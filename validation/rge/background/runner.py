"""Numerical all-16 UV -> all-F-at-MF -> scalar-only EFT1 batch.

Uses existing repository RGBeta expression evaluator, state/vector classes and
DOP853 ODE solvers. B does not perform Wilson evolution or scalar matching.
"""
from __future__ import annotations
import sys as _v59_sys
import sys as _v59_sys

from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import subprocess
import traceback
from typing import Any, Mapping

import numpy as np

from validation.rge.background.contracts import (MIXED, SELF, MODELS, HEAVY, ContractError,
                        DEFAULT_BATCH1, check_pair, check_finite, encode_complex,
                        hash_file, read_json, safe_run_id, save_json, tag,
                        verify_batch1_provenance)
from validation.rge.background.contracts import (evaluate_formal_llss, evaluate_mixed_native_candidate,
                      check_external_hard_matching)


@dataclass(frozen=True)
class Options:
    root: Path
    run_id: str = 'B_all16_qualitative_v1'
    batch1: str = DEFAULT_BATCH1
    mu_uv: float = 1e6
    mu_f: float = 1e5
    mu_s: float = 1e3
    uv_samples: int = 17
    eft1_samples: int = 33
    rtol: float = 1e-8
    atol: float = 1e-11
    hard_matching_root: str | None = None
    force: bool = False

    def validated(self) -> 'Options':
        safe_run_id(self.run_id)
        if not (math.isfinite(self.mu_uv) and math.isfinite(self.mu_f)
                and math.isfinite(self.mu_s)
                and self.mu_uv > self.mu_f > self.mu_s > 0):
            raise ContractError('Required scale hierarchy mu_UV > MF > MS > 0')
        if min(self.uv_samples, self.eft1_samples) < 3:
            raise ContractError('Need at least three samples in each segment')
        if not (0 < self.rtol <= 1e-3 and 0 < self.atol <= 1e-5):
            raise ContractError('Invalid ODE tolerances')
        return self


def _git(root: Path, *args: str) -> str | None:
    try:
        p = subprocess.run(['git', *args], cwd=root, capture_output=True,
                           check=True, timeout=8)
        return p.stdout.decode('utf-8', 'replace').strip()
    except (OSError, subprocess.SubprocessError):
        return None


def _matrix_pattern(name: str, model: str) -> np.ndarray:
    """Three-generation, complex and non-diagonal, deterministic benchmark.

    No fit, no PMNS/CKM claim. Nonzero allowed channels are distinguished;
    MF remains diagonal initially (a valid heavy mass basis at mu_UV).
    """
    if name in ('yu', 'yd', 'ye'):
        diagonal = {'yu': [1.3e-5, 4.8e-3, .79],
                    'yd': [2.4e-5, 4.5e-4, .021],
                    'ye': [2.9e-6, 5.9e-4, .010]}[name]
        y = np.diag(np.asarray(diagonal, dtype=complex))
        y[0,1] = 0.005 * diagonal[1] * (1+0.32j)
        y[1,2] = 0.003 * diagonal[2] * (1-0.24j)
        y[2,0] = 0.002 * diagonal[2] * (1+0.17j)
        return y
    if name in ('y1','y2','y1Conj','y2Conj'):
        fi = MODELS.index(model)
        factor = {'y1': .028,'y2': .023,'y1Conj': .014,'y2Conj': .016}[name]
        phase = 0.15 + 0.015 * fi
        return factor * np.asarray([
            [1+.11j, .20-.14j, .08+.06j],
            [.14+.12j, .86-.06j, .19+.13j],
            [.07-.17j, .12+.05j, 1.04+.09j]], dtype=complex) * np.exp(1j*phase)
    raise ContractError(f'Not a Yukawa matrix: {name}')


def _bench_overrides(model: str, beta_names: list[str], opts: Options) -> dict:
    """Named benchmark values; every unknown required beta is still rejected
    by GeneralRunningBenchmark.initial_state/spec_for (never zero-filled)."""
    result: dict[str, Any] = {}
    for name in beta_names:
        if name in ('yu','yd','ye','y1','y2','y1Conj','y2Conj'):
            result[name] = encode_complex(_matrix_pattern(name, model))
        elif name == 'MF':
            result[name] = encode_complex(np.diag(
                [0.91 * opts.mu_f, 1.00 * opts.mu_f, 1.09 * opts.mu_f]).astype(complex))
        elif name == 'mS1Sq':
            result[name] = (1.32*opts.mu_s)**2
        elif name == 'mS2Sq':
            result[name] = (1.47*opts.mu_s)**2
        elif name.startswith('muT3General'):
            # Do not invent phase-removal arguments for neutral self-bilinears.
            result[name] = {'real': 0.013 * opts.mu_s**2,
                            'imag': 0.004 * opts.mu_s**2}
        elif name == 'lambdaT3':
            result[name] = {'real': 0.015, 'imag': 0.005}
        elif name.startswith('lambdaT3GeneralQ'):
            # Independent quartics, with genuinely complex phases.
            idx = sum(ord(ch) for ch in name) % 13
            result[name] = {'real': .006 + idx * .00035,
                            'imag': .001 + (idx % 5) * .0002}
        elif name in ('gY','g2','g3','lambdaH'):
            result[name] = {'gY': .36,'g2': .64,'g3': 1.04,'lambdaH': .13}[name]
        # Baseline in the source-verified benchmark initializer handles the
        # remaining real and complex scalar potential coordinates. There are
        # NO unrepresented beta keys, because initial_state enforces closure.
    return result


def _snapshot(trajectory: Any, environment: Any, names: list[str]
              ) -> dict[str, np.ndarray]:
    result: dict[str, np.ndarray] = {}
    for i, _ in enumerate(trajectory.mu_gev):
        state = trajectory.state_at_index(i)
        env = environment(state)
        if set(env) != set(names):
            raise ContractError('Saved trajectory state keys differ from native beta inventory: '
                                f'missing={sorted(set(names)-set(env))}, '
                                f'extra={sorted(set(env)-set(names))}')
        for name in names:
            result.setdefault(name, []).append(np.asarray(env[name], dtype=np.complex128))
    stacked = {name: np.stack(values).astype(np.complex128)
               for name, values in result.items()}
    check_finite(*stacked.values())
    return stacked


def _endpoint_fingerprint(uv: Mapping[str, np.ndarray], names: list[str]) -> str:
    h = hashlib.sha256()
    for name in sorted(names):
        h.update(name.encode('utf-8') + b'\x00')
        a = np.ascontiguousarray(uv[name][-1], dtype=np.complex128)
        h.update(str(a.shape).encode('ascii') + b'\x00')
        h.update(a.tobytes())
    return h.hexdigest()


def _save_npz(path: Path, arrays: Mapping[str, np.ndarray]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.stem + '.partial.npz')
    np.savez_compressed(tmp, **arrays)
    tmp.replace(path)


def _input_paths(opts: Options, model: str) -> tuple[Path, Path, Path, Path]:
    batch = opts.root / opts.batch1
    t = tag(model)
    return (batch / 'models' / f'{t}.json', batch / 'rgbeta' / t / 'uv.json',
            batch / 'rgbeta' / t / 'eft1.json', batch)


def _manifest_base(model: str, opts: Options) -> dict:
    return {'schema': 't3-parallel-B-background-v1', 'model': model,
            'input_scales_gev': {'UV':opts.mu_uv,'F':opts.mu_f,'S':opts.mu_s},
            'eft_order': ['UV', 'integrate_ALL_F_together_at_MF',
                          'EFT1_with_S1_and_S2_active', 'C_joint_scalar_matching_not_performed'],
            'numerical_scheme': 'MSbar one-loop candidate RGBeta report_betas; t=ln(mu)',
            'renormalisable_matching_at_F': 'tree-level identity projection of common scalar/SM couplings; one-loop finite renormalisable hard threshold not computed',
            'scalar_basis': 'native RGBeta invariant coordinates; no certified Matchete dictionary',
            'mass_basis': 'initial diagonal positive heavy MF; UV one-loop matrix running; heavy singular/Takagi values at MF',
            'SM_yukawa_basis': 'complex 3x3 numerical input; not a fitted physical CKM basis',
            'full_general_symmetry_certified': False,
            'matchete_rgbeta_coupling_dictionary_certified': False,
            'dimension_five_running_performed': False,
            'scalar_matching_performed': False,
            'complete_one_loop_matching': False,
            'physical_neutrino_mass_claim': False}


def run_one(opts: Options, model: str) -> dict:
    from Numerical.Pipeline import initial_state
    from Numerical.running import state_environment
    from Numerical.running import (
        intermediate_scalar_state_environment)
    from Numerical.Pipeline import (
        build_intermediate_scalar_boundary)
    from Numerical.running import run_uv_segment
    from Numerical.running import run_intermediate_scalar_segment

    opts.validated()
    if model not in MODELS:
        raise ContractError(f'Invalid model: {model}')
    out = opts.root/'output/parallel_t3/background'/opts.run_id/tag(model)
    if out.exists() and not opts.force:
        # Never silently overwrite an earlier completed/partially blocked run.
        raise ContractError(f'Output already exists: {out}; choose new run-id '
                            'or use --force to rebuild only Workstream B output')
    out.mkdir(parents=True, exist_ok=True)
    if opts.force:
        # Only output files owned by B; clear stale success when retry blocks.
        for filename in ('background.npz','background_manifest.json',
                         'fermion_boundary_formal.npz','fermion_boundary_manifest.json',
                         'blocker.json'):
            (out/filename).unlink(missing_ok=True)
    record_path, uv_path, eft_path, batch = _input_paths(opts, model)
    record, uv_json, eft_json = [read_json(p) for p in (record_path, uv_path, eft_path)]
    names_uv, names_eft = check_pair(model, uv_json, eft_json)
    provenance = verify_batch1_provenance(opts.root, batch, model, record,
                                          uv_path, eft_path)
    overrides = _bench_overrides(model, names_uv, opts)
    declared, state = initial_state(uv_json, mu_uv=opts.mu_uv, mu_f=opts.mu_f,
                                    mu_s=opts.mu_s, overrides=overrides)
    if declared != model:
        raise ContractError('Benchmark initializer returned the wrong model')
    uv_scales = np.geomspace(opts.mu_uv, opts.mu_f, opts.uv_samples)
    eft_scales = np.geomspace(opts.mu_f, opts.mu_s, opts.eft1_samples)
    uv_run = run_uv_segment(state, uv_json, opts.mu_f,
                            save_scales_gev=uv_scales, rtol=opts.rtol, atol=opts.atol)
    state_f = uv_run.final_state
    at_f = build_intermediate_scalar_boundary(state_f, matching_scale_gev=opts.mu_f)
    eft_run = run_intermediate_scalar_segment(
        at_f, eft_json, opts.mu_s, save_scales_gev=eft_scales,
        rtol=opts.rtol, atol=opts.atol)
    uv_snap = _snapshot(uv_run, state_environment, names_uv)
    eft_snap = _snapshot(eft_run, intermediate_scalar_state_environment, names_eft)
    for name in names_eft:
        if not np.allclose(uv_snap[name][-1], eft_snap[name][0], atol=1e-9, rtol=1e-11):
            raise ContractError(f'{model}: discontinuous common coupling at MF: {name}')
    if HEAVY & set(eft_snap):
        raise ContractError(f'{model}: heavy F still active in saved EFT1')
    if not all(np.isfinite(v).all() for v in [uv_run.y, eft_run.y]):
        raise ContractError(f'{model}: nonfinite RGE trajectory')
    if (np.max(np.abs(uv_snap['gY'])) >= 4*math.pi or
        np.max(np.abs(eft_snap['gY'])) >= 4*math.pi):
        raise ContractError(f'{model}: gauge coupling nonperturbative')
    # A rough numerical benchmark veto, not a proof of vacuum stability.
    for stage in (uv_snap, eft_snap):
        for name, value in stage.items():
            if name.startswith('lambda') and np.max(np.abs(value)) >= 4*math.pi:
                raise ContractError(f'{model}: quartic {name} exceeds 4pi')
    uv_hash = _endpoint_fingerprint(uv_snap, names_uv)
    arrays = {'mu_uv_gev': np.asarray(uv_run.mu_gev, dtype=np.float64),
              'mu_eft1_gev': np.asarray(eft_run.mu_gev, dtype=np.float64),
              't_uv': np.asarray(uv_run.t, dtype=np.float64),
              't_eft1': np.asarray(eft_run.t, dtype=np.float64)}
    arrays.update({f'uv__{n}': x for n,x in uv_snap.items()})
    arrays.update({f'eft1__{n}': x for n,x in eft_snap.items()})
    _save_npz(out/'background.npz', arrays)
    manifest = _manifest_base(model, opts)
    manifest.update({
        'status': 'CandidateRenormalisableBackgroundSuccess',
        'input_provenance': provenance,
        'local_git_head': _git(opts.root,'rev-parse','HEAD'),
        'local_git_working_tree': _git(opts.root,'status','--short'),
        'beta_symbol_order_uv': names_uv, 'beta_symbol_order_eft1': names_eft,
        'beta_symbols_uv': {n: {'kind':'complex128', 'shape_per_sample':list(uv_snap[n].shape[1:])}
                            for n in names_uv},
        'beta_symbols_eft1': {n: {'kind':'complex128', 'shape_per_sample':list(eft_snap[n].shape[1:])}
                              for n in names_eft},
        'UV_endpoint_sha256': uv_hash,
        'benchmark_input_overrides': overrides,
        'complete_initial_uv_values': encode_complex(state_environment(state)),
        'SM_at_MS_gauge': {n:float(eft_snap[n][-1].real) for n in ('gY','g2','g3')},
        'scalar_coordinates_at_MS': {
            n: encode_complex(eft_snap[n][-1]) for n in names_eft
            if n.startswith('lambda') or n.startswith('mS') or n.startswith('muT3')},
        'scalar_mass_matrix_at_MS_status':
            'coordinate_values_only; require Workstream C exact CG/basis map',
        'neutral_self_bilinear_complex_phase':
            'not_certified_by_native_real_splitting' if model in SELF else 'not_applicable',
        'mixed_scalar_mass_basis':
            'requires_Workstream_C_native_XY_adapter' if model in MIXED else 'not_applicable',
        'UV_ODE': {'success':uv_run.solver_success, 'nfev':uv_run.nfev,
                   'message':uv_run.solver_message},
        'EFT1_ODE': {'success':eft_run.solver_success, 'nfev':eft_run.nfev,
                     'message':eft_run.solver_message},
        'background_npz_sha256':hash_file(out/'background.npz'),
        'numerical_engine_source_sha256': {
            relative: hash_file(opts.root/relative) for relative in (
                'Numerical/running/IVP.py',
                'Numerical/State.py',
                'Numerical/Pipeline.py',
                'Numerical/interfaces/RGBetaInputs.py',
                'Numerical/running/Renormalisable.py',
                'Numerical/running/BetaFunctions.py',
            )},
        'last_eft1_sample_is_MS': bool(np.isclose(eft_run.mu_gev[-1], opts.mu_s)),
        'all_fermion_betas_removed_at_MF': sorted(set(names_uv)-set(names_eft)),
        'common_state_continuity_at_MF': True,
    })
    save_json(out/'background_manifest.json', manifest)
    f_manifest = {'schema':'t3-parallel-B-fermion-boundary-v1', 'model':model,
                  'mu_F_gev':opts.mu_f, 'same_run_uv_state_sha256':uv_hash,
                  'formal_LLsS_tree_available':False,
                  'hard_C5_status':'hard_C5_unavailable',
                  'hard_C5_is_physically_zero':None,
                  'complete_one_loop_matching':False,
                  'gammaCC_to_weyl_signed_conversion_certified':False,
                  'active_BSM_fields_below_MF':['S1','S2'],
                  'all_three_heavy_fermions_decoupled_at_single_MF':True,
                  'fermion_matching_source_basis':'Matchete GammaCC source, not canonical Weyl'}
    boundary_status = 'Blocked_MissingFThreshold'
    b_arrays: dict[str, np.ndarray] = {}
    try:
        if model in MIXED:
            b_arrays, detail = evaluate_mixed_native_candidate(
                model, state_f, at_f, root=opts.root, mf=opts.mu_f)
            boundary_status = 'FormalNativeMixedXYFermionTreeCandidate'
        else:
            b_arrays, detail = evaluate_formal_llss(
                model, state_f, root=opts.root, batch=batch,
                record=record, mf=opts.mu_f)
            boundary_status = 'FormalSourceExactFermionTreeLLSS'
        f_manifest.update(detail)
        f_manifest['formal_LLsS_tree_available'] = True
    except Exception as exc:
        # Boundary can fail independently of the completed renormalisable run.
        # Preserve exact reason and all RGE output. NEVER replace by a proxy.
        boundary_status = 'Blocked_'+type(exc).__name__
        f_manifest.update({'blocker':str(exc),
                           'traceback_tail':traceback.format_exc(limit=4)})
    if opts.hard_matching_root is not None:
        try:
            hroot = opts.root / opts.hard_matching_root / tag(model)
            hard, hmeta = check_external_hard_matching(
                hroot/'hard_C5.npz', hroot/'hard_C5_manifest.json', model=model,
                mf=opts.mu_f, uv_state_sha=uv_hash)
            b_arrays['C5_hard_external'] = hard
            f_manifest['hard_C5_status'] = 'external_independent_one_loop_candidate'
            f_manifest['hard_C5_basis'] = hmeta['basis']
            f_manifest['hard_C5_manifest_sha256'] = hash_file(hroot/'hard_C5_manifest.json')
            # Hard LLHH alone is not proof of other hard operators or completeness.
        except Exception as exc:
            f_manifest['hard_C5_status'] = 'hard_C5_requested_but_blocked'
            f_manifest['hard_C5_blocker'] = str(exc)
    if b_arrays:
        _save_npz(out/'fermion_boundary_formal.npz', b_arrays)
        f_manifest['fermion_boundary_npz_sha256'] = hash_file(out/'fermion_boundary_formal.npz')
    f_manifest['status'] = boundary_status
    save_json(out/'fermion_boundary_manifest.json', f_manifest)
    return {'model':model,'tag':tag(model), 'background':manifest['status'],
            'fermion_boundary':boundary_status,
            'hard_C5_status':f_manifest['hard_C5_status'],
            'model_output':str(out.relative_to(opts.root))}


def run_all(opts: Options, models: tuple[str,...] = MODELS) -> dict:
    opts.validated()
    root_out = opts.root/'output/parallel_t3/background'/opts.run_id
    root_out.mkdir(parents=True, exist_ok=True)
    summary = {'schema':'t3-parallel-B-batch-v1','run_id':opts.run_id,
               'created_utc':datetime.now(timezone.utc).isoformat(),
               'local_repo':str(opts.root), 'models_requested':list(models),
               'input_batch1_root':opts.batch1,
               'physics_scope': 'one-loop candidate renormalisable UV and EFT1 + formal F-tree LLSS only',
               'model_results':{}}
    for model in models:
        print(f'B {model}: start', flush=True)
        try:
            row = run_one(opts, model)
        except Exception as exc:
            row = {'model':model, 'tag':tag(model),
                   'background':'Blocked_'+type(exc).__name__,
                   'fermion_boundary':'NotAttempted_BackgroundFailed',
                   'hard_C5_status':'hard_C5_unavailable',
                   'blocker':str(exc),'traceback_tail':traceback.format_exc(limit=5)}
            out = root_out / tag(model)
            out.mkdir(parents=True,exist_ok=True)
            save_json(out/'blocker.json',row)
        summary['model_results'][model] = row
        save_json(root_out/'summary.json', summary)
        print(f"B {model}: {row['background']} / {row['fermion_boundary']}",flush=True)
    summary['completed_utc'] = datetime.now(timezone.utc).isoformat()
    summary['background_success_count'] = sum(
        r['background']=='CandidateRenormalisableBackgroundSuccess'
        for r in summary['model_results'].values())
    summary['formal_f_tree_success_count'] = sum(
        r['fermion_boundary'] in ('FormalSourceExactFermionTreeLLSS',
                                    'FormalNativeMixedXYFermionTreeCandidate')
        for r in summary['model_results'].values())
    save_json(root_out/'summary.json', summary)
    return summary


# RunT3All16CoupledLLSS independent reference
runt3all16coupledllss__doc = 'Run baseline one-loop scalar-EFT flow and simultaneous scalar decoupling.'



import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from Numerical.running import evaluate_inputform_expression
from Numerical.Pipeline import _baseline
from validation.rge.background.contracts import decode_native
from validation.rge.background.contracts import encode_native
from validation.matching.NativeExpressionChecks import split_matchete_sum
from validation.rge.wilson.MasterBoundary import sm_yukawa_tensor
from Numerical.matching.ScalarMatching import bubble_amplitude, extract_lepton_sectors, project_master
from Numerical.matching.ScalarMatching import mass_eigenbasis, scalar_gauge_ward_residuals
from validation.matching.scalar.bc_majorana_scalar import fermion_gauge_matching
from validation.matching.scalar.bc_majorana_scalar import fermion_lepton_matching
from validation.matching.scalar.bc_majorana_scalar import scalar_threshold_audit
from validation.rge.wilson.basis import embed_c5
from validation.rge.background.ScalarTensorReference import decode_3, higgs_quartic, original_scalar_generators
from validation.rge.wilson.basis import F_LABELS, fermion_gauge_generators
from validation.rge.background.ContinuousScalarReference import beta
from validation.rge.background.ContinuousScalarReference import evolve
from validation.rge.background.ContinuousScalarReference import gauge_tensors
from validation.rge.background.ContinuousScalarReference import higgs_lambda
from validation.rge.background.ContinuousScalarReference import three_pairings
from Numerical.running.WilsonBeta import Couplings
from Numerical.running.Wilson import TensorBasis, gauge_ward_residual
from Numerical.running.WilsonBeta import six_term_beta_total
from RGE.running.weinberg.WeinbergRGE import sm_weinberg_beta
from validation.matching.fermion.CheckT3All16LLSSQuartic import classes, native_two_yukawa, potential_channels, sum_heavy
from validation.matching.fixed_order_references import ALL_MODELS
from validation.matching.fixed_order_references import HBAR
from validation.matching.fixed_order_references import MASSES
from validation.matching.fixed_order_references import MU_F
from validation.matching.fixed_order_references import MU_S
from validation.matching.fixed_order_references import PORTAL
from validation.matching.fixed_order_references import REPRESENTATIONS
from validation.matching.fixed_order_references import SCALAR_SQUARES
from validation.matching.fixed_order_references import TOL
from validation.matching.fixed_order_references import archived_data_dir
from validation.matching.fixed_order_references import encode
from validation.matching.fixed_order_references import insist
from validation.matching.fixed_order_references import model_audit
from validation.matching.fixed_order_references import original_basis
from validation.matching.fixed_order_references import portal_tensor
from validation.matching.fixed_order_references import quartic_tensor
from validation.matching.fixed_order_references import read_json as runt3all16coupledllss__read_json
from validation.matching.fixed_order_references import relative
from validation.matching.fixed_order_references import sha
from validation.matching.fixed_order_references import tensor
from validation.matching.ReferenceContracts import run_reference_smeft
from validation.matching.fermion.RunT3GeneralFThresholdBatch import combine
from validation.matching.fermion.RunT3GeneralFThresholdBatch import load_archive
from validation.matching.fermion.RunT3GeneralFThresholdBatch import load_live
from validation.matching.fermion.RunT3GeneralFThresholdBatch import project
from validation.matching.fermion.RunT3GeneralFThresholdBatch import registry
from validation.rge.background.GeneralT3ScalarRGState import common_scalar_scale
from validation.matching.fermion.bc_majorana_llss import llss
from validation.rge.wilson.workflow import beta_small
from validation.matching.fermion.FiniteCorrections import match_fermion_scalar

HIGGS = np.arange(4)
ROOT = Path(__file__).resolve().parents[3]
SM_NAMES = ("gY", "g2", "g3", "lambdaH", "ye", "yu", "yd")
LEPTON_LABELS = tuple(label for label in F_LABELS if label.startswith(("L[", "ec[")))
LEPTON_BLOCK = np.array([F_LABELS.index(label) for label in LEPTON_LABELS])
LEPTONS = np.array([[LEPTON_LABELS.index(f"L[{p},{w}]") for w in (1, 2)] for p in (1, 2, 3)])
INIT_QUARTIC = 0.03


def boundary(model, sm, values, indexed_path):
    """Assemble the native tree and all baseline finite Wilson boundary pieces."""
    data = archived_data_dir(model)
    wilson_path = data / "eft1_after_F_wilson_seed.json"
    potential_path = data / "eft1_after_F_scalar_quartic_seed.json"
    tree_path = data / "eft1_after_F_tree_inputform.txt"
    loop_path = data / "eft1_after_F_one_loop_inputform.txt"
    wilson, potential = runt3all16coupledllss__read_json(wilson_path), runt3all16coupledllss__read_json(potential_path)
    cgs = registry([*potential["CGRegistry"], *wilson["CGRegistry"]])
    basis = original_basis(model)
    d1, d2, _ = REPRESENTATIONS[model[0]]
    size = basis.total_dimension
    tensor_basis = TensorBasis(len(LEPTON_LABELS), size, tuple(map(tuple, LEPTONS)), tuple(HIGGS))
    heavy = np.arange(4, size)
    lepton_heavy = np.ix_(LEPTONS.ravel(), LEPTONS.ravel(), heavy, heavy)

    tree_by_f = np.zeros((len(MASSES), 6, 6, len(heavy), len(heavy)), complex)
    for row in llss(tree_path, loop=False):
        chirality, coeff = tensor(row, cgs, basis, values, "tree")
        if chirality == "PL":
            tree_by_f += coeff[:, :, :, 4:, 4:]
    tree = sum_heavy(1 / MASSES, tree_by_f)
    reference = model_audit(model, values)
    hard_hh = decode_3(reference["C5_GeVinv"]["F_hard"])
    pieces = {"tree_and_hard_LLHH": embed_c5(hard_hh, tensor_basis)}
    pieces["tree_and_hard_LLHH"][lepton_heavy] = tree

    grouped, _ = classes(llss(loop_path, loop=True))
    q_f = portal_tensor(potential, d1, d2) + sm["lambdaH"] * higgs_quartic(size)
    channels = {"gL": sm["g2"]**2, "gY": sm["gY"]**2}
    for name, rows in potential_channels(potential).items():
        q_f += INIT_QUARTIC * quartic_tensor(potential, rows, d1, d2, name, 1.)
        channels[name] = INIT_QUARTIC
    for name, coupling in channels.items():
        if name not in grouped:
            continue
        coeff = native_two_yukawa(grouped[name], name, cgs, basis, values, tree_by_f.shape)
        kernel = sum_heavy(1 / MASSES, coeff["PL", "constant"])
        kernel += sum_heavy(2 * np.log(MU_F / MASSES) / MASSES, coeff["PL", "log"])
        part = "finite_gauge" if name in ("gL", "gY") else "finite_scalar_quartic"
        if part not in pieces:
            pieces[part] = np.zeros_like(pieces["tree_and_hard_LLHH"])
        pieces[part][lepton_heavy] += HBAR * coupling * kernel

    if indexed_path is None:
        # Internal numerical regression using the common-mass archive.
        live, _ = load_archive(model)
        y4 = combine(project(live, values, np.full_like(MASSES, MU_F), MU_F))
        indexed_tree_residual = None
    else:
        live, _ = load_live(indexed_path, model)
        y4 = combine(project(live, values, MASSES, MU_F))
        indexed_tree_residual = relative(tree, y4["PL", "tree"])
        insist(indexed_tree_residual < TOL, f"{model}: indexed tree and portal reference disagree")
    pieces["finite_four_Yukawa"] = np.zeros_like(pieces["tree_and_hard_LLHH"])
    pieces["finite_four_Yukawa"][lepton_heavy] = y4["PL", "hard"]
    mass = np.diag(np.r_[np.full(4, -0.5 * sm["lambdaH"] * 246.22**2),
                        np.repeat(SCALAR_SQUARES, (2 * d1, 2 * d2))])
    return pieces, q_f, mass, reference, indexed_tree_residual


def coupling_factory(model):
    fermions = fermion_gauge_generators()
    scalars = original_scalar_generators(model)
    sectors = {
        name: tuple(zip(fermions[group], scalars[group]))
        for group, name in (("SU2", "g2"), ("U1", "gY"), ("SU3", "g3"))
    }
    reduced = {name: tuple((t[np.ix_(LEPTON_BLOCK, LEPTON_BLOCK)], theta) for t, theta in pairs)
               for name, pairs in sectors.items()}

    def at(sm, q, *, full=False):
        y = sm_yukawa_tensor({key: sm[key].conj() for key in ("ye", "yu", "yd")}, tuple(F_LABELS))
        if len(q) > y.shape[-1]:
            y = np.pad(y, ((0, 0), (0, 0), (0, len(q) - y.shape[-1])))
        if full:
            return Couplings(y, q, tuple((sm[name], pairs) for name, pairs in sectors.items()))
        small = Couplings(y[LEPTON_BLOCK[:, None], LEPTON_BLOCK], q,
                          tuple((sm[name], pairs) for name, pairs in reduced.items()))
        trace = 3 * sum(np.vdot(sm[name], sm[name]).real for name in ("yu", "yd"))
        return small, np.diag(np.r_[np.full(4, trace), np.zeros(len(q) - 4)])

    return at


def lepton_reduction_check(c, point, full):
    size = c.shape[-1]
    indices = np.ix_(LEPTON_BLOCK, LEPTON_BLOCK, range(size), range(size))
    embedded = np.zeros((len(F_LABELS), len(F_LABELS), size, size), complex)
    embedded[indices] = c
    got = six_term_beta_total(embedded, full)
    expected = np.zeros_like(got)
    expected[indices] = beta_small(c, point)
    return relative(expected, got)


def transport(seeds, point, *, rtol, mu_s=MU_S, mu_f=MU_F):
    initial = np.stack(seeds)
    norms = np.linalg.norm(initial.reshape(len(initial), -1), axis=1)
    scale = np.where(norms > 0, norms, 1.)[:, None, None, None, None]

    def rhs(t, flat):
        background = point(t)
        derivative = [beta_small(c, background) for c in flat.reshape(initial.shape)]
        return (HBAR * np.stack(derivative)).ravel()

    out = solve_ivp(rhs, (np.log(mu_f), np.log(mu_s)), (initial / scale).ravel(),
                    rtol=rtol, atol=rtol * 1e-4, method="DOP853", max_step=0.8)
    insist(out.success and np.isfinite(out.y).all(), "Wilson evolution failed")
    return out.y[:, -1].reshape(initial.shape) * scale, out.nfev


def scalar_match(wilson, quartic, mass, *, tree=None, mu_s=MU_S):
    """Match all scalar eigenstates together, using evolved LLSS unless tree is supplied."""
    size = len(mass)
    args = (LEPTONS, HIGGS, np.arange(4, size))
    hh, ss = extract_lepton_sectors(wilson, *args, number_of_real_scalars=size)
    if tree is not None:
        _, ss = extract_lepton_sectors(tree, *args, number_of_real_scalars=size)
    bubble = bubble_amplitude(ss, quartic[:4, :4, 4:, 4:], mass[4:, 4:], mu_s, detailed=False)
    return project_master(hh + bubble["amplitude"], tolerance=1e-9)[0], bubble["masses2"]


def run_smeft(c5, sm, low, *, mu_s=MU_S):
    point = {"scale_GeV": mu_s, "no_heavy_fermions_active": True,
             "native_eft1_rgbeta_couplings_at_muS": encode_native(sm)}
    result = run_reference_smeft(c5, point, low, boundary="T3 baseline real-scalar component matching",
                        status="All16CoupledScalarEFTBaseline")
    result["renormalisable_boundary"] = "Tree continuity from the evolved scalar-EFT endpoint"
    return result


def rgbeta_scalar_control(model, sm, mass, formulas, gauge):
    """Compare independent scalar beta projections where the archive basis is explicit."""
    d1, _, _ = REPRESENTATIONS[model[0]]
    split = 4 + 2 * d1
    species = np.repeat((0, 1, 2), (4, split - 4, len(mass) - split))
    projectors = [np.diag(species == i).astype(float) for i in (0, 1, 2)]
    control = {
        "lambdaH": (0, 0, sm["lambdaH"]),
        "lambdaS1": (1, 1, 0.07), "lambdaS2": (2, 2, 0.10),
        "lambdaH1": (0, 1, 0.03), "lambdaH2": (0, 2, 0.05), "lambda12": (1, 2, 0.08),
    }
    q = np.zeros((len(mass),) * 4)
    for a, b, value in control.values():
        u, v = projectors[a], projectors[b]
        term = np.einsum("ij,kl->ijkl", u, v)
        q += value * three_pairings(term if a == b else term + term.transpose(2, 3, 0, 1))
    mass = mass.copy()
    mass[:4, :4] = 0.
    env = {**dict.fromkeys(formulas, 0.), **sm, **{key: item[2] for key, item in control.items()},
           "mS1Sq": mass[4, 4], "mS2Sq": mass[split, split]}
    _, d_mass, d_q = beta(sm, mass, q, gauge)
    checks = {f"RGBeta_{name}": relative(value, evaluate_inputform_expression(formulas[name], env))
              for name, value in (("mS1Sq", d_mass[4, 4]), ("mS2Sq", d_mass[split, split]),
                                  ("lambdaH", higgs_lambda(d_q)))}
    potential = runt3all16coupledllss__read_json(archived_data_dir(model) / "eft1_after_F_scalar_quartic_seed.json")
    portal = portal_tensor(potential, d1, (len(mass) - split) // 2)
    _, _, with_portal = beta(sm, mass, q + portal, gauge)
    expected = evaluate_inputform_expression(formulas["lambdaT3"], {**env, "lambdaT3": PORTAL}) / PORTAL
    got = np.vdot(portal, with_portal - d_q) / np.vdot(portal, portal)
    checks["RGBeta_portal_linear_beta"] = relative(got, expected)
    return checks


def audit(model, indexed_path, low, *, finite_thresholds=False, fermion_scalar=False):
    finite_thresholds = finite_thresholds or fermion_scalar
    sm = {name: _baseline(name, mu_f=MU_F, mu_s=MU_S) for name in SM_NAMES}
    rng = np.random.default_rng(42)
    values = {name: .15 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))) for name in ("y1", "y2")}
    pieces, q_f, mass_f, reference, tree_check = boundary(model, sm, values, indexed_path)
    gauge = gauge_tensors(model)
    rgb_path = archived_data_dir(model) / "eft1_rgbeta_rge.json"
    formulas = runt3all16coupledllss__read_json(rgb_path)["report_betas"]
    beta_sm, _, _ = beta(sm, mass_f, q_f, gauge)
    checks = {f"RGBeta_{name}": relative(beta_sm[name], evaluate_inputform_expression(formulas[name], sm))
              for name in beta_sm}
    checks.update(rgbeta_scalar_control(model, sm, mass_f, formulas, gauge))
    pure_h = sm["lambdaH"] * higgs_quartic(len(q_f))
    _, _, beta_pure_h = beta(sm, mass_f, pure_h, gauge)
    sm_args = {**{name: sm[name] for name in ("gY", "g3", "ye", "yu", "yd")},
               "g2_value": sm["g2"], "lambdaH_value": sm["lambdaH"]}
    checks["SM_limit_lambdaH"] = relative(higgs_lambda(beta_pure_h),
                                          sm_weinberg_beta(**sm_args, K=np.zeros((3, 3)))[3])

    point = coupling_factory(model)
    inputs = point(sm, q_f)
    initial = list(pieces.values())
    total_initial = sum(initial)
    base = initial[0]
    tree = base.copy()
    tree[:, :, :4, :4] = 0.
    q_uv, mass_uv = q_f, mass_f
    checks["reduced_vs_full_Wilson_beta"] = lepton_reduction_check(total_initial, inputs, point(sm, q_f, full=True))
    only_hh = base - tree
    beta_hh = beta_small(only_hh, point(sm, pure_h))
    hh, _ = extract_lepton_sectors(beta_hh, LEPTONS, HIGGS, np.arange(4, len(q_f)),
                                   number_of_real_scalars=len(q_f))
    checks["SM_limit_Weinberg"] = relative(project_master(hh)[0],
                                           sm_weinberg_beta(**sm_args, K=decode_3(reference["C5_GeVinv"]["F_hard"]))[-1])
    if tree_check is not None:
        checks["live_vs_archive_tree"] = tree_check

    sm_f = sm
    threshold_report = {}
    threshold_sources = {}
    if finite_thresholds:
        data = archived_data_dir(model)
        uv_path = data / "uv_rgbeta_rge.json"
        source = data / "eft1_after_F_one_loop_inputform.txt"
        rows = split_matchete_sum(source.read_text(encoding="utf-8-sig"))
        delta, fermion_checks = fermion_gauge_matching(
            runt3all16coupledllss__read_json(uv_path), {"report_betas": formulas}, rows,
            sm, MASSES, MU_F,
        )
        checks.update(fermion_checks)
        delta_ye, lepton_checks = fermion_lepton_matching(
            (data / "eft1_after_F_tree_inputform.txt").read_text(encoding="utf-8-sig"),
            rows, sm["ye"], values, MASSES, MU_F,
        )
        checks.update(lepton_checks)
        sm_f = {**sm, **{key: sm[key] + value for key, value in delta.items()}}
        sm_f["ye"] = sm["ye"] + delta_ye
        threshold_report["fermion_gauge_shift_below_minus_above"] = delta
        threshold_report["fermion_Ye_shift_below_minus_above"] = encode(delta_ye)
        threshold_sources[uv_path.name] = sha(uv_path)
    if fermion_scalar:
        scalars = np.arange(4, len(mass_f))
        llss_tree = tree[np.ix_(LEPTONS.ravel(), LEPTONS.ravel(), scalars, scalars)]
        mass_f, q_f, to_symmetric, threshold_checks, sources = match_fermion_scalar(
            ROOT, model, values, sm["ye"], MASSES, MU_F, mass_f, q_f, llss_tree, delta_ye, gauge[0]
        )
        initial = [to_symmetric @ c @ to_symmetric.T for c in initial]
        total_initial = sum(initial)
        threshold_report["fermion_scalar_matching"] = {
            "checks": threshold_checks,
            "scalar_masses_above_mu_F_GeV": np.sqrt(mass_eigenbasis(mass_uv[4:, 4:])[0]).tolist(),
            "scalar_masses_below_mu_F_GeV": np.sqrt(mass_eigenbasis(mass_f[4:, 4:])[0]).tolist(),
            "scalar_quartic_shift_norm": float(np.linalg.norm(q_f - q_uv)),
        }
        threshold_sources.update(sources)

    def solve(rtol, seeds):
        floor = min(MU_S, np.sqrt(mass_eigenbasis(mass_f[4:, 4:])[0].min()) / 2) if fermion_scalar else MU_S
        background, n_bg = evolve(model, sm_f, mass_f, q_f, MU_F, floor, rtol=rtol)
        mu_s, balance = common_scalar_scale(background, floor, upper=MU_F) if fermion_scalar else (MU_S, 0.)

        def at(t):
            g, _, q = background(float(np.clip(np.exp(t), floor, MU_F)))
            return point(g, q)

        result, n_w = transport(seeds, at, rtol=rtol, mu_s=mu_s)
        return background(mu_s), result, (n_bg, n_w), mu_s, balance

    (sm_s, mass_s, q_s), final, fine_evals, mu_s, balance = solve(1e-9, initial)
    (coarse_sm, coarse_mass, coarse_q), coarse, coarse_evals, coarse_mu_s, _ = solve(2e-7, [*initial, total_initial])
    if fermion_scalar:
        checks["scalar_scale_balance"] = balance
        checks["scalar_scale_solver_convergence"] = relative(coarse_mu_s, mu_s)
    strict = base + HBAR * np.log(mu_s / MU_F) * beta_small(tree, inputs)
    strict_c5, _ = scalar_match(strict, q_uv, mass_uv, tree=tree, mu_s=mu_s)
    checks["strict_vs_direct_UV"] = relative(strict_c5, decode_3(reference["C5_GeVinv"]["UV_radial_leading_power"]))
    checks["mass_solver_convergence"] = relative(coarse_mass, mass_s)
    checks["quartic_solver_convergence"] = relative(coarse_q, q_s)
    checks["SM_solver_convergence"] = max(relative(coarse_sm[key], sm_s[key]) for key in sm_s)
    checks["Wilson_solver_convergence"] = max(relative(a, b) for a, b in zip(coarse, final))
    checks["Wilson_superposition"] = relative(coarse[-1], coarse[:-1].sum(axis=0))
    for label, mass, q in (("initial", mass_f, q_f), ("endpoint", mass_s, q_s)):
        ward = scalar_gauge_ward_residuals(q, mass[4:, 4:], gauge[0])
        insist(ward["passed"], f"{model}: {label} scalar background fails the Ward test")
    total = final.sum(axis=0)
    checks["endpoint_Wilson_Ward"] = max(gauge_ward_residual(total, t, theta)
                                         for _, pairs in inputs[0].gauge[:2] for t, theta in pairs)
    c5, squared = scalar_match(total, q_s, mass_s, mu_s=mu_s)
    by_source = {name: scalar_match(c, q_s, mass_s, mu_s=mu_s)[0] for name, c in zip(pieces, final)}
    checks["scalar_matching_superposition"] = relative(sum(by_source.values()), c5)
    rotation = np.eye(len(mass_s))
    rotation[4:, 4:] = np.linalg.qr(rng.normal(size=mass_s[4:, 4:].shape))[0]
    rotated = np.einsum("ai,bj,ck,dl,ijkl->abcd", rotation, rotation, rotation, rotation, q_s, optimize=True)
    rotated_c5, _ = scalar_match(rotation @ total @ rotation.T, rotated, rotation @ mass_s @ rotation.T,
                                 mu_s=mu_s)
    checks["scalar_threshold_basis_covariance"] = relative(rotated_c5, c5)

    sm_below = sm_s
    if finite_thresholds:
        sm_below, scalar_report, scalar_checks = scalar_threshold_audit(mass_s, q_s, sm_s, gauge, mu_s)
        checks.update(scalar_checks)
        threshold_report["scalar_threshold"] = scalar_report
    insist(max(checks.values()) < 2e-8, f"{model}: running benchmark checks failed {checks}")

    low_all = run_smeft(c5, sm_below, low, mu_s=mu_s)
    low_base = run_smeft(by_source["tree_and_hard_LLHH"], sm_below, low, mu_s=mu_s)
    low_llss_shift = relative(decode_native(low_all["C5_low_GeVinv"]), decode_native(low_base["C5_low_GeVinv"]))
    if finite_thresholds:
        low_all["renormalisable_boundary"] = "Finite one-loop scalar-potential and gauge matching at muS"
        before = run_smeft(c5, sm_s, low, mu_s=mu_s)
        threshold_report["scalar_threshold_effect_on_low_C5"] = relative(
            decode_native(low_all["C5_low_GeVinv"]), decode_native(before["C5_low_GeVinv"])
        )
    return {
        "checks": checks,
        "four_Yukawa_input": "indexed split masses" if indexed_path is not None else "common-mass archive control",
        "low_scale_finite_LLSS_relative_shift": low_llss_shift,
        "running_vs_strict_relative_shift_at_muS": relative(c5, strict_c5),
        **({"mu_S_GeV": mu_s} if fermion_scalar else {}),
        "scalar_masses_GeV_at_muS": np.sqrt(squared).tolist(),
        "SMEFT": low_all,
        **({"renormalisable_thresholds": threshold_report} if finite_thresholds else {}),
        "C5_muS_GeVinv": {"total": encode(c5), "strict": encode(strict_c5),
                           **{key: encode(c) for key, c in by_source.items()}},
        "solver_evaluations": {"fine_background_and_Wilson": fine_evals, "coarse_background_and_Wilson": coarse_evals},
        "source_sha256": {**reference["source_sha256"], **threshold_sources, "eft1_rgbeta_rge.json": sha(rgb_path),
                          **({"indexed_llss.json": sha(indexed_path)} if indexed_path is not None else {})},
    }


def indexed_checksum_matches(source, fingerprint):
    raw = source.read_bytes()
    if sha256(raw).hexdigest() == fingerprint:
        return True
    lf = raw.replace(b"\r\n", b"\n")
    crlf = lf.replace(b"\n", b"\r\n")
    # Git normalises line endings when moving an export between Windows/Linux.
    return raw in (lf, crlf) and any(sha256(version).hexdigest() == fingerprint for version in (lf, crlf))


def indexed_source(model, run_dir, reuse_dirs, validated):
    row = validated["models"].get(model, {})
    insist(row.get("status") == "Passed", f"{model}: indexed threshold validation is pending")
    fingerprint = row["source_sha256"]["indexed_llss.json"]
    for directory in (run_dir, *reuse_dirs):
        path = directory / model / "indexed_llss.json"
        if path.is_file() and indexed_checksum_matches(path, fingerprint):
            return path
    raise FileNotFoundError(f"{model}: missing indexed source matching the validated checksum")


def main():
    parser = argparse.ArgumentParser(description=runt3all16coupledllss__doc)
    parser.add_argument("--indexed-run-dir", type=Path, required=True)
    parser.add_argument("--reuse-run-dir", type=Path, action="append", default=[])
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--model", choices=ALL_MODELS, action="append")
    parser.add_argument("--low-scale", type=float, default=91.1876)
    parser.add_argument("--finite-thresholds", action="store_true",
                        help="Apply finite gauge/Ye matching at muF and finite potential/gauge matching at muS")
    parser.add_argument("--fermion-scalar-matching", action="store_true",
                        help="Also match the scalar potential at muF and solve for a common scalar threshold")
    args = parser.parse_args()
    if not 0 < args.low_scale <= (MU_F if args.fermion_scalar_matching else MU_S):
        parser.error("--low-scale must be positive and at or below the matching scale")
    finite_thresholds = args.finite_thresholds or args.fermion_scalar_matching
    validated = runt3all16coupledllss__read_json(args.indexed_run_dir / "summary.json")
    chosen = dict.fromkeys(args.model or ALL_MODELS)
    results = {}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    for model in chosen:
        try:
            source = indexed_source(model, args.indexed_run_dir, args.reuse_run_dir, validated)
            row = audit(model, source, args.low_scale, finite_thresholds=finite_thresholds,
                        fermion_scalar=args.fermion_scalar_matching)
            row["validated_indexed_source_sha256"] = validated["models"][model]["source_sha256"]["indexed_llss.json"]
            results[model] = {"status": "Passed", **row}
            print(f"{model}: max check {max(row['checks'].values()):.3e}; "
                  f"finite LLSS impact at low scale {100 * row['low_scale_finite_LLSS_relative_shift']:.6f}%", flush=True)
            if finite_thresholds:
                thresholds = row["renormalisable_thresholds"]
                scalar = thresholds["scalar_threshold"]["finite_shift_below_minus_above"]
                print(f"  delta mH^2 {scalar['mH_squared_GeV2']:+.6g} GeV^2; "
                      f"delta lambdaH {scalar['lambdaH']:+.6e}; "
                      f"scalar-threshold low C5 shift {100*thresholds['scalar_threshold_effect_on_low_C5']:.6g}%",
                      flush=True)
            if args.fermion_scalar_matching:
                match = thresholds["fermion_scalar_matching"]
                print(f"  muS {row['mu_S_GeV']:.6g} GeV; fermion–scalar check {max(match['checks'].values()):.3e}; "
                      f"same-point strict UV residual {row['checks']['strict_vs_direct_UV']:.3e}", flush=True)
        except (OSError, ValueError, RuntimeError, KeyError) as error:
            results[model] = {"status": "Failed", "reason": str(error)}
            print(f"{model}: FAILED, {error}", flush=True)
        count_passed = sum(r["status"] == "Passed" for r in results.values())
        report = {
            "requested": len(chosen), "passed": count_passed, "failed": len(results) - count_passed,
            "pending": len(chosen) - len(results), "models": results,
            "mu_F_GeV": MU_F, "mu_S_GeV": None if args.fermion_scalar_matching else MU_S, "low_scale_GeV": args.low_scale,
            "fermion_masses_GeV": MASSES.tolist(), "input_scalar_masses_GeV": np.sqrt(SCALAR_SQUARES).tolist(),
            "input_topology_portal": {"real": PORTAL.real, "imag": PORTAL.imag},
            "initial_archived_heavy_quartic_coefficient": INIT_QUARTIC,
            "finite_thresholds": finite_thresholds,
            "fermion_scalar_matching": args.fermion_scalar_matching,
            "scope": "Baseline y1/y2 and archived scalar directions in native coordinates. "
                     + ("Finite gauge, charged-lepton and scalar-potential matching at muF, followed by "
                        "finite Higgs-potential and gauge matching at the running scalar geometric mean. "
                        if args.fermion_scalar_matching else
                        "Finite gauge and charged-lepton Yukawa matching at muF, and finite Higgs-potential "
                        "and gauge matching at muS. The scalar potential at muF uses tree continuity. "
                        if finite_thresholds else "Renormalisable thresholds use tree continuity. ")
                     + "Low-scale masses use a fixed VEV. "
                     + "Wilson initial conditions use "
                     "finite one-loop matching. Evolved C5 includes the selected higher-order insertions from "
                     "one-loop LLSS evolution and scalar decoupling. The strict UV comparison is first order in loops.",
        }
        temporary = args.output.with_suffix(args.output.suffix + ".tmp")
        temporary.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        temporary.replace(args.output)
    print(f"Report: {args.output}")
    return 0 if count_passed == len(chosen) else 1



def _v59_entry_RunT3All16CoupledLLSS():
    raise SystemExit(main())



# RunSourceAuditedBenchmark independent reference
runsourceauditedbenchmark__doc = 'Source-audited conditional fermion-first all-16 benchmark.\n\nTwo explicit modes: source-audited (zero hard C5 boundary) and hard-triangle\n(one computed fermion-hard triangle, NOT a complete one-loop match).\nBoth use saved Workstream B inputs and a common all-scalar threshold.\nOriginal output formats, source checks and conditional classifications remain.\n'

import argparse
import csv
import json
from pathlib import Path
import shutil
import sys
from dataclasses import dataclass

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

import numpy as np

from validation.matching.scalar import benchmark_inputs as builder
from validation.rge.background.contracts import tag
from validation.rge.wilson.basis import ALL_MODELS as runsourceauditedbenchmark__ALL_MODELS
from validation.rge.wilson.basis import embed_formal_llss
from validation.rge.wilson.WilsonContracts import load_canonical
from validation.rge.wilson.WilsonContracts import write_c_endpoint
from validation.rge.wilson.workflow import run_wilson
from validation.rge.wilson.workflow import beta as runsourceauditedbenchmark__beta
from validation.rge.wilson.workflow import total_beta
from validation.rge.wilson.ward_and_synthetic import _gauge_norm
from validation.rge.wilson.source_audited_all16 import (
    convert_a4_boundary, SOURCE_REL)
from validation.rge.wilson.source_audited_all16 import _json
from validation.rge.wilson.source_audited_all16 import _npz
from validation.rge.wilson.source_audited_all16 import _load_npz
from validation.rge.wilson.source_audited_all16 import _update_boundary
from validation.rge.wilson.source_audited_all16 import _update_mass
from validation.rge.wilson.source_audited_all16 import _BASE_QUARTIC_UNITS
from validation.rge.wilson.source_audited_all16 import assert_source_rgbeta_definition
from validation.rge.wilson.source_audited_all16 import hash_file as runsourceauditedbenchmark__hash_file
from validation.rge.wilson.source_audited_all16 import source_invariant_units
from validation.rge.wilson.source_audited_all16 import source_scalar_map
from validation.rge.wilson.source_audited_all16 import mass_ward_report
from validation.rge.wilson.source_audited_all16 import validated_wilson_map
from validation.rge.wilson.source_audited_all16 import covariance_corrected_mass
from validation.matching.scalar.WardDiagnostics import gauge_ward_report
from validation.matching.scalar.rough_adapter import prepare_pair
from validation.matching.scalar.rough_adapter import preflight_pair
from validation.matching.ReferenceContracts import run_rough_case
from validation.matching.fermion.HardTriangle import install_hard_boundary

@dataclass(frozen=True)
class BenchmarkMode:
    format: str
    delivery: str
    run_id: str
    classification: str
    complete_status: str
    eft_status: str
    scalar_status: str
    hard_triangle: bool

    @property
    def output(self):
        return Path('output/parallel_t3') / self.run_id

    @property
    def inputs(self):
        return Path('output/parallel_t3/rough_inputs') / self.run_id


MODES = {
    'source-audited': BenchmarkMode(
        't3-source-audited-conditional-all16-v1', 'source-corrected-all16-batch-v2',
        'source_audited_all16_v1', 'SourceCGAndInvariantMappedNumericalCandidateNotCertified',
        'NUMERICAL_CANDIDATE_NOT_CERTIFIED', 'PASS_FULL_COUPLED_DOP853',
        'PASS_ONE_COMMON_MS_COMPLETE_MASS_MATRIX', False),
    'hard-triangle': BenchmarkMode(
        't3-fhard-triangle-conditional-all16-batch1-v1', 'fermion-hard-triangle-batch1-v1',
        'fhard_triangle_all16_batch1_v1', 'FermionHardOneLoopTriangleConditionalNumericalCandidateNotCertified',
        'NUMERICAL_FHARD_TRIANGLE_CANDIDATE_NOT_CERTIFIED',
        'PASS_FULL_COUPLED_DOP853_WITH_F_HARD_TRIANGLE',
        'PASS_ONE_COMMON_MS_SCALAR_BUBBLE_ONLY', True),
}


def _preflight_source_case(project:Path, model:str, folder:Path,
                           tol:float, *, unit_source:dict, mode:BenchmarkMode) -> tuple[object,dict]:
    case=load_canonical(project,folder,model,c5_boundary='require' if mode.hard_triangle else 'zero')
    b=case.basis
    report={'source_invariant_definition':unit_source}
    report['MF_Wilson_Ward']=_gauge_norm(case.initial,b)
    if max(report['MF_Wilson_Ward'].values())>tol:
        raise ValueError('MF source Wilson not gauge invariant: '+repr(report['MF_Wilson_Ward']))
    # The underlying native trajectories remain those saved by Workstream B.
    for label,tensor,sector in (
        ('MF_Yukawa',case.background.y[-1],'yukawa'),
        ('MS_Yukawa',case.background.y[0],'yukawa'),
        ('MF_quartic',case.background.quartic[-1],'quartic'),
        ('MS_quartic',case.background.quartic[0],'quartic')):
        w=gauge_ward_report(tensor,b,sector=sector)
        report[label+'_Ward']=w['ward_relative']
        if not w['passed'] or w['max_relative']>tol:
            raise ValueError(f'{label} source component gauge Ward failed: {w["ward_relative"]}')
    # Check full coupled scalar quadratic mixing, including B/C special X/Y.
    sc=project/mode.inputs/'c'/tag(model)/'background.npz'
    if not sc.is_file():
        raise ValueError('Common-scalar matching background missing')
    mass=_load_npz(sc)['mass_squared_gev2_ms']
    mw=mass_ward_report(mass,b)
    report['MS_full_heavy_mass_Ward']=mw
    if max(mw.values())>tol:
        raise ValueError('MS scalar mass mixing not canonical gauge invariant: '+repr(mw))
    if np.min(np.linalg.eigvalsh(mass)) <= 0:
        raise ValueError('MS scalar mass matrix has nonpositive mass-squared eigenvalues')
    b0,backend=runsourceauditedbenchmark__beta(case.initial,*case.background.at(np.log(case.mf)),
                    variant='fonseca_eq22_six_term')
    report['MF_beta_backend']=backend
    report['MF_beta_Ward']=_gauge_norm(total_beta(b0),b)
    if max(report['MF_beta_Ward'].values())>tol:
        raise ValueError('Candidate full ADM fails source-corrected MF beta Ward')
    return case,report


def runsourceauditedbenchmark__run_one(project:Path, out:Path, model:str, *, mode:BenchmarkMode,tol:float,steps:int,
            rtol:float,atol:float,gamma_factor:float,skip_ode:bool=False) -> dict:
    item={'model':model,'slug':tag(model),'status':'BLOCKED',
          'classification':'BlockedUnresolvedNativeSourceConvention',
          'source_map':'BLOCKED','boundary_Ward':'BLOCKED','quartic_Ward':'BLOCKED',
          'EFT1':'NOT_RUN','scalar_matching':'NOT_RUN','neutrino_masses':'NOT_RUN'}
    folder=project/mode.inputs/'a'/tag(model)
    try:
        opt=builder.Options(root=project,B_run_id=builder.B_RUN,out_run_id=mode.run_id,
                            gamma_factor=gamma_factor, assume_formal_identity=True,
                            assume_sm_weyl_yukawa=True,reduced_potential=True,
                            hard_c5_zero_benchmark=True,overwrite=True)
        # Local in-process injection into the EXISTING Stream1 builder. Not a
        # new RGE, not a replacement of the saved Workstream B trajectory.
        original=builder.quartic_unit_tensors
        if original is not _BASE_QUARTIC_UNITS:
            raise ValueError('Unexpected runtime quartic builder already modified')
        try:
            builder.quartic_unit_tensors=source_invariant_units
            built=builder.build_model(model,opt)
        finally:
            builder.quartic_unit_tensors=original
        item['source_builder']=built['status']
        src,correction=_update_boundary(project,folder,model,tol)
        item['source_map']='VERIFIED_ORTHOGONAL_OR_WARD_GATED_IDENTITY'
        item['boundary_Ward']=correction['ward']
        item['source_CG']=src
        item['source_boundary_norm']=correction
        item['scalar_mass_transform']=_update_mass(project,model,mode.inputs)
        if mode.hard_triangle:
            item['hard_fermion_triangle']=install_hard_boundary(
                project,model,input_run_id=mode.run_id,
                output=out/'hard_fermion'/tag(model),gamma_factor=gamma_factor)
            item['stage']='F_HARD_TRIANGLE_COMPUTED_AND_INJECTED'
        case,pre=_preflight_source_case(project,model,folder,tol,
                   unit_source=assert_source_rgbeta_definition(project),mode=mode)
        item['quartic_Ward']={
            'MF':pre['MF_quartic_Ward'],'MS':pre['MS_quartic_Ward']}
        item['preflight_Ward']=pre
        item['stage']='SOURCE_AND_MF_VALIDATED'
        if skip_ode:
            item.update(status='BOUNDARY_ONLY',classification=mode.classification)
            return item
        result=run_wilson(case.basis,case.initial,case.background,
                          case.mf,case.ms,adm_variant='fonseca_eq22_six_term',
                          solver='DOP853',steps=steps,rtol=rtol,atol=atol)
        item['MS_Wilson_Ward']=_gauge_norm(result['C_final'],case.basis)
        if max(item['MS_Wilson_Ward'].values())>tol:
            raise ValueError('Full coupled EFT1 Wilson fails MS Ward')
        item['EFT1']=mode.eft_status
        case.source['source_CG_evidence']=src
        case.source['RGBeta_invariant_status']='conditional_native_normalisation'
        dest=out/'wilson'/tag(model)
        write_c_endpoint(case,result,dest,adm_variant='fonseca_eq22_six_term',
                         rtol=rtol,atol=atol,steps=steps,overwrite=False)
        wpath=dest/'wilson.json'
        wm=json.loads(wpath.read_text(encoding='utf-8'))
        wm.update({'output_status':mode.classification,'source_CG_map':src,
                   'not_a_certified_prediction':True})
        _json(wpath,wm)
        bpath=project/mode.inputs/'c'/tag(model)/'background.json'
        pair=prepare_pair(model,wpath,bpath,out/'adapted'/tag(model))
        pf=preflight_pair(pair.wilson,pair.background,expected_model=model)
        item['C_preflight']=pf
        if pf['status']!='ready_conditional':
            raise ValueError('Common MS scalar matching preflight: '+repr(pf['blockers']))
        stage=out/'_unclassified'/tag(model)
        info=run_rough_case(model,pair,stage,allow_projection_residual=False)
        manifest=stage/'manifest.json'
        observables=stage/'observables.json'
        m=json.loads(manifest.read_text(encoding='utf-8'))
        o=json.loads(observables.read_text(encoding='utf-8'))
        m.update({'status':mode.classification,'classification':mode.classification,
                  'source_CG_map':src,'not_a_certified_prediction':True})
        o.update({'status':mode.classification,'not_a_certified_prediction':True})
        _json(manifest,m);_json(observables,o)
        target=out/'results'/tag(model)
        target.parent.mkdir(parents=True,exist_ok=True)
        stage.rename(target)
        item['scalar_matching']=mode.scalar_status
        item['neutrino_masses']='CONDITIONAL_NUMERICAL_ONLY'
        item['masses_eV_CONDITIONAL']=info['masses_eV']
        item['dm21_sq_eV2_CONDITIONAL']=info['dm21_sq_eV2']
        item['classification']=mode.classification
        item['status']=mode.complete_status
        item['stage']='FULL_EFT_CHAIN'
    except Exception as exc:
        item['blocker']=f'{type(exc).__name__}: {exc}'
        item['blocked_at_stage']=item.get('stage','SOURCE_INPUT_OR_MAPPING')
        item['status']='BLOCKED'
        print(model,'BLOCKED',item['blocker'],file=sys.stderr)
    return item



def _record_baseline_comparison(project:Path, out:Path, summary:dict)->None:
    """Numerical delta to frozen v2 benchmark; this is not physics validation."""
    old=project/'output/parallel_t3/source_audited_all16_v1/summary.json'
    if not old.is_file():
        summary['comparison_to_v2']={'status':'BASELINE_NOT_AVAILABLE',
                                      'reference_path':str(old)}
        return
    ref=json.loads(old.read_text(encoding='utf-8-sig'))
    if ref.get('format')!='t3-source-audited-conditional-all16-v1':
        summary['comparison_to_v2']={'status':'UNRECOGNISED_BASELINE',
                                      'reference_path':str(old)}
        return
    rows=[]
    for model in runsourceauditedbenchmark__ALL_MODELS:
        record=summary['results'].get(model,{})
        baseline=ref.get('results',{}).get(model,{})
        mb=np.asarray(baseline.get('masses_eV_CONDITIONAL',[]),float)
        mn=np.asarray(record.get('masses_eV_CONDITIONAL',[]),float)
        if mb.shape!=(3,) or mn.shape!=(3,) or not np.isfinite(mb).all() or not np.isfinite(mn).all():
            continue
        d=mn-mb
        rel=d/np.maximum(np.abs(mb),1e-100)
        record['reference_v2_mass_shift_eV']=d.tolist()
        record['reference_v2_mass_relative_shift']=rel.tolist()
        row={'model':model}
        for i in range(3):
            row.update({f'm{i+1}_baseline_eV':float(mb[i]),
                        f'm{i+1}_batch1_eV':float(mn[i]),
                        f'm{i+1}_delta_eV':float(d[i]),
                        f'm{i+1}_relative_shift':float(rel[i])})
        row['C5_hard_F_triangle_norm_gev_inverse']=record['hard_fermion_triangle']['MF_hard_C5_frobenius']
        rows.append(row)
    if rows:
        csv_path=out/'mass_comparison_vs_source_audited_v2.csv'
        with csv_path.open('w',encoding='utf-8',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
            writer.writeheader();writer.writerows(rows)
    summary['comparison_to_v2']={
        'status':'MATCHED_MODELS_COMPARED' if rows else 'NO_OVERLAPPING_COMPLETED_MODELS',
        'baseline_relative_path':str(old.relative_to(project)),
        'baseline_sha256':runsourceauditedbenchmark__hash_file(old),
        'models_compared':len(rows),
        'table_relative_path':str((out/'mass_comparison_vs_source_audited_v2.csv').relative_to(project)) if rows else None,
        'comparison_not_physics_certification':True}


def execute(project:Path,*,mode:BenchmarkMode,output:Path|None=None,models=runsourceauditedbenchmark__ALL_MODELS,
            overwrite:bool=False,boundary_only:bool=False,steps:int=6,
            rtol:float=1e-6,atol:float=1e-21,ward_tol:float=1e-7,
            gamma_factor:float=1.,resume:bool=False)->dict:
    project=Path(project).resolve()
    output=mode.output if output is None else Path(output)
    out=output if output.is_absolute() else project/output
    if out.resolve()==project or not (project/'validation/matching/scalar/benchmark_inputs.py').is_file():
        raise ValueError('Project root / output path is not a valid local checkout')
    if overwrite and resume:
        raise ValueError('--overwrite and --resume cannot be combined')
    present=out.exists() and any(out.iterdir())
    if present and not (overwrite or resume):
        raise FileExistsError('Output exists; pass --resume to retry blocked models, or --overwrite to rerun all')
    old_summary=None
    if present:
        check=out/'summary.json'
        if not check.is_file():
            raise FileExistsError('Existing output lacks summary; cannot safely resume/overwrite')
        old_summary=json.loads(check.read_text(encoding='utf-8'))
        if old_summary.get('format')!=mode.format:
            raise FileExistsError('Refusing an unrecognised summary output directory')
    if overwrite and present:
        shutil.rmtree(out)
    out.mkdir(parents=True,exist_ok=True)
    summary=(old_summary if resume and old_summary else {
             'format':mode.format,'classification':mode.classification,
             'run_id':mode.run_id,'mf_gev':100000.,'ms_gev':1000.,
             'models_requested':list(models),'results':{},
             'eft_order':'UV -> ALL fermions -> EFT1 with BOTH scalars -> ALL scalars -> SMEFT',
             'candidate_ADM':'fonseca_eq22_six_term',
             'full_NPZ_outputs_from_genuine_saved_Workstream_B':True,
             'source_mapping_convention_status':'CG-derived, RGBeta quartic coefficients conditional',
             'gamma_cc_to_weyl_factor_certified':False,
             'scalar_coupling_normalisations_certified':False,
             'candidate_ADM_certified':False,
             'not_certified_physical_predictions':True})
    if mode.hard_triangle:
        summary.update(hard_fermion_triangle_one_loop_subset_included=True,
                       hard_fermion_other_topologies_not_computed=True)
    summary['delivery_revision']=mode.delivery
    summary['resume_last_requested']=bool(resume)
    summary['models_requested']=list(runsourceauditedbenchmark__ALL_MODELS) if resume else list(models)
    _json(out/'summary.json',summary)
    if resume:
        selected=[model for model in models if summary['results'].get(model,{}).get('status')
                  !=mode.complete_status]
        print('Resume selected:',', '.join(selected) if selected else '(none)')
    else:
        selected=list(models)
    for model in selected:
        if resume:
            # Clear only this model's previous partial outputs. Completed models
            # are never touched; rerunning a blocked model is deterministic.
            for kind in ('wilson','adapted','results','_unclassified'):
                owned=out/kind/tag(model)
                if owned.is_dir():shutil.rmtree(owned)
        summary['results'][model]=runsourceauditedbenchmark__run_one(project,out,model,mode=mode,tol=ward_tol,
            steps=steps,rtol=rtol,atol=atol,gamma_factor=gamma_factor,
            skip_ode=boundary_only)
        _json(out/'summary.json',summary)
        r=summary['results'][model]
        if 'masses_eV_CONDITIONAL' in r:
            print(model,r['status'],'masses_eV:',r['masses_eV_CONDITIONAL'])
        elif r['status']=='BOUNDARY_ONLY':
            print(model,'MF SOURCE AND WARD PASS')
    if mode.hard_triangle:
        _record_baseline_comparison(project,out,summary)
    summary['executed_this_call']=list(selected)
    summary['complete_count']=sum(v['status']==mode.complete_status
                                  for v in summary['results'].values())
    summary['blocked_count']=sum(v['status']=='BLOCKED' for v in summary['results'].values())
    summary['boundary_only_count']=sum(v['status']=='BOUNDARY_ONLY'
                                    for v in summary['results'].values())
    _json(out/'summary.json',summary)
    return summary


def show(output:Path,mode:BenchmarkMode) -> None:
    data=json.loads((output/'summary.json').read_text(encoding='utf-8'))
    if data.get('format')!=mode.format:
        raise ValueError('Unrecognized all-16 summary')
    print('Model   Status                              Conditional masses (eV) or exact blocker')
    print('-'*120)
    for m,record in data['results'].items():
        if 'masses_eV_CONDITIONAL' in record:
            message=', '.join(f'{x:.8g}' for x in record['masses_eV_CONDITIONAL'])
        else:
            message=record.get('blocker',record.get('stage','not run'))
        print(f'{m:7} {record["status"]:35} {message}')
    if mode.hard_triangle:
        print('Hard MF triangle INCLUDED; other hard topologies NOT computed. Conditional only.')
    else:
        print('Conditional numerical, NOT certified physical masses.')


def runsourceauditedbenchmark__main(argv=None) -> int:
    p=argparse.ArgumentParser(description=runsourceauditedbenchmark__doc)
    p.add_argument('--project-root',type=Path,default=ROOT)
    p.add_argument('--mode',choices=MODES,required=True)
    p.add_argument('--output',type=Path)
    p.add_argument('--overwrite',action='store_true')
    p.add_argument('--resume',action='store_true',help='Only retry blocked/missing models from existing batch')
    p.add_argument('--boundary-only',action='store_true')
    p.add_argument('--show',action='store_true')
    p.add_argument('--model',choices=runsourceauditedbenchmark__ALL_MODELS,help='Optional isolated regression case')
    p.add_argument('--steps',type=int,default=6)
    p.add_argument('--rtol',type=float,default=1e-6)
    p.add_argument('--atol',type=float,default=1e-21)
    p.add_argument('--ward-tolerance',type=float,default=1e-7)
    p.add_argument('--gamma-factor',type=float,default=1.)
    args=p.parse_args(argv)
    mode=MODES[args.mode]
    if args.output is None: args.output=mode.output
    try:
        output=args.output if args.output.is_absolute() else args.project_root/args.output
        if args.show:
            show(output,mode)
            return 0
        summary=execute(args.project_root,mode=mode,output=args.output,
                        models=[args.model] if args.model else runsourceauditedbenchmark__ALL_MODELS,
                        overwrite=args.overwrite,boundary_only=args.boundary_only,
                        steps=args.steps,rtol=args.rtol,atol=args.atol,
                        ward_tol=args.ward_tolerance,gamma_factor=args.gamma_factor,
                        resume=args.resume)
        print('Batch summary:',output/'summary.json',
              'complete=',summary['complete_count'],
              'blocked=',summary['blocked_count'])
        return 0 if summary['blocked_count']==0 else 2
    except Exception as e:
        print('ALL16 SOURCE-AUDITED RUNNER ERROR:',type(e).__name__,str(e),file=sys.stderr)
        return 1


def _v59_entry_RunSourceAuditedBenchmark():
    raise SystemExit(runsourceauditedbenchmark__main())

