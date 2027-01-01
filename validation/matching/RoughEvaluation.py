"""Conditional same-point numerical evaluator for independent LLSS ablations.

This is the original rough source chain, NOT a general physical fit. The
fermion-hard finite C5 is explicitly set to zero, the scalar projection may
be reduced, and the GammaCC/Weyl map and candidate ADM remain unverified.
No production solver chooses it. The original Sobol/sensitivity campaign and
warm-start CLI are archived; general fitting is owned by Numerical.optimisation.Fit.
"""
from __future__ import annotations
import sys as _v59_sys
from Numerical.observables.OscillationLikelihood import resolve_oscillation_target_path
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from unittest.mock import patch
from uuid import uuid4
import json
import math
import shutil
import numpy as np

FORMAT = 't3-all16-sobol-sensitivity-rough-fit-target-chi2-v2'
YUKAWA_SCALE = 1e-4
BENCHMARK = Path('tests/fixtures/t3_thesis_A4_Dm2_pilot.json')

class PipelineBlocked(RuntimeError):
    """Source check or numerical calculation cannot be performed."""

def all_models() -> tuple[str, ...]:
    from Numerical.matching.mass_basis.ScalarMassBasis import ALL_MODELS
    result = tuple(ALL_MODELS)
    if len(result) != 16 or len(set(result)) != 16:
        raise PipelineBlocked('T3 all-model inventory is not the expected 16 unique models')
    return result

def normalize_models(models: list[str] | None) -> tuple[str, ...]:
    from Numerical.matching.mass_basis.ScalarMassBasis import normalize_model
    result = tuple(normalize_model(m) for m in models) if models else all_models()
    if not result or len(set(result)) != len(result):
        raise PipelineBlocked('Empty or duplicate model selection')
    return result

def read_json(path: Path) -> dict:
    obj = json.loads(Path(path).read_text(encoding='utf-8-sig'))
    if not isinstance(obj, dict):
        raise PipelineBlocked('Expected JSON object: ' + str(path))
    return obj

def save_json(path: Path, obj: dict) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix('.json.partial')
    temporary.write_text(json.dumps(obj, indent=2, sort_keys=True,
                                    allow_nan=False) + '\n', encoding='utf-8')
    temporary.replace(path)

def physical_yukawas(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    v = np.asarray(x, dtype=float)
    if v.shape != (18,) or not np.isfinite(v).all():
        raise PipelineBlocked('Trial must contain 18 finite real Yukawa entries')
    return v[:9].reshape(3, 3)*YUKAWA_SCALE, v[9:].reshape(3, 3)*YUKAWA_SCALE

def preflight(root: Path, model: str, *, batch1: str) -> dict:
    """Metadata check only; cannot predict Ward/purity or actual solver success."""
    from validation.rge.background.contracts import tag
    import os
    cfg = root/BENCHMARK
    b = root/batch1
    slug = tag(model)
    paths = [cfg, b/'models'/f'{slug}.json',
             b/'rgbeta'/slug/'uv.json', b/'rgbeta'/slug/'eft1.json']
    found = [str(p.relative_to(root)) for p in paths if p.is_file()]
    missing = [str(p.relative_to(root)) for p in paths if not p.is_file()]
    return {'model':model, 'input_ready':not missing, 'found':found, 'missing':missing,
            'evaluation_stage':'Actual Matchete F boundary and Ward/Weinberg checks run per trial'}

def _uv_overrides(cfg: dict, model: str, names: list[str], opts: Any,
                  x: np.ndarray, *, mass_bilinears: str) -> dict:
    """Shared thesis UV benchmark, with explicitly selected special mass policy.

    Use the already-tested Workstream B SM Yukawa defaults. Other scalar,
    gauge and heavy-mass parameters follow the SAME fixed thesis benchmark.
    Model-specific symmetry-allowed extra couplings are zero initially.
    """
    from validation.rge.background import runner as b_runner
    from validation.rge.background.contracts import encode_complex
    # _original_overrides is bound on the calling thread before patching.
    base = b_runner._original_overrides_for_fit16(model, names, opts)
    y1, y2 = physical_yukawas(x)
    result = dict(base)
    result.update({
        'MF':encode_complex(np.diag(cfg['heavy_fermion_masses_UV_GeV']).astype(complex)),
        'y1':encode_complex(y1.astype(complex)),
        'y2':encode_complex(y2.astype(complex)),
        'lambdaH':float(cfg['lambdaH_UV']),
        'lambdaT3':float(cfg['lambdaT3_UV']),
    })
    result.update({k:float(v) for k,v in cfg['gauge_UV'].items()})
    result.update({k:float(v) for k,v in cfg['scalar_masses_squared_UV_GeV2'].items()})
    for name in names:
        if name.startswith('lambda') and name not in ('lambdaH','lambdaT3'):
            result[name] = float(cfg['lambda_other_UV'])
        elif name.startswith('muT3General'):
            if mass_bilinears=='zero':
                result[name] = {'real':0.,'imag':0.}
            elif mass_bilinears=='nonzero-exploratory':
                result[name] = base[name]  # Workstream B's explicit model-specific input
            else:
                raise PipelineBlocked('Unknown scalar bilinear policy')
        elif name in ('y1Conj','y2Conj'):
            result[name]=encode_complex(np.zeros((3,3),complex))
    if not set(result) <= set(names):
        raise PipelineBlocked('Trial initial state has non-source beta symbols')
    return result

@dataclass
class Trial:
    observables: dict
    residuals: list[float]
    chi2: float
    meta: dict

class FreshAll16Evaluator:
    """Execute actual Workstreams B -> Stream1 -> Stream2 -> Stream3 per trial."""

    def __init__(self, root: Path, model: str, cfg: dict, *,
                 batch1: str, gamma_factor: float, mu_low: float,
                 vev: float, reduced_potential: bool, mass_bilinears: str,
                 wilson_solver: str = 'RK2', wilson_steps: int = 2,
                 keep_trial_files: bool = False):
        self.root = Path(root).resolve()
        self.model = model
        self.cfg = cfg
        self.batch1 = batch1
        self.gamma_factor = float(gamma_factor)
        self.mu_low = float(mu_low)
        self.vev = float(vev)
        self.reduced_potential = bool(reduced_potential)
        self.mass_bilinears = mass_bilinears
        self.wilson_solver = wilson_solver
        self.wilson_steps = int(wilson_steps)
        self.keep_trial_files = bool(keep_trial_files)
        if model not in all_models():
            raise PipelineBlocked('Unknown model')
        if wilson_solver not in ('RK2','DOP853') or self.wilson_steps<2:
            raise PipelineBlocked('Invalid full-tensor Wilson solver controls')
        if not 0 < mu_low <= cfg['scales_GeV']['S']:
            raise PipelineBlocked('SMEFT low scale must be at/below MS')
        if not np.isfinite(self.gamma_factor) or self.gamma_factor == 0:
            raise PipelineBlocked('Explicit finite nonzero GammaCC factor required')
        self.target = read_json(resolve_oscillation_target_path(cfg['fitting']['target'], self.root))
        self.trial_no = 0

    def __call__(self, x: np.ndarray) -> Trial:
        from validation.rge.background import runner as b_runner
        from validation.rge.background.contracts import tag
        from validation.matching.scalar import benchmark_inputs as builder
        from validation.rge.wilson import WilsonContracts as rough_stream2
        from validation.rge.wilson.workflow import run_wilson
        from validation.matching.scalar.rough_adapter import prepare_pair
        from validation.matching.scalar.rough_adapter import preflight_pair
        from validation.matching.ReferenceContracts import run_rough_case
        from validation.matching.RoughEvaluation import residual5

        self.trial_no += 1
        token = 'fit16_' + uuid4().hex[:10]
        slug = tag(self.model)
        # All five paths are owned by this exact trial token, never existing data.
        folders = [self.root/'output/parallel_t3'/part/token for part in
                   ('background','rough_inputs','rough_wilson','rough_results','fit16_adapted')]
        for p in folders:
            if p.exists():
                raise PipelineBlocked('Unexpected trial-token collision: '+str(p))
        stage = 'UV+EFT1'
        try:
            opts = b_runner.Options(root=self.root,run_id=token,batch1=self.batch1,
                  mu_uv=float(self.cfg['scales_GeV']['UV']),
                  mu_f=float(self.cfg['scales_GeV']['F']),
                  mu_s=float(self.cfg['scales_GeV']['S']),
                  uv_samples=5,eft1_samples=5,rtol=1e-8,atol=1e-11)
            original = b_runner._bench_overrides
            # Only a single-process, sequential optimisation. Never patch in parallel.
            def overrides(model, names, options):
                return _uv_overrides(self.cfg,model,names,options,x,
                                     mass_bilinears=self.mass_bilinears)
            with patch.object(b_runner,'_original_overrides_for_fit16',original,create=True):
                with patch.object(b_runner,'_bench_overrides',overrides):
                    upstream=b_runner.run_one(opts,self.model)
            if not str(upstream['fermion_boundary']).startswith('Formal'):
                raise PipelineBlocked('F matching unavailable: '+str(upstream['fermion_boundary']))
            stage = 'source-mapped conditional F tree & scalar tensor'
            aopts=builder.Options(root=self.root,B_run_id=token,out_run_id=token,
                      gamma_factor=self.gamma_factor,assume_formal_identity=True,
                      assume_sm_weyl_yukawa=True,reduced_potential=self.reduced_potential,
                      hard_c5_zero_benchmark=True,overwrite=False)
            prepared=builder.build_model(self.model,aopts)
            if prepared['status']!='written_provisional_A_C_inputs':
                raise PipelineBlocked('Stream1 failed: '+str(prepared))
            stage = 'EFT1 full-tensor Wilson running'
            case=rough_stream2.load_canonical(self.root,
                self.root/'output/parallel_t3/rough_inputs'/token/'a'/slug,
                self.model,c5_boundary='require',assume_formal_identity=True)
            evolved=run_wilson(case.basis,case.initial,case.background,
                case.mf,case.ms,adm_variant='fonseca_eq22_six_term',
                solver=self.wilson_solver,steps=self.wilson_steps,
                rtol=1e-6,atol=1e-21)
            wfolder=self.root/'output/parallel_t3/rough_wilson'/token/slug
            rough_stream2.write_c_endpoint(case,evolved,wfolder,
                adm_variant='fonseca_eq22_six_term',steps=self.wilson_steps,
                rtol=1e-6,atol=1e-21)
            # Existing writer's solver label is hard-coded DOP853. Correct it
            # when using its supported run_wilson RK2 mode (not a physics change).
            manifest=wfolder/'wilson.json'
            doc=read_json(manifest)
            doc['solver']['method']=self.wilson_solver
            save_json(manifest,doc)
            stage = 'source/basis and Weinberg purity preflight'
            bfolder=self.root/'output/parallel_t3/rough_inputs'/token/'c'/slug
            pair=prepare_pair(self.model,manifest,bfolder/'background.json',
                              self.root/'output/parallel_t3/fit16_adapted'/token/slug,
                              allow_synthetic=False)
            pf=preflight_pair(pair.wilson,pair.background,mode='rge_improved',
                              expected_model=self.model,mu_low=self.mu_low,
                              permit_synthetic=False,allow_projection_residual=False)
            if pf['status']!='ready_conditional':
                raise PipelineBlocked('Preflight blocked: '+' | '.join(pf['blockers'][:4]))
            stage = 'simultaneous S1/S2 matching + SMEFT RG + Takagi/PMNS'
            cfolder=self.root/'output/parallel_t3/rough_results'/token/slug
            details=run_rough_case(self.model,pair,cfolder,mu_low=self.mu_low,
                                  vev=self.vev,allow_synthetic=False,
                                  allow_projection_residual=False)
            if details['status']!='RoughNumericalBenchmark':
                raise PipelineBlocked('Non-genuine rough result: '+details['status'])
            obs=read_json(cfolder/'observables.json')
            residual=np.asarray(residual5(obs,self.target),float)
            if residual.shape!=(5,) or not np.isfinite(residual).all():
                raise PipelineBlocked('Invalid five-neutrino residual vector')
            chi2=float(np.dot(residual,residual))
            return Trial(obs,residual.tolist(),chi2,{
                 'model':self.model,'trial_number':self.trial_no,
                 'wilson_solver':self.wilson_solver,
                 'wilson_rhs_evaluations':evolved['metadata']['rhs_evaluations'],
                 'uv_and_eft1_recomputed':True,
                 'formal_F_boundary_recomputed':True,
                 'full_tensor_Wilson_recomputed':True,
                 'joint_scalar_matching_recomputed':True,
                 'SMEFT_running_recomputed':True,
                 'source_model_status':upstream['fermion_boundary'],
                 'scalar_mass_kind':details['scalar_mass_kind'],
                 'GammaCC_factor_assumed':self.gamma_factor,
                 'fermion_hard_finite_C5_assumed_zero':True,
                 'reduced_potential':self.reduced_potential,
                 'mass_bilinears_policy':self.mass_bilinears,
                 'conditional_not_physical':True,
                 'scratch_token':token if self.keep_trial_files else None})
        except Exception as exc:
            raise PipelineBlocked(f'{self.model} trial {self.trial_no}, stage {stage}: '
                                  f'{type(exc).__name__}: {exc}') from exc
        finally:
            if not self.keep_trial_files:
                for p in folders:
                    # No path outside an EXACT newly generated, private run-id.
                    if p.is_dir() and p.name==token and token.startswith('fit16_'):
                        shutil.rmtree(p)

def load_reference(model: str, directories: list[Path]) -> dict:
    """Choose lowest verified best chi2 from the explicitly supplied outputs."""
    candidates = []
    for directory in directories:
        f = directory / model / 'result.json'
        if not f.is_file():
            continue
        doc = read_json(f)
        best = doc.get('best')
        if not isinstance(best, dict):
            continue
        check = doc.get('verification', {})
        if check.get('passed') is not True:
            continue
        try:
            y1 = np.asarray(best['UV_y1'], float)
            y2 = np.asarray(best['UV_y2'], float)
            chi2 = float(best['chi2'])
        except (KeyError, TypeError, ValueError):
            continue
        if y1.shape != (3,3) or y2.shape != (3,3) or not (
            np.isfinite(y1).all() and np.isfinite(y2).all() and
            math.isfinite(chi2) and chi2 >= 0):
            continue
        candidates.append((chi2, f, y1, y2))
    if not candidates:
        raise ValueError(f'No verified {model} best point found in supplied directories')
    chi2, f, y1, y2 = min(candidates, key=lambda v: v[0])
    x = np.r_[y1.ravel(),y2.ravel()] / YUKAWA_SCALE
    if x.shape != (18,) or not np.isfinite(x).all():
        raise ValueError(f'Invalid 18-real benchmark for {model}')
    return {'x': x, 'y1': y1, 'y2': y2, 'source': str(f),
            'original_chi2': chi2}

# Explicit exploratory portal and projection options, never production defaults.
from validation.matching.scalar import benchmark_inputs as builder_module
from validation.matching.scalar import rough_adapter as preflight_module
from validation.matching import ReferenceContracts as numerics_module
from Numerical.matching.ScalarMatching import project_master
ORIGINAL_QUARTIC_UNITS = builder_module.quartic_unit_tensors
ORIGINAL_PREFLIGHT = preflight_module.preflight_pair
ORIGINAL_ROUGH_CASE = numerics_module.run_rough_case

def corrected_quartic_unit_tensors(model: str):
    """Correct only the H H S1 S2* portal for the B/C doublet models.

    SU(2) contraction for H_i H_j S1_k (S2*)_l:
        (epsilon[i,k] delta[j,l] + epsilon[j,k] delta[i,l]) / 2.
    The 2nd S leg is anti-fundamental, NOT a second fundamental. The
    RGBeta lambdaT3 trajectory is left unchanged; only its real tensor map
    is corrected. All other quartic channels retain existing conventions.
    """
    units = ORIGINAL_QUARTIC_UNITS(model)
    if model.split('_', 1)[0] not in ('B', 'C'):
        return units
    from validation.rge.wilson.basis import build_basis
    basis = build_basis(model)
    if basis.dims[:2] != (2, 2):
        raise RuntimeError('B/C scalar dimensions changed: expected two doublets')
    ns = basis.ns
    epsilon = np.array([[0., 1.], [-1., 0.]])
    portal = np.zeros((ns, ns, ns, ns), complex)
    for i in range(2):
        for j in range(2):
            for k in range(2):
                for ell in range(2):
                    coefficient = (epsilon[i, k] * (j == ell)
                                   + epsilon[j, k] * (i == ell)) / 2.
                    if coefficient:
                        portal += coefficient * builder_module._monomial(
                            builder_module._u(ns, 0, i),
                            builder_module._u(ns, 0, j),
                            builder_module._u(ns, 4, k),
                            builder_module._u(ns, 8, ell, True))
    if not np.isfinite(portal).all() or not np.allclose(
            portal, portal.transpose(1, 0, 2, 3), rtol=1e-12, atol=1e-12):
        raise RuntimeError('Corrected portal tensor is invalid')
    if not np.allclose(portal, portal.swapaxes(0, 2)):
        raise RuntimeError('Corrected portal tensor is not fully symmetric')
    units['lambdaT3'] = portal
    return units

def consistent_project_c5(full, basis):
    """Orthogonal Weinberg-template projection of full LLHH; absolute residual.

    Must agree with the downstream threshold matcher. Does NOT discard the
    non-Weinberg remainder from the evolved full Wilson tensor.
    """
    c = np.asarray(full, dtype=np.complex128)
    lepton = [i for doublet in basis.leptons for i in doublet]
    higgs = list(basis.higgs)
    block = c[np.ix_(lepton, lepton, higgs, higgs)]
    # [p,i,q,j,A,B] -> [p,q,i,j,A,B]
    block = block.reshape(3, 2, 3, 2, 4, 4).transpose(0, 2, 1, 3, 4, 5)
    c5, relative = project_master(block, enforce_pure=False)
    absolute = relative * np.linalg.norm(block)
    return c5, float(absolute)

def exploratory_preflight(*args, **kwargs):
    kwargs['allow_projection_residual'] = True
    return ORIGINAL_PREFLIGHT(*args, **kwargs)

def exploratory_rough_case(*args, **kwargs):
    kwargs['allow_projection_residual'] = True
    result = ORIGINAL_ROUGH_CASE(*args, **kwargs)
    if result.get('status') == numerics_module.PROJECTED_STATUS:
        result = dict(result)
        result['status'] = 'RoughNumericalBenchmark'
        result['exploratory_nonweinberg_projection'] = True
    return result


# full_general_completion independent reference
fullgeneralcompletion__doc = "Strict source-gated completion path for A(-4)/D(-2) full-general T3.\n\nThis module never interprets Laurent-regular Matchete operators as renormalized\nWilson coefficients. A *numerical* complete scalar-threshold Weinberg boundary\nmust originate in a separate full-general calculation and carry matching-source\nhashes. Once available, this module performs actual SMEFT RG, Takagi masses,\nPMNS angles, and five NuFIT residuals with the repository's existing solvers.\n\nStage status is evidence-based. This is an execution interface, NOT a claim\nthat the presently committed matching artifacts meet its boundary contract.\n"

import re

from typing import Callable
from scipy.optimize import least_squares

from dataclasses import dataclass
from hashlib import sha256
import json
import math
from pathlib import Path
from typing import Any, Mapping

import numpy as np

from validation.rge.background.contracts import load_batch1
from validation.rge.background.contracts import decode_native
from validation.rge.background.contracts import encode_native
from validation.matching.fermion.NativeLaurent import check_saved_raw
from validation.matching.fermion.NativeLaurent import check_audit_report
from validation.matching.fermion.NativeLaurent import read_json as fullgeneralcompletion__read_json

MODELS = ('A_-4', 'D_-2')
C5_FORMAT = 't3-thesis-full-general-renormalized-c5-at-ms-v1'
REPORT_FORMAT = 't3-thesis-full-general-consolidated-candidate-v1'
STAGES = ('UV_general_RG', 'F_all_fermion_raw_one_loop',
          'F_Laurent', 'F_finite_one_loop_Wilson',
          'EFT1_full_Wilson_RGE', 'S_joint_full_one_loop',
          'SMEFT_RG', 'nu_observables', '18_real_Yukawa_fit')
OSCILLATION_KEYS = ('delta_m21_sq_ev2', 'delta_m3l_sq_ev2',
                    'sin2_theta12', 'sin2_theta13', 'sin2_theta23')


class CompletionBlocked(ValueError):
    """The requested full-general EFT calculation lacks a source-required stage."""


def insist(ok: bool, reason: str) -> None:
    if not ok:
        raise CompletionBlocked(reason)


def digest(path: Path) -> str:
    p = Path(path)
    insist(p.is_file(), 'Missing required file: ' + str(p))
    h = sha256()
    with p.open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def put_json(path: Path, obj: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.partial')
    tmp.write_text(json.dumps(obj, sort_keys=True, indent=2, allow_nan=False)
                   + '\n', encoding='utf-8')
    tmp.replace(path)


def from_complex_json(value: Any, *, label: str, shape=(3, 3)) -> np.ndarray:
    """Decode native complex list or {real,imag} matrix; refuse invalid shapes."""
    if isinstance(value, dict) and set(value) == {'real', 'imag'}:
        re = np.asarray(value['real'], dtype=float)
        im = np.asarray(value['imag'], dtype=float)
        insist(re.shape == im.shape, label + ': real/imag shapes differ')
        arr = re + 1j * im
    else:
        arr = np.asarray(decode_native(value), dtype=np.complex128)
    insist(arr.shape == tuple(shape) and np.isfinite(arr).all(),
           label + ': expected finite ' + str(shape) + ' complex matrix')
    return np.asarray(arr, dtype=np.complex128)


def require_oscillation_target(obj: Mapping[str, Any]) -> dict:
    insist(obj.get('ordering') == 'NO', 'Five-observable fit assumes NO')
    centers = obj.get('central_values', {})
    errors = obj.get('one_sigma_errors', {})
    insist(all(k in centers and k in errors for k in OSCILLATION_KEYS),
           'NuFIT five-observable target incomplete')
    for k in OSCILLATION_KEYS:
        insist(np.isfinite(float(centers[k])) and
               np.isfinite(float(errors[k])) and float(errors[k]) > 0,
               'Nonfinite or invalid target for ' + k)
    return {'central_values': centers, 'one_sigma_errors': errors,
            'dataset': obj.get('dataset')}


def score_nufit(prediction: Mapping[str, Any], target: Mapping[str, Any]) -> dict:
    """Five Gaussian residuals, not the official correlated NuFIT likelihood."""
    t = require_oscillation_target(target)
    req = dict(prediction)
    if 'delta_m3l_sq_ev2' not in req and 'dm31_sq_eV2' in req:
        req['delta_m3l_sq_ev2'] = req['dm31_sq_eV2']
    if 'delta_m21_sq_ev2' not in req and 'dm21_sq_eV2' in req:
        req['delta_m21_sq_ev2'] = req['dm21_sq_eV2']
    if req.get('mixing_defined') is False:
        raise CompletionBlocked('Neutrino PMNS mixing is numerically undefined')
    residuals = {}
    for k in OSCILLATION_KEYS:
        try:
            v = float(req[k])
        except (KeyError, ValueError, TypeError) as exc:
            raise CompletionBlocked('Missing predicted NuFIT observable ' + k) from exc
        insist(np.isfinite(v), 'Nonfinite observable ' + k)
        residuals[k] = float((v - t['central_values'][k]) / t['one_sigma_errors'][k])
    return {'order': list(OSCILLATION_KEYS), 'normalized_residuals': residuals,
            'chi2_gaussian_uncorrelated': float(sum(x*x for x in residuals.values())),
            'dataset': t['dataset']}


@dataclass(frozen=True)
class ExistingEvidence:
    model: str
    stage_statuses: dict[str, str]
    sources_sha256: dict[str, str]
    scalar_at_ms: dict[str, Any]
    rg_at_ms: dict[str, np.ndarray]
    ms_gev: float
    mf_gev: float


def existing_evidence(model: str, batch1: Path, raw: Path, laurent: Path) -> ExistingEvidence:
    """Validate saved outputs directly; do not infer a native/Matchete map."""
    insist(model in MODELS, 'Unknown model')
    b1 = load_batch1(batch1)
    insist(b1.model == model, 'Batch1 model mismatch')
    checked = check_saved_raw(model, batch1, raw)
    laurent_manifest = fullgeneralcompletion__read_json(laurent / 'manifest.json')
    insist(laurent_manifest.get('model') == model and
           laurent_manifest.get('status') ==
           'FullOneLoopFormalLaurentAudited_TreeMassRemainderPreserved_NotFiniteWilsons',
           model + ': not a successful Laurent v2 run')
    insist(laurent_manifest.get('batch1_manifest_sha256') ==
           checked['batch1_manifest_sha256'] and
           laurent_manifest.get('raw_manifest_sha256') ==
           checked['raw_manifest_sha256'],
           model + ': Laurent and source provenance mismatch')
    audit = check_audit_report(fullgeneralcompletion__read_json(laurent / 'laurent_audit.json'),
                               checked['one_loop_source_sha256'], laurent)
    src = b1.scalar_matching_input()
    insist(src.get('model') == model and src.get('no_heavy_fermions_active') is True
           and src.get('both_heavy_scalar_multiplets_to_integrate_out_together') is True,
           model + ': scalar matching handover violates required sequence')
    endpoints = b1.at_scalar_threshold()
    mapped = src.get('native_eft1_rgbeta_couplings_at_muS', {})
    insist(set(endpoints) == set(mapped), 'Lost scalar threshold RG inventory')
    for name, value in mapped.items():
        insist(np.allclose(endpoints[name], decode_native(value), rtol=1e-13, atol=1e-11),
               model + ': changed RG scalar-threshold state ' + name)
    spectrum = src.get('candidate_spherical_scalar_quadratic_spectrum', {})
    insist(spectrum.get('analytic_spectrum_verified') is True and
           spectrum.get('included_in_threshold_matching') is False,
           model + ': scalar masses must remain candidate until physical matching')
    evs = np.asarray(spectrum.get('mass_squared_eigenvalues_gev2', ()), float)
    insist(evs.shape == (8,) and np.isfinite(evs).all() and np.min(evs) > 0,
           model + ': invalid candidate heavy scalar squared masses')
    if model == 'D_-2':
        extras = [x for x in endpoints if x.startswith('lambdaT3GeneralQ')]
        insist(len(extras) == 5 and 'muT3GeneralS2Sq' in endpoints
               and src.get('quadratic_holomorphic_mass_symbol') == 'muT3GeneralS2Sq',
               'D(-2): fifth quartic or self-bilinear missing')
        insist(spectrum.get('additional_quadratic_structures') == 1,
               'D(-2): scalar self-bilinear omitted')
    else:
        insist(not any(x.startswith('lambdaT3GeneralQ') for x in endpoints)
               and spectrum.get('additional_quadratic_structures') == 0,
               'A(-4): unexpected additional structure')
    scale = b1.manifest['scales_gev']
    insist(scale == {'UV':1e7,'F':1e5,'S':1e3,'low':100},
           model + ': unexpected thesis scales')
    statuses = {
        'UV_general_RG': 'CompletedGeneralRenormalisableRG',
        'F_all_fermion_raw_one_loop': 'CompletedUnrenormalisedMatcheteFOnly',
        'F_Laurent': 'CompletedFormalLaurentNoSubtraction',
    }
    hashes = {
        'batch1_manifest': digest(batch1/'manifest.json'),
        'batch1_scalar_input': digest(batch1/'scalar_matching_input.json'),
        'raw_manifest': digest(raw/'manifest.json'),
        'raw_matching_ledger': checked['raw_ledger_sha256'],
        'laurent_manifest': digest(laurent/'manifest.json'),
        'laurent_audit': digest(laurent/'laurent_audit.json'),
        'laurent_unsubtracted_regular': audit['wolfram_output_sha256'].get(
            'epsilon_zero_regular_unsubtracted.wxf'),
    }
    return ExistingEvidence(model, statuses, hashes, src, endpoints,
                            float(scale['S']), float(scale['F']))


def verify_completed_c5_document(path: Path, evidence: ExistingEvidence) -> tuple[np.ndarray, dict]:
    """Require a truly independent finite physical matching input.

    Metadata-only declarations do not prove the physics of a source, so this
    interface does not call the calculation 'certified'. The input MUST
    provide an actual numerical MSbar coefficient at the scalar scale and
    all pertinent source hashes; the saved Laurent regular part alone fails.
    """
    document = fullgeneralcompletion__read_json(path)
    insist(document.get('format') == C5_FORMAT, 'Wrong renormalized C5 input format')
    insist(document.get('model') == evidence.model, 'C5 model mismatch')
    insist(document.get('status') == 'SourceDerivedFiniteFullGeneralC5AtMS',
           'C5 is not a completed finite full-general matching result')
    insist(document.get('renormalization_scheme') == 'MSbar'
           and document.get('fermion_threshold_subtraction') == 'UV_hard_minus_EFT1_soft_plus_counterterms',
           'Finite UV/EFT1 subtraction and MSbar counterterms not supplied')
    insist(document.get('one_loop_full_EFT1_wilson_running_performed') is True
           and document.get('one_loop_joint_scalar_threshold_matching_performed') is True,
           'EFT1 Wilson RG and BOTH-scalar one-loop matching must be complete')
    insist(document.get('integrated_heavy_fields_in_order') ==
           [['F'], ['S1', 'S2']], 'EFT field-decoupling order wrong')
    insist(float(document.get('scale_GeV', 0)) == evidence.ms_gev,
           'C5 scale mismatch')
    hashes = document.get('input_sha256', {})
    for key in ('batch1_manifest','raw_manifest','laurent_manifest'):
        insist(hashes.get(key) == evidence.sources_sha256[key],
               'C5 source hash differs from completed RG/matching input: ' + key)
    # Hash an independently generated symbolic scalar-matching source, not
    # just its user-supplied file name.
    sources = document.get('symbolic_sources', {})
    insist(isinstance(sources, dict) and 'scalar_matching_eft_wxf' in sources,
           'Missing complete source-derived scalar threshold matching expression')
    source = sources['scalar_matching_eft_wxf']
    insist(isinstance(source, dict) and 'file' in source and 'sha256' in source,
           'Scalar matching source record incomplete')
    symbolic_path = Path(source['file'])
    if not symbolic_path.is_absolute():
        symbolic_path = path.parent / symbolic_path
    insist(digest(symbolic_path) == source['sha256'],
           'Scalar matching source WXF hash mismatch')
    c5 = from_complex_json(document.get('C5_MS_GeV_inverse'),label='MS C5')
    insist(np.allclose(c5,c5.T,rtol=1e-10,atol=1e-22),
           'Weinberg Wilson C5 must be complex symmetric, not Hermitian')
    return (c5+c5.T)/2, document


def finish_smeft(evidence: ExistingEvidence, c5: np.ndarray, *,
                 vev: float, target: Mapping[str, Any]) -> dict:
    """Actual one-loop SMEFT RGE and Takagi/PMNS with project-native solvers."""
    from Numerical.running.SMEFT import (
        SMWeinbergInitialConditions, evolve_sm_weinberg,
    )
    from validation.matching.ReferenceContracts import neutrino_observables
    from validation.rge.background.contracts import encode_native
    s = evidence.rg_at_ms
    initial = SMWeinbergInitialConditions(
        gY=float(np.real(s['gY'])),g2=float(np.real(s['g2'])),
        g3=float(np.real(s['g3'])),lambdaH=float(np.real(s['lambdaH'])),
        ye=np.asarray(s['ye'],complex),yu=np.asarray(s['yu'],complex),
        yd=np.asarray(s['yd'],complex),K=c5,
    )
    low = evolve_sm_weinberg(initial, evidence.ms_gev, 100.)
    insist(low.solver_success, 'SMEFT one-loop RG failed')
    mass=-.5*float(vev)**2*np.asarray(low.K,complex)
    observables, mixing_matrices = neutrino_observables(mass, low.ye)
    score = score_nufit(observables, target)
    return {
        'status': 'NumericalSMEFTEvolvedAndNeutrinoObservablesComputed',
        'model': evidence.model,
        'C5_MS_GeV_inverse':encode_native(c5),
        'C5_100GeV_GeV_inverse':encode_native(low.K),
        'mnu_100GeV_eV':encode_native(mass*1e9),
        'observables':observables,
        'nufit_gaussian_approximation': score,
        'PMNS_matrices': {name:encode_native(v) for name,v in mixing_matrices.items()},
        'smeft_solver_nfev':low.nfev,
        'smeft_scheme':'SM + Weinberg, one-loop existing repository solver',
        'physical_normalization_independently_certified':False,
        'source_contract': evidence.sources_sha256,
    }


# Explicit signed source-sector conversion (not a physical normalisation).
BENCHMARK = Path('tests/fixtures/t3_thesis_A4_Dm2_pilot.json')

def _require_declared_source_factor(ok: bool, reason: str) -> None:
    if not ok:
        raise ValueError('Batch12: '+reason)

def candidate_c5_as_smeft(c5: np.ndarray, signed_factor: float) -> np.ndarray:
    _require_declared_source_factor(not isinstance(signed_factor,bool) and
            math.isfinite(float(signed_factor)) and float(signed_factor)!=0,
            'Signed GammaCC->Weyl convention factor must be explicit, finite, nonzero')
    c=np.asarray(c5,complex)
    _require_declared_source_factor(c.shape==(3,3) and np.isfinite(c).all() and
            np.allclose(c,c.T,rtol=1e-10,atol=1e-24),
            'Candidate 3x3 source sector must be complex symmetric')
    return float(signed_factor)*c

# Source-gated numerical objective and Yukawa fit
# Numerical 18-real-Yukawa objective for a fully sourced C5 callback.
# 
# The objective is model-independent. A caller must supply a genuine complete
# source-based C5 pipeline; no surrogate triangle or scalar bubble is inserted.

OBS = ('delta_m21_sq_ev2','delta_m3l_sq_ev2','sin2_theta12',
       'sin2_theta13','sin2_theta23')


def residual5(observables:dict, target:dict)->np.ndarray:
    if observables.get('mixing_defined') is False:
        raise ValueError('PMNS undefined')
    center=target['central_values']
    sigma=target['one_sigma_errors']
    pred=dict(observables)
    pred.setdefault('delta_m21_sq_ev2',pred.get('dm21_sq_eV2'))
    pred.setdefault('delta_m3l_sq_ev2',pred.get('dm31_sq_eV2'))
    z=np.asarray([(float(pred[k])-float(center[k]))/float(sigma[k])
                  for k in OBS],float)
    if not np.isfinite(z).all():
        raise ValueError('Nonfinite fit residual')
    return z


def fit_18_real(initial:np.ndarray, evaluate:Callable[[np.ndarray],dict],
                target:dict,*,max_nfev:int=120,
                max_yukawa:float=0.2, penalty:float=1e4)->dict:
    """Fit all 18 real UV y1/y2 entries against 5 Gaussian observables.

    A bad trial receives a penalty and is never treated as a physical point.
    The caller's `evaluate` must perform all requested threshold stages.
    """
    initial=np.asarray(initial,float)
    if initial.shape != (18,) or not np.isfinite(initial).all():
        raise ValueError('Fit requires exactly 18 finite real UV Yukawas')
    if not 1e-5 < max_yukawa < np.sqrt(4*np.pi):
        raise ValueError('Invalid Yukawa bound')
    if max_nfev<1 or penalty<=100 or not np.isfinite(penalty):
        raise ValueError('Invalid optimiser limits')
    records=[]
    best=None
    cache={}
    def residual(x):
        nonlocal best
        key=np.asarray(x,float).tobytes()
        if key in cache: return cache[key].copy()
        try:
            pred=evaluate(np.asarray(x,float))
            values=residual5(pred,target)
            status='CompleteSourceObjectiveEvaluated'
        except Exception as exc:
            values=np.full(5,penalty,dtype=float)
            status='InvalidTrial:'+type(exc).__name__+':'+str(exc)[:160]
        chi2=float(np.dot(values,values))
        row={'evaluation':len(records)+1,'chi2':chi2,'status':status}
        records.append(row)
        if status=='CompleteSourceObjectiveEvaluated' and (
                best is None or chi2 < best['chi2']):
            best={'chi2':chi2,'parameters':np.asarray(x,float).tolist(),
                  'residuals':values.tolist(),'evaluation':len(records)}
        cache[key]=values
        return values.copy()
    lb=np.full(18,-max_yukawa)
    ub=np.full(18,max_yukawa)
    clipped=np.maximum(lb+1e-11,np.minimum(ub-1e-11,initial))
    sol=least_squares(residual,clipped,bounds=(lb,ub),
                      max_nfev=max_nfev,method='trf',
                      x_scale='jac',ftol=1e-8,xtol=1e-8,gtol=1e-8)
    return {
        'status':'SourceDrivenFitCandidate' if best is not None else 'Blocked_NoValidObjective',
        'best':best,'nfev_solver':int(sol.nfev),
        'unique_objective_calls':len(records),
        'optimizer_success':bool(sol.success),
        'optimizer_message':str(sol.message),
        'trials':records,
        'numerical_target':'uncorrelated Gaussian NuFIT five-observable approximation',
        'finite_native_C5_required_in_callback':True,
    }

# Formal hard LLHH source inventory and numerical unsubtracted terms
# Numerical FORMAL LLHH F-threshold source channel, not a physical C5.
# 
# Reads the actual complete Matchete one-loop operator ledger (six LLHH terms
# for A_-4, twelve for D_-2), WITHOUT calling an analytic triangle function.
# The selected terms have common raw factor 2/Sqrt[3] and organize into
# constant, 1/eps and log(mu_bar^2/M_r^2).  GammaCC/chiral conventions, EFT1
# soft subtraction and MSbar counterterms remain unresolved. These matrices
# must never be substituted for a full matched C5(MS).
# 
# Source-supported comparison: the B1 mass matrix off-diagonals are tiny.
# A diagonal-MF approximation is therefore allowed only below a hard relative
# threshold 1e-8; otherwise this provisional source calculation blocks.

class HardSourceError(ValueError):
    pass


_HARD_TERMS = {'A_-4':6, 'D_-2':12}
# Matchete holomorphic regular first-threshold terms have the following
# source string structures (verified in current committed operator ledgers).
_TYPES = ('regular_constant', 'explicit_pole', 'regular_log')


def _classify(term: dict, model: str) -> tuple[str,str,str]:
    text=term.get('raw_inputform')
    if not isinstance(text,str) or term.get('sector')!='CandidateLeptonNumberViolatingLLHH':
        raise HardSourceError(model+': invalid LLHH ledger entry')
    # Source has this exact coefficient for these operators; do not infer
    # arbitrary prefactors from unrelated graphs.
    if (not text.startswith('(2*hbar*') or text.count('hbar')!=1 or
            text.count('GammaCC')!=1 or
            text.count('Coupling[MF,')!=(2 if 'Log[' in text else 1) or text.count('Sqrt[3]')!=1):
        raise HardSourceError(model+': noncanonical hard source term; manual map needed')
    if 'Coupling[y1,' not in text or text.count('Coupling[y1,')!=1:
        raise HardSourceError(model+': changed y1 hard source')
    is_extra='Coupling[y2Conj,' in text
    ykind='y2Conj' if is_extra else 'y2'
    if text.count('Coupling['+ykind+',')!=1:
        raise HardSourceError(model+': changed y2 hard source')
    if is_extra:
        if model!='D_-2' or 'lambdaT3ExtraQ020101I1' not in text:
            raise HardSourceError('Unexpected extra-quartic hard channel')
        channel='extra_y2Conj'
    else:
        if 'Coupling[lambdaT3,' not in text:
            raise HardSourceError('Missing baseline quartic in hard channel')
        channel='baseline_y2'
    # Chiralities reported separately; never add H and Hdag terms together.
    if 'Proj[-1]' in text and 'Proj[1]' not in text:
        chirality='holomorphic_HH'
    elif 'Proj[1]' in text and 'Proj[-1]' not in text:
        chirality='anti_holomorphic_HdagHdag'
    else:
        raise HardSourceError('Ambiguous GammaCC chirality')
    has_log='Log[' in text
    has_pole=('ϵ' in text or 'ε' in text or '\\[CurlyEpsilon]' in text)
    if has_log and has_pole:
        raise HardSourceError('Mixed log/pole source not supported by this exact inventory')
    kind='regular_log' if has_log else 'explicit_pole' if has_pole else 'regular_constant'
    if has_log and 'Log[μbar2/Coupling[MF,' not in text:
        raise HardSourceError('Unknown scale-log source')
    if kind=='explicit_pole' and '/(Sqrt[3]*ϵ*Coupling[MF,' not in text:
        raise HardSourceError('Unexpected regulator/pole normalization')
    if kind!='explicit_pole' and '/(Sqrt[3]*Coupling[MF,' not in text:
        raise HardSourceError('Unexpected regular normalization')
    return channel,chirality,kind


def extract_inventory(model: str, ledger: dict) -> dict:
    if model not in _HARD_TERMS or ledger.get('status')!='UnrenormalisedOneLoopTermsEnumerated':
        raise HardSourceError('Unsupported or unsuccessful full Matchete ledger')
    entries=[t for t in ledger.get('terms',())
             if t.get('sector')=='CandidateLeptonNumberViolatingLLHH']
    if len(entries)!=_HARD_TERMS[model]:
        raise HardSourceError('LLHH term inventory changed from source')
    channels={}
    for term in entries:
        chan,chi,kind=_classify(term,model)
        key=(chan,chi)
        channel=channels.setdefault(key,[])
        channel.append(kind)
    expected=[('baseline_y2',c) for c in
              ('holomorphic_HH','anti_holomorphic_HdagHdag')]
    if model=='D_-2':
        expected += [('extra_y2Conj',c) for c in
                     ('holomorphic_HH','anti_holomorphic_HdagHdag')]
    if set(channels)!=set(expected) or any(sorted(channels[x])!=sorted(_TYPES) for x in expected):
        raise HardSourceError('Changed scalar/Yukawa/loop inventory in full source')
    return {f'{ch}:{chi}':tuple(sorted(channels[(ch,chi)])) for ch,chi in expected}


def numerical_unsubtracted_source(model: str, ledger: dict,
                                  native_at_F: dict, *, mu_f:float=1e5) -> dict:
    inventory=extract_inventory(model,ledger)
    values=native_at_F
    mf=np.asarray(decode_native(values['MF']),complex)
    y1=np.asarray(decode_native(values['y1']),complex)
    y2=np.asarray(decode_native(values['y2']),complex)
    if any(x.shape!=(3,3) or not np.isfinite(x).all() for x in (mf,y1,y2)):
        raise HardSourceError('Must have finite 3x3 native MF/y1/y2')
    diag=np.diag(mf)
    if np.min(np.abs(diag))<=0:
        raise HardSourceError('MF diagonal has zero mode')
    offdiag=float(np.linalg.norm(mf-np.diag(diag))/np.linalg.norm(mf))
    if offdiag>1e-8:
        raise HardSourceError(f'Non-diagonal MF needs documented chiral basis rotation: {offdiag:.4g}')
    if np.max(abs(diag.imag))>1e-8*np.max(abs(diag)):
        raise HardSourceError('Complex MF phases require mass basis rotation')
    mass=np.asarray(diag.real,float)
    if np.min(mass)<=0 or not math.isfinite(mu_f) or mu_f<=0:
        raise HardSourceError('Require three positive masses and matching scale')
    lam=complex(np.asarray(decode_native(values['lambdaT3'])))
    extra=np.zeros((3,3),complex)
    if model=='D_-2':
        extra=np.asarray(decode_native(values['y2Conj']),complex)
        if extra.shape!=(3,3):
            raise HardSourceError('D2 y2Conj must be 3x3')
        # Physical extra-quartic normalization is NOT yet a verified
        # Matchete<->RGBeta coordinate. Block rather than assuming equality
        # when this channel is active.
        if np.any(extra != 0):
            raise HardSourceError('D2 nonzero y2Conj needs independent Matchete/RGBeta extra-quartic normalization')
    ratio=1+np.log(mu_f**2/mass**2)
    if not np.isfinite(ratio).all():
        raise HardSourceError('Invalid heavy flavour log')
    # These are only formal RAW ordered GammaCC components; no C5 sign,
    # spinor normalization, or physical hard/soft subtraction is assigned.
    common=2/(math.sqrt(3)*16*math.pi**2)
    ordered_holo=common*lam* (y1.conj() * (ratio/mass)[None,:]) @ y2.conj().T
    ordered_anti=common*lam.conjugate()* (y1 * (ratio/mass)[None,:]) @ y2.T
    pole_holo=common*lam*(y1.conj()/mass[None,:]) @ y2.conj().T
    pole_anti=common*lam.conjugate()*(y1/mass[None,:]) @ y2.T
    return {
        'status':'NumericalRawHardLLHHSourceOnly_NotMSbarWilson',
        'model':model,
        'source_term_count':_HARD_TERMS[model],
        'source_channel_inventory':inventory,
        'matching_scale_GeV':float(mu_f),
        'MF_diagonal_coordinate_approximation_used':True,
        'MF_offdiagonal_Frobenius_relative':offdiag,
        'baseline_ordered_holomorphic_regular_GeVinv':encode_native(ordered_holo),
        'baseline_ordered_holomorphic_pole_GeVinv':encode_native(pole_holo),
        'baseline_ordered_anti_holomorphic_regular_GeVinv':encode_native(ordered_anti),
        'baseline_ordered_anti_holomorphic_pole_GeVinv':encode_native(pole_anti),
        'baseline_ordered_holomorphic_regular_Frobenius_GeVinv':float(np.linalg.norm(ordered_holo)),
        'baseline_ordered_holomorphic_pole_Frobenius_GeVinv':float(np.linalg.norm(pole_holo)),
        'pole_cancelled':False,
        'one_loop_MSbar_renormalized':False,
        'GammaCC_to_Weyl_normalization_verified':False,
        'full_EFT1_Wilson_RGE_performed':False,
        'scalar_threshold_matched':False,
        'physical_C5_computed':False,
        'formula_source':'Each verified raw GammaCC LLHH ledger channel consists of 2*hbar/Sqrt[3] times (1, 1/epsilon, Log[mu_bar^2/MF[r]^2]), times y1*y2/MF[r].',
        'warning':'Only a formal Matchete ordered field coefficient. Not a neutrino mass and not a finite EFT Wilson.'
    }
