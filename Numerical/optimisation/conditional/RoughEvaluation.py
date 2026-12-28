"""Conditional same-point numerical evaluator for independent LLSS ablations.

This is the original rough source chain, NOT a general physical fit. The
fermion-hard finite C5 is explicitly set to zero, the scalar projection may
be reduced, and the GammaCC/Weyl map and candidate ADM remain unverified.
No production solver chooses it. The original Sobol/sensitivity campaign and
warm-start CLI are archived; general fitting is owned by Numerical.optimisation.Fit.
"""
from __future__ import annotations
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
BENCHMARK = Path('validation/matching/rough_inputs/t3_thesis_A4_Dm2_pilot.json')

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
    from validation.matching.background.contracts import tag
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
    from validation.matching.background import runner as b_runner
    from validation.matching.background.contracts import encode_complex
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
        from validation.matching.background import runner as b_runner
        from validation.matching.background.contracts import tag
        from validation.matching.rough_inputs import builder
        from validation.rge.wilson import rough_stream2
        from validation.rge.wilson.workflow import run_wilson
        from validation.matching.scalar_thresholds.rough_adapter import prepare_pair
        from validation.matching.scalar_thresholds.preflight import preflight_pair
        from validation.matching.scalar_thresholds.rough_numerics import run_rough_case
        from validation.matching.conditional.final_one_batch_fit import residual5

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
from validation.matching.rough_inputs import builder as builder_module
from validation.matching.scalar_thresholds import preflight as preflight_module
from validation.matching.scalar_thresholds import rough_numerics as numerics_module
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
