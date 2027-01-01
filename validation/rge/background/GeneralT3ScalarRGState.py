"""Generic model-dependent RGBeta state extension for general scalar quartics.

This is experimental plumbing. It requires a complete RG beta export and does
not identify RGBeta couplings with Matchete's potential coefficients. The eight
per-model quadratic mixing structures have not been inserted in mass matrices.
"""
from __future__ import annotations
import sys as _v59_sys
import sys as _v59_sys

from Numerical.running.SMEFT import SMWeinbergInitialConditions
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import BlockSpec
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import StageContract
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import EFTState
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import HandoffContractError

from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any, Mapping
import json
import math
from validation.matching.scalar import bc_mass_checks as closure

import numpy as np
from Numerical.running import integrate_log_ivp as solve_ivp

from Numerical.State import beta_values_to_derivative
from Numerical.running import evaluate_inputform_expression, state_environment
from Numerical.State import T3UVState
from Numerical.State import StateVectorLayout, VectorBlock, pack_uv_state, unpack_uv_state
from Numerical.running import intermediate_scalar_state_environment
from Numerical.State import T3IntermediateScalarState
from Numerical.State import (
    pack_intermediate_scalar_state, unpack_intermediate_scalar_state,
)

Status = 'CandidateGeneralScalarRGBetaOnly'
_EXPECTED_CONVENTION = '16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g'


def _model_name(rep: Any) -> str:
    models={(1,3,2):'A',(2,2,1):'B',(2,2,3):'C',(3,1,2):'D',(3,3,2):'E'}
    key=(int(rep.d_s1),int(rep.d_s2),int(rep.d_f))
    if key not in models:
        raise ValueError(f'Not one of the certified 16 ordinary models: {key}')
    a=int(rep.alpha)
    return f'{models[key]}_{a:+d}'


def registry_model(registry:Mapping[str,Any], rep:Any) -> dict[str,Any]:
    name=_model_name(rep)
    model=registry.get('models',{}).get(name)
    if not isinstance(model,dict):
        raise ValueError(f'Model {name!r} missing from general RGBeta registry.')
    if list(model.get('dimensions',[]))!=[rep.d_s1,rep.d_s2,rep.d_f] or model.get('alpha')!=rep.alpha:
        raise ValueError('General RGBeta registry representation mismatch.')
    if model.get('quadratics_not_implemented',0) > 0:
        # Note this in reports; RG state still safely represents only quartics.
        pass
    if len(model['new_rgbeta_symbols'])+len(model['preexisting_rgbeta_symbols'])!=model['total_additional_quartics']:
        raise ValueError('General scalar quartic inventory is incomplete.')
    return model


@dataclass(frozen=True)
class GeneralT3ScalarRGState:
    baseline: T3UVState | T3IntermediateScalarState
    extra: Mapping[str,complex]

    def validated(self, registry:Mapping[str,Any]) -> 'GeneralT3ScalarRGState':
        base=self.baseline.validated()
        model=registry_model(registry,base.representation)
        expected={item['name'] for item in model['new_rgbeta_symbols']}
        received=set(self.extra)
        if expected!=received:
            raise ValueError(f'Additional RGBeta state couplings differ: missing={sorted(expected-received)} extra={sorted(received-expected)}')
        for item in model['preexisting_rgbeta_symbols']:
            attr=item['existing_name']
            if getattr(base,attr,None) is None:
                raise ValueError(f'Existing RGBeta coupling {attr} missing in baseline state.')
        values={}
        for name in sorted(expected):
            val=complex(self.extra[name])
            if not (np.isfinite(val.real) and np.isfinite(val.imag)):
                raise ValueError(f'{name}: nonfinite complex coupling')
            values[name]=val
        return GeneralT3ScalarRGState(base,values)


def _pack_baseline(baseline):
    if isinstance(baseline,T3UVState):
        return pack_uv_state(baseline)
    if isinstance(baseline,T3IntermediateScalarState):
        return pack_intermediate_scalar_state(baseline)
    raise TypeError('Only ordinary T3 UV/EFT1 states are supported.')


def pack_general_scalar_state(state:GeneralT3ScalarRGState, registry:Mapping[str,Any]):
    state=state.validated(registry)
    vector,base_layout=_pack_baseline(state.baseline)
    blocks=list(base_layout.blocks)
    values=[vector]
    end=base_layout.size
    for name in sorted(state.extra):
        z=state.extra[name]
        blocks.append(VectorBlock(name=name,kind='complex_scalar',start=end,stop=end+2,shape=()))
        values.append(np.array([z.real,z.imag],dtype=float))
        end+=2
    layout=StateVectorLayout(representation=base_layout.representation,
                             reference_mu_gev=base_layout.reference_mu_gev,
                             shared_scalar=False,blocks=tuple(blocks))
    return np.concatenate(values),layout


def unpack_general_scalar_state(vector,layout,registry,*,uv:bool,mu_gev:float):
    v=np.asarray(vector,dtype=float)
    if v.shape!=(layout.size,) or not np.all(np.isfinite(v)):
        raise ValueError('Invalid general scalar ODE vector.')
    model=registry_model(registry,layout.representation)
    extra_names=sorted(x['name'] for x in model['new_rgbeta_symbols'])
    end=layout.size-2*len(extra_names)
    base_blocks=tuple(b for b in layout.blocks if b.stop<=end)
    base_layout=replace(layout,blocks=base_blocks)
    baseline=(unpack_uv_state(v[:end],base_layout,mu_gev=mu_gev) if uv else
              unpack_intermediate_scalar_state(v[:end],base_layout,mu_gev=mu_gev))
    extra={name:complex(float(v[end+2*i]),float(v[end+2*i+1]))
           for i,name in enumerate(extra_names)}
    return GeneralT3ScalarRGState(baseline,extra).validated(registry)


def evaluate_general_scalar_derivative(payload, state, registry):
    """Evaluate all declared betas, fail closed for missing/extra keys."""
    state=state.validated(registry)
    meta=payload.get('metadata',{})
    if payload.get('status')!='Success' or not isinstance(meta,dict):
        raise ValueError('Invalid general RGBeta payload status/metadata.')
    rep=state.baseline.representation
    model=_model_name(rep)
    stage='UV' if isinstance(state.baseline,T3UVState) else 'EFT1'
    expected_meta={'GeneralScalarModel':model,'GeneralScalarStage':stage,
                   'GeneralScalarBasisStatus':'CandidateNativeRGBetaUnmappedToMatchete',
                   'dS1':rep.d_s1,'dS2':rep.d_s2,'dF':rep.d_f,'alpha':rep.alpha,
                   'ReportBetaConvention':_EXPECTED_CONVENTION}
    for k,v in expected_meta.items():
        if meta.get(k)!=v:
            raise ValueError(f'General RGBeta metadata mismatch {k}: expected {v!r}, got {meta.get(k)!r}')
    expected_extras=sorted(state.extra)
    if sorted(meta.get('GeneralScalarNewBetaKeys',[]))!=expected_extras:
        raise ValueError('General RGBeta additional beta keys mismatch registry.')
    betas=payload.get('report_betas')
    if not isinstance(betas,dict):
        raise ValueError('Missing report_betas dictionary.')
    env=(state_environment(state.baseline) if stage=='UV' else
         intermediate_scalar_state_environment(state.baseline))
    env.update(state.extra)
    values={name:evaluate_inputform_expression(expr,env) for name,expr in betas.items()}
    _,layout=pack_general_scalar_state(state,registry)
    dy=beta_values_to_derivative(values,layout,divide_by_loop_factor=True)
    return dy,layout


def run_general_scalar_segment(initial:GeneralT3ScalarRGState,payload,registry,mu_final_gev:float,
                               *,rtol=1e-8,atol=1e-11):
    """Generic experimental UV or scalar-EFT solve_ivp evolution."""
    initial=initial.validated(registry)
    y0,layout=pack_general_scalar_state(initial,registry)
    uv=isinstance(initial.baseline,T3UVState)
    mu0=float(initial.baseline.mu_gev)
    mu1=float(mu_final_gev)
    if not np.isfinite(mu1) or mu1<=0 or mu1==mu0:
        raise ValueError('Final RG scale must be positive and different.')
    test,other_layout=evaluate_general_scalar_derivative(payload,initial,registry)
    if layout!=other_layout or test.shape!=y0.shape:
        raise RuntimeError('General scalar derivative/layout mismatch.')
    def rhs(t,y):
        yy=np.array(y,dtype=float,copy=True)
        if uv and layout.representation.majorana_fermion:
            block=layout.block('MF')
            n=int(np.prod(block.shape))
            mreal=yy[block.start:block.start+n].reshape(block.shape)
            mimag=yy[block.start+n:block.stop].reshape(block.shape)
            mreal[:]=0.5*(mreal+mreal.T)
            mimag[:]=0.5*(mimag+mimag.T)
        state=unpack_general_scalar_state(yy,layout,registry,uv=uv,mu_gev=float(np.exp(t)))
        return evaluate_general_scalar_derivative(payload,state,registry)[0]
    sol=solve_ivp(rhs,(np.log(mu0),np.log(mu1)),y0,method='DOP853',rtol=rtol,atol=atol)
    if not sol.success:raise RuntimeError('General scalar RGE integration failed: '+str(sol.message))
    final_vector=np.array(sol.y[:,-1],copy=True)
    if uv and layout.representation.majorana_fermion:
        block=layout.block('MF')
        n=int(np.prod(block.shape))
        mr=final_vector[block.start:block.start+n].reshape(block.shape)
        mi=final_vector[block.start+n:block.stop].reshape(block.shape)
        mr[:]=0.5*(mr+mr.T)
        mi[:]=0.5*(mi+mi.T)
    final=unpack_general_scalar_state(final_vector,layout,registry,uv=uv,mu_gev=mu1)
    return {'status':Status,'solver_success':True,'mu_initial_gev':mu0,
            'mu_final_gev':mu1,'nfev':int(sol.nfev), 'state':final,
            'physical_neutrino_mass_prediction':False,
            'quartic_matchete_mapping_verified':False}


def load_registry(path:Path|str):
    report=json.loads(Path(path).read_text(encoding='utf-8'))
    if report.get('status')!='GeneratedCandidateBasisNotWolframVerified' or report['totals']['matchete_extra_quartics']!=50:
        raise ValueError('Unexpected general RGBeta registry status/completeness.')
    return report


def project_general_after_fermion(state:GeneralT3ScalarRGState,registry):
    """Tree-level projection F -> scalar EFT, retaining *all* extra quartics."""
    from Numerical.Pipeline import build_intermediate_scalar_boundary
    st=state.validated(registry)
    if not isinstance(st.baseline,T3UVState):
        raise TypeError('Fermion projection requires a UV state.')
    eft=build_intermediate_scalar_boundary(st.baseline,matching_scale_gev=st.baseline.mu_gev)
    return GeneralT3ScalarRGState(eft,dict(st.extra)).validated(registry)


def run_general_scalar_two_segments(initial, uv_payload, eft1_payload, registry,
                                    *,mu_fermion_gev:float,mu_scalar_gev:float):
    """Renormalisable UV + EFT1 flow only; no full general-scalar matching."""
    from Numerical.Pipeline import fermion_threshold_masses
    from Numerical.Pipeline import scalar_threshold_masses,build_final_sm_boundary
    initial=initial.validated(registry)
    if not isinstance(initial.baseline,T3UVState):
        raise TypeError('Two-stage flow requires a UV state.')
    mu0=float(initial.baseline.mu_gev)
    mu_f=float(mu_fermion_gev)
    mu_s=float(mu_scalar_gev)
    if not (np.isfinite(mu_f) and np.isfinite(mu_s) and mu0>mu_f>mu_s>0):
        raise ValueError('Require mu_UV > mu_F > mu_S > 0')
    uv=run_general_scalar_segment(initial,uv_payload,registry,mu_f)
    at_f=uv['state']
    masses_f=fermion_threshold_masses(at_f.baseline)
    if min(masses_f.masses_gev)<=mu_f:
        raise ValueError('Grouped F-first benchmark invalid: active fermion lighter than mu_F.')
    after_f=project_general_after_fermion(at_f,registry)
    if dict(at_f.extra)!=dict(after_f.extra):
        raise RuntimeError('Extra quartic discontinuity at tree-level fermion threshold')
    eft=run_general_scalar_segment(after_f,eft1_payload,registry,mu_s)
    at_s=eft['state']
    masses_s=scalar_threshold_masses(at_s.baseline)
    if max(masses_s.masses_gev)>=mu_f or min(masses_s.masses_gev)<=mu_s:
        raise ValueError('Grouped scalar threshold ordering invalid for current running masses.')
    sm=build_final_sm_boundary(at_s.baseline,matching_scale_gev=mu_s)
    model=registry_model(registry,initial.baseline.representation)
    return {'status':'GeneralScalarRenormalisableTwoSegmentCandidate',
            'model':model['model'],'uv':uv,'eft1':eft,
            'final_sm_boundary':sm,'uv_nfev':uv['nfev'],'eft1_nfev':eft['nfev'],
            'mass_mixing_quadratics_not_included':model['quadratics_not_implemented'],
            'all_extra_quartics_transported':True,
            'full_general_scalar_neutrino_mass_prediction':False,
            'general_scalar_wilson_matching_complete':False}

# Native coordinate-state bridge
# Workstream D Stage 4: native T3 state <-> Stage 3 EFT envelope adapters.
# 
# Only coordinates already held by the original native states are transported.
# No RG callback, matching formula, or physical certification is supplied.
# 
# Complex block storage is delegated to the EXISTING production pack/unpack
# functions. The optional quadratic mu2 coordinate is explicit because the
# continuous runner appends it outside the ordinary RGBeta state layout.

QUADRATIC_KINDS = ('none', 'self_s1', 'self_s2', 'mixed')
MASS_SQUARED_NAMES = frozenset(('mS1Sq', 'mS2Sq', 'mSSq'))


def _spec_for_block(block: Any) -> BlockSpec:
    if block.kind not in ('real_scalar', 'complex_scalar', 'complex_matrix'):
        raise HandoffContractError(f'Unsupported native coordinate {block.name}: {block.kind}')
    shape = tuple(block.shape) if block.kind == 'complex_matrix' else ()
    dtype = 'real' if block.kind == 'real_scalar' else 'complex'
    units = ('GeV' if block.name == 'MF' else 'GeV^2' if block.name in MASS_SQUARED_NAMES
             else 'dimensionless')
    return BlockSpec(block.name, shape, dtype, units=units)


def _unpack_blocks(vector: Any, layout: StateVectorLayout) -> dict[str, Any]:
    """Read exactly the existing real/imag production packing convention."""
    x = np.asarray(vector, dtype=float)
    if x.shape != (layout.size,) or not np.isfinite(x).all():
        raise HandoffContractError('Invalid native packed vector')
    values: dict[str, Any] = {}
    previous = 0
    for block in layout.blocks:
        if block.start != previous or block.stop > layout.size or block.name in values:
            raise HandoffContractError('Non-contiguous or duplicate native layout blocks')
        raw = x[block.start:block.stop]
        if block.kind == 'real_scalar' and raw.size == 1:
            value: Any = float(raw[0])
        elif block.kind == 'complex_scalar' and raw.size == 2:
            value = complex(raw[0], raw[1])
        elif block.kind == 'complex_matrix':
            shape = tuple(block.shape)
            n = int(np.prod(shape))
            if len(shape) != 2 or raw.size != 2*n:
                raise HandoffContractError(f'{block.name}: malformed matrix block')
            value = raw[:n].reshape(shape) + 1j*raw[n:].reshape(shape)
        else:
            raise HandoffContractError(f'{block.name}: malformed coordinate block')
        values[block.name] = value
        previous = block.stop
    if previous != layout.size:
        raise HandoffContractError('Native layout does not cover entire packed vector')
    return values


def _repack_blocks(parameters: Mapping[str, Any], layout: StateVectorLayout) -> np.ndarray:
    pieces: list[np.ndarray] = []
    for block in layout.blocks:
        arr = np.asarray(parameters[block.name])
        if block.kind == 'real_scalar':
            pieces.append(np.asarray([float(arr)], dtype=float))
        elif block.kind == 'complex_scalar':
            z = complex(arr)
            pieces.append(np.asarray([z.real, z.imag], dtype=float))
        else:
            a = np.asarray(arr, dtype=complex)
            pieces.append(np.concatenate((a.real.ravel(), a.imag.ravel())))
    vector = np.concatenate(pieces)
    if vector.shape != (layout.size,) or not np.isfinite(vector).all():
        raise HandoffContractError('Native coordinates cannot be repacked')
    return vector


@dataclass(frozen=True)
class RestoredNativeState:
    native: T3UVState | T3IntermediateScalarState | GeneralT3ScalarRGState | SMWeinbergInitialConditions
    mu_gev: float
    quadratic_mu2_gev2: complex | None


@dataclass(frozen=True)
class NativeBridge:
    """Explicitly describes one numerical envelope, not a verified EFT map."""
    contract: StageContract
    state: EFTState
    source_kind: str
    layout: StateVectorLayout | None
    registry: Mapping[str, Any] | None
    quadratic_kind: str

    def restore(self, evolved: EFTState) -> RestoredNativeState:
        """Rebuild a SAME-stage native state; no threshold projection occurs."""
        validated = self.contract.validate(evolved)
        if validated.model != self.state.model:
            raise HandoffContractError('Cannot restore a different T3 model')
        mu = float(validated.mu_gev)
        mu2 = (complex(validated.parameters['mu2'])
               if self.quadratic_kind != 'none' else None)
        if self.source_kind == 'sm_weinberg':
            p = validated.parameters
            native = SMWeinbergInitialConditions(
                gY=float(p['gY']), g2=float(p['g2']), g3=float(p['g3']),
                lambdaH=float(p['lambdaH']),
                ye=np.array(p['ye'], copy=True), yu=np.array(p['yu'], copy=True),
                yd=np.array(p['yd'], copy=True),
                K=np.array(validated.wilson['C5'], copy=True),
            ).validated()
            return RestoredNativeState(native, mu, None)
        if self.layout is None:
            raise HandoffContractError('Native layout absent')
        vector = _repack_blocks(validated.parameters, self.layout)
        if self.source_kind == 'uv':
            native = unpack_uv_state(vector, self.layout, mu_gev=mu)
        elif self.source_kind == 'eft1':
            native = unpack_intermediate_scalar_state(vector, self.layout, mu_gev=mu)
        elif self.source_kind in ('general_uv', 'general_eft1'):
            if self.registry is None:
                raise HandoffContractError('General RGBeta registry missing')
            native = unpack_general_scalar_state(
                vector, self.layout, self.registry,
                uv=self.source_kind == 'general_uv', mu_gev=mu,
            )
        else:
            raise HandoffContractError('Unknown source state kind')
        if _model_name(native.baseline.representation if isinstance(native, GeneralT3ScalarRGState)
                       else native.representation) != validated.model:
            raise HandoffContractError('Restored model representation changed')
        return RestoredNativeState(native, mu, mu2)


def bridge_native_state(
    model: str, native: Any, *, stage: str,
    active_particles: tuple[str, ...],
    registry: Mapping[str, Any] | None = None,
    quadratic_kind: str = 'none', quadratic_mu2_gev2: complex | None = None,
    mu_gev: float | None = None,
    c5_operator_basis: str = '', c5_normalization: str = '',
) -> NativeBridge:
    """Construct a strictly validated Stage 3 envelope from a native state.

    `SMWeinbergInitialConditions` has no intrinsic scale, so `mu_gev` is
    mandatory for that input and its K coefficient is mapped to envelope C5.
    No matching or physical provenance is inferred from the passed strings.
    """
    if quadratic_kind not in QUADRATIC_KINDS:
        raise HandoffContractError('Unsupported scalar quadratic structure')
    if quadratic_kind == 'none' and quadratic_mu2_gev2 is not None:
        raise HandoffContractError('No mu2 coordinate in this model')
    if quadratic_kind != 'none' and quadratic_mu2_gev2 is None:
        raise HandoffContractError('The bilinear mu2 coordinate is required')
    if not isinstance(model, str) or not model.strip() or not isinstance(stage, str) or not stage.strip():
        raise HandoffContractError('Model and stage labels are required')
    layout: StateVectorLayout | None = None
    if isinstance(native, SMWeinbergInitialConditions):
        if quadratic_kind != 'none' or registry is not None:
            raise HandoffContractError('SM+Weinberg stage cannot contain general scalar coordinates')
        if mu_gev is None:
            raise HandoffContractError('SM+Weinberg scale must be explicit')
        src = 'sm_weinberg'
        validated = native.validated()
        p = {name: getattr(validated, name) for name in
             ('gY', 'g2', 'g3', 'lambdaH', 'yu', 'yd', 'ye')}
        specs = tuple(BlockSpec(name, (3,3) if name in ('yu','yd','ye') else (),
                                'complex' if name in ('yu','yd','ye') else 'real')
                      for name in p)
        if not c5_operator_basis.strip() or not c5_normalization.strip():
            raise HandoffContractError('C5 requires explicitly supplied source basis/normalization')
        wspec = (BlockSpec('C5',(3,3),'complex',True,'GeV^-1',
                           operator_basis=c5_operator_basis,
                           normalization=c5_normalization,mass_dimension=-1),)
        wilson = {'C5': validated.K}
        scale = mu_gev
    else:
        if isinstance(native, GeneralT3ScalarRGState):
            if registry is None:
                raise HandoffContractError('General RGBeta state requires the original registry')
            validated = native.validated(registry)
            src = 'general_uv' if isinstance(validated.baseline, T3UVState) else 'general_eft1'
            scale = validated.baseline.mu_gev
            rep = validated.baseline.representation
            vector, layout = pack_general_scalar_state(validated, registry)
        elif isinstance(native, T3UVState):
            validated = native.validated()
            src = 'uv'
            scale = validated.mu_gev
            rep = validated.representation
            vector, layout = pack_uv_state(validated)
        elif isinstance(native, T3IntermediateScalarState):
            validated = native.validated()
            src = 'eft1'
            scale = validated.mu_gev
            rep = validated.representation
            vector, layout = pack_intermediate_scalar_state(validated)
        else:
            raise HandoffContractError('Unsupported native state type')
        if rep.shared_scalar or _model_name(rep) != model:
            raise HandoffContractError('Model label does not match native T3 representation')
        if mu_gev is not None and not np.isclose(float(mu_gev), float(scale), rtol=1e-13, atol=0):
            raise HandoffContractError('Native state already declares a different scale')
        p = _unpack_blocks(vector, layout)
        specs = tuple(_spec_for_block(block) for block in layout.blocks)
        wspec = ()
        wilson = {}
    if quadratic_kind != 'none':
        if 'mu2' in p:
            raise HandoffContractError('Native layout already owns mu2')
        p['mu2'] = complex(quadratic_mu2_gev2)
        specs += (BlockSpec('mu2',(), 'complex',units='GeV^2'),)
    contract = StageContract(stage, active_particles, specs, wspec)
    envelope = contract.validate(EFTState(model, stage, scale, active_particles, p, wilson))
    return NativeBridge(contract, envelope, src, layout, registry, quadratic_kind)

# Mixed B/C five-coordinate mass-sector reference (used by joint threshold replay).
MASS_NAMES = closure.NAMES

MIXED = "muT3GeneralS1S2"

LOOP = 16.0 * math.pi**2

def require(condition: bool, reason: str) -> None:
    if not condition:
        raise ValueError("B/C coupled five-real-mass EFT1: " + reason)

def merge_beta_reports(old_betas: Mapping[str, str],
                       new_mass_betas: Mapping[str, str],
                       layout_names: tuple[str, ...] | list[str]) -> dict[str, str]:
    """Retain ALL old dimensionless betas, replace ALL four mass betas.

    The baseline layout includes the two diagonal BSM masses but not the
    independent complex mixed bilinear or the Higgs quadratic mass.
    """
    expected_old = set(layout_names) | {MIXED}
    require(set(old_betas) == expected_old,
            f"old beta inventory mismatch: {sorted(set(old_betas) ^ expected_old)}")
    require(set(new_mass_betas) == set(MASS_NAMES),
            "new live mass beta inventory must be exactly four symbols")
    require({"mS1Sq", "mS2Sq"}.issubset(set(layout_names)),
            "baseline numerical state is missing BSM diagonal masses")
    require("mHSq" not in layout_names and MIXED not in layout_names,
            "baseline layout unexpectedly contains an extra mass coordinate")
    require(all(isinstance(v, str) and v.strip() for v in
                list(old_betas.values()) + list(new_mass_betas.values())),
            "non-string or empty beta expression")
    merged = {key: expr for key, expr in old_betas.items()
              if key not in MASS_NAMES}
    merged.update(new_mass_betas)
    require(set(merged) == set(layout_names) | {"mHSq", MIXED},
            "merged beta inventory does not cover the coupled ODE state")
    for key in MASS_NAMES:
        require(merged[key] == new_mass_betas[key],
                f"outdated mass beta survived for {key}")
    return merged

def _real(name: str, value: Any) -> float:
    z = complex(value)
    require(math.isfinite(z.real) and math.isfinite(z.imag),
            f"nonfinite {name} beta")
    # Exact result is real by Hermiticity; tolerate only roundoff generated
    # while evaluating terms of the form z*conjugate(w)+conjugate(z)*w.
    require(abs(z.imag) <= 1.0e-9 * max(1.0, abs(z.real)),
            f"unexpected imaginary component in {name} beta: {z.imag}")
    return float(z.real)

def _complex(name: str, value: Any) -> complex:
    z = complex(value)
    require(math.isfinite(z.real) and math.isfinite(z.imag),
            f"nonfinite complex beta for {name}")
    return z

def beta_derivative(vector: np.ndarray, *, mu_gev: float, layout: Any,
                    registry: dict, betas: Mapping[str, str]) -> np.ndarray:
    """Pack [existing baseline, Re(mu), Im(mu), mHSq] into one derivative."""
    y = np.asarray(vector, dtype=float)
    n = layout.size
    require(y.shape == (n + 3,) and np.isfinite(y).all(),
            "wrong size or nonfinite coupled ODE vector")
    require(math.isfinite(mu_gev) and mu_gev > 0, "invalid RG scale")
    state = unpack_general_scalar_state(y[:n], layout, registry,
                                        uv=False, mu_gev=mu_gev)
    env = intermediate_scalar_state_environment(state.baseline)
    env.update(state.extra)
    env[MIXED] = complex(float(y[n]), float(y[n+1]))
    env["mHSq"] = float(y[n+2])
    # One common environment, including the live Higgs/mixed masses, is used
    # for every dimensionless and every dimensionful beta at this ODE step.
    values = {name: evaluate_inputform_expression(expr, env)
              for name, expr in betas.items()}
    for name in ("mHSq", "mS1Sq", "mS2Sq"):
        values[name] = _real(name, values[name])
    mixed_beta = _complex(MIXED, values.pop(MIXED))
    higgs_beta = values.pop("mHSq")
    base = beta_values_to_derivative(values, layout,
                                     divide_by_loop_factor=True)
    dy = np.concatenate((base, np.array([
        mixed_beta.real/LOOP, mixed_beta.imag/LOOP,
        higgs_beta/LOOP], dtype=float)))
    require(dy.shape == y.shape and np.isfinite(dy).all(),
            "nonfinite or mispacked derivative")
    return dy


# RunGeneralT3GeneralQuarticRGBeta independent reference
rungeneralt3generalquarticrgbeta__doc = 'Stage 20: inspect/generate all 16 experimental general-quartic RGBeta bases.\n\n--export-betas additionally calls the locally installed Wolfram/RGBeta backend.\nNo changes are made to the production T3RGBetaModel.wl or GitHub.\n'

import argparse
import os
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from RGE.running.rgbeta.GenerateQuarticRegistry import (MANIFEST, OUTPUT,generate,audit_candidate_gauge_structures)


def verify_existing_rgbeta(registry:dict, source:Path):
    if not source.is_file():
        return {'status':'BlockedMissingProductionRGBetaSource','path':str(source)}
    text=source.read_text(encoding='utf-8')
    names=sorted({item['existing_name'] for body in registry['models'].values()
                  for item in body['preexisting_rgbeta_symbols']})
    missing=[n for n in names if not re.search(r'\bAddQuartic\s*\[\s*'+re.escape(n)+r'\s*,',text)]
    if missing:
        raise ValueError(f'Production RGBeta symbols not present: {missing}')
    return {'status':'SourceStructuralReuseVerified','distinct_reused_symbols':len(names)}


def check_export(path:Path,model:str,stage:str,expected:list[str]) -> dict:
    payload=json.loads(path.read_text(encoding='utf-8-sig'))
    if payload.get('status')!='Success':
        raise ValueError(f'{path}: RGBeta status is not Success')
    meta=payload.get('metadata',{})
    if meta.get('GeneralScalarModel')!=model or meta.get('GeneralScalarStage')!=stage:
        raise ValueError('General scalar RGBeta model/stage mismatch.')
    if sorted(meta.get('GeneralScalarNewBetaKeys',[]))!=sorted(expected):
        raise ValueError('RGBeta beta keys missing one or more new couplings.')
    betas=payload.get('report_betas')
    if not isinstance(betas,dict):
        raise ValueError('No report_betas exported.')
    missing=sorted(set(expected)-set(betas))
    if missing:
        raise ValueError(f'New beta keys missing from serialized report_betas: {missing}')
    if any(not isinstance(betas[k],str) or not betas[k].strip() for k in expected):
        raise ValueError('Empty or non-string extra quartic beta expression.')
    return {'status':'RGBetaBetasExportedCandidateBasis','model':model,'stage':stage,
            'new_complex_quartics':len(expected),'total_beta_keys':len(betas),
            'matchete_coupling_mapping_verified':False}


def normalise_model_selection(models: list[str] | None) -> list[str] | None:
    """Accept comma-separated PowerShell -Models values and repeated --model flags.

    For example, both ['B_-1,C_-1'] and ['B_-1', 'C_-1'] select the
    same two models. Preserve the requested order and avoid duplicate exports.
    None/[] means the caller's default (all models).
    """
    if not models:
        return None
    selected: list[str] = []
    for value in models:
        for part in str(value).split(','):
            name = part.strip()
            if not name:
                raise ValueError('Empty model name in --model/-Models selection.')
            if name not in selected:
                selected.append(name)
    return selected


def wolfram_integer_token(value: int) -> str:
    """Encode negative integers as mN for WolframScript's option parser.

    This matches T3RGBetaParseIntegerToken in T3RGBetaRunnerCommon.wl.
    Literal '-1' can be parsed as a WolframScript switch rather than a
    positional argument (even after -file), producing process exit code 2.
    """
    value = int(value)
    return f'm{-value}' if value < 0 else str(value)


def general_rgbeta_command(
    executable: str, script: Path, stage: str,
    d_s1: int, d_s2: int, d_f: int, alpha: int,
    model: str, destination: Path,
) -> list[str]:
    """Build the script + profile/stage argument CLI expected by RunBetaFunctions.wl."""
    if stage not in {'UV', 'EFT1'}:
        raise ValueError(f'Unsupported general RGBeta stage {stage!r}')
    return [
        str(executable), '-file', str(script), "GENERAL", stage,
        wolfram_integer_token(d_s1),
        wolfram_integer_token(d_s2),
        wolfram_integer_token(d_f),
        wolfram_integer_token(alpha),
        str(model), str(destination),
    ]


def _process_log(*, command: list[str], returncode: int, stdout: str, stderr: str) -> str:
    """Keep the exact Wolfram invocation and its complete captured output."""
    import subprocess as _subprocess
    return (
        'Command: ' + _subprocess.list2cmdline(command) + '\n'
        + f'ExitCode: {returncode}\n'
        + 'STDOUT:\n' + stdout + '\nSTDERR:\n' + stderr + '\n'
    )


def _error_tail(stdout: str, stderr: str, max_lines: int = 30) -> str:
    lines = [line for line in (stdout + '\n' + stderr).splitlines() if line.strip()]
    return '\n'.join(lines[-max_lines:]) if lines else '(WolframScript returned no output)'


def run_stage20(*, export_betas:bool=False, models:list[str]|None=None,
                stage:str='both',output_dir:Path|None=None,check_gauge:bool=False) -> dict:
    out=OUTPUT if output_dir is None else Path(output_dir)
    manifest=json.loads(MANIFEST.read_text(encoding='utf-8'))
    registry=generate(manifest,out)
    source=ROOT/'RGE/running/rgbeta/T3RGBetaModel.wl'
    reuse=verify_existing_rgbeta(registry,source)
    requested=normalise_model_selection(models) or sorted(registry['models'])
    unknown=sorted(set(requested)-set(registry['models']))
    if unknown:raise ValueError(f'Unknown model(s): {unknown}')
    report={'status':'CandidateBasisGenerated', 'coverage':registry['totals'],
            'source_reuse':reuse, 'selected_models':requested,
            'quartic_running_validated':False,
            'quadratic_mass_mixing_implemented':False,
            'physical_c5_matching_generalised':False,
            'reports':[],'gauge_invariance_checked':False,
            'gauge_check_method':'NotRequested',
            'native_rgbeta_checkinvariance_used':False}
    if check_gauge and not export_betas:
        raise ValueError('--check-gauge requires --export-betas')
    if check_gauge:
        audit=audit_candidate_gauge_structures(registry)
        report['candidate_gauge_structure_audit']=audit
        report['gauge_check_method']=audit['status']
        # Do not claim that RGBeta performed its rejected native check.
        report['gauge_invariance_checked']=False
    if export_betas:
        if reuse['status']!='SourceStructuralReuseVerified':
            raise RuntimeError('Cannot export without verifying current production RGBeta source.')
        exe=shutil.which('wolframscript')
        if exe is None:
            raise RuntimeError('wolframscript is not on PATH; cannot generate general quartic beta functions.')
        target=ROOT/'output/general_t3_stage20'
        target.mkdir(parents=True,exist_ok=True)
        for model in requested:
            body=registry['models'][model]
            d1,d2,df=body['dimensions']
            alpha=body['alpha']
            expected=[v['name'] for v in body['new_rgbeta_symbols']]
            for name in (['UV','EFT1'] if stage=='both' else [stage]):
                dest=target/f'{model}_{name.lower()}_rgbeta.json'
                command=general_rgbeta_command(
                    exe, ROOT/'RGE/running/rgbeta/RunBetaFunctions.wl',
                    name,d1,d2,df,alpha,model,dest,
                )
                print(f'Stage20 {model} {name}: exporting {len(expected)} new quartic betas',flush=True)
                proc=subprocess.run(command,cwd=ROOT,capture_output=True,text=True,
                    env={k:v for k,v in os.environ.items()
                         if k != 'T3_GENERAL_RGBETA_VERIFY_GAUGE'})
                log_path=target/f'{model}_{name.lower()}_rgbeta.log'
                log_path.write_text(
                    _process_log(command=command, returncode=proc.returncode,
                                 stdout=proc.stdout, stderr=proc.stderr),
                    encoding='utf-8',
                )
                if proc.returncode:
                    raise RuntimeError(
                        f'{model} {name} RGBeta failed (code {proc.returncode}).\n'
                        f'Log: {log_path}\n'
                        f'Wolfram output (last lines):\n'
                        + _error_tail(proc.stdout,proc.stderr)
                    )
                report['reports'].append(check_export(dest,model,name,expected))
        report['status']='RGBetaCandidateBetasExportedForSelectedModels'
        report['quartic_running_validated']=False  # Beta export alone is not ODE or matched-basis validation.
    summary=ROOT/'output/general_t3_stage20/stage20_summary.json'
    summary.parent.mkdir(parents=True,exist_ok=True)
    summary.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    return report


def main():
    ap=argparse.ArgumentParser(description=rungeneralt3generalquarticrgbeta__doc)
    ap.add_argument('--export-betas',action='store_true')
    ap.add_argument('--check-gauge',action='store_true',
        help='Check U(1) charge, Z2 parity, field orientation and SU(2) candidate rank in Python; RGBeta native CheckInvariance is unsupported here.')
    ap.add_argument('--model',action='append',help='e.g. A_-2; repeat to select multiple models')
    ap.add_argument('--stage',choices=['UV','EFT1','both'],default='both')
    a=ap.parse_args()
    summary=run_stage20(export_betas=a.export_betas,models=a.model,stage=a.stage,
                        check_gauge=a.check_gauge)
    print('Stage20:',summary['status'])
    print('Manifest couplings:',summary['coverage']['matchete_extra_quartics'])
    print('Reused:',summary['coverage']['rgbeta_preexisting_structural'])
    print('New RGBeta vertices:',summary['coverage']['rgbeta_new_vertices'])
    print('Extra quadratic masses still excluded:',summary['coverage']['quadratic_couplings_blocked'])
    print('Beta exports:',len(summary['reports']))
    print('Report: output/general_t3_stage20/stage20_summary.json')
    return 0


def _v59_entry_RunGeneralT3GeneralQuarticRGBeta():
    raise SystemExit(main())



# joint_threshold_state independent reference
jointthresholdstate__doc = 'Independent validation calculations: joint threshold state.\n\nOriginal source-specific checks and their acceptance gates remain distinct.\n'

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import hashlib
import json
import math
from pathlib import Path
from typing import Any
from typing import Callable
import numpy as np
from Numerical.running import integrate_log_ivp as solve_ivp
from scipy.optimize import brentq
import re

# bc_joint_scalar_scale_v28 reference
bc_joint_scalar_scale_v28_MODELS = ("B_-1", "C_-1")
bc_joint_scalar_scale_v28_FORMAT = 't3-parallel-a-bc-joint-scalar-eft1-threshold-state-v28'
bc_joint_scalar_scale_v28_STATUS = 'CandidateEFT1BothScalarsRunningAtOneCommonScale_NoPhysicalScalarMatching'
bc_joint_scalar_scale_v28_ORDER = 'UV -> integrate out ALL fermions -> integrate out ALL scalars -> SMEFT'

class JointScaleBlocked(ValueError):
    pass


def bc_joint_scalar_scale_v28_need(cond: Any, message: str) -> None:
    if not bool(cond):
        raise JointScaleBlocked('Workstream A v28: ' + message)


def bc_joint_scalar_scale_v28_sha(path: Path) -> str:
    bc_joint_scalar_scale_v28_need(path.is_file(), 'missing source file: '+str(path))
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bc_joint_scalar_scale_v28_read(path: Path) -> dict:
    bc_joint_scalar_scale_v28_need(path.is_file(), 'missing input file: '+str(path))
    result = json.loads(path.read_text(encoding='utf-8-sig'), parse_constant=lambda s: (_ for _ in ()).throw(JointScaleBlocked('nonfinite JSON '+s)))
    bc_joint_scalar_scale_v28_need(isinstance(result, dict), 'JSON object required')
    return result


def bc_joint_scalar_scale_v28_checked_complex(x: Any, name: str) -> complex:
    bc_joint_scalar_scale_v28_need(isinstance(x, dict) and set(x)=={'real','imag'}, 'bad complex pair '+name)
    z=complex(float(x['real']),float(x['imag']))
    bc_joint_scalar_scale_v28_need(math.isfinite(z.real) and math.isfinite(z.imag),'nonfinite '+name)
    return z


def common_scalar_scale(at, lower, *, upper=100_000.0):
    """Use the geometric mean of all running real scalar eigenmasses."""
    from Numerical.matching.ScalarMatching import mass_eigenbasis

    def balance(log_mu):
        _, m, _ = at(float(np.clip(np.exp(log_mu), lower, upper)))
        squares, _ = mass_eigenbasis(m[4:,4:])
        return log_mu - .5*np.log(squares).mean()

    log_mu = brentq(balance, np.log(lower), np.log(upper), xtol=1e-12)
    return float(np.exp(log_mu)), abs(float(balance(log_mu)))


def joint_scale_from_running(t_low: float, t_high: float,
                             eigenvalues: Callable[[float], np.ndarray],
                             *, scheme: str = 'geometric', samples: int = 81) -> dict:
    """Locate mu_S = sqrt(mX(mu_S)*mY(mu_S)) (or mY, when requested).

    Require one isolated, bracketed sign crossing. The "upper" prescription
    matches both scalars simultaneously at the Y mass; no intermediate EFT2.
    """
    bc_joint_scalar_scale_v28_need(scheme in ('geometric','upper'),'unknown joint scalar scale prescription')
    bc_joint_scalar_scale_v28_need(math.isfinite(t_low) and math.isfinite(t_high) and t_high > t_low,
         'invalid EFT1 logarithmic scale interval')
    bc_joint_scalar_scale_v28_need(11<=samples<=1001,'invalid root bracket sampling')
    evaluation_count=0
    def evaluate(t:float)->tuple[float,np.ndarray]:
        nonlocal evaluation_count
        evaluation_count+=1
        eig=np.asarray(eigenvalues(t),dtype=float)
        bc_joint_scalar_scale_v28_need(eig.shape==(2,) and np.isfinite(eig).all() and np.all(eig>0)
             and eig[0]<=eig[1],'tachyonic, nonfinite or unordered mixed-scalar eigenvalues')
        log_masses=.5*np.log(eig)
        target=.5*(log_masses[0]+log_masses[1]) if scheme=='geometric' else log_masses[1]
        return t-target,eig
    grid=np.linspace(t_low,t_high,samples)
    values=np.asarray([evaluate(float(t))[0] for t in grid])
    crosses=np.flatnonzero(values[:-1]*values[1:]<0)
    zeros=np.flatnonzero(np.abs(values)<1e-12)
    bc_joint_scalar_scale_v28_need(len(crosses)+len(zeros)==1, 'matching-scale root missing or non-unique in EFT1 interval')
    if len(zeros)==1:
        tstar=float(grid[zeros[0]])
    else:
        i=int(crosses[0]);tstar=brentq(lambda t:evaluate(float(t))[0],float(grid[i]),float(grid[i+1]),xtol=2e-13,rtol=1e-13)
    residual,eig=evaluate(tstar)
    mu=math.exp(tstar)
    mx,my=np.sqrt(eig)
    bc_joint_scalar_scale_v28_need(abs(residual)<1e-10 and t_low<=tstar<=t_high,'joint root residual/interval invalid')
    return {'matching_scale_gev':mu,'scheme':scheme,
            'self_consistent_root_log_residual':abs(residual),
            'mX_gev':float(mx),'mY_gev':float(my),
            'scalar_mass_squared_eigenvalues_gev2':eig.tolist(),
            'log_mu_over_mX':math.log(mu/mx),
            'log_mu_over_mY':math.log(mu/my),
            'log_mY_over_mX':math.log(my/mx),
            'max_absolute_scalar_matching_log':max(abs(math.log(mu/mx)),abs(math.log(mu/my))),
            'sample_count':samples,'function_evaluations':evaluation_count,
            'two_scalar_eigenstates_both_retained_in_EFT1_until_matching':True,
            'intermediate_single_scalar_EFT2_used':False}


def compare_endpoint(actual: np.ndarray, reference: np.ndarray, *, tol:float=2e-6)->float:
    a=np.asarray(actual,dtype=float);b=np.asarray(reference,dtype=float)
    bc_joint_scalar_scale_v28_need(a.shape==b.shape and a.ndim==1 and np.isfinite(a).all() and np.isfinite(b).all(),
         'saved EFT1 endpoint array invalid')
    err=float(np.linalg.norm(a-b)/max(1.,np.linalg.norm(b)))
    bc_joint_scalar_scale_v28_need(err<tol, 'replayed EFT1 1 TeV endpoint does not match saved candidate result')
    return err


def _imports():
    from validation.rge.background import RunGeneralT3QuadraticEFT1 as qeft
    from validation.rge.background import GeneralT3ScalarRGState as full
    from validation.rge.background import IntermediateEFTRunning as s34
    from validation.rge.background import IntermediateEFTRunning as s33
    from validation.matching.scalar import bc_mass_checks as closure
    from validation.rge.background.GeneralT3ScalarRGState import (
        GeneralT3ScalarRGState,load_registry,pack_general_scalar_state,
        registry_model,unpack_general_scalar_state)
    from Numerical.matching.mass_basis.ScalarMassBasis import load_manifest, quadratic_kind, quadratic_mass_hessian
    from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis, verify_su2_covariance
    return (qeft,full,s34,s33,closure,GeneralT3ScalarRGState,load_registry,
            pack_general_scalar_state,registry_model,unpack_general_scalar_state,
            load_manifest,quadratic_kind,quadratic_mass_hessian,MixedDoubletMassBasis,verify_su2_covariance)


def verify_saved_beta_sources(saved: dict, files: dict[str,Path]) -> None:
    """Recheck live beta/registry/manifest hashes recorded by older Windows/POSIX qeft.

    Compare full normalized paths; unlike a basename lookup, collisions and
    unrelated source with the same filename cannot pass this check.
    """
    recorded=saved.get('input_sha256')
    bc_joint_scalar_scale_v28_need(isinstance(recorded,dict),'missing saved quadratic EFT1 source hashes')
    normalized={}
    for key,value in recorded.items():
        bc_joint_scalar_scale_v28_need(isinstance(key,str) and isinstance(value,str) and len(value)==64 and
             all(c in '0123456789abcdef' for c in value),
             'invalid saved EFT1 source digest')
        canonical=key.replace('\\','/').casefold()
        bc_joint_scalar_scale_v28_need(canonical not in normalized,'duplicate normalized source hash paths')
        normalized[canonical]=value
    for name,path in files.items():
        key=str(path).replace('\\','/').casefold()
        bc_joint_scalar_scale_v28_need(normalized.get(key)==bc_joint_scalar_scale_v28_sha(Path(path)),
             'saved quadratic EFT1 source changed: '+name)


def _stage33_or_saved_qeft(model: str, backend: str, root: Path, *,
                           stage33_dir: Path, qeft_dir: Path,
                           mass_dir: Path, higgs_mass_squared:float,
                           mu2_fraction:float, mu2_phase:float):
    (qeft,full,s34,s33,closure,GeneralState,load_registry,pack,reg_model,unpack,
     load_manifest,quadratic_kind,hessian,Basis,gauge_check)=_imports()
    registry=load_registry(qeft.REGISTRY)
    manifest=load_manifest(qeft.MANIFEST)
    sources={'registry':Path(qeft.REGISTRY),'manifest':Path(qeft.MANIFEST)}
    tag=s34.safe_model(model)
    beta_q=Path(qeft_dir)/f'{tag}_eft1_quadratic_live_rgbeta.json'
    sources['native_full_quartic_quadratic_beta']=beta_q
    if backend=='five_mass':
        _,baseline,sidecar,reused,hashes=s34.verify_boundary(model,stage33_dir)
        info=reg_model(registry,baseline.representation)
        bc_joint_scalar_scale_v28_need(quadratic_kind(manifest,model)=='mixed', 'five_mass B/C quadratic kind changed')
        bc_joint_scalar_scale_v28_need(set(sidecar)=={x['name'] for x in info['new_rgbeta_symbols']}
             and set(reused)=={x['existing_name'] for x in info['preexisting_rgbeta_symbols']},
             'incomplete Stage33 quartic couplings')
        state=GeneralState(baseline,{k:qeft.decode_complex(z,k) for k,z in sidecar.items()}).validated(registry)
        ybase,layout=pack(state,registry)
        bc_joint_scalar_scale_v28_need(min(baseline.mS1Sq,baseline.mS2Sq)>0,'nonpositive Stage33 scalar masses')
        mu2=mu2_fraction*min(baseline.mS1Sq,baseline.mS2Sq)*complex(math.cos(mu2_phase),math.sin(mu2_phase))
        y0=np.r_[ybase,mu2.real,mu2.imag,higgs_mass_squared]
        report=qeft.checked_payload(model,baseline.representation,'mixed',layout,registry,beta_q)
        mass_file=Path(mass_dir)/f'{tag}_eft1_full_mass_v1.json'
        sources['native_five_scalar_mass_betas']=mass_file
        mass_payload=closure.read_payload(mass_file)
        betas=full.merge_beta_reports(report,closure.check_payload(mass_payload,model,'EFT1'),layout.names)
        rhs=lambda t,y:full.beta_derivative(np.asarray(y),mu_gev=math.exp(t),layout=layout,registry=registry,betas=betas)
        saved=None
        mu_start=float(baseline.mu_gev)
    elif backend=='quadratic_only':
        savedfile=Path(qeft_dir)/f'{tag}_eft1_quadratic_running.json'
        sources['saved_candidate_quadratic_run']=savedfile
        saved=bc_joint_scalar_scale_v28_read(savedfile)
        bc_joint_scalar_scale_v28_need(saved.get('format')==qeft.FORMAT and
             saved.get('status')=='CandidateQuadraticAndFullQuarticEFT1Integrated' and
             saved.get('model')==model and saved.get('quadratic_kind')=='mixed' and
             saved.get('physical_matchete_rgbeta_mapping_certified') is False and
             saved.get('scalar_mass_threshold_matching_performed') is False and
             saved.get('wilson_coefficient_matching_performed') is False,
             'saved quadratic EFT1 evidence incompatible or overclaimed')
        baseline=s34.decode_intermediate_state(saved['initial_baseline'])
        state=GeneralState(baseline,{k:qeft.decode_complex(z,k) for k,z in saved['initial_new_quartics'].items()}).validated(registry)
        ybase,layout=pack(state,registry)
        mu2=bc_joint_scalar_scale_v28_checked_complex(saved['mu2_initial_gev2'],'mu2_initial_gev2')
        y0=np.r_[ybase,mu2.real,mu2.imag]
        report=qeft.checked_payload(model,baseline.representation,'mixed',layout,registry,beta_q)
        bc_joint_scalar_scale_v28_need(set(saved.get('beta_keys',[]))==set(report),'saved beta inventory differs from current native RGBeta')
        verify_saved_beta_sources(saved,{'native_beta':beta_q, 'registry':Path(qeft.REGISTRY),
                                         'manifest':Path(qeft.MANIFEST)})
        rhs=lambda t,y:qeft.derivative(np.asarray(y),scale_gev=math.exp(t),layout=layout,kind='mixed',registry=registry,report=report)
        mu_start=float(baseline.mu_gev)
    else:
        raise JointScaleBlocked('unknown backend')
    bc_joint_scalar_scale_v28_need(abs(mu_start-1e5)/1e5<1e-12, 'fermion threshold must be 1e5 GeV for this Stage33 candidate')
    return locals()


def run_model(root:Path, model:str, *,backend:str='auto',scheme:str='geometric',
              qeft_dir:Path|None=None,mass_dir:Path|None=None,stage33_dir:Path|None=None,
              higgs_mass_squared:float=-7800.,mu2_fraction:float=.01,mu2_phase:float=.6,
              rtol:float=1e-8,atol:float=1e-11)->dict:
    root=Path(root).resolve()
    bc_joint_scalar_scale_v28_need(model in bc_joint_scalar_scale_v28_MODELS,'only B_-1 and C_-1 supported')
    bc_joint_scalar_scale_v28_need(backend in ('auto','five_mass','quadratic_only'),'unknown RGE backend')
    bc_joint_scalar_scale_v28_need(math.isfinite(higgs_mass_squared) and math.isfinite(mu2_fraction)
         and 0<=mu2_fraction<=.45 and math.isfinite(mu2_phase),'invalid mass benchmark')
    bc_joint_scalar_scale_v28_need(0<rtol<=1e-6 and 0<atol<=1e-7,'unsupported integration tolerances')
    qeft_dir=Path(qeft_dir or root/'output/general_t3_quadratic_eft1')
    mass_dir=Path(mass_dir or root/'output/audits/workstream_b_bc_full_mass')
    # The Stage33 DATA directory is defined by the installed repository,
    # rather than guessed from old and potentially stale report filenames.
    if stage33_dir is None:
        from validation.rge.background import IntermediateEFTRunning as s34
        stage33_dir=Path(s34.DATA)
    else:stage33_dir=Path(stage33_dir)
    tag=model.replace('-','m').replace('+','p')
    mass_path=mass_dir/f'{tag}_eft1_full_mass_v1.json'
    qrun_path=qeft_dir/f'{tag}_eft1_quadratic_running.json'
    if backend=='auto':
        backend='five_mass' if mass_path.is_file() else 'quadratic_only'
    bc_joint_scalar_scale_v28_need(backend!='five_mass' or mass_path.is_file(),
         f'missing native full-mass beta {mass_path}; run existing Workstream B export or use --backend quadratic_only')
    bc_joint_scalar_scale_v28_need(backend!='quadratic_only' or qrun_path.is_file(),
         f'missing saved candidate quadratic EFT1 {qrun_path}; generate via validation.rge.background.RunGeneralT3QuadraticEFT1')
    ctx=_stage33_or_saved_qeft(model,backend,root,stage33_dir=stage33_dir,
                               qeft_dir=qeft_dir,mass_dir=mass_dir,
                               higgs_mass_squared=higgs_mass_squared,
                               mu2_fraction=mu2_fraction,mu2_phase=mu2_phase)
    rhs=ctx['rhs'];y0=ctx['y0'];layout=ctx['layout'];registry=ctx['registry']
    unpack=ctx['unpack'];Basis=ctx['Basis'];gauge_check=ctx['gauge_check'];hessian=ctx['hessian']
    s34=ctx['s34'];manifest=ctx['manifest'];sources=ctx['sources'];qeft=ctx['qeft']
    stop=float(s34.STOP)
    mu0=ctx['mu_start']
    bc_joint_scalar_scale_v28_need(0<stop<mu0,'invalid candidate EFT1 integration scale interval')
    sol=solve_ivp(rhs,(math.log(mu0),math.log(stop)),y0,method='DOP853',
                  rtol=rtol,atol=atol,dense_output=True)
    bc_joint_scalar_scale_v28_need(sol.success and sol.sol is not None and np.isfinite(sol.y).all(),
         'candidate EFT1 RG integration failed: '+str(sol.message))
    def state_at(t:float):
        z=np.asarray(sol.sol(t),dtype=float)
        bc_joint_scalar_scale_v28_need(z.shape==y0.shape and np.isfinite(z).all(),'invalid dense EFT1 state')
        st=unpack(z[:layout.size],layout,registry,uv=False,mu_gev=math.exp(t))
        mix=complex(z[layout.size],z[layout.size+1])
        basis=Basis.build(model,float(st.baseline.mS1Sq),float(st.baseline.mS2Sq),mix)
        bc_joint_scalar_scale_v28_need(not basis.tachyonic,'tachyon at sampled EFT1 scale')
        return z,st,basis
    # Existing candidate endpoint is verified only in the backend that shares
    # its four-mass-coordinate beta system. The 5-mass benchmark is independent.
    qsaved=ctx['saved']
    endpoint_residual=None
    if qsaved is not None:
        z,st,be=state_at(math.log(stop))
        endpoint_residual=compare_endpoint(np.array([st.baseline.mS1Sq,st.baseline.mS2Sq,
                              be.mu_sq.real,be.mu_sq.imag]),
                       np.array([qsaved['final_baseline']['mS1Sq'],
                                 qsaved['final_baseline']['mS2Sq'],
                                 bc_joint_scalar_scale_v28_checked_complex(qsaved['mu2_final_gev2'],'final_mu').real,
                                 bc_joint_scalar_scale_v28_checked_complex(qsaved['mu2_final_gev2'],'final_mu').imag]))
        for name,zval in st.extra.items():
            bc_joint_scalar_scale_v28_need(name in qsaved['final_new_quartics'],'missing saved new quartic: '+name)
            ref=bc_joint_scalar_scale_v28_checked_complex(qsaved['final_new_quartics'][name],name)
            bc_joint_scalar_scale_v28_need(abs(zval-ref)<2e-6*max(1.,abs(ref)),
                 'saved new-quartic endpoint mismatch: '+name)
    joint=joint_scale_from_running(math.log(stop),math.log(mu0),
           lambda t:state_at(t)[2].eigenvalues_sq,scheme=scheme)
    other_scheme='upper' if scheme=='geometric' else 'geometric'
    other_joint=joint_scale_from_running(math.log(stop),math.log(mu0),
           lambda t:state_at(t)[2].eigenvalues_sq,scheme=other_scheme)
    bc_joint_scalar_scale_v28_need(other_joint['matching_scale_gev'] >= joint['matching_scale_gev'] if scheme=='geometric'
         else other_joint['matching_scale_gev'] <= joint['matching_scale_gev'],
         'common-scale scheme ordering inconsistent')
    mu=joint['matching_scale_gev']
    _,st,basis=state_at(math.log(mu))
    bc_joint_scalar_scale_v28_need(mu<mu0 and mu>stop, 'common scale outside usable interval')
    gauge_error=float(gauge_check(basis,trials=20,seed=2812))
    independent=hessian(manifest,model,basis.m_s1_sq,basis.m_s2_sq,basis.mu_sq)
    reference=np.repeat(basis.eigenvalues_sq,4)
    eig=np.asarray(independent['mass_squared_eigenvalues_gev2'],dtype=float)
    bc_joint_scalar_scale_v28_need(eig.shape==(8,) and np.allclose(eig,reference,rtol=3e-11,atol=4e-6),
         'independent Cartesian-real scalar Hessian disagrees with complex mass basis')
    U=np.asarray(basis.U,dtype=complex)
    projectors=[np.outer(U[:,i],U[:,i].conj()) for i in range(2)]
    bc_joint_scalar_scale_v28_need(np.allclose(sum(projectors),np.eye(2),atol=2e-12) and
         np.allclose(projectors[0]@projectors[1],np.zeros((2,2)),atol=2e-12),
         'joint scalar eigenprojectors incomplete')
    from validation.rge.background import IntermediateEFTRunning as s33
    quartics={k:s33.json_state(z) for k,z in st.extra.items()}
    result={'format':bc_joint_scalar_scale_v28_FORMAT,'status':bc_joint_scalar_scale_v28_STATUS,'model':model,'backend':backend,
       'backend_full_higgs_mass_beta':backend=='five_mass',
       'source_mass_parameters_at_start':{'mu2_fraction':mu2_fraction,'mu2_phase':mu2_phase,
                                          'mHSq_gev2':higgs_mass_squared} if backend=='five_mass'
                      else {'taken_from_saved_candidate_quadratic_eft1':True},
       'different_benchmark_from_v21_v27_possible':True,
       'EFT_order':bc_joint_scalar_scale_v28_ORDER,'mu_fermion_first_gev':mu0,
       'mu_saved_candidate_endpoint_gev':stop,
       'common_scalar_matching_scale':joint,
       'other_joint_scale_scheme':other_joint,
       'state_at_common_scale':{'mu_gev':mu,'base':s33.json_state(st.baseline),
                    'extra_quartics':quartics,
                    'muT3GeneralS1S2_gev2':s33.json_state(basis.mu_sq),
                    'mHSq_gev2':float(sol.sol(math.log(mu))[layout.size+2]) if backend=='five_mass' else None,
                    'mass_basis':basis.info()},
       'native_scalar_component_tensor_transport_repeated_here':False,
       'independent_real_hessian_spectrum_verified':True,
       'epsilon_SU2_covariance_max_absolute_error':gauge_error,
       'scalar_eigenprojectors_complete':True,
       'saved_quadratic_endpoint_relative_residual':endpoint_residual,
       'one_loop_beta_convention':'16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g',
       'rge_solver':'scipy solve_ivp DOP853 dense_output',
       'rge_nfev':int(sol.nfev),'rge_rtol':rtol,'rge_atol':atol,
       'source_sha256':{k:bc_joint_scalar_scale_v28_sha(v) for k,v in sources.items()},
       'source_files':{k:Path(v).resolve().relative_to(root).as_posix() for k,v in sources.items()},
       'certification':{'all_two_scalar_eigenstates_retained_to_common_matching_scale':True,
         'physical_Matchete_RGBeta_coupling_dictionary':False,
         'fermion_threshold_Wilson_boundary_computed':False,
         'signed_GammaCC_to_Weyl':False,'full_one_loop_dim5_ADM':False,
         'joint_two_scalar_threshold_Wilson_matching_performed':False,
         'physical_SMEFT_C5_generated':False,'physical_Wilson_evolution_authorized':False}}
    return result

# bc_joint_scalar_scale_audit_v29 reference
F28 = bc_joint_scalar_scale_v28_FORMAT
S28 = bc_joint_scalar_scale_v28_STATUS
bc_joint_scalar_scale_audit_v29_ORDER = bc_joint_scalar_scale_v28_ORDER
bc_joint_scalar_scale_audit_v29_MODELS = bc_joint_scalar_scale_v28_MODELS
bc_joint_scalar_scale_audit_v29_need = bc_joint_scalar_scale_v28_need
bc_joint_scalar_scale_audit_v29_sha = bc_joint_scalar_scale_v28_sha
bc_joint_scalar_scale_audit_v29_read = bc_joint_scalar_scale_v28_read
bc_joint_scalar_scale_audit_v29_checked_complex = bc_joint_scalar_scale_v28_checked_complex

bc_joint_scalar_scale_audit_v29_FORMAT='t3-parallel-a-bc-joint-threshold-state-readiness-v29'
bc_joint_scalar_scale_audit_v29_STATUS='TwoScalarCommonEFT1ScaleStatesReauthenticated_C5AndScalarMatchingBlocked'


def source_paths(root: Path, report: dict)->dict[str,Path]:
    root=Path(root).resolve()
    paths=report.get('source_files');hashes=report.get('source_sha256')
    bc_joint_scalar_scale_audit_v29_need(isinstance(paths,dict) and set(paths)==set(hashes or {}) and len(paths)>=3,
         'missing source path/digest inventory')
    result={}
    for key,value in paths.items():
        bc_joint_scalar_scale_audit_v29_need(isinstance(key,str) and isinstance(value,str)
             and len(value)<350 and '\\' not in value and ':' not in value,
             'invalid provenance source path')
        parts=value.split('/')
        bc_joint_scalar_scale_audit_v29_need(all(part not in ('','.','..') for part in parts) and not value.startswith('/'),
             'source escapes repository')
        path=(root / Path(*parts)).resolve()
        bc_joint_scalar_scale_audit_v29_need(path.is_relative_to(root), 'source path resolves outside repository')
        recorded=hashes.get(key)
        bc_joint_scalar_scale_audit_v29_need(isinstance(recorded,str) and bool(re.fullmatch('[0-9a-f]{64}',recorded)) and
             bc_joint_scalar_scale_audit_v29_sha(path)==recorded,'stale source hash: '+value)
        result[key]=path
    return result


def audit_model(root:Path,report:dict)->dict:
    model=report.get('model')
    bc_joint_scalar_scale_audit_v29_need(report.get('format')==F28 and report.get('status')==S28 and
         model in bc_joint_scalar_scale_audit_v29_MODELS and report.get('EFT_order')==bc_joint_scalar_scale_audit_v29_ORDER,
         'unknown or incorrect EFT1 source report')
    certification=report.get('certification')
    for field in ('physical_Matchete_RGBeta_coupling_dictionary',
                  'fermion_threshold_Wilson_boundary_computed',
                  'signed_GammaCC_to_Weyl','full_one_loop_dim5_ADM',
                  'joint_two_scalar_threshold_Wilson_matching_performed',
                  'physical_SMEFT_C5_generated','physical_Wilson_evolution_authorized'):
        bc_joint_scalar_scale_audit_v29_need(isinstance(certification,dict) and certification.get(field) is False,
             'unsupported physics authorization: '+field)
    bc_joint_scalar_scale_audit_v29_need(certification.get('all_two_scalar_eigenstates_retained_to_common_matching_scale') is True and
         report.get('native_scalar_component_tensor_transport_repeated_here') is False and
         report.get('independent_real_hessian_spectrum_verified') is True and
         report.get('scalar_eigenprojectors_complete') is True,
         'missing full-scalar source-frame checks')
    bc_joint_scalar_scale_audit_v29_need(report.get('backend') in ('five_mass','quadratic_only') and
         report.get('backend_full_higgs_mass_beta') is (report['backend']=='five_mass'),
         'incorrect beta backend class')
    if report['backend']=='quadratic_only':
        bc_joint_scalar_scale_audit_v29_need(report.get('state_at_common_scale',{}).get('mHSq_gev2') is None,
             'quadratic-only audit pretends to evolve Higgs mass')
        bc_joint_scalar_scale_audit_v29_need(report.get('saved_quadratic_endpoint_relative_residual') is not None and
             0<=report['saved_quadratic_endpoint_relative_residual']<2e-6,
             'missing saved quadratic endpoint replay check')
    else:
        bc_joint_scalar_scale_audit_v29_need(math.isfinite(report.get('state_at_common_scale',{}).get('mHSq_gev2',float('nan'))),
             'full Higgs mass beta missing from five-mass state')
    muF=float(report['mu_fermion_first_gev']);mu0=float(report['mu_saved_candidate_endpoint_gev'])
    bc_joint_scalar_scale_audit_v29_need(muF>mu0>0 and muF==1e5 and mu0==1e3,'candidate EFT1 scale hierarchy changed')
    data=report.get('common_scalar_matching_scale');other=report.get('other_joint_scale_scheme')
    bc_joint_scalar_scale_audit_v29_need(isinstance(data,dict) and isinstance(other,dict) and
         {data.get('scheme'),other.get('scheme')}=={'geometric','upper'},
         'both common-scale prescriptions must be sampled')
    for item in (data,other):
        mu=float(item.get('matching_scale_gev',float('nan')))
        mx=float(item.get('mX_gev',float('nan')))
        my=float(item.get('mY_gev',float('nan')))
        bc_joint_scalar_scale_audit_v29_need(all(math.isfinite(x) and x>0 for x in (mu,mx,my)) and
             mu0<mu<muF and mx<=my,'nonpositive/unordered scalar spectrum')
        bc_joint_scalar_scale_audit_v29_need(abs(float(item['self_consistent_root_log_residual']))<1e-9 and
             abs(math.log(mu/mx)-item['log_mu_over_mX'])<1e-10 and
             abs(math.log(mu/my)-item['log_mu_over_mY'])<1e-10,
             'joint crossing logs inconsistent')
        if item['scheme']=='geometric':
            bc_joint_scalar_scale_audit_v29_need(abs(math.log(mu)-.5*(math.log(mx)+math.log(my)))<1e-9,
                 'geometric common scale fails self-consistency')
        else:
            bc_joint_scalar_scale_audit_v29_need(abs(math.log(mu/my))<1e-9,'upper common scale fails self-consistency')
        bc_joint_scalar_scale_audit_v29_need(item.get('two_scalar_eigenstates_both_retained_in_EFT1_until_matching') is True and
             item.get('intermediate_single_scalar_EFT2_used') is False,
             'invalid EFT scalar decoupling order')
    actual=report.get('state_at_common_scale',{})
    bc_joint_scalar_scale_audit_v29_need(abs(actual.get('mu_gev',-1)-data['matching_scale_gev'])<2e-8*data['matching_scale_gev'],
         'state at wrong RGE scale')
    basis=actual.get('mass_basis',{})
    eig=np.asarray(basis.get('masses_squared_gev2',[]),float)
    u=basis.get('unitary_flavour_rotation_U',{})
    bc_joint_scalar_scale_audit_v29_need(eig.shape==(2,) and np.isfinite(eig).all() and np.all(eig>0),
         'mass basis eigenvalues invalid')
    bc_joint_scalar_scale_audit_v29_need(np.allclose(eig,data['scalar_mass_squared_eigenvalues_gev2'],rtol=2e-11,atol=3e-7),
         'mass basis eigenvalues differ from self-consistent crossing')
    bc_joint_scalar_scale_audit_v29_need(basis.get('matchete_field_redefinition_installed') is False and
         basis.get('threshold_matching_performed') is False,
         'new matching falsely reported')
    bc_joint_scalar_scale_audit_v29_need(isinstance(u,dict) and set(u)=={'real','imag'},'invalid eigenbasis U representation')
    U=np.asarray(u['real'],float)+1j*np.asarray(u['imag'],float)
    bc_joint_scalar_scale_audit_v29_need(U.shape==(2,2) and np.isfinite(U).all() and
         np.allclose(U.conj().T@U,np.eye(2),atol=3e-12),
         'joint scalar mass basis U not unitary')
    A=basis['mass_squared_flavour_matrix_gev2']
    amat=np.asarray(A['real'],float)+1j*np.asarray(A['imag'],float)
    bc_joint_scalar_scale_audit_v29_need(amat.shape==(2,2) and np.isfinite(amat).all() and
         np.allclose(U.conj().T@amat@U,np.diag(eig),atol=5e-5,rtol=2e-11),
         'joint eigenbasis does not diagonalise saved mass matrix')
    bc_joint_scalar_scale_audit_v29_need(float(report['epsilon_SU2_covariance_max_absolute_error'])<3e-12,
         'SU2 epsilon covariance failed')
    paths=source_paths(root,report)
    return {'model':model,'backend':report['backend'],
        'common_muS_gev':data['matching_scale_gev'],
        'scalar_masses_gev':[data['mX_gev'],data['mY_gev']],
        'max_log':data['max_absolute_scalar_matching_log'],
        'upper_muS_gev':other['matching_scale_gev'],
        'source_file_count':len(paths),
        'candidate_renormalizable_EFT1_state_revalidated':True,
        'physical_C5_boundary_missing':True}


def audit(root:Path,a:dict,b:dict)->dict:
    bc_joint_scalar_scale_audit_v29_need({a.get('model'),b.get('model')}==set(bc_joint_scalar_scale_audit_v29_MODELS),'need B_-1 and C_-1 jointly')
    results={d['model']:audit_model(root,d) for d in (a,b)}
    return {'format':bc_joint_scalar_scale_audit_v29_FORMAT,'status':bc_joint_scalar_scale_audit_v29_STATUS,'models':results,'models_checked':2,
            'single_joint_scalar_threshold_for_each_model':True,
            'intermediate_single_eigenstate_EFT2_not_used':True,
            'certification':{'EFT_order':bc_joint_scalar_scale_audit_v29_ORDER,'physical_fermion_Wilson_boundary':False,
                'full_one_loop_Wilson_ADM':False,'signed_Weyl_normalization':False,
                'all_scalar_matching_done':False,'SMEFT_C5_generated':False,
                'physical_Wilson_evolution_authorized':False}}
