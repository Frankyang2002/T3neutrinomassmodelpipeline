"""Opt-in joint EFT1 evolution with complete running quartic tensor.

The exact existing seven-term Wilson evaluator is reused. No RGBeta scalar
normalisation is inferred. This module is INACTIVE unless explicitly called
with a supplied, validated RunningQuarticBasis.

The joint solution evolves [renormalisable running vector, complex master
Wilson tensor] on ONE DOP853 IVP. In particular, it does NOT evolve the
fermion-decoupled Wilson tensor with frozen quartics.
"""
from __future__ import annotations
import sys as _v59_sys

import hashlib
import json
from pathlib import Path
from validation.rge.quartic_beta_reference import QuarticEvidenceError, RunningQuarticBasis, expected_scalar_symbols
from dataclasses import dataclass
from typing import Callable, Mapping, Any
import math
import numpy as np
from Numerical.running import integrate_log_ivp as solve_ivp
from validation.rge.quartic_beta_reference import RunningQuarticBasis, QuarticEvidenceError
from validation.rge.quartic_beta_reference import running_seven_term_beta


@dataclass(frozen=True)
class JointEFT1Adapter:
    """Existing production state boundary, supplied by the respective model.

    unpack: (ren_vector, mu_gev) -> (running dict, HHSS tensor)
    derivative: (ln_mu, ren_vector) -> d(ren_vector)/dln_mu
    context: (running_dict, HHSS, mu_gev) -> (Wilson Context, extra gamma)
    """
    model: str
    mu_f: float
    mu_s: float
    unpack: Callable
    derivative: Callable
    context: Callable
    required_quartics: tuple[str, ...] = ()


def _pack_complex(c: np.ndarray) -> np.ndarray:
    return np.r_[np.asarray(c.real).ravel(),np.asarray(c.imag).ravel()]


def _unpack_complex(z: np.ndarray, shape: tuple[int,...]) -> np.ndarray:
    n = math.prod(shape)
    if np.asarray(z).shape != (2*n,):
        raise QuarticEvidenceError('Invalid master Wilson packed shape')
    return (z[:n] + 1j*z[n:]).reshape(shape)


def integrate_extended_eft1(
    adapter: JointEFT1Adapter, start_ren: np.ndarray,
    initial_wilson: np.ndarray, basis: RunningQuarticBasis,
    *, loop_factor: float = 1/(16*math.pi**2),
    rtol: float = 2e-7, atol: float = 1e-10,
    max_step: float = 0.35,
    check_hhss: bool = True,
    eft_on: bool = True,
) -> dict[str,Any]:
    """Run certified-response-capable joint DOP853. No extra EFT threshold.

    A caller must supply *all* independent baseline and model-specific scalar
    coupling response tensors. The HHSS check is mandatory for production;
    check_hhss=False is provided ONLY for controlled synthetic tests.
    """
    if adapter.required_quartics and set(basis.symbols) != set(adapter.required_quartics):
        raise QuarticEvidenceError(
            'Full quartic response inventory mismatch: missing=' +
            str(sorted(set(adapter.required_quartics)-set(basis.symbols))) +
            ' excess=' + str(sorted(set(basis.symbols)-set(adapter.required_quartics))))
    if adapter.model != basis.model:
        raise QuarticEvidenceError('Joint adapter and quartic model mismatch')
    if not (0 < adapter.mu_s < adapter.mu_f):
        raise QuarticEvidenceError('Expected EFT1 fermion->scalar flow muF>muS>0')
    if not (math.isfinite(loop_factor) and 0 < loop_factor < 1):
        raise QuarticEvidenceError('Invalid Wilson loop prefactor')
    ren0 = np.asarray(start_ren,dtype=float)
    if ren0.ndim != 1 or not ren0.size or not np.isfinite(ren0).all():
        raise QuarticEvidenceError('Invalid initial renormalisable vector')
    c0=np.asarray(initial_wilson,dtype=complex)
    if c0.ndim!=4 or c0.shape[0]!=c0.shape[1] or c0.shape[2]!=c0.shape[3]:
        raise QuarticEvidenceError('Expected rank-four master Wilson tensor')
    norm=float(np.linalg.norm(c0))
    if not (0<norm<math.inf):
        raise QuarticEvidenceError('Initial Wilson coefficient norm zero/nonfinite')
    nren=ren0.size
    shape=c0.shape
    if nren+2*c0.size>1_000_000:
        raise QuarticEvidenceError('Unexpectedly large combined EFT1 system')
    z0=np.r_[ren0,_pack_complex(c0/norm)]
    calls=0

    def evaluate(t, ren, c):
        state, hhss=adapter.unpack(ren,float(np.exp(t)))
        if not isinstance(state,Mapping):
            raise QuarticEvidenceError('State adapter must expose named coupling map')
        context,gamma=adapter.context(state,hhss,float(np.exp(t)))
        if context.model!=adapter.model:
            raise QuarticEvidenceError('Wilson model mismatch during joint running')
        expected=hhss if check_hhss else None
        beta,terms=running_seven_term_beta(
            context,c,state,basis,expected_hhss=expected,
            extra_scalar_anomalous_dimension=gamma)
        return beta,terms

    _, initial_terms=evaluate(math.log(adapter.mu_f),ren0,c0)
    initial_source=np.array(initial_terms['scalar_pair'],copy=True)
    def rhs(t,z):
        nonlocal calls
        ren=z[:nren]
        c=_unpack_complex(z[nren:],shape)
        beta,_=evaluate(t,ren,c)
        dr=(np.asarray(adapter.derivative(t,ren),float) if eft_on
            else np.zeros_like(ren))
        if dr.shape!=ren.shape or not np.isfinite(dr).all():
            raise QuarticEvidenceError('Invalid renormalisable RGBeta derivative')
        calls+=1
        return np.r_[dr,_pack_complex(loop_factor*beta)]

    sol=solve_ivp(rhs,(math.log(adapter.mu_f),math.log(adapter.mu_s)),z0,
                  method='DOP853',rtol=rtol,atol=atol,max_step=max_step)
    if not sol.success:
        raise RuntimeError('Extended simultaneous EFT1 failed: '+sol.message)
    final_ren=np.array(sol.y[:nren,-1],copy=True)
    final_c=norm*_unpack_complex(sol.y[nren:,-1],shape)
    if not np.isfinite(final_ren).all() or not np.isfinite(final_c).all():
        raise QuarticEvidenceError('Nonfinite joint EFT1 endpoint')
    sf=float(np.linalg.norm(final_c-final_c.swapaxes(0,1))/norm)
    ss=float(np.linalg.norm(final_c-final_c.swapaxes(2,3))/norm)
    if max(sf,ss)>1e-6:
        raise QuarticEvidenceError(f'Master pair symmetry failed: {sf} {ss}')
    return {'end_ren_vector':final_ren,'end_c':final_c,
            'nfev':int(sol.nfev),'steps':int(sol.t.size),'rhs_calls':calls,
            'initial_scalar_pair':initial_source,
            'fermion_symmetry':sf,'scalar_symmetry':ss,
            'tensor_drift':float(np.linalg.norm(final_c-c0)/norm),
            'quartic_tensor_source':basis.source,
            'complete_quartic_response_used':True,
            'ren_beta_active':bool(eft_on)}

# Explicit ordinary and mixed state adapters
# Opt-in production-state adapters for the extended EFT1 DOP853 IVP.
# 
# The existing entry points remain untouched. To opt in, pass the adapter,
# initial renormalisable vector, initial master C tensor, and source-backed
# RunningQuarticBasis to integrate_extended_eft1.




# Explicit source-certificate binding before integration
# Fail-closed Stage 22 -> full-quartic EFT1 production boundary.
# 
# A response JSON is NOT certified merely because it declares a provenance string.
# This module requires an explicit post-Stage22 response-to-certificate binding,
# including a SHA256 of the exact response bytes and a per-model verification.
# It does not construct or certify physical tensors independently.

CERT_STATUS = 'ExactTensorAndExplicitPrefactorAlgebraPassed'
CERT_BLOCK = 'ExactAlgebraPassed'
BINDING_FORMAT = 't3-quartic-response-certificate-binding-v1'


def _load_json(path: Path) -> dict:
    try:
        obj = json.loads(path.read_text(encoding='utf-8-sig'))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise QuarticEvidenceError(f'Unable to load {path}: {exc}') from exc
    if not isinstance(obj, dict):
        raise QuarticEvidenceError(f'Expected JSON object: {path}')
    return obj


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def registry_baseline_symbols(registry: Mapping, model: str,
                              baseline_symbols: set[str]) -> set[str]:
    """Require registry extra couplings and all supplied baseline couplings."""
    return expected_scalar_symbols(registry, model, baseline_symbols)


def audit_gate(registry_path: Path, stage22_path: Path,
               response_path: Path, binding_path: Path,
               model: str, baseline_symbols: set[str]) -> dict:
    """Check all pieces of evidence, without integrating or changing outputs."""
    registry = _load_json(registry_path)
    stage22 = _load_json(stage22_path)
    response = _load_json(response_path)
    binding = _load_json(binding_path)
    expected = registry_baseline_symbols(registry, model, baseline_symbols)
    if stage22.get('normalisation_certified') is not True or \
       stage22.get('certification_status') != CERT_STATUS:
        raise QuarticEvidenceError('Stage 22 has not certified native coupling normalization')
    cert_models = stage22.get('certification', {}).get('models', {})
    row = cert_models.get(model)
    if not isinstance(row, dict) or row.get('status') != CERT_BLOCK:
        raise QuarticEvidenceError(f'Stage 22 model {model} not certified')
    blocks = row.get('blocks', [])
    if not isinstance(blocks, list) or any(b.get('status') != CERT_BLOCK for b in blocks):
        raise QuarticEvidenceError(f'Stage 22 {model}: incomplete certified block list')
    if row.get('slots') != registry['models'][model]['total_additional_quartics']:
        raise QuarticEvidenceError(f'Stage 22 {model}: slot inventory mismatch')
    if binding.get('format') != BINDING_FORMAT or binding.get('model') != model:
        raise QuarticEvidenceError('Incorrect response certificate binding format/model')
    if binding.get('status') != 'IndependentlyVerifiedResponseMapping':
        raise QuarticEvidenceError('Response mapping not independently verified')
    if binding.get('stage22_sha256') != _sha(stage22_path):
        raise QuarticEvidenceError('Stage 22 report changed after response verification')
    if binding.get('response_sha256') != _sha(response_path):
        raise QuarticEvidenceError('Response tensor bytes changed after verification')
    if binding.get('registry_sha256') != _sha(registry_path):
        raise QuarticEvidenceError('Quartic registry changed after verification')
    checks = binding.get('checks', {})
    required_checks = ('field_component_alignment','potential_prefactors',
                       'rgbeta_to_real_cartesian','coupling_direction_completeness')
    if not isinstance(checks, dict) or any(checks.get(k) is not True for k in required_checks):
        raise QuarticEvidenceError('Missing independent real-Cartesian response checks')
    basis = RunningQuarticBasis.from_payload(response, expected)
    if basis.model != model:
        raise QuarticEvidenceError('Tensor response model mismatch')
    return {'model':model, 'status':'ResponseEvidenceBound',
            'response_sha256':_sha(response_path),
            'stage22_sha256':_sha(stage22_path),
            'registry_sha256':_sha(registry_path),
            'coupling_count':len(expected),
            'response_directions':len(basis.directions),
            'basis':basis}


def integrate_certified_eft1(adapter, start_ren, initial_wilson, *,
                             registry_path: Path, stage22_path: Path,
                             response_path: Path, binding_path: Path,
                             baseline_symbols: set[str], **solver_options):
    """A full-quartic production entry point gated on immutable evidence.

    Keeps the seven-term RHS and single DOP853 joint IVP of Batch 4.
    Existing unguarded synthetic solver remains available for tests.
    """
    from validation.rge.wilson.T3ExtendedSimultaneousEFT1 import integrate_extended_eft1
    evidence = audit_gate(Path(registry_path), Path(stage22_path),
                          Path(response_path), Path(binding_path),
                          adapter.model, set(baseline_symbols))
    if set(adapter.required_quartics) != set(evidence['basis'].symbols):
        raise QuarticEvidenceError('Adapter/state quartic list differs from certified basis')
    if solver_options.get('check_hhss') is False:
        raise QuarticEvidenceError('HHSS validation cannot be disabled in production')
    result = integrate_extended_eft1(adapter, start_ren, initial_wilson,
                                     evidence['basis'], **solver_options)
    result['quartic_normalisation_certified'] = True
    result['quartic_response_sha256'] = evidence['response_sha256']
    result['quartic_stage22_sha256'] = evidence['stage22_sha256']
    return result


# T3BCCoupledWilsonTensor independent reference
t3bccoupledwilsontensor__doc = 'Numerical L/eC one-generation gauge-index closure of the project psi2phi2 RGE.\n\nThe Wilson coefficients carry six independent *physical* lepton-flavor pairs;\ninternal SM Yukawa and gauge indices retain the published one-generation RGE\nconvention.  No full three-generation charged-lepton anomalous dimension is\nclaimed.  Exactly the seven terms of RGE.running.intermediate.tensors.WilsonTensorRGE are evaluated.\n'

from dataclasses import dataclass
from itertools import product
from math import factorial, pi
from pathlib import Path
from typing import Any, Mapping
import json

import numpy as np
import sympy as sp
from Numerical.running import integrate_log_ivp as solve_ivp

LOOP = 16.0*pi*pi
PAIRS = ((0,0),(0,1),(0,2),(1,1),(1,2),(2,2))
BASE_COUPLINGS = {
    'λ':'lambdaH',
    'lambdaS1Inv1':'lambdaS1', 'lambdaS2Inv1':'lambdaS2',
    'lambdaH1Inv1':'lambdaH1', 'lambdaH1Inv2':'lambdaH1Adj',
    'lambdaH2Inv1':'lambdaH2', 'lambdaH2Inv2':'lambdaH2Adj',
    'lambda12Inv1':'lambda12', 'lambda12Inv2':'lambda12Adj',
    'lambdaT3':'lambdaT3',
}


def require(value: bool, msg: str) -> None:
    if not value:
        raise ValueError('B/C coupled Wilson: '+msg)


def finite_complex(x: Any, name: str) -> complex:
    z=complex(x)
    require(np.isfinite(z.real) and np.isfinite(z.imag), name+' nonfinite')
    return z


def flavor_pairs(masses: np.ndarray, y1: np.ndarray, y2: np.ndarray) -> np.ndarray:
    """F11, F12(ordered Majorana sum), F22, each of shape (6,).

    F12 contains BOTH cross orientations, matching the established project
    hierarchy adapter (WeinbergFlavorMatching.build_majorana_c5_flavor_matrix)
    and DirectWilsonSequential.pair_matrix. The old average introduced an
    exact 1/2 in the direct-source parity check. The same-Yukawa F11/F22
    channels are intentionally unchanged (independent Stage17 normalization).
    This is parity with the established candidate convention, not an
    independent physical matching-normalization certificate.
    """
    m=np.asarray(masses,dtype=float)
    a=np.conjugate(np.asarray(y1,dtype=complex))
    b=np.conjugate(np.asarray(y2,dtype=complex))
    require(m.shape==(3,) and np.all(m>0) and np.isfinite(m).all(), 'three positive heavy masses required')
    require(a.shape==b.shape==(3,3) and np.isfinite(a).all() and np.isfinite(b).all(), 'invalid Yukawa flavor data')
    f11=(a/m[None,:])@a.T
    # Preserve BOTH ordered cross orientations used by the project's existing
    # full-flavor Majorana C5 lift. Do not average here: it halves the direct
    # Wilson beta relative to the separately saved hierarchical calculation.
    f12=(a/m[None,:])@b.T+(b/m[None,:])@a.T
    f22=(b/m[None,:])@b.T
    return np.asarray([[mat[p,q] for p,q in PAIRS] for mat in (f11,f12,f22)],dtype=complex)


def independent_tensor(wilson: Any, factors: np.ndarray, *, nf: int=3, ns: int=12) -> np.ndarray:
    """Lift the published PL tree tensor into full flavor; three polynomial probes.

    A one-generation product conj(y1)*conj(y2) is lifted using the ordered
    Majorana cross sum (F12) in the historical project matching convention.
    """
    require(factors.shape==(3,len(PAIRS)), 'flavor basis mismatch')
    c=np.zeros((nf,nf,ns,ns,len(PAIRS)),dtype=complex)
    for (i,j,aa,bb),expr in wilson.nonzero_items():
        require(1<=i<=nf and 1<=j<=nf and 1<=aa<=ns and 1<=bb<=ns,'seed support outside L/eC closure')
        expression=sp.sympify(expr)
        # ScalarOnlyTensorAdapters._term_prefactor uses Symbol('MF', nonzero=True).
        # SymPy treats it as different from Symbol('MF'), so constructing a
        # fresh unassumed mass symbol leaves 1/MF unevaluated in the probes.
        # Bind by name to the *actual* symbols present in each seed component.
        by_name={}
        for symbol in expression.free_symbols:
            by_name.setdefault(symbol.name,[]).append(symbol)
        require(set(by_name)<= {'y1','y2','MF'} and 'MF' in by_name,
                'unresolved PL Yukawa/fermion mass in seed: '+str(expression))
        require(all(len(symbols)==1 for symbols in by_name.values()),
                'ambiguous symbolic assumptions in PL Wilson seed: '+str(expression))
        a=by_name.get('y1',[sp.Symbol('y1')])[0]
        b=by_name.get('y2',[sp.Symbol('y2')])[0]
        mf=by_name['MF'][0]
        substitutions=[{a:1,b:0,mf:1},{a:0,b:1,mf:1},{a:1,b:1,mf:1}]
        v=[]
        for params in substitutions:
            x=sp.N(expression.subs(params),16)
            require(not x.free_symbols,'unresolved PL Yukawa/fermion mass in seed: '+str(x))
            v.append(complex(x))
        co=np.asarray([v[0],v[2]-v[0]-v[1],v[1]],dtype=complex)
        c[i-1,j-1,aa-1,bb-1]=co@factors
    require(np.allclose(c,c.swapaxes(0,1),rtol=1e-11,atol=1e-25),'seed fermion symmetry')
    require(np.allclose(c,c.swapaxes(2,3),rtol=1e-11,atol=1e-25),'seed scalar symmetry')
    return c


def _symmetric_lookup(lookup: Mapping[tuple[int,int,int,int],Any], ns:int=12) -> np.ndarray:
    tensor=np.zeros((ns,ns,ns,ns),dtype=complex)
    for key,value in lookup.items():
        for perm in set(__import__('itertools').permutations(tuple(k-1 for k in key))):
            tensor[perm]=complex(value)
    return tensor


def _sympy_expression_lambdas(expressions: Mapping[tuple[int,int,int,int],Any]):
    keys=sorted(expressions)
    expr=[sp.sympify(expressions[k]) for k in keys]
    symbols=sorted(set().union(*(e.free_symbols for e in expr)),key=str)
    unknown={str(s) for s in symbols}-set(BASE_COUPLINGS)
    require(not unknown, 'unmapped Matchete baseline quartic parameters '+repr(unknown))
    fn=sp.lambdify(symbols,expr,modules='numpy',cse=True)
    return keys,symbols,fn


def _matchete_complex(text: Any) -> complex:
    from RGE.running.intermediate.MatcheteParsing import parse_mathematica_scalar
    return complex(sp.N(parse_mathematica_scalar(str(text)),17))


def extra_matchete_templates(payload: Mapping[str,Any], model: str) -> dict[str, dict[tuple[int,int,int,int],complex]]:
    """Expand saved stage22 CGs in the (R, I) real-component ordering.

    Returns polynomial coefficients for lambda_M * monomial, before H.c.
    """
    require(payload.get('format')=='stage22-exact-tensors-v1','stage22 tensor contract changed')
    tensors=payload.get('models',{}).get(model,{}).get('tensors')
    require(isinstance(tensors,list) and len(tensors)==7,'expected exactly seven additional B/C quartics')
    answer={}
    for row in tensors:
        symbol=row['symbol'];dims=row['dimensions'];species=row['species']
        require(len(species)==len(dims)==4 and all(int(d)==2 for d in dims),'B/C quartic component dimensions changed')
        require(row.get('potential_prefactor')=='1','stage22 quartic prefactor convention changed')
        vals=row['components']
        require(len(vals)==int(np.prod(dims)),'incomplete stage22 tensor data')
        poly={}
        for flat,raw in enumerate(vals):
            z=_matchete_complex(raw)
            if abs(z)<1e-14:continue
            coords=np.unravel_index(flat,dims)
            opts=[]
            for leg,k in zip(species,coords):
                base='H' if leg.startswith('H') else ('S1' if leg.startswith('S1') else 'S2')
                start={'H':0,'S1':4,'S2':8}[base]
                real=start+2*k+1
                imag=real+1
                sign=-1j if leg.endswith('dag') else 1j
                opts.append(((real,1/np.sqrt(2)),(imag,sign/np.sqrt(2))))
            for bits in product((0,1),repeat=4):
                chosen=[opts[i][v] for i,v in enumerate(bits)]
                key=tuple(sorted(t[0] for t in chosen))
                prod=z*np.prod([t[1] for t in chosen])
                poly[key]=poly.get(key,0j)+prod
        require(symbol not in answer,'duplicate stage22 quartic '+symbol)
        answer[symbol]=poly
    return answer


def matchete_from_rgbeta(model: str, handoff:Mapping[str,Any], state:Any) -> dict[str,complex]:
    """Apply the *candidate*, not physically certified, stage29 signed map."""
    require(handoff.get('format')=='stage29-conditional-uv-quartic-handoff-v1','stage29 mapping format changed')
    require(handoff.get('physical_coupling_mapping_certified') is False,'stage29 certification changed: review required')
    meta=handoff['models'][model]
    result={}
    for block in meta['blocks']:
        rhs=[]
        for symbol in block['rgbeta_symbols']:
            if symbol.startswith('lambdaT3General'):
                v=state.extra[symbol]
            else:
                v=getattr(state.baseline,symbol)
            rhs.append(finite_complex(v,symbol))
        raw=block['signed_map_exact']
        mat=np.array([[complex(sp.N(sp.sympify(str(t)),16)) for t in r] for r in raw],dtype=complex)
        require(mat.shape==(len(rhs),len(block['matchete_symbols'])) and mat.shape[0]==mat.shape[1], 'unexpected stage29 map matrix')
        cond=np.linalg.cond(mat)
        require(np.isfinite(cond) and cond<1e8,'ill-conditioned stage29 map')
        values=np.linalg.solve(mat,np.array(rhs))
        for symbol,v in zip(block['matchete_symbols'],values):
            require(symbol not in result,'duplicate stage29 mapped symbol')
            result[symbol]=finite_complex(v,symbol)
    return result


@dataclass
class QuarticEvaluator:
    baseline: Any
    extra_templates: dict
    handoff: Mapping[str,Any]
    model: str
    keys: list
    symbols: list
    function: Any

    @classmethod
    def build(cls,base_tensor:Any, stage22:Mapping[str,Any],handoff:Mapping[str,Any],model:str):
        keys,syms,fn=_sympy_expression_lambdas(dict(base_tensor.nonzero_items()))
        return cls(base_tensor,extra_matchete_templates(stage22,model),handoff,model,keys,syms,fn)

    def evaluate(self,state:Any, *, include_extra:bool=True, omit_active:bool=False)->np.ndarray:
        base=state.baseline
        env={s:finite_complex(getattr(base.sm,'lambdaH') if str(s)=='λ' else getattr(base,BASE_COUPLINGS[str(s)]),str(s)) for s in self.symbols}
        raw=np.atleast_1d(self.function(*[env[s] for s in self.symbols]))
        require(len(raw)==len(self.keys),'baseline quartic evaluation returned wrong size')
        coefficients={k:complex(v) for k,v in zip(self.keys,raw)}
        if include_extra:
            mapped=matchete_from_rgbeta(self.model,self.handoff,state)
            require(set(mapped)==set(self.extra_templates),'stage22/stage29 additional quartic coverage mismatch')
            for coupling,poly in self.extra_templates.items():
                # Certified B/C active two-Higgs quartics are reconstructed
                # from the Stage17 RGBeta potential, not the provisional
                # Matchete-group mapping.
                if coupling in ('lambdaT3ExtraQ020020I1','lambdaT3ExtraQ020200I1'):
                    continue
                # Saved Stage22 tensor is the Matchete Lagrangian tensor.
                # V4=-L4; stage29 map contains the same Lagrangian sign.
                lam=-mapped[coupling]
                for key,value in poly.items():
                    mult=np.prod([factorial(key.count(k)) for k in set(key)])
                    coefficients[key]=coefficients.get(key,0j)+2*np.real(lam*value)*mult
            if not omit_active:
                from validation.rge.wilson.GeneralT3ExtraWilsonTransport import real_quartic_entries
                if not hasattr(self,'_active_functions'):
                    symbols=[sp.Symbol('lambdaHHdagS2S2'),sp.Symbol('lambdaHHdagS1barS1bar')]
                    source=real_quartic_entries()
                    self._active_keys=sorted(source)
                    self._active_functions=sp.lambdify(symbols,
                              [source[k] for k in self._active_keys], modules='numpy',cse=True)
                v=self._active_functions(base.lambdaHHdagS2S2,base.lambdaHHdagS1barS1bar)
                for key,value in zip(self._active_keys,np.atleast_1d(v)):
                    coefficients[key]=coefficients.get(key,0j)+complex(value)
        tensor=_symmetric_lookup(coefficients)
        require(np.max(np.abs(np.imag(tensor)))<2e-9,'quartic potential is not real')
        return np.asarray(np.real(tensor),dtype=float)


def build_static_kinetics(context:Any)->dict:
    """Numerical generators and Yukawa basis from the project's SM master."""
    from RGE.running.intermediate.tensors.GaugeGenerators import quadratic_casimir_matrix
    nf=context.inputs.fermion_dimension
    ns=context.model.total_real_scalar_dimension
    require(ns==12 and nf>=15,'B/C scalar and SM fermion dimensions changed')
    ids=[context.fermion_basis.global_index('L',1)-1,
         context.fermion_basis.global_index('L',2)-1,
         context.fermion_basis.global_index('eC',1)-1]
    require(len(set(ids))==3,'L/eC closure indexing changed')
    Y=[]
    syms=tuple(sp.Symbol(z) for z in ('ye','yu','yd'))
    for symbol in syms:
        array=np.zeros((nf,nf,ns),dtype=complex)
        for i in range(nf):
            for j in range(nf):
                for a in range(ns):
                    val=context.inputs.yukawa(i+1,j+1,a+1)
                    if val!=0:
                        x=sp.N(val.subs({x:1 if x==symbol else 0 for x in syms}),16)
                        require(not x.free_symbols,'unrecognised one-generation SM Yukawa')
                        array[i,j,a]=complex(x)
        Y.append(array)
    gauge=[]
    for sector in context.inputs.gauge_sectors:
        name=str(sector.coupling)
        require(name in ('g1','g2'),'unexpected gauge generator convention '+name)
        ts=[np.asarray(mat,dtype=complex) for mat in sector.scalar_generators]
        tf=[np.asarray(mat,dtype=complex) for mat in sector.fermion_generators]
        cs=np.asarray(quadratic_casimir_matrix(sector.scalar_generators),dtype=complex)
        cf=np.asarray(quadratic_casimir_matrix(sector.fermion_generators),dtype=complex)
        require(all(t.shape==(ns,ns) for t in ts) and all(t.shape==(nf,nf) for t in tf),'gauge tensor dimensions wrong')
        gauge.append((name,ts,tf,cs,cf))
    return {'indices':np.array(ids,dtype=int),'Ybasis':np.asarray(Y),'gauge':gauge,'nf':nf,'ns':ns}


def kernels(state:Any,static:dict,quartic:np.ndarray)->dict[str,np.ndarray]:
    """Background-dependent inputs for the seven-term Wilson master."""
    sm=state.baseline.sm
    # The published gauge-index master has a one-generation SM Yukawa tensor.
    # Match the Higgs anomalous-dimension trace using Frobenius norms, while
    # retaining full lepton flavor on the BSM Wilson coefficient itself.
    sm_norms=[]
    for name in ('ye','yu','yd'):
        matrix=np.asarray(getattr(sm,name),dtype=complex)
        require(matrix.shape==(3,3) and np.isfinite(matrix).all(), 'SM '+name+' 3x3 state invalid')
        sm_norms.append(float(np.linalg.norm(matrix,'fro')))
    ye,yu,yd=sm_norms
    Y=np.einsum('x,xija->ija',np.array([ye,yu,yd]),static['Ybasis'],optimize=True)
    ids=static['indices'];n=3
    y=Y[np.ix_(ids,ids,np.arange(12))]
    y_iall=Y[ids,:,:]
    y_allj=Y[:,ids,:]
    gamma_s=np.zeros((12,12),dtype=complex)
    gamma_f=np.zeros((n,n),dtype=complex)
    scalar_gauge=np.zeros((12,12,12,12),dtype=complex)
    mixed_gauge=np.zeros((n,n,12,12),dtype=complex)
    for name,ts,tf,cs,cf in static['gauge']:
        g=finite_complex(sm.gY if name=='g1' else sm.g2,name)
        g2=g*g
        gamma_s+=-4*g2*cs
        gamma_f+=-3*g2*cf[np.ix_(ids,ids)]
        for t_s,t_f in zip(ts,tf):
            scalar_gauge+=2*g2*np.einsum('ac,bd->abcd',t_s,t_s,optimize=True)
            mixed_gauge+=4*g2*np.einsum('lj,bc->jlbc',t_f[np.ix_(ids,ids)],t_s,optimize=True)
    gamma_s+=0.5*(np.einsum('jia,jib->ab',Y,np.conj(Y),optimize=True)+np.einsum('jib,jia->ab',Y,np.conj(Y),optimize=True))
    gamma_f+=0.5*np.einsum('ika,jka->ij',y_iall,np.conj(y_iall),optimize=True)
    yukmix=2*np.einsum('jkc,klb->jlbc',y_iall,np.conj(y_allj),optimize=True)
    yukmix+=np.einsum('jkb,klc->jlbc',y_iall,np.conj(y_allj),optimize=True)
    return {'y':y,'quartic':quartic,'scalarg':scalar_gauge,
            'mixed':yukmix+mixed_gauge,'gammas':gamma_s,'gammaf':gamma_f}


def rhs_master(C:np.ndarray, k:Mapping[str,np.ndarray])->np.ndarray:
    """All seven terms of RGE.running.intermediate.tensors.WilsonTensorRGE, same pair swaps."""
    c=np.asarray(C,dtype=complex)
    require(c.ndim==5 and c.shape[:4]==(3,3,12,12),'Wilson tensor must be (3,3,12,12,nflavor)')
    y=k['y']
    term=np.einsum('ijd,kld,klabf->ijabf',y,np.conj(y),c,optimize=True)
    term+=np.einsum('abcd,ijcdf->ijabf',k['quartic']-k['scalarg'],c,optimize=True)
    mixed=np.einsum('jlbc,ilacf->ijabf',k['mixed'],c,optimize=True)
    term+=mixed+mixed.swapaxes(0,1)+mixed.swapaxes(2,3)+mixed.swapaxes(0,1).swapaxes(2,3)
    crossed=np.einsum('jla,ikc,lkbcf->ijabf',y,y,c,optimize=True)
    term+=crossed+crossed.swapaxes(0,1).swapaxes(2,3)
    cc=np.conj(c)
    term+=2*np.einsum('ild,jkd,klabf->ijabf',y,y,cc,optimize=True)
    term+=np.einsum('ijd,kld,klabf->ijabf',y,y,cc,optimize=True)
    gs=np.einsum('bd,ijadf->ijabf',k['gammas'],c,optimize=True)
    term+=gs+gs.swapaxes(2,3)
    gf=np.einsum('jk,ikabf->ijabf',k['gammaf'],c,optimize=True)
    term+=gf+gf.swapaxes(0,1)
    require(np.isfinite(term).all(),'Wilson beta nonfinite')
    return term


def weinberg_projection(C:np.ndarray,template:Mapping,ids:np.ndarray,*,threshold:float=2e-5)->tuple[np.ndarray,float]:
    """Check ALL 30 independent LLHH entries against the Weinberg template.

    The template mapping is sparse: entries absent from it must also vanish.
    Testing only nonzero template entries would accept a gauge-breaking tensor.
    """
    from itertools import combinations_with_replacement
    require(all(i-1 in ids for i in (1,2)), 'L indices missing from closure')
    T=[];A=[]
    for i,j in combinations_with_replacement((1,2),2):
        ii=int(np.flatnonzero(ids==i-1)[0]);jj=int(np.flatnonzero(ids==j-1)[0])
        for a,b in combinations_with_replacement((1,2,3,4),2):
            T.append(complex(template.get((i,j,a,b),0)))
            A.append(C[ii,jj,a-1,b-1,:])
    require(len(T)==30,'expected exactly 30 independent LLHH tensors')
    T=np.asarray(T,dtype=complex)
    A=np.asarray(A,dtype=complex)
    denom=np.vdot(T,T)
    require(denom.real>0,'empty Weinberg reference template')
    projected=(np.conj(T)[:,None]*A).sum(axis=0)/denom
    residual=np.linalg.norm(A-T[:,None]*projected[None,:])/max(np.linalg.norm(A),1e-300)
    require(np.isfinite(residual) and residual<=threshold,
            'Higgs output not a pure Weinberg SU(2) tensor: residual='+str(residual))
    return projected,float(residual)


def flavor_to_matrix(values:np.ndarray)->np.ndarray:
    v=np.asarray(values,dtype=complex)
    require(v.shape==(6,),'expected six lepton flavor pairs')
    m=np.zeros((3,3),dtype=complex)
    for k,(p,q) in enumerate(PAIRS):m[p,q]=m[q,p]=v[k]
    return m


def interpolate_kernels(log_mu:np.ndarray, components:list[Mapping[str,np.ndarray]], t:float)->dict:
    """Linear interpolation in log(mu); endpoints fail closed."""
    grid=np.asarray(log_mu,dtype=float)
    require(np.all(np.diff(grid)<0),'source scales must strictly descend')
    require(grid[-1]-1e-10<=t<=grid[0]+1e-10,'requested scale outside EFT1 background')
    t=float(np.clip(t,grid[-1],grid[0]))
    q=np.searchsorted(-grid,-t,side='right')
    if q==0:return components[0]
    if q>=len(grid):return components[-1]
    a=q-1;b=q
    weight=(t-grid[a])/(grid[b]-grid[a])
    return {k:(1-weight)*components[a][k]+weight*components[b][k] for k in components[0]}


def integrate_coupled(initial:np.ndarray, mu:np.ndarray, kernels_on_grid:list,
                      *,rtol:float=5e-7,atol:float=1e-24):
    """Integrate a real-linear complex Wilson system (C and conjugate C)."""
    t=np.log(np.asarray(mu,dtype=float));require(len(t)==len(kernels_on_grid) and len(t)>=9,'invalid EFT1 Wilson background grid')
    shape=initial.shape
    def fun(x,vector):
        flat=vector.reshape((2,)+shape)
        c=flat[0]+1j*flat[1]
        k=interpolate_kernels(t,kernels_on_grid,x)
        b=rhs_master(c,k)/LOOP
        return np.stack([b.real,b.imag]).ravel()
    init=np.stack([initial.real,initial.imag]).ravel()
    output=solve_ivp(fun,(float(t[0]),float(t[-1])),init,method='RK45',rtol=rtol,atol=atol,
                     t_eval=t,max_step=0.15)
    require(output.success and np.isfinite(output.y).all(),'Wilson ODE integration failed: '+str(output.message))
    trajectory=output.y.reshape((2,)+shape+(len(t),))
    return trajectory[0]+1j*trajectory[1],output
