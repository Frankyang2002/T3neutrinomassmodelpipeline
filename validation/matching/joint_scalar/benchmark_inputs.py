"""Independent validation calculations: benchmark inputs.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

from dataclasses import dataclass
from hashlib import sha256
import json
import math
from pathlib import Path
from typing import Any
import numpy as np
from common.SourceHashes import text_sha256_matches
from validation.matching.joint_scalar.fermion_boundary_bridge import SourceBoundary
from validation.matching.joint_scalar.fermion_boundary_bridge import require
from validation.matching.joint_scalar.fermion_boundary_bridge import slug
from validation.matching.joint_scalar.source_tensors import QuarticChannels
from validation.matching.joint_scalar.source_tensors import evaluate_channels
from validation.matching.joint_scalar.source_tensors import POTENTIAL_CONVENTION
from validation.matching.joint_scalar.large_batch import load_background
from validation.matching.joint_scalar.large_batch import evaluate_conditional
from validation.matching.joint_scalar.fermion_boundary_bridge import digest
from validation.matching.joint_scalar.adapter import CONVENTION
from Numerical.matching.mass_basis.ScalarMassBasis import SelfBilinearMassBasis
from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis

# numerical_benchmark_v5 reference
BENCHMARK_FORMAT = 't3-joint-scalar-source-backed-exploratory-benchmark-v5'
RESULT_FORMAT = 't3-joint-scalar-exploratory-c5-per-unknown-gammacc-v5'
SOURCE_SNAPSHOT = 'output/general_observable/all16_v1/{model}/running.json'
REGULAR = frozenset(('A_-4','B_-3','B_+1','C_-3','C_+1','D_+2','E_-4','E_+2'))
numerical_benchmark_v5_SPECIAL = frozenset(('A_-2','A_+0','B_-1','C_-1','D_-2','D_+0','E_-2','E_+0'))

# These aliases encode a *candidate*, NOT a certified Matchete <-> RGBeta map.
# Source native 'Inv1/Inv2' numbering and normalization are not independently
# checked against RGBeta here. This is why all outputs are exploratory.
ALIASES = {
    'lambdaT3': 'lambdaT3',
    'lambdaH1Inv1': 'lambdaH1',
    'lambdaH1Inv2': 'lambdaH1Adj',
    'lambdaH2Inv1': 'lambdaH2',
    'lambdaH2Inv2': 'lambdaH2Adj',
}

@dataclass(frozen=True)
class numerical_benchmark_v5_RunningSnapshot:
    model: str
    source: Path
    sha256: str
    mu_f: float
    mu_s: float
    scalar_mass1_sq: float
    scalar_mass2_sq: float
    couplings: dict[str, Any]
    evidence: dict[str, Any]


def _real_positive(x: Any, label: str) -> float:
    require(type(x) in (int,float), f'{label} must be a real number')
    v=float(x)
    require(math.isfinite(v) and v>0, f'{label} must be finite and positive')
    return v


def load_running_snapshot(path: Path, model: str) -> numerical_benchmark_v5_RunningSnapshot:
    """Require the actual EFT1@S snapshot, not UV / F values or interpolates."""
    path=Path(path)
    doc=json.loads(path.read_text(encoding='utf-8-sig'))
    require(isinstance(doc,dict) and doc.get('model')==model,
            'benchmark running model mismatch')
    require(doc.get('status')=='NumericalRenormalisableRunningOnly',
            'unexpected running pipeline status')
    require(doc.get('eft1_wilson_running_performed') is False,
            'do not reuse an altered Wilson-running provenance')
    require(doc.get('illustrative_benchmark') is True and
            doc.get('physical_mass_parameters_available') is False,
            'this v5 adapter only handles non-certified illustrative benchmark snapshots')
    scales=doc.get('scales_gev')
    require(isinstance(scales,dict) and 'F' in scales and 'S' in scales,
            'missing F/S EFT scales')
    mf=_real_positive(scales['F'],'muF')
    ms=_real_positive(scales['S'],'muS')
    require(ms<mf and math.isclose(mf,1e5,rel_tol=1e-10),
            'incompatible EFT1 threshold scales')
    state=doc.get('eft1_at_scalar_threshold')
    require(isinstance(state,dict),'actual EFT1 scalar-threshold state missing')
    m1=_real_positive(state.get('mS1Sq'),'mS1Sq at muS')
    m2=_real_positive(state.get('mS2Sq'),'mS2Sq at muS')
    require(isinstance(doc.get('symbolic_provenance'),dict),
            'symbolic/source provenance missing')
    return numerical_benchmark_v5_RunningSnapshot(model,path,sha256(path.read_bytes()).hexdigest(),mf,ms,
                           m1,m2,state,doc['symbolic_provenance'])


def numerical_benchmark_v5_select_candidate_couplings(ch: QuarticChannels, snapshot: numerical_benchmark_v5_RunningSnapshot
                               ) -> tuple[dict[str,Any],dict[str,str]]:
    """Never silently fill missing or unmapped source couplings with zero."""
    require(ch.model==snapshot.model,'quartic and running model mismatch')
    values={}
    mapping={}
    for native in sorted(ch.by_name):
        require(native in ALIASES,
                f'UNMAPPED Matchete quartic {native}: no numerical value inferred')
        rhs=ALIASES[native]
        require(rhs in snapshot.couplings,
                f'{native}: missing candidate RGBeta parameter {rhs} at muS')
        raw=snapshot.couplings[rhs]
        require(type(raw) in (float,int) or (isinstance(raw,dict) and
                set(raw)=={'real','imag'}),f'unsupported muS coupling representation: {rhs}')
        values[native]=raw
        mapping[native]=rhs
    return values,mapping


def inspect_model(ch: QuarticChannels,boundary: SourceBoundary,
                  snapshot: numerical_benchmark_v5_RunningSnapshot) -> dict[str,Any]:
    """Report diagnostics for all 16 even where numerical matching is blocked."""
    require(ch.model==boundary.model==snapshot.model,'model mismatch')
    mf_ratio=abs(snapshot.mu_f/boundary.mu_f_gev-1)
    require(mf_ratio<1e-10,'F matching scale differs from source boundary')
    identical=ch.source_basis_labels==boundary.labels
    special=ch.model in numerical_benchmark_v5_SPECIAL
    require(ch.model in numerical_benchmark_v5_SPECIAL|REGULAR,'unknown T3 model')
    require(identical==(not special),
            'special/ordinary basis classification differs from release')
    candidate={}
    try:
        _,candidate=numerical_benchmark_v5_select_candidate_couplings(ch,snapshot)
        mapping_status='candidate_all_native_HHSS_channels_mapped'
    except ValueError as exc:
        mapping_status=f'candidate_coupling_mapping_blocked: {exc}'
    blockers=[
        'absolute Matchete GammaCC to Weyl factor/sign remains unknown',
        'Matchete invariant coupling normalization vs RGBeta parameter map is NOT certified',
        'full scalar UV operator completeness and full hard one-loop matching NOT certified',
    ]
    if special:
        blockers.append('split-real or B/C mixed heavy-scalar mass and original-to-boundary map at muS missing')
    return {'model':ch.model,'mu_f_gev':snapshot.mu_f,'mu_s_gev':snapshot.mu_s,
            'mass_source':'renormalisable EFT1@S illustrative endpoint',
            'source_scalar_basis_matches_fermion_boundary':identical,
            'candidate_coupling_map':candidate,'coupling_mapping_status':mapping_status,
            'scalar_mass_parameters_gev2':{'mS1Sq':snapshot.scalar_mass1_sq,
                                           'mS2Sq':snapshot.scalar_mass2_sq},
            'running_snapshot_sha256':snapshot.sha256,
            'source_quartic_seed_sha256':ch.seed_sha256,
            'fermion_boundary_sha256':boundary.hash,
            'special_mixing_or_split_required':special,
            'physical_predictions_certified':False,'remaining_blockers':blockers}


def build_ordinary_background(ch: QuarticChannels,boundary: SourceBoundary,
                              snapshot: numerical_benchmark_v5_RunningSnapshot,output_dir: Path
                              ) -> dict[str,Any]:
    """Build conditional V3-compatible tensor background for eight regular bases.

    The diagonal scalar mass matrix is the unbroken EFT1 *benchmark* quadratic
    mass.  No EWSB corrections, special mixing, or full-mass claims are made.
    """
    require(ch.model in REGULAR and ch.source_basis_labels==boundary.labels,
            'ordinary ORIGINAL=BOUNDARY basis required; special models are blocked')
    require(abs(snapshot.mu_f/boundary.mu_f_gev-1)<1e-10,'muF mismatch')
    values,mapping=numerical_benchmark_v5_select_candidate_couplings(ch,snapshot)
    channel_tensors,names=evaluate_channels(ch,values)
    n=ch.n
    d1=n//2-{'A':3,'B':2,'C':2,'D':1,'E':3}[ch.model[0]]
    # The dimensions above are fixed to the same scalar blocks as v4.
    require(d1=={'A':1,'B':2,'C':2,'D':3,'E':3}[ch.model[0]],
            'scalar layout incompatible with v4')
    mass=np.diag([snapshot.scalar_mass1_sq]*(2*d1)+
                 [snapshot.scalar_mass2_sq]*(n-2*d1))
    require(np.isfinite(channel_tensors).all() and channel_tensors.shape[1:]==(4,4,n,n),
            'incomplete source-derived numerical quartic array')
    full=channel_tensors.sum(axis=0)
    target=Path(output_dir)
    target.mkdir(parents=True,exist_ok=True)
    basename=slug(ch.model)
    meta_path=target/f'{basename}.json'
    npz_path=target/f'{basename}.npz'
    require(not meta_path.exists() and not npz_path.exists(),
            'refusing to overwrite existing v5 background')
    np.savez_compressed(npz_path,
                        source_to_matching_real_U=np.eye(n),
                        mass_squared_gev2_muS=mass,
                        lambda_HHSS_muS=full,
                        lambda_HHSS_channels_muS=channel_tensors)
    meta={
        'format':'t3-joint-scalar-conditional-background-v1',
        'model':ch.model,'source_boundary_sha256':boundary.hash,
        'source_scalar_real_labels':list(boundary.labels),
        'renormalization_scheme':'MSbar',
        'tensor_convention':'T3_REAL_LLSS_HHSS_WEINBERG_v1',
        'mu_f_gev':snapshot.mu_f,'mu_s_gev':snapshot.mu_s,
        'reference_scale_gev':snapshot.mu_s,
        'scalar_mass_origin':'unbroken_electroweak',
        'same_muS_quartic_and_mass':True,'no_separate_scalar_threshold':True,
        'tensor_npz':npz_path.name,'quartic_channel_names':list(names),
        'provenance':{
            'source':f'Illustrative renormalisable EFT1 running {snapshot.source}; '
                     f'Matchete-source HHSS seed {ch.seed_path}; '
                     'candidate Matchete-to-RGBeta parameter aliases (UNVERIFIED)',
            'quartic_potential_normalization':POTENTIAL_CONVENTION,
            'running_snapshot_sha256':snapshot.sha256,
            'source_quartic_seed_sha256':ch.seed_sha256,
            'source_boundary_sha256':boundary.hash,
            'candidate_native_to_rgbeta_aliases':mapping,
            'coupling_alias_normalization_certified':False,
        },
        'benchmark_not_physical':True,
        'physical_C5_certified':False,
        'absolute_GammaCC_to_Weyl_factor':None,
        'operator_inventory_complete':False,
    }
    meta_path.write_text(json.dumps(meta,indent=2,ensure_ascii=False,allow_nan=False)+'\n',
                         encoding='utf-8')
    # Strictly re-open the exact v3 background format to catch convention errors.
    background=load_background(meta_path,boundary)
    return {'background_json':str(meta_path),'background_npz':str(npz_path),
            'mu_s_gev':background.mu_s,'mass_eigenvalues_gev2':
             [snapshot.scalar_mass1_sq,snapshot.scalar_mass2_sq],
            'source_HHSS_channels':list(names),
            'coupling_aliases_NOT_CERTIFIED':mapping,'physical_C5_certified':False}


def evaluate_ordinary_response(boundary:SourceBoundary,background_metadata:Path
                               ) -> dict[str,Any]:
    bg=load_background(background_metadata,boundary)
    response=evaluate_conditional(boundary,bg)
    return {'format':RESULT_FORMAT,'model':boundary.model,
            'interpretation':'Illustrative LLSS fixed-order leading-log + simultaneous finite scalar bubble, per unit unknown GammaCC/Weyl factor; NOT physical C5',
            'response':response,'physical_C5_certified':False,
            'source_to_master_spinor_factor':None,
            'matchete_rgbeta_quartic_map_certified':False,
            'hard_one_loop_fermion_matching_included':False,
            'complete_dim5_sector_certified':False}


def read_v4_cached_channels(path:Path, seed_path:Path,
                            boundary:SourceBoundary) -> QuarticChannels:
    """Reuse existing v4 source-derived symbolic tensors after exact hash checks."""
    import sympy as sp
    from validation.matching.joint_scalar.source_tensors import source_quartic_v4_FORMAT as FORMAT, _model_dimensions
    path=Path(path)
    doc=json.loads(path.read_text(encoding='utf-8-sig'))
    seed_path=Path(seed_path)
    seed_bytes = seed_path.read_bytes()
    sha = sha256(seed_bytes).hexdigest()
    require(doc.get('format')==FORMAT and doc.get('model')==boundary.model,
            'cached v4 quartic format/model mismatch')
    expected_boundary_sha = doc.get('source_boundary_sha256')
    boundary_matches = expected_boundary_sha == boundary.hash
    if not boundary_matches:
        boundary_bytes = boundary.path.read_bytes()
        boundary_matches = (sha256(boundary_bytes).hexdigest() == boundary.hash and
                            text_sha256_matches(boundary_bytes, expected_boundary_sha))
    require(boundary_matches and text_sha256_matches(seed_bytes, doc.get('seed_quartic_sha256')),
            'cached v4 tensor hashes do not match the CURRENT source files')
    d1,d2=_model_dimensions(boundary.model)
    labels=('NewScalar1',)*(2*d1)+('NewScalar2',)*(2*d2)
    require(doc.get('source_real_scalar_labels')==list(labels) and
            doc.get('fermion_boundary_real_scalar_labels')==list(boundary.labels),
            'cached quartic real basis differs from F-boundary')
    require(doc.get('potential_tensor_normalization')==POTENTIAL_CONVENTION,
            'wrong potential factorial convention')
    raw=doc.get('channels')
    require(isinstance(raw,dict) and set(raw)==set(doc.get('couplings_required_at_muS',[])),
            'malformed cached v4 quartic inventory')
    out={}
    n=2*(d1+d2)
    for name,entries in raw.items():
        require(isinstance(name,str) and name and isinstance(entries,list) and entries,
                'empty source-derived HHSS coupling channel')
        found={}
        for item in entries:
            key=item.get('component_zero_based_HA_HB_Sa_Sb')
            expression=item.get('exact_expr')
            require(isinstance(key,list) and len(key)==4 and
                    all(type(k)==int for k in key) and
                    all(0<=k<bound for k,bound in zip(key,(4,4,n,n))) and
                    isinstance(expression,str),
                    f'bad cached HHSS coordinate for {name}')
            key=tuple(key)
            require(key not in found,'duplicate cached quartic component')
            # Expressions are generated by the repository's own exact v4 SymPy
            # emitter, hash-tied to the unchanged Matchete seed. Never accept
            # arbitrary Python execution in symbol names.
            import re
            require(re.fullmatch(r'[A-Za-z_0-9*+/().,\- ]+',expression) is not None,
                    f'invalid cached SymPy expression for {name}')
            allowed={name,'sqrt','conjugate','I','re','im'}
            tokens=set(re.findall(r'[A-Za-z_][A-Za-z_0-9]*',expression))
            require(tokens<=allowed,
                    f'cached source expression uses unrecognised symbols: {sorted(tokens-allowed)}')
            expr=sp.sympify(expression,locals={'sqrt':sp.sqrt,'conjugate':sp.conjugate,
                                                'I':sp.I,'re':sp.re,'im':sp.im})
            require(expr.free_symbols <= {sp.Symbol(name)},
                    f'cached HHSS channel {name} has cross/unknown coupling symbols')
            found[key]=expr
        out[name]=found
    return QuarticChannels(boundary.model,seed_path,sha,labels,out,
                           int(doc['hhss_native_terms']),int(doc['all_quartic_native_terms']),
                           'hash-verified v4 Matchete CG quartic cache')

# special_mass_v6 reference
special_mass_v6_RunningSnapshot = numerical_benchmark_v5_RunningSnapshot
special_mass_v6_SPECIAL = numerical_benchmark_v5_SPECIAL
special_mass_v6_select_candidate_couplings = numerical_benchmark_v5_select_candidate_couplings





FORMAT = 't3-joint-scalar-exploratory-special-mass-background-v6'
MIXED = frozenset(('B_-1', 'C_-1'))
SELF_S1 = frozenset(('A_+0', 'D_+0', 'E_+0'))
SELF_S2 = frozenset(('A_-2', 'D_-2', 'E_-2'))
MU_PARAMETER = {'self_s1': 'muT3GeneralS1Sq',
                'self_s2': 'muT3GeneralS2Sq',
                'mixed': 'muT3GeneralS1S2'}
DIMS = {'A':(1,3),'B':(2,2),'C':(2,2),'D':(3,1),'E':(3,3)}


def kind_for_model(model: str) -> str:
    require(model in special_mass_v6_SPECIAL, f'{model} is not one of eight special scalar models')
    if model in MIXED: return 'mixed'
    if model in SELF_S1: return 'self_s1'
    if model in SELF_S2: return 'self_s2'
    raise ValueError(f'missing special scalar category: {model}')


def _finite_complex(value: Any, label: str) -> complex:
    if isinstance(value, dict) and set(value)=={'real','imag'}:
        z=complex(float(value['real']),float(value['imag']))
    elif type(value) in (float,int):
        z=complex(float(value))
    else:
        raise ValueError(f'{label}: expected explicit real/imag numerical value')
    require(math.isfinite(z.real) and math.isfinite(z.imag),f'{label}: nonfinite mass term')
    return z


def expected_special_labels(model: str) -> tuple[str,...]:
    d1,d2=DIMS[model[0]]
    kind=kind_for_model(model)
    if kind=='mixed':
        return ('NewScalarX',)*(2*d1)+('NewScalarY',)*(2*d2)
    if kind=='self_s1':
        return ('T3Scalar1Minus',)*d1+('T3Scalar1Plus',)*d1+('NewScalar2',)*(2*d2)
    return ('NewScalar1',)*(2*d1)+('T3Scalar2Minus',)*d2+('T3Scalar2Plus',)*d2


def _stack_components(z: np.ndarray) -> np.ndarray:
    a=np.asarray(z,dtype=complex)
    return np.column_stack((a.real,a.imag)).reshape(-1)*math.sqrt(2)


def _split_complex_real(flat: np.ndarray) -> np.ndarray:
    a=np.asarray(flat,float)
    require(a.size%2==0,'real scalar coordinates must have even dimension')
    return (a[0::2]+1j*a[1::2])/math.sqrt(2)


def _self_rotation(dim: int) -> np.ndarray:
    """Exact Matchete split-field map, with unchanged native SU(2) indices.

    Lagrangian/matching/MassBasis.wl defines, component by component,
        S[k] = (T3ScalarMinus[k] + i*T3ScalarPlus[k])/sqrt(2).
    Its 'Minus' field is the Cartesian real part, 'Plus' the imaginary
    part.  In canonical real coordinates (Re, Im) interleaved in each
    triplet slot, this is a pure permutation; NO spherical intertwiner W.

    The unrelated GeneralT3ScalarQuadraticMasses / T3SelfBilinearMassBasis
    prototype uses spherical triplet indices and is not the field map
    of the source Matchete LLSS release.  Multiplying this map by W
    breaks the source Weinberg Ward contraction for d=3.
    """
    require(dim in (1,3),'native self-bilinear dimension must be 1 or 3')
    out=np.zeros((2*dim,2*dim),float)
    for k in range(dim):
        out[2*k,k]=1.0           # Re S[k] = Minus[k]/sqrt(2)
        out[2*k+1,dim+k]=1.0    # Im S[k] = Plus[k]/sqrt(2)
    return out


def _native_self_mass_block(dim:int,mass2:float,mu:complex)->np.ndarray:
    """Unbroken scalar quadratic Hessian in the FIXED native Minus/Plus basis.

    The Matchete source convention is L_int=+mu (S_dag)^2+h.c., hence
    V2 = m^2 S_dag S - [mu (S_dag)^2+h.c.].  With S=(Minus+i Plus)/sqrt2,
    the Hessian is [[(m²-2 Re mu) I,-2 Im mu I],
                    [-2 Im mu I,(m²+2 Re mu) I]].
    For nonreal mu, leave the offdiagonal mass mixing present: the
    existing joint scalar bubble diagonalizes it automatically.  This
    keeps the muF matched scalar labels unchanged at the muS endpoint.
    """
    require(dim in (1,3),'invalid real self-bilinear multiplet dimension')
    a=float(mass2);z=complex(mu)
    require(np.isfinite([a,z.real,z.imag]).all(),'nonfinite self quadratic parameters')
    I=np.eye(dim,dtype=float)
    return np.block([[(a-2*z.real)*I,-2*z.imag*I],
                     [-2*z.imag*I,(a+2*z.real)*I]])


def _mixed_rotation(U: np.ndarray) -> np.ndarray:
    """Old interleaved (S1,S2) = R @ new interleaved (X,Y).

    Reuses MixedDoubletMassBasis.original_fields, including the crucial
    -epsilon conjugation mapping of S2.
    """
    from Numerical.matching.mass_basis.ScalarMassBasis import EPS
    out=np.zeros((8,8),float)
    for j in range(8):
        v=np.zeros(8)
        v[j]=1.
        X=_split_complex_real(v[:4]);Y=_split_complex_real(v[4:])
        s1=U[0,0]*X+U[0,1]*Y
        s2=-EPS@(U[1,0]*X+U[1,1]*Y).conj()
        out[:,j]=np.r_[_stack_components(s1),_stack_components(s2)]
    return out


def build_special_basis(model: str, snapshot: special_mass_v6_RunningSnapshot,
                        boundary: SourceBoundary) -> dict[str, Any]:
    """Construct R: original S1/S2 real vector = R @ boundary real vector.

    Mass eigenfields are evaluated at muS. The source muF field definitions
    are assumed to agree with these at the intended exploratory accuracy.
    """
    require(model==snapshot.model==boundary.model,'special model mismatch')
    expected=expected_special_labels(model)
    require(tuple(boundary.labels)==expected,
            f'{model}: signed source-boundary scalar ordering differs from mass prototype')
    kind=kind_for_model(model)
    parameter=MU_PARAMETER[kind]
    require(parameter in snapshot.couplings,
            f'{model}: missing {parameter} at muS; zero must not be inferred')
    mu=_finite_complex(snapshot.couplings[parameter],parameter)
    d1,d2=DIMS[model[0]]
    n=2*(d1+d2)
    m1,m2=snapshot.scalar_mass1_sq,snapshot.scalar_mass2_sq
    if kind=='mixed':
        basis=MixedDoubletMassBasis.build(model,m1,m2,mu)
        require(not basis.tachyonic,'mixed scalar squared mass not positive')
        R=_mixed_rotation(basis.U)
        lo,hi=map(float,basis.eigenvalues_sq)
        mass=np.diag([lo]*4+[hi]*4)
        masses={'X_gev2':lo,'Y_gev2':hi}
        convention='(S1,epsilon*conjugate(S2))=U@(X,Y), epsilon12=+1; muS U reused as muF boundary field definition (exploratory)'
    else:
        dim=d1 if kind=='self_s1' else d2
        species='S1' if kind=='self_s1' else 'S2'
        basis=SelfBilinearMassBasis.build(species,dim,m1 if species=='S1' else m2,mu)
        require(not basis.tachyonic,'self-bilinear squared mass not positive')
        # Use the same Matchete source-field map used to generate the muF
        # LLSS release; do not change the definition of Minus/Plus at muS.
        transform=_self_rotation(dim)
        native_mass=_native_self_mass_block(dim,m1 if species=='S1' else m2,mu)
        expected=np.sort(np.repeat(basis.eigen_masses_squared,dim))
        require(np.allclose(np.linalg.eigvalsh(native_mass),expected,
                            rtol=2e-12,atol=1e-8),
                'native Cartesian self mass spectrum differs from analytic split')
        minus=float(basis.eigen_masses_squared[1])
        plus=float(basis.eigen_masses_squared[0])
        if kind=='self_s1':
            R=np.zeros((n,n),float)
            R[:2*d1,:2*d1]=transform
            R[2*d1:,2*d1:]=np.eye(2*d2)
            mass=np.zeros((n,n),float)
            mass[:2*d1,:2*d1]=native_mass
            mass[2*d1:,2*d1:]=m2*np.eye(2*d2)
        else:
            R=np.zeros((n,n),float)
            R[:2*d1,:2*d1]=np.eye(2*d1)
            R[2*d1:,2*d1:]=transform
            mass=np.zeros((n,n),float)
            mass[:2*d1,:2*d1]=m1*np.eye(2*d1)
            mass[2*d1:,2*d1:]=native_mass
        masses={'minus_gev2':minus,'plus_gev2':plus,
                'unsplit_other_gev2':m2 if kind=='self_s1' else m1}
        convention=('Native Matchete fixed component map: S[k]=(Minus[k]+i Plus[k])/sqrt(2), '
                    'same SU2 index k, no spherical W; muS quadratic Hessian includes complex mu mixing; '
                    'muF/muS running coupling map remains exploratory')
    require(R.shape==(n,n) and np.isfinite(R).all() and
            np.allclose(R.T@R,np.eye(n),rtol=1e-11,atol=1e-11),
            'special field change is not orthogonal in canonical real scalar coordinates')
    require(np.isfinite(mass).all() and
            float(np.linalg.eigvalsh(mass)[0])>0,
            'special mass eigenstate squared mass not positive')
    # Strong independent mass check: trace is preserved under real rotation.
    expected_trace=2*d1*m1+2*d2*m2
    require(abs(np.trace(mass)-expected_trace)<=1e-9*max(1.,abs(expected_trace)),
            'special mass basis changes real scalar mass trace')
    return {'R_original_from_boundary':R,'mass2_boundary':mass,'mu2':mu,
            'mass_parameter':parameter,'mass_eigenvalues':masses,
            'quadratic_kind':kind,'mass_basis_assumption':convention,
            'orthogonality_residual':float(np.max(abs(R.T@R-np.eye(n))))}


def build_special_background(ch: QuarticChannels, boundary: SourceBoundary,
                             snapshot: special_mass_v6_RunningSnapshot, output_dir: Path) -> dict[str,Any]:
    require(ch.model in special_mass_v6_SPECIAL and ch.model==boundary.model==snapshot.model,
            'special scalar builder requires matching special model/source/snapshot')
    require(ch.source_basis_labels!=boundary.labels,
            'special case unexpectedly has identical native and boundary basis')
    require(abs(snapshot.mu_f/boundary.mu_f_gev-1)<1e-10,'fermion matching scales differ')
    basis=build_special_basis(ch.model,snapshot,boundary)
    values,aliases=special_mass_v6_select_candidate_couplings(ch,snapshot)
    native,names=evaluate_channels(ch,values)
    R=basis['R_original_from_boundary']
    # quartic ORIGINAL source fields = R @ named matching-boundary fields
    transformed=np.einsum('cABij,ia,jb->cABab',native,R,R,optimize=True)
    summed=transformed.sum(axis=0)
    require(np.isfinite(summed).all() and np.isrealobj(transformed),
            'transformed special quartic must be real and finite')
    target=Path(output_dir)
    target.mkdir(parents=True,exist_ok=True)
    stem=slug(ch.model)
    meta_path=target/f'{stem}.json'; npz_path=target/f'{stem}.npz'
    require(not meta_path.exists() and not npz_path.exists(),
            'refusing to overwrite existing special model background')
    np.savez_compressed(npz_path,source_to_matching_real_U=np.eye(ch.n),
                        mass_squared_gev2_muS=basis['mass2_boundary'],
                        lambda_HHSS_muS=summed,
                        lambda_HHSS_channels_muS=transformed)
    obj={'format':'t3-joint-scalar-conditional-background-v1',
         'model':ch.model,'source_boundary_sha256':boundary.hash,
         'source_scalar_real_labels':list(boundary.labels),
         'renormalization_scheme':'MSbar','tensor_convention':CONVENTION,
         'mu_f_gev':snapshot.mu_f,'mu_s_gev':snapshot.mu_s,
         'reference_scale_gev':snapshot.mu_s,
         'scalar_mass_origin':'unbroken_electroweak',
         'same_muS_quartic_and_mass':True,'no_separate_scalar_threshold':True,
         'tensor_npz':npz_path.name,'quartic_channel_names':list(names),
         'provenance':{
           'source':f'EXPLORATORY mixed/self scalar prototype: {snapshot.source} + {ch.seed_path}',
           'quartic_potential_normalization':POTENTIAL_CONVENTION,
           'running_snapshot_sha256':snapshot.sha256,
           'source_quartic_seed_sha256':ch.seed_sha256,
           'source_boundary_sha256':boundary.hash,
           'candidate_native_to_rgbeta_aliases':aliases,
           'quadratic_parameter_name':basis['mass_parameter'],
           'mass_basis_assumption':basis['mass_basis_assumption'],
           'muF_muS_basis_alignment_certified':False,
           'native_spherical_CG_identification_certified':False,
           'coupling_alias_normalization_certified':False},
         'benchmark_not_physical':True,'physical_C5_certified':False,
         'absolute_GammaCC_to_Weyl_factor':None,
         'operator_inventory_complete':False}
    meta_path.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    bg=load_background(meta_path,boundary)
    return {'background_json':str(meta_path),'background_npz':str(npz_path),
            'mu_s_gev':bg.mu_s,'mass_eigenvalues_gev2':np.linalg.eigvalsh(bg.mass2).tolist(),
            'mass_eigenvalues_gev':np.sqrt(np.linalg.eigvalsh(bg.mass2)).tolist(),
            'quadratic_kind':basis['quadratic_kind'],
            'source_mu2_parameter':basis['mass_parameter'],
            'muS_mass_in_fixed_muF_source_basis':True,
            'source_mu2':{'real':basis['mu2'].real,'imag':basis['mu2'].imag},
            'mass_basis_assumption_NOT_CERTIFIED':basis['mass_basis_assumption'],
            'orthogonality_residual':basis['orthogonality_residual'],
            'coupling_aliases_NOT_CERTIFIED':aliases,
            'physical_C5_certified':False}
