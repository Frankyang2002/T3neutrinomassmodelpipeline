"""Independent validation calculations: benchmark inputs.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations
import sys as _v59_sys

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
from validation.matching.scalar.adapter import SourceBoundary
from validation.matching.scalar.adapter import require
from validation.matching.scalar.adapter import slug
from validation.matching.scalar.joint_scalar_source import QuarticChannels
from validation.matching.scalar.joint_scalar_source import evaluate_channels
from validation.matching.scalar.joint_scalar_source import POTENTIAL_CONVENTION
from validation.matching.scalar.adapter import load_background
from validation.matching.scalar.adapter import evaluate_conditional
from validation.matching.scalar.adapter import digest
from validation.matching.scalar.adapter import CONVENTION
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
    from validation.matching.scalar.joint_scalar_source import source_quartic_v4_FORMAT as FORMAT
    from validation.matching.scalar.joint_scalar_source import _model_dimensions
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


# rough_input_builder independent reference
roughinputbuilder__doc = "Fermion-first rough numerical adapters; never evolve Wilsons or match scalars.\n\nRead ONLY B's saved, checksum-protected UV/EFT1 trajectories and F-tree boundary.\nEach production output records any non-source-certified coordinate convention.\nThe intentionally selected reduced potential is a *projection* of B's numerical\ntrajectory, NOT the full original RGBeta scalar potential or a re-solved RGE.\n"

from dataclasses import dataclass
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from typing import Mapping

import numpy as np

from validation.rge.background.contracts import Background, load_formal_boundary
from validation.rge.background.contracts import MODELS, hash_file, read_json, tag
from validation.rge.wilson.basis import build_basis, spin_generators
from validation.rge.wilson.basis import embed_c5, embed_formal_llss, symmetry_residual
from Numerical.matching.mass_basis.ScalarMassBasis import from_parameters, special_kind
from validation.rge.wilson.WilsonContracts import BASIS_ID

B_RUN = 'B_all16_qualitative_v1'
RUN_ID = 'rough_fermion_first_v1'
A_FORMAT = 't3-parallel-a-input-v1'
C_FORMAT = 't3-parallel-c-background-input-v1'
W_CONVENTION = 'C_ijab_full_sum_no_factorial_C5_1over2_H_R_interleaved_v1'
Q_CONVENTION = 'V4_lambda_real_symmetric_over_4factorial_v1'
C_SCALAR_ID = 'T3_RGBeta_reference_Weyl45_real_interleaved_v1'
MF = 1e5
MS = 1e3

class InputBlocked(ValueError):
    """No invented input or unrecorded coordinate mapping is permitted."""


def _save_json(path: Path, data: Mapping) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    p = path.with_suffix(path.suffix + '.partial')
    p.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + '\n', encoding='utf-8')
    p.replace(path)


def _save_npz(path: Path, arrays: dict) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    p = path.with_suffix('.partial.npz')
    np.savez_compressed(p, **arrays)
    p.replace(path)
    return hash_file(path)


def _nonzero(x: np.ndarray, tolerance=1e-15) -> bool:
    return bool(np.max(np.abs(x)) > tolerance)


def _real(x: np.ndarray | complex, name: str, tol=1e-9) -> float:
    v = complex(np.asarray(x).item())
    if not np.isfinite([v.real,v.imag]).all() or abs(v.imag)>tol*max(1.,abs(v.real)):
        raise InputBlocked(f'{name}: expected finite real RGBeta running coupling, got {v}')
    return v.real


def _complex_json(z: complex) -> dict:
    return {'real': float(np.real(z)), 'imag': float(np.imag(z))}


def _source_ids(bg: dict, boundary: dict, folder: Path) -> dict:
    src = bg.get('input_provenance',{}).get('local_sources',{})
    sources = {name: value['sha256'] for name,value in src.items()
               if isinstance(value,dict) and value.get('required_for_B_reuse') is True
               and isinstance(value.get('sha256'),str)}
    if not sources: raise InputBlocked('B background lacks actual source SHA256 provenance')
    return {'source_sha256':sources,
            'matching_context_id': ('B:'+bg['UV_endpoint_sha256']+':'+boundary['source_signature_sha256']),
            'matched_seed_id':boundary['source_matchete_seed_sha256'],
            'lagrangian_source_id': sources.get('Lagrangian/interactions/ScalarPotential.wl'),
            'B_background_manifest_sha256':hash_file(folder/'background_manifest.json'),
            'B_boundary_manifest_sha256':hash_file(folder/'fermion_boundary_manifest.json'),
            'B_background_npz_sha256':hash_file(folder/'background.npz'),
            'B_boundary_npz_sha256':hash_file(folder/'fermion_boundary_formal.npz')}


def _u(ns: int, offset: int, index: int, barred: bool=False) -> np.ndarray:
    """Complex component as a linear form in interleaved real fields."""
    a = np.zeros(ns, complex)
    a[offset+2*index] = 1/np.sqrt(2)
    a[offset+2*index+1] = (-1j if barred else 1j)/np.sqrt(2)
    return a


def _bilinear(ns: int, offset1: int, offset2: int, M: np.ndarray) -> np.ndarray:
    """z1^dag M z2 = phi.T @ B @ phi (B symmetric, possibly complex)."""
    n1,n2 = M.shape
    B = np.zeros((ns,ns),complex)
    for i in range(n1):
        a=_u(ns,offset1,i,True)
        for j in range(n2):
            if M[i,j] != 0:
                b=_u(ns,offset2,j)
                B += M[i,j]*np.outer(a,b)
    return (B+B.T)/2


def _product(A:np.ndarray, B:np.ndarray) -> np.ndarray:
    """Fourth derivative of (phi.T A phi)(phi.T B phi)."""
    out=np.zeros(A.shape*2,complex)
    for a,b,c,d in ((0,1,2,3),(0,2,1,3),(0,3,1,2),
                    (2,3,0,1),(1,3,0,2),(1,2,0,3)):
        # assign A to two positions and B to the other two
        p=np.einsum('ij,kl->ijkl',A,B,optimize=True)
        out+=4*p.transpose(np.argsort((a,b,c,d)))
    return out


def _monomial(a:np.ndarray,b:np.ndarray,c:np.ndarray,d:np.ndarray)->np.ndarray:
    """Fourth derivative of a product of four scalar linear forms."""
    raw=np.einsum('a,b,c,d->abcd',a,b,c,d,optimize=True)
    out=np.zeros_like(raw)
    for perm in permutations(range(4)):
        out+=raw.transpose(perm)
    return out


def _cg() -> np.ndarray:
    # Explicit CONDITIONAL orthonormal symmetric-spinor SU(2) frame.
    g=np.zeros((3,2,2))
    g[0,0,0]=1
    g[1,0,1]=g[1,1,0]=1/np.sqrt(2)
    g[2,1,1]=1
    return g


def _triple(g:np.ndarray)->np.ndarray:
    # Source T3RGBetaS2TripleInvariant from T3RGBetaModel.wl lines 462-470.
    eps=np.array([[0,1],[-1,0]],float)
    return np.einsum('aij,bkl,cmn,ik,jm,ln->abc',
                     g,g,g,eps,eps,eps,optimize=True)


def quartic_unit_tensors(model: str) -> dict[str,np.ndarray]:
    """Explicit source-basic and adjoint RGBeta invariants + conditional T3 portal.

    These component maps do NOT certify the Matchete or RGBeta native CG frame.
    Unsupported further native invariants must be selected as explicit imposed zeros.
    """
    basis=build_basis(model)
    d1,d2,_=basis.dims
    ns=basis.ns
    offsets={'H':0,'S1':4,'S2':4+2*d1}
    dims={'H':2,'S1':d1,'S2':d2}
    labels={}
    identity={key:_bilinear(ns,offsets[key],offsets[key],np.eye(dim))
              for key,dim in dims.items()}
    for key,kind in [('lambdaH','H'),('lambdaS1','S1'),('lambdaS2','S2')]:
        labels[key]=_product(identity[kind],identity[kind]).real/2
    for key,a,b in [('lambdaH1','H','S1'),('lambdaH2','H','S2'),
                    ('lambda12','S1','S2')]:
        labels[key]=_product(identity[a],identity[b]).real
    generators={key:spin_generators(dim) for key,dim in dims.items()}
    for key,a,b,factor in [('lambdaH1Adj','H','S1',1),
                           ('lambdaH2Adj','H','S2',1),
                           ('lambdaS1Adj','S1','S1',.5),
                           ('lambdaS2Adj','S2','S2',.5),
                           ('lambda12Adj','S1','S2',1)]:
        if key.startswith('lambdaH') and dims[b]==1: continue
        if key.startswith('lambdaS') and dims[a]!=3: continue
        if key=='lambda12Adj' and min(d1,d2)==1: continue
        val=np.zeros((ns,)*4,complex)
        for G1,G2 in zip(generators[a],generators[b]):
            val += _product(_bilinear(ns,offsets[a],offsets[a],G1),
                            _bilinear(ns,offsets[b],offsets[b],G2))
        labels[key]=factor*val.real
    if d1==3 and d2==3:
        val=np.zeros((ns,)*4,complex)
        for i in range(3):
            for j in range(3):
                # del[i,k]del[j,l]+del[i,l]del[j,k]
                val+=_product(_bilinear(ns,offsets['S1'],offsets['S1'],
                                          np.eye(3)[i:i+1].T@np.eye(3)[j:j+1]),
                              _bilinear(ns,offsets['S2'],offsets['S2'],
                                          (np.eye(3)[i:i+1].T@np.eye(3)[j:j+1]
                                           +np.eye(3)[j:j+1].T@np.eye(3)[i:i+1])))
        labels['lambda12Cross']=val.real
    g=_cg()
    if (d1,d2)==(1,3):
        T=np.einsum('aij->ija',g).reshape(2,2,1,3)
    elif (d1,d2)==(3,1):
        T=np.einsum('aij->ija',g).reshape(2,2,3,1)
    elif (d1,d2)==(2,2):
        T=np.einsum('aij,akl->ijkl',g,g,optimize=True)
    elif (d1,d2)==(3,3):
        T=np.einsum('aij,abc->ijbc',g,_triple(g),optimize=True)
    else:
        raise InputBlocked('No source-declared lambdaT3 invariant for '+model)
    lam=np.zeros((ns,)*4,complex)
    for i,j,k,l in np.argwhere(np.abs(T)>1e-14):
        lam += T[i,j,k,l] * _monomial(_u(ns,0,int(i)),_u(ns,0,int(j)),
                  _u(ns,4,int(k)),_u(ns,4+2*d1,int(l),True))
    # lambdaT3 is complex and the source has explicitly + h.c.
    labels['lambdaT3']=lam
    return labels


def assemble_quartic(units: Mapping[str,np.ndarray],
                     state: Mapping[str, np.ndarray], *, reduced: bool) -> tuple[np.ndarray,dict]:
    ns=next(iter(units.values())).shape[0]
    lam=np.zeros((ns,)*4,float)
    omissions={}
    for key,val in state.items():
        if not key.startswith('lambda'): continue
        z=np.asarray(val).item()
        if key in units:
            if key=='lambdaT3':
                lam+=2*np.real(z*units[key])
            else:
                coeff=_real(z,key)
                lam+=coeff*units[key]
        else:
            if _nonzero(np.asarray(z)):
                if not reduced:
                    raise InputBlocked(f'Unmapped nonzero native quartic {key}={z}; select --reduced-potential')
                omissions[key]=_complex_json(z)
            else:
                omissions[key]=_complex_json(z)
    if not np.isfinite(lam).all():raise InputBlocked('Nonfinite scalar quartic tensor')
    # Up to floating-point round-off, all four real indices are symmetric.
    for p in ((1,0,2,3),(0,2,1,3),(0,1,3,2)):
        if not np.allclose(lam,lam.transpose(p),rtol=1e-10,atol=1e-10):
            raise InputBlocked('Constructed quartic tensor is not fully symmetric')
    return lam,omissions


def sm_yukawa_tensor(basis, yu: np.ndarray,yd: np.ndarray,ye: np.ndarray)->np.ndarray:
    """Conditional convention -YQuc(Q.eps.H)-YQdc(Q.H*)-YLec(L.H*) +h.c.

    Returned Y symmetric in fermion indices, L_Y=-Y_ija psi_i psi_j phi_a/2.
    Exact overall UV RGBeta-to-Weyl signed relation is NOT independently fixed.
    """
    ns=basis.ns
    y=np.zeros((basis.nf,basis.nf,ns),complex)
    f={lab:i for i,lab in enumerate(basis.fermion_labels)}
    eps=((0,1),(-1,0))
    for p in range(3):
        for q in range(3):
            for w in range(2):
                for col in range(1,4):
                    Q=f[f'Q[{p+1},{col},{w+1}]']
                    u=f[f'uc[{q+1},{col}]']
                    d=f[f'dc[{q+1},{col}]']
                    # epsilon Q_i H_j, epsilon[1,2]=+1
                    for v in range(2):
                        vcoef=eps[w][v]
                        if vcoef:
                            for ri in range(2):
                                h=(1 if ri==0 else 1j)/np.sqrt(2)
                                y[Q,u,2*v+ri]+=yu[p,q]*vcoef*h
                    for ri in range(2):
                        h=(1 if ri==0 else -1j)/np.sqrt(2)
                        y[Q,d,2*w+ri]+=yd[p,q]*h
                L=f[f'L[{p+1},{w+1}]']
                e=f[f'ec[{q+1}]']
                for ri in range(2):
                    h=(1 if ri==0 else -1j)/np.sqrt(2)
                    y[L,e,2*w+ri]+=ye[p,q]*h
    return y+y.swapaxes(0,1)


@dataclass
class Options:
    root: Path
    B_run_id: str = B_RUN
    out_run_id: str = RUN_ID
    gamma_factor: float = 1.
    assume_formal_identity: bool = False
    assume_sm_weyl_yukawa: bool = False
    reduced_potential: bool = False
    hard_c5_zero_benchmark: bool = False
    hard_c5_root: Path | None = None
    overwrite: bool = False


def _c5_hard(folder:Path, opt:Options, arrays:dict, meta:dict):
    if opt.hard_c5_root is not None:
        if opt.hard_c5_zero_benchmark:
            raise InputBlocked('Do not select both an external and zero hard-C5 input')
        fp=opt.root/opt.hard_c5_root/tag(meta['model'])/'hard_C5.npz'
        fmeta=fp.with_name('hard_C5_manifest.json')
        d=read_json(fmeta)
        if (d.get('model')!=meta['model'] or d.get('mu_F_gev')!=MF or
                d.get('same_run_uv_state_sha256')!=meta['UV_endpoint_sha256'] or
                d.get('hard_c5_file_sha256')!=hash_file(fp)):
            raise InputBlocked('Supplied hard C5 metadata not same-run or hash-invalid')
        with np.load(fp,allow_pickle=False) as z:c5=z['C5_hard'].astype(complex)
        origin='supplied_independent_file'
        evidence={'file':str(fp.relative_to(opt.root)),'sha256':hash_file(fp)}
    elif 'C5_hard_external' in arrays:
        c5=np.asarray(arrays['C5_hard_external'],complex)
        origin='B_supplied_external';evidence={'boundary_manifest':str(folder/'fermion_boundary_manifest.json')}
    elif opt.hard_c5_zero_benchmark:
        c5=np.zeros((3,3),complex)
        origin='explicit_zero_benchmark_not_physical_vanishing';evidence={}
    else:
        raise InputBlocked('Hard C5 is unknown: use --hard-c5-zero-benchmark or --hard-c5-root')
    if (c5.shape!=(3,3) or not np.isfinite(c5).all()
            or not np.allclose(c5,c5.T,atol=1e-23,rtol=1e-10)):
        raise InputBlocked('Hard C5 must be symmetric finite complex 3x3')
    return c5,origin,evidence


def _source_hash_check(root:Path, provenance:dict)->None:
    # B's provenance is already immutable in B file manifests; detect source drift.
    # Only required-for-B files are hard gates (Wilson-only may have changed).
    for rel,info in provenance.get('local_sources',{}).items():
        if info.get('required_for_B_reuse',False):
            path=root/rel
            if not path.is_file() or hash_file(path)!=info['sha256']:
                raise InputBlocked(f'Source changed from saved B input: {rel}')


def _scalar_mass(model:str,state:dict):
    a=_real(state['mS1Sq'],'mS1Sq')
    b=_real(state['mS2Sq'],'mS2Sq')
    kind=special_kind(model)
    if kind=='ordinary': return from_parameters(model,a,b)
    mu_names=sorted(n for n in state if n.startswith('muT3'))
    if len(mu_names)!=1:raise InputBlocked(f'{model}: expected one complex mixing/splitting input, got {mu_names}')
    mu=complex(np.asarray(state[mu_names[0]]).item())
    return from_parameters(model,a,b,mu_sq=mu)


def _a_manifest(model:str,basis,provenance:dict,path:Path,kind:str,options:Options,
                *, npz_sha256:str, is_boundary:bool, hard_origin:str | None=None)->dict:
    data={'schema':A_FORMAT,'format':A_FORMAT,'model':model,'basis_id':BASIS_ID,
          'fermion_labels':list(basis.fermion_labels),
          'scalar_labels':list(basis.scalar_labels),
          'full_SM_three_generation_Weyl_basis':True,
          'MF_gev':MF,'MS_gev':MS,'npz_sha256':npz_sha256,
          'source_sha256':provenance['source_sha256'],
          'operator_basis':'psi2phi2_no_factorial',
          'numeric_input_kind':'saved_B_projected_reduced_potential' if options.reduced_potential else 'saved_B_full_native_mapping',
          'gamma_cc_to_weyl_signed_factor':options.gamma_factor,
          'gamma_cc_to_weyl_factor_independently_certified':False,
          'Matchete_RGBeta_scalar_map_certified':False,
          'sm_weyl_yukawa_assumed':options.assume_sm_weyl_yukawa,
          'run_id':options.out_run_id,'B_run_id':options.B_run_id,
          'source_B_manifest_sha256':provenance['B_background_manifest_sha256'],
          'matching_context_id':provenance['matching_context_id'],
          'matched_seed_id':provenance['matched_seed_id'],
          'lagrangian_source_id':provenance['lagrangian_source_id'],
          'scalar_basis_id':model+':canonical_interleaved',
          'scheme':'MSbar','units':'GeV'}
    if is_boundary:
        data.update({'C5_hard_origin':hard_origin,'C_full_is_canonical':False,
                    'native_source_path':str(path).replace('\\','/'),
                    'corrected_Aminus4_portal_evidence':model=='A_-4'})
    return data


def build_model(model:str, opt:Options)->dict:
    if model not in MODELS:raise InputBlocked('Not an all-16 production model: '+model)
    if not opt.assume_formal_identity:
        raise InputBlocked('No certified formal scalar map: explicit --assume-formal-identity needed')
    if not opt.assume_sm_weyl_yukawa:
        raise InputBlocked('No certified SM native-to-Weyl Yukawa map: explicit --assume-sm-weyl-yukawa needed')
    if not np.isfinite(opt.gamma_factor):raise InputBlocked('Nonfinite GammaCC factor')
    root=Path(opt.root)
    folder=root/'output/parallel_t3/background'/opt.B_run_id/tag(model)
    # B API verifies checksum, UV/EFT1 inventories, MF continuity, finite data.
    bg=Background.load(folder)
    boundary, fmeta=load_formal_boundary(folder)
    bmeta=bg.manifest
    if fmeta.get('model')!=model or bmeta.get('model')!=model:
        raise InputBlocked('Model mismatch across B files')
    if (not fmeta.get('all_three_heavy_fermions_decoupled_at_single_MF',False)
            or fmeta.get('same_run_uv_state_sha256')!=bmeta.get('UV_endpoint_sha256')):
        raise InputBlocked('All-fermion common-MF or same-state provenance mismatch')
    if (bmeta['input_scales_gev']['F']!=MF or bmeta['input_scales_gev']['S']!=MS or
           float(fmeta.get('mu_F_gev',-1))!=MF):
        raise InputBlocked('B save has wrong MF/MS')
    _source_hash_check(root,bmeta.get('input_provenance',{}))
    seed_rel=str(fmeta.get('source_matchete_seed','')).replace('\\','/')
    if not seed_rel or Path(seed_rel).is_absolute() or '..' in Path(seed_rel).parts:
        raise InputBlocked('Invalid or absent Matchete fermion source path')
    seed=root/seed_rel
    if not seed.is_file() or hash_file(seed)!=fmeta.get('source_matchete_seed_sha256'):
        raise InputBlocked('Saved Matchete F-boundary source is missing or SHA-mismatched: '+seed_rel)
    if model=='A_-4' and not seed_rel.startswith(
            'output/general_observable/fermion_first_hermitian_portal_v1/A_m4/'):
        raise InputBlocked('A(-4): source is not the corrected Hermitian portal seed')
    if model in ('B_-1','C_-1') and fmeta.get('mixed_scalar_mass_matrix_scale')!='MF':
        raise InputBlocked('B/C(-1): formal X/Y source was not constructed at common MF')
    basis=build_basis(model)
    nh=basis.ns-4
    raw=boundary['C_LLSS_formal']
    if raw.shape!=(3,3,2,2,nh,nh):raise InputBlocked('Wrong F-boundary real scalar geometry')
    c5, hard_origin,hard_evidence=_c5_hard(folder,opt,boundary,bmeta)
    # Formal-source scalar slots mapped by explicitly selected identity convention.
    c=embed_formal_llss(raw,basis,np.eye(nh),opt.gamma_factor) + embed_c5(c5,basis)
    if symmetry_residual(c)>max(1e-24,1e-10*np.max(np.abs(c))):
        raise InputBlocked('Full canonical Wilson symmetry mismatch')
    t=np.asarray(bg.arrays['mu_eft1_gev'],float)
    nstep=len(t)
    units=quartic_unit_tensors(model)
    y=np.empty((nstep,basis.nf,basis.nf,basis.ns),complex)
    lam=np.empty((nstep,)+(basis.ns,)*4,float)
    omitted={}
    for k in range(nstep):
        state={name:bg.arrays['eft1__'+name][k] for name in bg.manifest['beta_symbol_order_eft1']}
        y[k]=sm_yukawa_tensor(basis,state['yu'],state['yd'],state['ye'])
        lam[k],lost=assemble_quartic(units,state,reduced=opt.reduced_potential)
        for name,z in lost.items():
            item=omitted.setdefault(name,{'native_at_mf':None,'native_at_ms':None,
                                          'max_abs_over_saved_trajectory':0.,
                                          'imposed_value_in_tensor':_complex_json(0j)})
            if k==0:item['native_at_mf']=z
            if k==nstep-1:item['native_at_ms']=z
            item['max_abs_over_saved_trajectory']=max(item['max_abs_over_saved_trajectory'],
                                                        abs(complex(state[name].item())))
    msstate={name:bg.arrays['eft1__'+name][-1] for name in bg.manifest['beta_symbol_order_eft1']}
    adapter=_scalar_mass(model,msstate)
    # In our selected source=canonical=background real frame, C requires identity.
    R=np.eye(nh)
    mass=np.asarray(adapter.mass2_canonical_gev2,float)
    if mass.shape!=(nh,nh) or not np.allclose(mass,mass.T,atol=1e-9):
        raise InputBlocked('Scalar Hessian mismatch')
    mu=bg.arrays['mu_eft1_gev']; src=_source_ids(bmeta,fmeta,folder)
    out=root/'output/parallel_t3/rough_inputs'/opt.out_run_id
    a=out/'a'/tag(model);cb=out/'c'/tag(model)
    if not opt.overwrite and (a/'boundary.npz').exists():
        raise InputBlocked('Output already exists; use --overwrite to replace this rough run')
    # Store exact B native trajectories and history in separate names, no re-solving.
    native={name:bg.arrays['eft1__'+name] for name in bg.manifest['beta_symbol_order_eft1']}
    source={'mu_uv_gev':bg.arrays['mu_uv_gev'],
            'mu_eft1_gev':bg.arrays['mu_eft1_gev'],
            't_uv':bg.arrays['t_uv'],'t_eft1':bg.arrays['t_eft1']}
    for name in bg.manifest['beta_symbol_order_uv']:
        source['uv__'+name]=bg.arrays['uv__'+name]
    for name in bg.manifest['beta_symbol_order_eft1']:
        source['eft1__'+name]=bg.arrays['eft1__'+name]
    ssha=_save_npz(a/'saved_native_trajectory.npz',source)
    a_sha=_save_npz(a/'background.npz',{
        'mu_gev':t,'Y':y,'lambda4':lam,'gY':np.real(native['gY']),
        'g2':np.real(native['g2']),'g3':np.real(native['g3'])})
    b_sha=_save_npz(a/'boundary.npz',{
        'C_full':c,'C5_hard':c5,'C_LLSS_formal_muF':raw,
        'heavy_source_from_canonical':np.eye(nh)})
    # A interchange.load_boundary can read C_full ONLY when canonical certification
    # is claimed. Export the *formal* path for that loader; keep C_full as extra
    # for direct consumers, and mark it provisional rather than certified.
    # Remove C_full from the loader-bound file; retain full tensor in C_full_provisional.
    b_sha=_save_npz(a/'boundary.npz',{
        'C_full_provisional':c, 'C5_hard':c5,
        'C_LLSS_formal_muF':raw, 'heavy_source_from_canonical':np.eye(nh)})
    a_bg=_a_manifest(model,basis,src,folder/'background_manifest.json','background',opt,npz_sha256=a_sha,is_boundary=False)
    a_bd=_a_manifest(model,basis,src,folder/'fermion_boundary_manifest.json','boundary',opt,npz_sha256=b_sha,is_boundary=True,hard_origin=hard_origin)
    a_bd['gamma_cc_to_weyl_signed_factor']=float(opt.gamma_factor)
    a_bd['operator_basis']='psi2phi2_no_factorial'
    a_bd['canonical_provisional_tensor_npz_key']='C_full_provisional'
    a_bd['native_source_path']=str(fmeta['source_matchete_seed']).replace('\\','/')
    a_bd['source_sha256'][str(fmeta['source_matchete_seed']).replace('\\','/')]=fmeta['source_matchete_seed_sha256']
    a_bd['corrected_Aminus4_portal_evidence']=(model=='A_-4')
    _save_json(a/'background.json',a_bg)
    _save_json(a/'boundary.json',a_bd)
    _save_json(a/'assumptions.json',{
        'model':model,'run_id':opt.out_run_id,'original_saved_B_trajectories_untouched':True,
        'no_fermions_below_MF':True,'both_scalars_retained_to_MS':True,
        'full_45_Weyl_tensor_created':True,
        'GammaCC_to_Weyl_signed_factor':opt.gamma_factor,'factor_verified':False,
        'formal_scalar_index_map':'identity_selected_not_certified',
        'SM_Yukawa_Weyl_embedding':'explicit_provisional_convention',
        'scalar_quartic_frame':'RGBeta declared SU2 conditional CG',
        'reduced_potential':opt.reduced_potential,
        'omitted_native_nonzero_quartic_coordinates':omitted,
        'reduced_potential_trajectory_status':'projection_of_full_RGBeta_running_not_reintegrated_reduced_RGEs',
        'hard_C5':{'origin':hard_origin,'evidence':hard_evidence,'physical_zero_claim':False},
        'mass_basis_phase_and_native_scalar_map_certified':False,
        'model_mass_kind':adapter.kind,
        'source_B_sha256':src})
    # Workstream C: heavy-only Hessian; H included only in quartic tensor.
    c_sha=_save_npz(cb/'background.npz',{
        'mass_squared_gev2_ms':mass,'R_wilson_from_background':R,
        'quartic_real_full_ms':lam[-1],
        'ye':np.asarray(msstate['ye'],complex),'yu':np.asarray(msstate['yu'],complex),
        'yd':np.asarray(msstate['yd'],complex)})
    sm={key:_real(msstate[key],key) for key in ('gY','g2','g3','lambdaH')}
    cmeta={'format':C_FORMAT,'tensor_npz':'background.npz','tensor_npz_sha256':c_sha,
        'model':model,'mu_f_gev':MF,'mu_s_gev':MS,'scheme':'MSbar','units':'GeV',
        'matching_context_id':src['matching_context_id'],
        'matched_seed_id':src['matched_seed_id'],
        'lagrangian_source_id':src['lagrangian_source_id'],
        'quartic_potential_convention':Q_CONVENTION,
        'quartic_inventory_status':'full_tensor',
        'original_RGBeta_potential_fully_mapped':not bool(omitted),
        'reduced_potential_explicit_zeros':bool(omitted),
        'wilson_scalar_basis_id':model+':canonical_interleaved',
        'background_scalar_basis_id':model+':canonical_interleaved_provisional',
        'scalar_background_real_labels':list(basis.scalar_labels[4:]),
        'single_common_scalar_threshold':True,
        'scalar_mass_origin':'unbroken_electroweak','synthetic_fixture':False,
        'sm_couplings_at_ms':sm, 'quartic_channel_names':[],
        'scalar_operator_inventory_certified':False,
        'native_matchete_rgbeta_normalization_certified':False,
        'gauge_ward_certified':False,
        'omitted_native_quartic_coordinates':omitted,
        'scalar_source_coordinate_assumption':'provisional Matchete/RGBeta identity',
        'mass_hessian_source':'threshold.models.from_parameters plus actual B MS quadratic coordinates',
        'scalar_eigenvalues_squared_gev2':np.linalg.eigvalsh(mass).tolist(),
        'log_scalar_mass2_over_MS2':np.log(np.linalg.eigvalsh(mass)/MS**2).tolist(),
        'common_MS_not_individual_eigenmass':True,
        'retain_mass_dependent_matching_logs':True,
        'source_B_sha256':src,
        'A_boundary_manifest':'a/'+tag(model)+'/boundary.json'}
    _save_json(cb/'background.json',cmeta)
    return {'model':model,'slug':tag(model),
            'status':'written_provisional_A_C_inputs',
            'a_background':str((a/'background.json').relative_to(root)),
            'a_boundary':str((a/'boundary.json').relative_to(root)),
            'c_background':str((cb/'background.json').relative_to(root)),
            'native_uv_samples':int(len(bg.arrays['mu_uv_gev'])),
            'native_eft1_samples':nstep,
            'canonical_wilson_shape':list(c.shape),
            'quartic_shape':list(lam.shape),
            'omitted_nonzero_running_quartic_names':sorted(n for n,item in omitted.items()
                                if item['max_abs_over_saved_trajectory']>1e-15),
            'scalar_mass_eigenvalues_squared_gev2':np.linalg.eigvalsh(mass).tolist(),
            'source_ids':src}


def run_batch(models:list[str],opt:Options)->dict:
    root=Path(opt.root)
    if not (root/'validation/rge/background/contracts.py').exists():
        raise InputBlocked('Run from the actual repository root, with Workstream B installed')
    output=root/'output/parallel_t3/rough_inputs'/opt.out_run_id
    results={}
    for model in models:
        try:
            results[model]=build_model(model,opt)
            print(f'{model}: A/C rough inputs written')
        except (ValueError,KeyError,TypeError,FileNotFoundError,OSError,RuntimeError) as e:
            results[model]={'model':model,'status':'blocked','blocker':type(e).__name__+': '+str(e)}
            print(f'{model}: BLOCKED: {e}')
    summary={'schema':'t3-parallel-rough-stream1-summary-v1',
        'run_id':opt.out_run_id,'B_run_id':opt.B_run_id,
        'MF_gev':MF,'MS_gev':MS,
        'requested_models':models,
        'count_written':sum(v['status']=='written_provisional_A_C_inputs' for v in results.values()),
        'count_blocked':sum(v['status']=='blocked' for v in results.values()),
        'models':results,
        'physical_normalization_certified':False,
        'extra_fermion_matching_performed':False,
        'Wilson_ODE_performed':False,'scalar_matching_performed':False,
        'EFT_order':'UV -> integrate out ALL fermions at MF -> retain BOTH scalars -> integrate out BOTH at MS -> SMEFT',
        'explicit_reduced_potential':opt.reduced_potential,
        'GammaCC_factor_benchmark':opt.gamma_factor}
    _save_json(output/'summary.json',summary)
    return summary
