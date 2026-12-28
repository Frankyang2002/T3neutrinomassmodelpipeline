"""Independent validation calculations: finite pole witness.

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
import re
from typing import Mapping as native_finite_batch4_Mapping
import numpy as np
from collections.abc import Mapping as native_pole_closure_batch7_Mapping
from collections.abc import Sequence
from math import isfinite
from typing import Any

# native_finite_batch4 reference
MF=100_000.0
LOOP=1/(16*math.pi**2)
TRIOS=Path('output/general_observable/lo_certification_spinor/pole_log_e515d82d118284ba_bridge01')
V3=Path('output/parallel_t3/wilson/additional_quartic_dictionary_conditional_v3.json')
B_RUN=Path('output/parallel_t3/background/B_all16_qualitative_v1')
MIXED={'B_-1','C_-1'}
EXPECTED_PL={'A_-4':1,'A_-2':2,'A_+0':2,'B_-3':1,'B_-1':34,'B_+1':1,
             'C_-3':1,'C_-1':34,'C_+1':1,'D_-2':2,'D_+0':2,'D_+2':1,
             'E_-4':1,'E_-2':2,'E_+0':2,'E_+2':1}
SOURCE_FORMAT='t3-f-first-source-resolved-pole-log-bridge-v1'
MAPPING_FORMAT='t3-parallel-a-extra-quartic-polynomial-dictionary-conditional-v3'
NATIVE_SCHEMA='t3-all16-native-pole-dropped-finite-candidate-batch4-v1'
_SOURCE=re.compile(r'^([+-])\s+\((.*?)hbar\*(.*)\)/(\(.*\)|Coupling\[MF.*\])$', re.DOTALL)
_COUPLING=re.compile(r'(?P<bar>Bar\[)?Coupling\[(?P<name>[a-zA-Z][a-zA-Z0-9]*),')
_YUK={'y1','y2','y1Conj','y2Conj'}
_MIX=re.compile(r'^T3MEU([12])([12])$')
_EXTRA=re.compile(r'^lambdaT3ExtraQ\d+I\d+$')


def digest(path:Path)->str:
    return sha256(Path(path).read_bytes()).hexdigest()


def read_json(path:Path)->dict:
    obj=json.loads(Path(path).read_text(encoding='utf-8-sig'))
    if not isinstance(obj,dict):raise ValueError('Expected object: '+str(path))
    return obj


def native_finite_batch4_relative(x:np.ndarray,y:np.ndarray)->float:
    return float(np.linalg.norm(np.asarray(x)-np.asarray(y))/max(np.linalg.norm(y),1e-100))


def _balanced_close(text:str,opening:int)->int:
    """Find closing ] for one nested Matchete head (no eval/exec)."""
    depth=0
    for i in range(opening,len(text)):
        if text[i]=='[':depth+=1
        elif text[i]==']':
            depth-=1
            if depth==0:return i
    raise ValueError('Unbalanced native Matchete coupling head')


def parse_scalar_number(s:str)->float:
    """Only exact numeric syntax present in the tracked Laurent kernels."""
    v=s.strip().rstrip('*')
    if not v:return 1.0
    pieces=v.split('*')
    out=1.0
    for part in pieces:
        if re.fullmatch(r'\d+(?:/\d+)?',part):
            a,*b=part.split('/')
            y=float(a)/(float(b[0]) if b else 1.0)
        elif re.fullmatch(r'Sqrt\[\d+(?:/\d+)?\]',part):
            y=math.sqrt(parse_scalar_number(part[5:-1]))
        else:raise ValueError('Unsupported native scalar prefactor: '+repr(part))
        out*=y
    if not math.isfinite(out) or out<=0:raise ValueError('Invalid source prefactor')
    return out


@dataclass(frozen=True)
class ParsedKernel:
    overall:float
    yukawas:tuple[tuple[str,bool],...]
    scalars:tuple[tuple[str,bool,int],...]
    source:str


def parse_native_kernel(s:str)->ParsedKernel:
    """Narrow lossless evaluator for the *actual* 88 PL finite kernels.

    Source H/L/epsilon/spinor structures are checked as a unique invariant,
    NOT silently parsed into a different operator. Only scalar prefactors,
    coupling monomials, and flavour labels enter the numerical evaluation.
    """
    if not isinstance(s,str):raise ValueError('Kernel must be InputForm text')
    m=_SOURCE.fullmatch(s.strip())
    if not m:raise ValueError('Unexpected native finite kernel syntax')
    sign, pref, body, den=m.groups()
    if not body.endswith(']') or 'DiracProduct[GammaCC, Proj[-1]]' not in body:
        raise ValueError('Not the native PL GammaCC Weinberg structure')
    if body.count('Field[H, Scalar,')!=2 or body.count('Field[l, Fermion,')!=2:
        raise ValueError('Not exactly two Higgs and two lepton fields')
    if body.count('CG[Bar[eps[SU2L]]')!=2 or 'CG[eps[SU2L]' in body:
        raise ValueError('Noncanonical native PL epsilon invariant')
    if body.count('hbar') or 'Log[' in body or 'ϵ' in body or 'ε' in body:
        raise ValueError('Kernel was not separated into constant/pole/log')
    # Exactly one heavy MF denominator with optional native numerical factor.
    if den.startswith('(') and den.endswith(')'):den=den[1:-1]
    md=re.fullmatch(r'(?:(Sqrt\[3\]|3)\*)?Coupling\[MF, (?:\{\}|\{Index\[d\$\$1, NFlavor\]\}), 0\]',den)
    if not md:raise ValueError('Unexpected heavy mass factor or index in native kernel')
    normal=parse_scalar_number(pref)/parse_scalar_number(md.group(1) or '')
    if sign=='-':normal=-normal
    result=[]
    spans=[]
    for x in _COUPLING.finditer(body):
        opening=body.index('[',x.start()+len(x.group('bar') or ''))
        last=_balanced_close(body,opening)
        barred=bool(x.group('bar'))
        end=last+1
        if barred:
            if end>=len(body) or body[end]!=']':raise ValueError('Unbalanced Bar[Coupling]')
            end+=1
        power_match=re.match(r'\^(\d+)',body[end:])
        power=int(power_match.group(1)) if power_match else 1
        if not 1<=power<=8:raise ValueError('Unsupported coupling multiplicity')
        end+=len(power_match.group(0)) if power_match else 0
        name=x.group('name')
        if name in _YUK:
            actual=body[opening+1:last]
            required=re.fullmatch(
                r'\w+, \{Index\[d\$\$([12]), Flavor\], Index\[d\$\$1, NFlavor\]\}, 0',
                actual)
            if required is None:
                raise ValueError('Unexpected Yukawa source heavy/external flavour indices')
        if name not in _YUK and name!='lambdaT3' and not _EXTRA.fullmatch(name) and not _MIX.fullmatch(name):
            raise ValueError('Unmapped native coupling '+name)
        result.append((name,barred,power))
        spans.append((x.start(),end))
    if not spans or any(b>c for (_,b),(c,_) in zip(spans,spans[1:])):
        raise ValueError('Overlapping or missing native couplings')
    # Enforce a fixed source polynomial grammar: only the other recognized
    # factor heads remain. Unsupported extra numerators must not be dropped.
    rest=body
    for start,end in reversed(spans):rest=rest[:start]+rest[end:]
    atoms=[part for part in rest.split('*') if part.strip()]
    if len(atoms)!=5:
        raise ValueError('Unexpected native numerator factor inventory: '+str(len(atoms)))
    if sum(x.startswith('CG[Bar[eps[SU2L]]') for x in atoms)!=2 or \
       sum(x.startswith('Field[H, Scalar,') for x in atoms)!=2 or \
       sum(x.startswith('NCM[Transp[Field[l, Fermion,') for x in atoms)!=1:
        raise ValueError('Unknown native external tensor/CG factor')
    for atom in atoms:
        if atom.startswith('CG[') and not re.fullmatch(
           r'CG\[Bar\[eps\[SU2L\]\], \{Bar\[Index\[d\$\$\d+, SU2L\[fund\]\]\], Bar\[Index\[d\$\$\d+, SU2L\[fund\]\]\]\}\]',atom):
            raise ValueError('Unexpected native epsilon CG')
        if atom.startswith('Field[') and not re.fullmatch(
           r'Field\[H, Scalar, \{Index\[d\$\$\d+, SU2L\[fund\]\]\}, \{\}\]',atom):
            raise ValueError('Unexpected native Higgs field factor')
        if atom.startswith('NCM['):
            if not atom.endswith(']') or atom.count('Field[l, Fermion,')!=2 or \
               atom.count('DiracProduct[GammaCC, Proj[-1]]')!=1 or \
               not atom.startswith('NCM[Transp[Field[l, Fermion,'):
                raise ValueError('Unexpected native PL fermion/spinor structure')
    yuk=[];scalar=[]
    for name,barred,power in result:
        if name in _YUK:
            yuk.extend([(name,barred)]*power)
        else:scalar.append((name,barred,power))
    if len(yuk)!=2 or len([x for x in scalar if x[0].startswith('lambda')])!=1:
        raise ValueError('Source must have precisely two Yukawas and one quartic')
    return ParsedKernel(normal,tuple(yuk),tuple(scalar),s)


def matchete_quartics(entry:native_finite_batch4_Mapping, native_state:native_finite_batch4_Mapping[str,np.ndarray])->tuple[dict,dict]:
    """Read full V3 conditional linear map r=A m and solve it, no zipped aliases."""
    mats=list(entry.get('matchete_symbols',[]));rgbs=list(entry.get('rgbeta_symbols',[]))
    if len(mats)!=len(set(mats)) or len(rgbs)!=len(set(rgbs)):
        raise ValueError('Duplicated quartic dictionary symbols')
    if not mats:return {},{'mapped_extra_count':0,'matrix_condition':None}
    raw=entry['map_rgbeta_from_matchete']
    A=np.asarray(raw['real'],float)+1j*np.asarray(raw['imag'],float)
    if A.shape!=(len(rgbs),len(mats)) or len(rgbs)!=len(mats):
        raise ValueError('V3 conditional quartic dictionary not square')
    if any(x not in native_state for x in rgbs):
        raise ValueError('Running RGBeta lacks extra native quartic coordinate: '+str(sorted(set(rgbs)-set(native_state))))
    rhs=np.asarray([complex(np.asarray(native_state[x]).item()) for x in rgbs])
    if not np.isfinite(rhs).all():raise ValueError('Nonfinite native quartic input')
    cond=float(np.linalg.cond(A))
    if not math.isfinite(cond) or cond>1e10:raise ValueError('Singular conditional quartic map')
    m=np.linalg.solve(A,rhs)
    if native_finite_batch4_relative(A@m,rhs)>1e-9:raise ValueError('Conditional Matchete/RGBeta quartic reconstruction failure')
    return dict(zip(mats,m)),{'mapped_extra_count':len(mats),'matrix_condition':cond,
        'basis':'V3 source-conditioned polynomial mapping; physical coupling normalization not independently fixed'}


def evaluate_kernels(kernels:list[ParsedKernel], masses:np.ndarray,
                     yukawas:native_finite_batch4_Mapping[str,np.ndarray],quartics:native_finite_batch4_Mapping[str,complex],
                     mixing_U:np.ndarray|None, *,mu_f:float=MF,
                     native_spinor_factor:float=1.0) -> tuple[np.ndarray,np.ndarray,list[dict]]:
    """Return [all-kernel,flavour], [kernel,heavy-index,flavour], audit rows.

    Multiplying by native_spinor_factor explicitly selects an UNVERIFIED
    GammaCC-to-canonical-Weyl overall factor; default 1 reproduces the
    existing conditional convention, not an independent amplitude derivation.
    """
    mf=np.asarray(masses,float)
    if mf.shape!=(3,) or not np.isfinite(mf).all() or np.any(mf<=0):
        raise ValueError('Need three positive same-scale heavy eigenmasses')
    if mu_f<=0 or not np.isfinite(native_spinor_factor):
        raise ValueError('Invalid matching scale or declared spinor factor')
    U=None if mixing_U is None else np.asarray(mixing_U,complex)
    if U is not None and (U.shape!=(2,2) or not np.allclose(U.conj().T@U,np.eye(2),atol=1e-9)):
        raise ValueError('Invalid source native X/Y U matrix')
    per=np.zeros((len(kernels),3,3,3),complex)
    rows=[]
    for n,kernel in enumerate(kernels):
        scalar=complex(kernel.overall)
        channel=[]
        for name,barred,power in kernel.scalars:
            if name.startswith('lambda'):
                if name not in quartics:raise ValueError('Unmapped named quartic '+name)
                val=complex(quartics[name])
                channel.append(name)
            else:
                match=_MIX.fullmatch(name)
                if match is None or U is None:raise ValueError('Native mixing spurion not available: '+name)
                val=complex(U[int(match[1])-1,int(match[2])-1])
            if barred:val=val.conjugate()
            scalar*=val**power
        y=[]
        for name,barred in kernel.yukawas:
            if name not in yukawas:raise ValueError('Missing heavy-basis Yukawa '+name)
            value=np.asarray(yukawas[name],complex)
            if value.shape!=(3,3) or not np.isfinite(value).all():
                raise ValueError('Invalid heavy-basis Yukawa '+name)
            y.append(value.conj() if barred else value)
        for mass_index,heavy_mass in enumerate(mf):
            pref=native_spinor_factor*LOOP*scalar/float(heavy_mass)
            pref*=1+math.log(float(mu_f)**2/float(heavy_mass)**2)
            w=pref*np.outer(y[0][:,mass_index],y[1][:,mass_index])
            per[n,mass_index]=(w+w.T)/2
        rows.append({'source_kernel_sha256':sha256(kernel.source.encode()).hexdigest(),
                     'yukawa_pair':[[name,bool(bar)] for name,bar in kernel.yukawas],
                     'native_quartic':channel[0],
                     'native_scalar_prefactor_re':float(scalar.real),
                     'native_scalar_prefactor_im':float(scalar.imag),
                     'by_fermion_norm':[float(np.linalg.norm(x)) for x in per[n]]})
    total=per.sum(axis=(0,1))
    if not np.isfinite(total).all() or not np.allclose(total,total.T,rtol=1e-10,atol=1e-25):
        raise ValueError('Nonfinite or nonsymmetric native finite C5')
    return total,per,rows


def native_all16_boundary(project:Path,model:str,*,native_spinor_factor:float=1.0)->tuple[np.ndarray,np.ndarray,dict]:
    """Evaluate one model with actual SHA-validated local B, V3 and Laurent sources."""
    from validation.matching.background.api import Background,load_formal_boundary
    from validation.matching.background.contracts import tag
    from validation.rge.wilson.fermion_hard_triangle_batch1 import _uv_at_mf,complex_matrix
    from Numerical.sources.NativeCoefficients import prepare_heavy_flavour

    root=Path(project).resolve()
    if model not in EXPECTED_PL:raise ValueError('Model outside all-16 set')
    slug=tag(model)
    trios_path=root/TRIOS/slug/'trios.json'
    source=read_json(trios_path)
    if (source.get('format')!=SOURCE_FORMAT or source.get('model')!=model or
            source.get('PL_groups')!=EXPECTED_PL[model] or
            source.get('PR_groups')!=EXPECTED_PL[model] or
            source.get('exact_kernel_groups')!=2*EXPECTED_PL[model] or
            source.get('raw_pole_residue_equals_finite_constant_equals_log_coefficient') is not True or
            source.get('EFT1_soft_subtraction_performed') is not False or
            source.get('counterterm_subtraction_performed') is not False or
            source.get('physical_MSbar_hard_coefficient') is not None or
            source.get('master_Weyl_phase') is not None):
        raise ValueError('Unexpected native one-loop source or physical-completion claim')
    all_records=source.get('records',[])
    pl=[x for x in all_records if x.get('chirality')=='PL']
    pr=[x for x in all_records if x.get('chirality')=='PR']
    if len(pl)!=EXPECTED_PL[model] or len(pr)!=len(pl):
        raise ValueError('All source PL/PR Laurent groups required')
    seen=set();kernels=[]
    for row in all_records:
        k=row.get('kernel_inputform','')
        if (row.get('kernel_sha256')!=sha256(k.encode()).hexdigest() or
                row.get('coefficient_factor')!='1 + 1/ϵ + Log[μbar2/MF^2]' or
                row.get('pole_residue_equals_constant_kernel') is not True or
                row.get('log_scale_coefficient_equals_pole_residue') is not True):
            raise ValueError('Changed native Laurent triplet source')
        ids=row.get('source_indices',{})
        if set(ids)!={'constant','pole','scale_log'} or any(not isinstance(i,int) or i in seen for i in ids.values()):
            raise ValueError('Incomplete native Laurent term indices')
        seen.update(ids.values())
        if row['chirality']=='PL':kernels.append(parse_native_kernel(k))
    dictpath=root/V3
    v3=read_json(dictpath)
    if v3.get('format')!=MAPPING_FORMAT or v3.get('model_count')!=16 or v3.get('n_failed_models')!=0:
        raise ValueError('V3 conditional Matchete quartic dictionary changed')
    entry=v3['models'][model]
    base=root/B_RUN/slug
    bg=Background.load(base)
    formal,fmeta=load_formal_boundary(base)
    if (fmeta.get('model')!=model or bg.manifest.get('model')!=model or
            fmeta.get('active_BSM_fields_below_MF')!=['S1','S2'] or
            fmeta.get('all_three_heavy_fermions_decoupled_at_single_MF') is not True):
        raise ValueError('B manifest/model/common heavy fermion threshold mismatch')
    if bg.manifest['input_scales_gev']['F']!=MF:
        raise ValueError('B UV and EFT1 trajectories use different MF')
    native_state={k:np.asarray(bg.arrays['eft1__'+k][0]) for k in bg.manifest['beta_symbol_order_eft1']}
    extra,mapaudit=matchete_quartics(entry,native_state)
    quartics={'lambdaT3':complex(np.asarray(native_state['lambdaT3']).item()),**extra}
    used={x[0] for k in kernels for x in k.scalars if x[0].startswith('lambda')}
    if not used<=set(quartics):raise ValueError('Source requires missing quartics: '+repr(used-set(quartics)))
    need={name for kernel in kernels for name,_ in kernel.yukawas}|{'y1','y2'}
    uv=_uv_at_mf(bg,model)
    masses,ys,heavy_audit=prepare_heavy_flavour(uv,need)
    saved_masses=np.asarray(formal['heavy_mass_eigenvalues_gev'],float)
    if not np.allclose(masses,saved_masses,rtol=2e-8,atol=5e-5):
        raise ValueError('Native one-loop source evolved heavy mass eigenbasis does not match B F-tree')
    mixed=None
    if model in MIXED:
        meta=fmeta.get('mixed_native_diagnostics',{})
        if 'mixing_U_muS' not in meta:raise ValueError('Missing original B/C MF mixed source U')
        mixed=complex_matrix(meta['mixing_U_muS'])
    c5,per,records=evaluate_kernels(kernels,masses,ys,quartics,mixed,
                                    native_spinor_factor=native_spinor_factor)
    channels={}
    for i,row in enumerate(records):
        name=row['native_quartic']
        channels[name]=channels.get(name,np.zeros((3,3),complex))+per[i].sum(axis=0)
    if native_finite_batch4_relative(sum(channels.values(),np.zeros((3,3),complex)),c5)>1e-11:
        raise ValueError('Native quartic C5 channels do not close')
    data={
        'schema':NATIVE_SCHEMA,'model':model,
        'native_pole_drop_is_physical_MSbar_subtraction':False,
        'EFT1_soft_subtraction_performed':False,'counterterm_subtraction_performed':False,
        'native_gamma_cc_to_master_Weyl_signed_factor':float(native_spinor_factor),
        'native_gamma_cc_factor_independently_certified':False,
        'benchmark_hbar':LOOP,'matching_scale_gev':MF,
        'operator_inputform_factor':'1 + 1/epsilon + Log[mubar2/Mk2]',
        'numerical_FORMAL_pole_dropped_factor':'1 + Log[MF2/Mk2]',
        'one_common_MF_all_fermions_out':True,'both_scalars_retained_at_MF':True,
        'native_PL_kernel_count':len(kernels),'native_PR_excluded_count':len(pr),
        'native_quartic_channels':{name:{'real':a.real.tolist(), 'imag':a.imag.tolist(),
                         'norm':float(np.linalg.norm(a))} for name,a in channels.items()},
        'kernel_records':records,
        'source_sha256':{'native_trios':digest(trios_path),'conditional_v3':digest(dictpath),
                         'B_background_npz':digest(base/'background.npz'),
                         'B_fermion_boundary_manifest':digest(base/'fermion_boundary_manifest.json')},
        'heavy_eigenmasses_gev':np.asarray(masses,float).tolist(),
        'heavy_flavour_basis_diagnostics':str(heavy_audit),
        'extra_quartic_map':mapaudit,
        'RGBeta_native_to_Matchete_quartic_coefficients_PHYSICAL_mapping_certified':False,
        'actual_UV_hard_subtraction_certified':False,
        'full_one_loop_matching_complete':False,
        'physics_status':'conditional_native_finite_source_scenario_only'}
    return c5,per,data

# native_pole_closure_batch7 reference
SCHEMA = "t3-native-source-pole-closure-batch7-v1"
STATUS = "NUMERICAL_SOURCE_RESOLVED_COUNTERTERM_AND_POLE_AUDIT_CONDITIONAL"
MODELS = (
    'A_-4', 'A_-2', 'A_+0', 'B_-3', 'B_-1', 'B_+1',
    'C_-3', 'C_-1', 'C_+1', 'D_-2', 'D_+0', 'D_+2',
    'E_-4', 'E_-2', 'E_+0', 'E_+2',
)
COMPLETE_MATCHING_GATES = (
    "native_expression_proven_bare_UV_1PI",
    "native_UV_counterterms_explicit",
    "complete_hard_topology_inventory",
    "signed_GammaCC_Weyl_normalisation_verified",
    "UV_minus_EFT1_soft_matching_verified",
    "all_scalar_threshold_matching_complete",
)


def _matrix(x: Any, label: str) -> np.ndarray:
    a = np.asarray(x, dtype=np.complex128)
    if a.shape != (3, 3) or not np.isfinite(a).all():
        raise ValueError(f"{label}: expected finite complex 3x3")
    return a


def native_pole_closure_batch7_relative(a: Any, b: Any) -> float:
    x, y = np.asarray(a), np.asarray(b)
    if x.shape != y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("Cannot compute relative norm for different/nonfinite tensors")
    return float(np.linalg.norm(x - y) / max(float(np.linalg.norm(y)), 1e-100))


def symmetry_split(x: Any, label: str = "matrix") -> dict[str, Any]:
    """Keep complex transpose, NEVER Hermitian conjugation for Majorana C5."""
    a = _matrix(x, label)
    s = (a + a.T) / 2
    antisym = (a - a.T) / 2
    return {
        "raw": a, "symmetric": s, "antisymmetric": antisym,
        "raw_norm": float(np.linalg.norm(a)),
        "symmetric_norm": float(np.linalg.norm(s)),
        "antisymmetric_norm": float(np.linalg.norm(antisym)),
        "antisymmetric_fraction": float(np.linalg.norm(antisym) /
                                        max(float(np.linalg.norm(a)), 1e-100)),
        "transpose_residual": native_pole_closure_batch7_relative(a, a.T),
    }


def physical_total(x: Any, label: str, tolerance: float = 1e-9) -> np.ndarray:
    """Only total Wilson coefficients or certified physical tensors use this gate."""
    if not isfinite(tolerance) or tolerance <= 0:
        raise ValueError("Invalid physical symmetry tolerance")
    part = symmetry_split(x, label)
    if part["transpose_residual"] > tolerance:
        raise ValueError(f"{label}: physical C5 violates flavour symmetry, "
                         f"relative={part['transpose_residual']:.6g}")
    return part["symmetric"]


def matrix_record(x: Any, label: str, *, physical: bool = False) -> dict[str, Any]:
    """JSON-ready exact raw matrix, and a NON-DESTRUCTIVE symmetry diagnostic.

    For a source summand with nonzero antisymmetry there is deliberately no
    mass interpretation and no symmetrisation. The raw matrix is unchanged.
    """
    p = symmetry_split(x, label)
    if physical:
        physical_total(x, label)
    a = p["raw"]
    return {
        "real": a.real.tolist(), "imag": a.imag.tolist(),
        "frobenius_GeV_inverse": p["raw_norm"],
        "symmetric_norm": p["symmetric_norm"],
        "antisymmetric_norm": p["antisymmetric_norm"],
        "transpose_residual": p["transpose_residual"],
        "antisymmetric_fraction": p["antisymmetric_fraction"],
        "physical_total_validation_applied": bool(physical),
    }


def _source_stack(arr: Any, names: Sequence[str], label: str) -> np.ndarray:
    x = np.asarray(arr, dtype=complex)
    if x.ndim != 3 or x.shape[1:] != (3, 3) or not len(names) == len(x):
        raise ValueError(f"{label}: require one finite complex 3x3 per source")
    if not np.isfinite(x).all() or not names or len(set(names)) != len(names):
        raise ValueError(f"{label}: invalid finite source tensor/name inventory")
    if any(not isinstance(n, str) or not n for n in names):
        raise ValueError(f"{label}: source names must be nonempty strings")
    return x


def source_cancellation_ledger(source_matrices: Any, names: Sequence[str],
                               expected_total: Any,
                               *, label: str, tolerance: float = 1e-9) -> dict[str, Any]:
    """Check complete source summation, preserving antisymmetric cancellation.

    A per-source antisymmetric contribution is NOT an independently physical
    Wilson coefficient. If their sum is symmetric they can cancel; if their
    sum is not symmetric the aggregate remains blocked.
    """
    arrays = _source_stack(source_matrices, names, label)
    expected = physical_total(expected_total, f"{label} expected total", tolerance)
    summed_raw = arrays.sum(axis=0)
    rel = native_pole_closure_batch7_relative(summed_raw, expected)
    if rel > tolerance:
        raise ValueError(f"{label}: source sum fails total reassembly {rel:.6g}")
    combined = physical_total(summed_raw, f"{label} source sum", tolerance)
    anti_sources = np.asarray([symmetry_split(m)["antisymmetric"] for m in arrays])
    total_source_antisym_norm = float(np.sum(np.linalg.norm(anti_sources, axis=(1, 2))))
    residual_anti_norm = float(np.linalg.norm(anti_sources.sum(axis=0)))
    return {
        "source_count": len(names),
        "source_names": list(names),
        "per_source": {name: matrix_record(value, name) for name, value in zip(names, arrays)},
        "total": matrix_record(combined, label + " total", physical=True),
        "reassembly_residual": rel,
        "sum_abs_antisymmetric_norm": total_source_antisym_norm,
        "net_antisymmetric_norm": residual_anti_norm,
        "antisymmetric_cancellation_fraction": (
            float(1 - residual_anti_norm / total_source_antisym_norm)
            if total_source_antisym_norm > 0 else 1.0),
        "source_matrices_preserved_unsymmetrised": True,
    }


def source_by_native_label(kernels: Any, labels: Sequence[str]) -> dict[str, np.ndarray]:
    """Retain *raw* native quartic grouping before any flavour symmetry gate.

    Native input geometry is [Matchete kernel, 3 heavy F, 3, 3]. A native
    source may not be separately symmetric, while the sum must be.
    """
    z = np.asarray(kernels, complex)
    if z.ndim != 4 or z.shape[1:] != (3, 3, 3) or len(labels) != len(z):
        raise ValueError("Native Matchete source tensor/label mismatch")
    if not np.isfinite(z).all() or not labels:
        raise ValueError("Nonfinite/empty native source tensor")
    grouped: dict[str, np.ndarray] = {}
    for label, piece in zip(labels, z):
        if not isinstance(label, str) or not label.startswith("lambda"):
            raise ValueError("Native quartic label absent")
        if label not in grouped:
            grouped[label] = np.zeros((3, 3), complex)
        grouped[label] += piece.sum(axis=0)
    total = z.sum(axis=(0, 1))
    if native_pole_closure_batch7_relative(sum(grouped.values(), np.zeros((3, 3), complex)), total) > 1e-10:
        raise ValueError("Native labelled source aggregation failed")
    return grouped


def linear_coefficient_diagnostic(reference: Any, candidate: Any) -> dict[str, Any]:
    """Complex least-squares scalar mapping, DIAGNOSTIC ONLY.

    Even a tiny residual is not a derivation of a spinor/Matchete convention;
    fitted coefficients MUST NOT feed the matching or neutrino mass.
    """
    x = _matrix(reference, "reference")
    y = _matrix(candidate, "candidate")
    norm_sq = float(np.vdot(x, x).real)
    if norm_sq <= 1e-200:
        return {"fit_defined": False, "coefficient_real": None,
                "coefficient_imag": None, "postfit_residual_relative": None,
                "fit_used_in_physics": False}
    z = np.vdot(x, y) / norm_sq
    fitted = z * x
    return {"fit_defined": True, "coefficient_real": float(z.real),
            "coefficient_imag": float(z.imag),
            "postfit_residual_relative": native_pole_closure_batch7_relative(y, fitted),
            "candidate_minus_reference_relative": native_pole_closure_batch7_relative(y, x),
            "fit_used_in_physics": False}


def native_pole_evidence(*, native: Any, eft1_ct: Any,
                         candidate_adm: Any,
                         candidate_scalar_adm: Any) -> dict[str, Any]:
    """Quantify, never artificially cancel, all known pole mismatches.

    Matchete MatchedEFT PL expressions have NOT been shown to represent the
    bare UV 1PI amplitude. Thus differences here are comparison diagnostics,
    NOT a sum of renormalized UV + EFT1 counterterms.
    """
    n = physical_total(native, "total native Laurent pole")
    c = physical_total(eft1_ct, "EFT1 scalar bubble CT")
    adm = physical_total(candidate_adm, "seven-channel EFT1 ADM CT")
    scalar = physical_total(candidate_scalar_adm, "EFT1 scalar-pair ADM CT")
    return {
        "native_pole": matrix_record(n, "native pole", physical=True),
        "EFT1_scalar_bubble_CT": matrix_record(c, "EFT1 scalar CT", physical=True),
        "native_minus_EFT1_scalar_CT": matrix_record(n - c, "native - EFT1 scalar CT", physical=True),
        "candidate_EFT1_seven_channel_CT": matrix_record(adm, "EFT1 candidate ADM", physical=True),
        "native_minus_candidate_ADM": matrix_record(n - adm, "native - candidate ADM", physical=True),
        "native_vs_scalar_CT_relative": native_pole_closure_batch7_relative(n, c),
        "native_vs_full_EFT1_ADM_relative": native_pole_closure_batch7_relative(n, adm),
        "explicit_scalar_CT_vs_candidate_scalar_ADM_relative": native_pole_closure_batch7_relative(c, scalar),
        "formal_normalisation_fit_native_vs_scalar_CT": linear_coefficient_diagnostic(c, n),
        "formal_normalisation_fit_native_vs_full_ADM": linear_coefficient_diagnostic(adm, n),
        "native_is_proven_bare_UV_amplitude": False,
        "native_UV_counterterms_calculated": False,
        "UV_pole_cancellation_verified": False,
        "counterterm_fitted_to_cancel_native": False,
    }


def scalar_integral_checks(*, explicit_ct: Any,
                           batch5_soft_pole: Any,
                           b0_scale_ct: Any,
                           atol_relative: float = 1e-8) -> dict[str, Any]:
    c = physical_total(explicit_ct, "explicit scalar CT")
    neg_soft = physical_total(-_matrix(batch5_soft_pole, "soft bare pole"), "negative soft pole")
    slope = physical_total(b0_scale_ct, "finite B0 scale slope")
    r1 = native_pole_closure_batch7_relative(c, neg_soft)
    r2 = native_pole_closure_batch7_relative(c, slope)
    if max(r1, r2) > atol_relative:
        raise ValueError(f"Explicit scalar CT disagrees with B0 or saved soft pole: {r1}, {r2}")
    return {"CT_vs_negative_soft_pole_relative": r1,
            "CT_vs_B0_scale_slope_relative": r2,
            "EFT1_scalar_bubble_self_pole_cancelled": True,
            "complete_UV_pole_cancelled": False}


def certify_matching(evidence: native_pole_closure_batch7_Mapping[str, bool] | None = None) -> dict[str, Any]:
    """Fail closed: no batch is allowed to imply external UV validation."""
    evidence = dict(evidence or {})
    extra = set(evidence) - set(COMPLETE_MATCHING_GATES)
    if extra:
        raise ValueError(f"Unknown certification gate(s): {sorted(extra)}")
    gates = {name: bool(evidence.get(name, False)) for name in COMPLETE_MATCHING_GATES}
    return {"gates": gates, "complete_matching_claim_allowed": all(gates.values()),
            "missing_gates": [name for name, ok in gates.items() if not ok],
            "no_synthetic_UV_counterterm": True}
