"""Strict Chat-1 -> simultaneous scalar matcher NPZ+JSON adapter.

This layer deliberately does not guess a Matchete CG normalization, infer a
quartic from its coupling name, or turn a scalar mixing angle into a tensor.
Chat 1 supplies the explicit canonical real-component tensors, with all
independent SU(2) contractions already included.
"""
from __future__ import annotations
import sys as _v59_sys

import math
from validation.matching.scalar.joint_scalar_source import b0bar
from validation.matching.scalar.joint_scalar_source import weinberg_tensor
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np

from validation.matching.scalar.joint_scalar_source import check_tensors
from validation.matching.scalar.joint_scalar_source import EigenBasis

CLASS_DIMS = {"A":(1,3,2),"B":(2,2,1),"C":(2,2,3),
              "D":(3,1,2),"E":(3,3,2)}
MODEL_ALPHAS = {"A":(-4,-2,0),"B":(-3,-1,1),
                "C":(-3,-1,1),"D":(-2,0,2),"E":(-4,-2,0,2)}
ALL_MODELS = tuple(f"{letter}_{alpha:+d}" if alpha>=0 else f"{letter}_{alpha}"
                   for letter, nums in MODEL_ALPHAS.items() for alpha in nums)
SELF_SPLIT = {"A_+0","A_-2","D_+0","D_-2","E_+0","E_-2"}
MIXED = {"B_-1","C_-1"}
SCHEMA_VERSION = 1
CONVENTION = "T3_REAL_LLSS_HHSS_WEINBERG_v1"


def normalize_model(model: str) -> str:
    """Map A_p0/A_m2, T3-A, T3_dS..., A_0 and A_-2 to A_+0/A_-2."""
    model = model.strip().replace("T3-", "")
    if model.startswith("T3_") and "_alpha_" in model:
        import re
        m = re.fullmatch(r"T3_dS1_(\d+)_dS2_(\d+)_dF_(\d+)_alpha_([mp]\d+)", model)
        if m:
            dims = tuple(int(x) for x in m.groups()[:3]);
            letter = next((key for key,val in CLASS_DIMS.items() if val==dims), None)
            if letter is None: raise ValueError("Unsupported model representation")
            model = letter+"_"+m.group(4)
    import re
    m = re.fullmatch(r"([A-E])_([mp]\d+|[+-]?\d+)", model)
    if not m: raise ValueError(f"Unknown T3 model {model!r}")
    x = m.group(2)
    a = (-int(x[1:]) if x.startswith("m") else int(x[1:]) if x.startswith("p") else int(x))
    label = f"{m.group(1)}_{a:+d}" if a >=0 else f"{m.group(1)}_{a}"
    if label not in ALL_MODELS: raise ValueError(f"Not one of the 16 models: {label}")
    return label


def scalar_groups(model: str) -> list[str]:
    model = normalize_model(model)
    d1,d2,_ = CLASS_DIMS[model[0]]
    return ["S1"]*(2*d1) + ["S2"]*(2*d2)


@dataclass(frozen=True)
class InputSet:
    model: str
    mu_f_gev: float
    mu_s_gev: float
    reference_scale_gev: float
    mass_squared: np.ndarray
    c_llss: np.ndarray
    lambda_hhss: np.ndarray
    c5_eft1: np.ndarray
    provenance: dict
    is_fixture: bool
    scalar_mass_origin: str
    quartic_channels: np.ndarray | None = None
    quartic_channel_names: tuple[str, ...] = ()


def load_input(metadata_path: Path) -> InputSet:
    """Read a metadata JSON and NPZ; no conversion from unknown tensor conventions."""
    path = Path(metadata_path)
    meta = json.loads(path.read_text(encoding="utf-8"))
    if meta.get("schema_version") != SCHEMA_VERSION:
        raise ValueError("Unsupported input schema_version")
    if meta.get("tensor_convention") != CONVENTION:
        raise ValueError("Uncertified tensor convention; explicit Chat-1 real-basis adapter required")
    if meta.get("renormalization_scheme") != "MSbar":
        raise ValueError("Only MSbar input supported, no implicit scheme conversion")
    model = normalize_model(meta["model"])
    mf,ms = float(meta["mu_f_gev"]),float(meta["mu_s_gev"])
    if not(np.isfinite([mf,ms]).all() and mf >= ms > 0):
        raise ValueError("Expect single scalar threshold 0 < mu_S <= mu_F")
    ref = float(meta.get("reference_scale_gev",ms))
    if not (np.isfinite(ref) and ref>0):raise ValueError("Invalid reference scale")
    mass_origin = meta.get("scalar_mass_origin")
    if mass_origin not in ("unbroken_electroweak", "EWSB_resummed", "synthetic_algebra_only"):
        raise ValueError("Must state scalar_mass_origin and EFT truncation implications")
    if mass_origin == "synthetic_algebra_only" and not bool(meta.get("synthetic_fixture",False)):
        raise ValueError("synthetic_algebra_only is valid only for explicitly marked fixtures")
    filename = meta.get("tensor_npz")
    if not filename or Path(filename).is_absolute() or len(Path(filename).parts)!=1:
        raise ValueError("tensor_npz must be a sibling basename")
    with np.load(path.parent/filename,allow_pickle=False) as z:
        required={"mass_squared_gev2","C_LLSS","lambda_HHSS","C5_EFT1"}
        if not required.issubset(z.files):
            raise ValueError(f"NPZ is missing {sorted(required-set(z.files))}")
        mass2 = np.array(z["mass_squared_gev2"])
        C = np.array(z["C_LLSS"])
        q = np.array(z["lambda_HHSS"])
        direct = np.array(z["C5_EFT1"])
        channels = np.array(z["lambda_HHSS_channels"]) if "lambda_HHSS_channels" in z.files else None
    groups = scalar_groups(model)
    if mass2.shape != (len(groups), len(groups)):
        raise ValueError("Scalar basis size incompatible with the model dimensions")
    EigenBasis.from_mass2(mass2)
    check_tensors(C,q,len(groups))
    if direct.shape!=(3,3) or not np.allclose(direct,direct.T,rtol=1e-10,atol=1e-28):
        raise ValueError("C5_EFT1 must be complex symmetric 3x3")
    provenance = meta.get("provenance")
    if not isinstance(provenance,dict) or "source" not in provenance:
        raise ValueError("Explicit provenance.source required")
    channel_names = tuple(meta.get("quartic_channel_names", []))
    if channels is not None:
        if channels.ndim != 5 or channels.shape[1:] != q.shape:
            raise ValueError("lambda_HHSS_channels shape should be (k,4,4,n,n)")
        if len(channel_names) != len(channels) or len(set(channel_names))!=len(channel_names) or not all(isinstance(x,str) and x.strip() for x in channel_names):
            raise ValueError("Every independent quartic channel needs a unique nonempty name")
        for tensor in channels:
            check_tensors(C,tensor,len(groups))
        if not np.allclose(np.sum(channels,axis=0),q,rtol=1e-11,
                           atol=1e-13*max(np.max(abs(q)),1e-300)):
            raise ValueError("Independent quartic channels do not sum to lambda_HHSS")
    elif channel_names:
        raise ValueError("quartic_channel_names provided without lambda_HHSS_channels")
    is_fixture = bool(meta.get("synthetic_fixture",False))
    return InputSet(model,mf,ms,ref,mass2,C,q,direct,provenance,is_fixture,mass_origin,channels,channel_names)


def save_input(destination: Path, inp: InputSet) -> Path:
    path=Path(destination)
    path.parent.mkdir(parents=True,exist_ok=True)
    npz_name=path.stem+".npz"
    tensor_payload={"mass_squared_gev2":inp.mass_squared,
                    "C_LLSS":inp.c_llss,"lambda_HHSS":inp.lambda_hhss,
                    "C5_EFT1":inp.c5_eft1}
    if inp.quartic_channels is not None:
        tensor_payload["lambda_HHSS_channels"]=inp.quartic_channels
    np.savez_compressed(path.parent/npz_name,**tensor_payload)
    meta={"schema_version":SCHEMA_VERSION,"model":inp.model,
          "tensor_convention":CONVENTION,"renormalization_scheme":"MSbar",
          "mu_f_gev":inp.mu_f_gev,"mu_s_gev":inp.mu_s_gev,
          "reference_scale_gev":inp.reference_scale_gev,
          "scalar_mass_origin":inp.scalar_mass_origin,"tensor_npz":npz_name,
          "synthetic_fixture":inp.is_fixture,"provenance":inp.provenance,
          "quartic_channel_names":list(inp.quartic_channel_names)}
    path.write_text(json.dumps(meta,indent=2)+"\n",encoding="utf-8")
    return path

# Synthetic tensor fixture generation (not physical T3)
# Synthetic, NON-PHYSICAL tensor fixtures for all 16 model dimensions.
# 
# Their amplitudes are deliberately engineered to project onto the Weinberg
# tensor, so these tests validate contractions, mixing, degeneracy, phases,
# finite scale dependence and serialization, NOT gauge-invariant T3 couplings.

def make_fixture(model: str) -> InputSet:
    model=normalize_model(model)
    groups=scalar_groups(model)
    n=len(groups); n1=groups.count("S1")
    mu_s=1000.0
    masses = np.array([925.+31*i for i in range(n1)]+[1175.+27*i for i in range(n-n1)])
    D=np.diag(masses*masses)
    # Engineer six independent *real* Higgs-quartic tensor structures.
    # For an internal pair (a,b), C carries an SU2 weak tensor while q carries
    # a symmetric real Higgs tensor; their product reconstructs O5.
    T=weinberg_tensor()
    flavor=np.array([[1.+.37j, .2+.08j, -.11+.04j],
                     [.2+.08j, .8-.2j, .13-.1j],
                     [-.11+.04j,.13-.1j,.6+.24j]],complex)*1.0e-10 * (1+0.03*ALL_MODELS.index(model)) * np.exp(1j*.04*ALL_MODELS.index(model))
    C=np.zeros((3,3,2,2,n,n),complex)
    Q=np.zeros((4,4,n,n))
    Qchannels=np.zeros((6,4,4,n,n))
    channels=[]
    for base in (0,n1):
        channels.extend([(base,base),(base+1,base+1),(base,base+1)])
    for k,(a,b) in enumerate(channels):
        weak=(0,0) if k < 2 else (0,1) if k < 4 else (1,1)
        coeff = (T[weak].real if k%2==0 else T[weak].imag)
        weak_matrix=np.zeros((2,2),complex)
        w=1.0 if k%2==0 else 1j
        weak_matrix[weak]=w
        weak_matrix[weak[::-1]]=w
        kernel=b0bar(D[a,a],D[b,b],mu_s)
        if abs(kernel)<1e-8:raise RuntimeError("Fixture bubble unexpectedly zero")
        # Tuned solely to make non-physical toy data a pure Weinberg tensor.
        C[...,a,b]=np.einsum("fg,ij->fgij",flavor,weak_matrix)
        C[...,b,a]=C[...,a,b]
        q=coeff / ((2 if a!=b else 1)*kernel)
        Q[...,a,b]=q
        Q[...,b,a]=q
        Qchannels[k,...,a,b]=q
        Qchannels[k,...,b,a]=q
    # Real orthogonal mass mixing of S1 and S2 (B/C), including all tensors.
    O=np.eye(n)
    if model in MIXED:
        angle=0.23
        i,j=0,n1
        O[i,i]=O[j,j]=math.cos(angle)
        O[i,j]=math.sin(angle);O[j,i]=-math.sin(angle)
        i,j=1,n1+1
        O[i,i]=O[j,j]=math.cos(angle)
        O[i,j]=-math.sin(angle);O[j,i]=math.sin(angle)
    mass2=O@D@O.T
    C=np.einsum("fgijab,ka,lb->fgijkl",C,O,O,optimize=True)
    Q=np.einsum("ABab,ka,lb->ABkl",Q,O,O,optimize=True)
    Qchannels=np.einsum("tABab,ka,lb->tABkl",Qchannels,O,O,optimize=True)
    C5_direct=1.5e-14*flavor/1e-10
    return InputSet(model,5000.,mu_s,1100.,mass2,C,Q,C5_direct,
                    {"source":"synthetic algebra-only fixture (not Chat 1, not physical T3)",
                     "rank_checks":"engineered Weinberg external tensor"},True,
                    "synthetic_algebra_only",Qchannels,
                    tuple(f"synthetic_higgs_tensor_channel_{i}" for i in range(6)))

# Joint scalar source input contract and conditional fixed-order scalar response
from dataclasses import dataclass
from pathlib import Path
from typing import Any
import json
import math
import re

import numpy as np

from validation.matching.scalar.joint_scalar_source import LOOP
from validation.matching.scalar.joint_scalar_source import EigenBasis
from validation.matching.scalar.joint_scalar_source import check_tensors
from validation.matching.scalar.joint_scalar_source import project_weinberg
from validation.matching.scalar.joint_scalar_source import scalar_bubble_matching


KERNEL_FORMAT = 't3-eft1-conditional-quartic-pivot-kernel-v1'
BACKGROUND_FORMAT = 't3-joint-scalar-conditional-background-v1'
BATCH_FORMAT = 't3-joint-scalar-integrated-conditional-batch-v2'
KERNEL_STATUS = 'ProvisionalLinearQuarticKernel_NotPhysicalC5'
EXPECTED_ORDER = ('H0R','H0R')


def encode_matrix(a: np.ndarray) -> dict:
    a = np.asarray(a, dtype=np.complex128)
    require(a.shape == (3,3) and np.isfinite(a).all(), 'nonfinite or non-3x3 matrix')
    return {'real':a.real.tolist(),'imag':a.imag.tolist()}


def parse_matrix(obj: Any) -> np.ndarray:
    require(isinstance(obj,dict) and set(('real','imag')).issubset(obj),
            'kernel complex matrix must have real/imag fields')
    a=np.asarray(obj['real'],float)+1j*np.asarray(obj['imag'],float)
    require(a.shape==(3,3) and np.isfinite(a).all(), 'nonfinite or wrong kernel matrix shape')
    return a


def _expected_pivot(source: SourceBoundary, idx: int, pair: tuple[int,int]) -> np.ndarray:
    a,b=pair
    n=len(source.labels)
    require(5<=a<=b<5+n,'pivot kernel has out-of-range, noncanonical scalar pair')
    # Existing source kernel's reported normalization: 4*(2-delta_ab)*
    # C_formal[L_su2=1,L_su2=1,a,b].  This is a SOURCE POLYNOMIAL
    # convention, and MUST NOT be silently equated with the full-tensor
    # Weinberg-projected master RGE until the spinor bridge is certified.
    mult=1 if a==b else 2
    return 4*mult*source.by_source[idx,:,:,0,0,a-5,b-5]


def validate_pivot_kernel(path: Path, source: SourceBoundary) -> dict:
    obj=read_json(path)
    require(obj.get('format')==KERNEL_FORMAT and obj.get('status')==KERNEL_STATUS,
            'unexpected source-pivot kernel version/status')
    require(obj.get('model')==source.model and obj.get('source_boundary_sha256')==source.hash,
            'source-pivot kernel is not tied to this fermion release')
    require(obj.get('real_scalar_dimension')==4+len(source.labels) and
            obj.get('H0R_real_scalar_index_one_based')==3,
            'pivot kernel field layout changed')
    norm=obj.get('physical_normalization',{})
    require(norm.get('certified') is False and norm.get('N_GammaCC_to_Weyl') is None,
            'source-pivot kernel must not silently assert a physical spinor normalization')
    require(obj.get('quartic_component_couplings') ==
            'UNSUPPLIED - no numerical C5 is computed',
            'kernel should not claim numerical quartic matching')
    rows=obj.get('per_source')
    require(isinstance(rows,list) and len(rows)==len(source.source_indices),
            'source pivot inventory differs from LLSS boundary')
    summed: dict[tuple[int,int],np.ndarray] = {}
    pair_contribution_scale: dict[tuple[int,int],float] = {}
    max_abs_diff=0.0
    n_terms=0
    for t,row in enumerate(rows):
        require(row.get('matchete_source_index')==source.source_indices[t],
                'Matchete source order changed in pivot kernel')
        entries=row.get('kernel_channels')
        require(isinstance(entries,list),'missing pivot channel list')
        expected_pairs=[]
        n=len(source.labels)
        for a in range(n):
            for b in range(a,n):
                if np.max(np.abs(source.by_source[t,:,:,0,0,a,b]))>0:
                    expected_pairs.append((5+a,5+b))
        seen=set()
        for entry in entries:
            pair=entry.get('heavy_scalar_pair_one_based')
            require(isinstance(pair,list) and len(pair)==2 and
                    all(isinstance(x,int) and not isinstance(x,bool) for x in pair),
                    'invalid pivot pair index')
            key=tuple(pair)
            require(key not in seen, 'duplicate scalar pair in source pivot')
            seen.add(key)
            require(entry.get('multiplicity_in_ordered_ab_sum')==(1 if key[0]==key[1] else 2),
                    'wrong source pivot pair multiplicity')
            require(entry.get('indeterminate_quartic')==f'lambda_[H0R,H0R,{key[0]},{key[1]}]',
                    'source pivot quartic label changed')
            actual=parse_matrix(entry['conditional_beta_C5_per_unit_quartic'])
            expected=_expected_pivot(source,t,key)
            diff=float(np.max(np.abs(actual-expected)))
            max_abs_diff=max(max_abs_diff,diff)
            scale=max(float(np.max(abs(actual))),float(np.max(abs(expected))),1e-30)
            require(diff<=2e-9*scale+1e-28,
                    f'pivot kernel disagrees with independent source coefficient {key}: {diff:g}')
            summed[key]=summed.get(key,np.zeros((3,3),complex))+expected
            pair_contribution_scale[key]=pair_contribution_scale.get(key,0.)+float(np.max(abs(expected)))
            n_terms+=1
        require(set(expected_pairs)==seen,'pivot omitted or added a nonzero scalar pair')
    combined=obj.get('summed_kernel_channels')
    require(isinstance(combined,list),'summed pivot inventory missing')
    # A whole scalar pair can cancel between distinct PL sources.  The upstream
    # pivot worker deliberately omits fully cancelled pairs (e.g. E_-2).
    # Do not demand a summed row for such a pair, but demand that its net
    # coefficient is numerically zero relative to its unsummed sources.
    seen=set()
    for entry in combined:
        key=tuple(entry.get('heavy_scalar_pair_one_based',()))
        require(key in summed and key not in seen,'summed pivot has duplicate/unknown pair')
        seen.add(key)
        actual=parse_matrix(entry['conditional_beta_C5_per_unit_quartic'])
        diff=float(np.max(np.abs(actual-summed[key])))
        max_abs_diff=max(max_abs_diff,diff)
        scale=max(float(np.max(abs(actual))),float(np.max(abs(summed[key]))),1e-30)
        require(diff<=2e-9*scale+1e-28,'summed source pivot coefficients mismatch')
    for key,value in summed.items():
        if key not in seen:
            require(float(np.max(abs(value))) <= 2e-9*pair_contribution_scale[key]+1e-28,
                    f'summed pivot omitted an uncancelled source pair {key}')
    return {'pivot_kernel_sha256':digest(path),'source_count':len(rows),
            'pivot_per_source_channels':n_terms,'distinct_scalar_pairs':len(combined),
            'cancelled_source_pairs_omitted_by_kernel':len(summed)-len(combined),
            'source_vs_kernel_max_abs_error':max_abs_diff,
            'pivot_convention':'4*(2-delta_ab)*C_formal[lepton_SU2=1,lepton_SU2=1,a,b]',
            'physical_normalization_certified':False}


@dataclass(frozen=True)
class ScalarBackground:
    path: Path
    model: str
    mu_f: float
    mu_s: float
    reference_scale: float
    mass_origin: str
    U: np.ndarray
    mass2: np.ndarray
    quartic: np.ndarray
    channels: np.ndarray
    names: tuple[str,...]
    provenance: dict


def load_background(path: Path, source: SourceBoundary) -> ScalarBackground:
    path=Path(path)
    obj=read_json(path)
    require(obj.get('format')==BACKGROUND_FORMAT,'wrong conditional background schema')
    require(obj.get('model')==source.model and obj.get('source_boundary_sha256')==source.hash,
            'conditional background not sourced from correct fermion LLSS release')
    require(obj.get('source_scalar_real_labels')==list(source.labels),
            'background scalar source real basis ordering changed')
    require(obj.get('renormalization_scheme')=='MSbar' and
            obj.get('tensor_convention')==CONVENTION,'background scheme/tensor convention mismatch')
    require(obj.get('no_separate_scalar_threshold') is True and
            obj.get('same_muS_quartic_and_mass') is True,
            'both scalar multiplets must share one scalar threshold and scale')
    require(obj.get('scalar_mass_origin') in ('unbroken_electroweak','EWSB_resummed'),
            'scalar mass origin must be declared; no synthetic physical claims')
    provenance=obj.get('provenance')
    require(isinstance(provenance,dict) and
            isinstance(provenance.get('source'),str) and provenance['source'].strip() and
            provenance.get('quartic_potential_normalization')=='V=lambda_abcd*phi_a*phi_b*phi_c*phi_d/4!',
            'independently supplied provenance and potential normalization required')
    mf=float(obj.get('mu_f_gev',float('nan')))
    ms=float(obj.get('mu_s_gev',float('nan')))
    ref=float(obj.get('reference_scale_gev',ms))
    require(all(map(math.isfinite,(mf,ms,ref))) and 0<ms<=mf and ref>0 and
            abs(mf/source.mu_f_gev-1)<1e-11,'background matching scales mismatch')
    name=obj.get('tensor_npz')
    require(isinstance(name,str) and name and Path(name).name==name and name not in ('.','..'),
            'adjacent NPZ basename required')
    with np.load(path.parent/name,allow_pickle=False) as arr:
        required={'source_to_matching_real_U','mass_squared_gev2_muS',
                  'lambda_HHSS_muS','lambda_HHSS_channels_muS'}
        require(required.issubset(arr.files),f'NPZ missing {sorted(required-set(arr.files))}')
        U=np.array(arr['source_to_matching_real_U'])
        mass2=np.array(arr['mass_squared_gev2_muS'])
        q=np.array(arr['lambda_HHSS_muS'])
        channels=np.array(arr['lambda_HHSS_channels_muS'])
    n=len(source.labels)
    require(U.shape==(n,n) and np.isrealobj(U) and np.isfinite(U).all() and
            np.allclose(U.T@U,np.eye(n),atol=1e-10,rtol=1e-10),
            'invalid source-to-matching orthogonal transform')
    EigenBasis.from_mass2(mass2)
    require(mass2.shape==(n,n),'mass matrix dimension mismatch')
    check_tensors(source.raw,q,n)
    names=tuple(obj.get('quartic_channel_names',()))
    require(channels.ndim==5 and channels.shape[1:]==q.shape and len(channels)==len(names)
            and len(names)>0 and len(set(names))==len(names)
            and all(isinstance(x,str) and x.strip() for x in names),
            'quartic channels missing or mismatched')
    for ch in channels: check_tensors(source.raw,ch,n)
    err=float(np.max(abs(channels.sum(axis=0)-q)))
    require(err<=1e-10*max(float(np.max(abs(q))),1e-30)+1e-28,
            'quartic channels do not sum to the full quartic tensor')
    return ScalarBackground(path,source.model,mf,ms,ref,obj['scalar_mass_origin'],
                            U,mass2,q,channels,names,provenance)


def _rotate(C: np.ndarray,U:np.ndarray)->np.ndarray:
    return np.einsum('fgijab,ak,bl->fgijkl',C,U,U,optimize=True)


def _beta_project(C:np.ndarray,q:np.ndarray,*,strict=False) -> tuple[np.ndarray,float]:
    # For the particular projected convention implemented by the joint bubble
    # kernel, 16pi² dC_LLhh/dln(mu) |quartic = lambda_HHSS*C_LLSS.
    amplitude=np.einsum('fgijab,ABab->fgijAB',C,q,optimize=True)
    return project_weinberg(amplitude,strict=strict)


def _response(C:np.ndarray,q:np.ndarray,mass2:np.ndarray,mf:float,ms:float):
    """Fixed-order LLSS-induced O(hbar) log + single joint-scalar bubble.

    No C_LLSS self-running: its hbar correction multiplied by the scalar
    hbar bubble starts at hbar², outside the claimed order.
    """
    beta,beta_residual=_beta_project(C,q,strict=False)
    generated=math.log(ms/mf)*beta/LOOP
    chunk=scalar_bubble_matching(C,q,mass2,ms,reference_scale=mf)
    bubble,bubble_residual=project_weinberg(chunk['amplitude'],strict=False)
    return {'beta':beta,'running':generated,'bubble':bubble,
            'sum':generated+bubble,'beta_residual':beta_residual,
            'bubble_residual':bubble_residual}


def evaluate_conditional(source:SourceBoundary, background:ScalarBackground)->dict:
    require(source.model==background.model,'model mismatch')
    C=_rotate(source.raw,background.U)
    q=background.quartic
    mass=background.mass2
    mf,ms=background.mu_f,background.mu_s
    whole=_response(C,q,mass,mf,ms)
    # Gauge Ward identity is checked on the FULL amplitude, not individual
    # quartics or PL operators, which need not be Weinberg by themselves.
    require(whole['beta_residual']<=1e-8 and whole['bubble_residual']<=1e-8,
            'full LLhh amplitude violates the Weinberg Ward projection; check scalar basis/quartics')
    # Compare a second reference matching scale while holding source tensors,
    # masses and couplings fixed.  The total O(hbar) result must be muS-invariant.
    other_scale=ms*math.exp(0.03125)
    shift=_response(C,q,mass,mf,other_scale)
    d=shift['sum']-whole['sum']
    size=max(float(np.linalg.norm(whole['running'])),
             float(np.linalg.norm(whole['bubble'])),
             float(np.linalg.norm(whole['sum'])),1e-30)
    r=float(np.linalg.norm(d)/size)
    require(r<=2e-9,'matching-scale log cancellation failed')
    sources=[]
    for t,index in enumerate(source.source_indices):
        resp=_response(_rotate(source.by_source[t],background.U),q,mass,mf,ms)
        sources.append({'matchete_PL_source_index':index,
                        'C5_leading_log_per_N_gev_inverse':encode_matrix(resp['running']),
                        'C5_finite_joint_scalar_per_N_gev_inverse':encode_matrix(resp['bubble']),
                        'C5_total_LLSS_per_N_gev_inverse':encode_matrix(resp['sum']),
                        'individual_weinberg_projection_residual':max(resp['beta_residual'],resp['bubble_residual'])})
    qs=[]
    for name,ch in zip(background.names,background.channels):
        resp=_response(C,ch,mass,mf,ms)
        qs.append({'name':name,
                   'C5_leading_log_per_N_gev_inverse':encode_matrix(resp['running']),
                   'C5_finite_joint_scalar_per_N_gev_inverse':encode_matrix(resp['bubble']),
                   'C5_total_LLSS_per_N_gev_inverse':encode_matrix(resp['sum']),
                   'individual_weinberg_projection_residual':max(resp['beta_residual'],resp['bubble_residual'])})
    def unpack(rows,key):
        return sum((parse_matrix(x[key]) for x in rows),np.zeros((3,3),complex))
    for rows in (sources,qs):
        for key,expected in [('C5_leading_log_per_N_gev_inverse',whole['running']),
                             ('C5_finite_joint_scalar_per_N_gev_inverse',whole['bubble']),
                             ('C5_total_LLSS_per_N_gev_inverse',whole['sum'])]:
            scale=max(float(np.max(abs(expected))),1e-30)
            require(np.max(abs(unpack(rows,key)-expected))<=1e-8*scale+1e-27,
                    'source/quartic decomposition fails to reproduce the total')
    eigen=EigenBasis.from_mass2(mass)
    return {'format':BATCH_FORMAT,'model':source.model,
            'status':'ConditionalOneLoopLLSSResponse_PerUnitUncertifiedSpinorNormalization',
            'model_source_boundary_sha256':source.hash,
            'background_json_sha256':digest(background.path),
            'background_npz_sha256':digest(background.path.parent/
                    read_json(background.path)['tensor_npz']),
            'renormalization_scheme':'MSbar',
            'mu_f_gev':mf,'mu_s_gev':ms,
            'scalar_mass_origin':background.mass_origin,
            'source_to_matching_real_U':background.U.tolist(),
            'scalar_eigenstate_masses_gev':np.sqrt(eigen.masses2).tolist(),
            'C5_LLSS_beta_16pi2_per_N_gev_inverse':encode_matrix(whole['beta']),
            'C5_EFT1_induced_leading_log_per_N_gev_inverse':encode_matrix(whole['running']),
            'C5_joint_scalar_finite_bubble_per_N_gev_inverse':encode_matrix(whole['bubble']),
            'C5_LLSS_total_one_loop_per_N_gev_inverse':encode_matrix(whole['sum']),
            'per_PL_source':sources,'per_independent_quartic':qs,
            'weinberg_beta_projection_residual':whole['beta_residual'],
            'weinberg_bubble_projection_residual':whole['bubble_residual'],
            'relative_matching_scale_cancellation_residual':r,
            'source_to_eft_weyl_normalization_factor':None,
            'physical_C5_certified':False,'full_one_loop_certified':False,
            'missing_coverage':['signed Matchete GammaCC to Weyl operator normalization',
                 'independent same-scale scalar mass/quartic provenance certification',
                 'hard one-loop matching of heavy fermions',
                 'possible additional EFT1 operator insertions and finite counterterms'],
            'interpretation':('The full LLSS-induced O(hbar) response is shown per unit '
                 'unknown signed source-to-Weyl factor N. The LLSS-induced EFT1 log '
                 'and one joint scalar bubble are added ONCE. No hbar LLSS self-running '
                 'is included (it would produce hbar² in this sector). '
                 'Not a physical neutrino mass or complete full-theory one-loop calculation.'),
            'sequence':'UV -> integrate out all F at muF -> EFT1(S1,S2) -> integrate out all scalars together at muS -> SMEFT'}



# fermion_boundary_bridge independent reference
fermionboundarybridge__doc = 'Read-only, source-verified bridge from the all-16 fermion-first LLSS release.\n\nThe release contains a *formal commuting-spinor polynomial*, not a physically\nnormalised EFT1 Wilson tensor. This module preserves its exact orbit convention\nand DOES NOT supply an implicit GammaCC/Weyl factor or EFT1 RG evolution.\n\nAn independently evidenced normalization certificate and an explicit same-scale\nEFT1 endpoint are required before preparing inputs for joint scalar matching.\n'

from dataclasses import dataclass
from hashlib import sha256
import json
import math
from pathlib import Path
import re
from typing import Any

import numpy as np


from validation.matching.scalar.joint_scalar_source import EigenBasis
from validation.matching.scalar.joint_scalar_source import check_tensors

SOURCE_FORMAT = "t3-lo-fermion-boundary-source-resolved-provisional-v1"
SOURCE_STATUS = "NumericalLLSSBySourceVerified_SpinorNormalizationOpen"
RELEASE_STATUS = "16of16NumericalLLSSTreeVerified_PhysicalNormalizationOpen"
ENDPOINT_FORMAT = "t3-joint-scalar-eft1-endpoint-v1"
BRIDGE_FORMAT = "t3-joint-scalar-source-bridge-v1"
_ORTHO_RTOL = 2e-10


def require(ok: bool, reason: str) -> None:
    if not bool(ok):
        raise ValueError("Joint-scalar fermion bridge: " + reason)


def read_json(path: Path) -> dict:
    data = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    require(isinstance(data, dict), f"JSON object required: {path}")
    return data


def digest(path: Path) -> str:
    return sha256(Path(path).read_bytes()).hexdigest()


def slug(model: str) -> str:
    return normalize_model(model).replace("-", "m").replace("+", "p")


def canonical(coordinate: tuple[int, ...]) -> tuple[int, ...]:
    i, p, j, q, a, b = coordinate
    if (i, p) > (j, q):
        i, p, j, q = j, q, i, p
    return (i, p, j, q, min(a, b), max(a, b))


def orbit(coordinate: tuple[int, ...]) -> tuple[tuple[int, ...], ...]:
    i, p, j, q, a, b = coordinate
    return tuple(sorted({
        (i,p,j,q,a,b), (i,p,j,q,b,a),
        (j,q,i,p,a,b), (j,q,i,p,b,a),
    }))


def _validate_labels(doc: dict, n: int) -> tuple[str, ...]:
    offsets = doc.get("scalar_field_offsets_one_based")
    dimensions = doc.get("scalar_field_complex_dimensions")
    require(isinstance(offsets, dict) and isinstance(dimensions, dict),
            "explicit scalar basis offsets/dimensions required")
    require(offsets.keys() == dimensions.keys(), "scalar offset/dimension labels differ")
    labels: list[str | None] = [None] * n
    for name, first_raw in offsets.items():
        require(isinstance(name,str) and name, "scalar label must be nonempty")
        first = int(first_raw)
        size = int(dimensions[name])
        require(size > 0, "scalar dimension must be positive")
        # Self-bilinear split-real multiplets are already canonical real fields.
        count = size if re.fullmatch(r"T3Scalar[12](Minus|Plus)", name) else 2*size
        require(5 <= first and first+count <= 5+n, f"scalar block {name} outside heavy range")
        for global_index in range(first, first+count):
            index = global_index - 5
            require(labels[index] is None, "overlapping heavy scalar basis blocks")
            labels[index] = name
    require(all(label is not None for label in labels),
            "heavy scalar blocks do not cover every real component")
    return tuple(str(x) for x in labels)


def _row_coordinates(rows: list[dict], n: int, label: str) -> dict[tuple[int,...], complex]:
    require(isinstance(rows,list), f"{label}: coordinate list required")
    result: dict[tuple[int,...], complex] = {}
    for item in rows:
        require(isinstance(item,dict) and set(("coordinate","coefficient_real","coefficient_imag","orbit_size")) <= set(item),
                f"{label}: incomplete coordinate")
        idx = item["coordinate"]
        require(isinstance(idx,list) and len(idx)==6 and all(isinstance(k,int) and not isinstance(k,bool) for k in idx),
                f"{label}: six integer coordinates required")
        key = tuple(idx)
        i,p,j,q,a,b = key
        require(i in (1,2) and j in (1,2) and p in (1,2,3) and q in (1,2,3),
                f"{label}: lepton/generation index out of range")
        require(5<=a<5+n and 5<=b<5+n, f"{label}: scalar index outside heavy region")
        require(key == canonical(key), f"{label}: noncanonical representative")
        require(item["orbit_size"] == len(orbit(key)), f"{label}: orbit size mismatch")
        require(key not in result, f"{label}: duplicate independent coordinate")
        z = complex(float(item["coefficient_real"]),float(item["coefficient_imag"]))
        require(math.isfinite(z.real) and math.isfinite(z.imag),f"{label}: nonfinite coefficient")
        result[key] = z
    return result


def _dense(rows: dict[tuple[int,...],complex], n: int) -> np.ndarray:
    tensor = np.zeros((3,3,2,2,n,n),dtype=np.complex128)
    for key, value in rows.items():
        for i,p,j,q,a,b in orbit(key):
            tensor[p-1,q-1,i-1,j-1,a-5,b-5] = value
    # Use the combined lepton SU(2)+flavour swap, not flavour alone.
    require(np.allclose(tensor, tensor.transpose(1,0,3,2,4,5),rtol=1e-12,atol=1e-30),
            "lepton exchange symmetry violated")
    require(np.allclose(tensor,tensor.swapaxes(4,5),rtol=1e-12,atol=1e-30),
            "scalar exchange symmetry violated")
    return tensor


@dataclass(frozen=True)
class SourceBoundary:
    model: str
    path: Path
    hash: str
    mu_f_gev: float
    raw: np.ndarray
    by_source: np.ndarray
    source_indices: tuple[int,...]
    labels: tuple[str,...]
    normalization_certified: bool
    source_status: str


def load_source(path: Path, *, expected_model: str | None = None) -> SourceBoundary:
    path = Path(path)
    doc = read_json(path)
    require(doc.get("format")==SOURCE_FORMAT and doc.get("status")==SOURCE_STATUS,
            "wrong source release format/status; no silent migration")
    model = normalize_model(doc.get("model", ""))
    if expected_model is not None:
        require(model==normalize_model(expected_model), "source model mismatch")
    n = 2*{"A":4,"B":4,"C":4,"D":4,"E":6}[model[0]]
    require(doc.get("real_scalar_dimension")==4+n,
            "release dimension must include four Higgs coordinates and all heavy scalars")
    require(doc.get("index_base")==1, "expected one-based Matchete coordinates")
    require(doc.get("index_order")==["lepton_su2_i","lepton_flavour_p","lepton_su2_j",
                                       "lepton_flavour_q","real_scalar_a","real_scalar_b"],
            "release tensor axis ordering changed")
    require(doc.get("units")=="GeV^-1", "wrong Wilson mass dimension")
    require(doc.get("formal_polynomial")==
            "sum C[i,p,j,q,a,b] psi[i,p] psi[j,q] phi[a] phi[b]",
            "release polynomial convention changed")
    require(doc.get("symmetric_tensor_orbit_rule")==
            "All distinct i,p<->j,q and a<->b orbit members equal representative. No extra orbit factor.",
            "formal polynomial orbit rule changed")
    fields = doc.get("field_content",{})
    require(fields.get("heavy_fermions_integrated_out")=="all at mu_F" and
            fields.get("heavy_scalar_multiplets")=="both retained in EFT1",
            "incorrect EFT1 field content")
    flags = doc.get("completeness",{})
    require(flags.get("F_tree_LLSS_included") is True and
            flags.get("distinct_PL_sources_retained") is True and
            flags.get("PR_Hermitian_conjugate_not_double_counted") is True,
            "incomplete PL/PR boundary handoff")
    require(flags.get("EFT1_running_performed") is False and
            flags.get("mu_S_scalar_matching_performed") is False,
            "source is not a muF-only boundary")
    mf = float(doc.get("mu_F_gev",float("nan")))
    require(math.isfinite(mf) and mf>0,"invalid muF")
    labels = _validate_labels(doc,n)
    summed = _row_coordinates(doc.get("summed_independent_symmetric_coordinates"),n,"summed")
    source_rows: list[np.ndarray] = []
    source_indices: list[int] = []
    sources=doc.get("sources")
    require(isinstance(sources,list) and len(sources)>0,"missing source-resolved PL operators")
    for src in sources:
        require(src.get("native_chirality")=="PL","PR or unknown operator in source list")
        number = src.get("matchete_source_index")
        require(isinstance(number,int) and number not in source_indices,"duplicate/invalid Matchete source index")
        source_indices.append(number)
        parsed = _row_coordinates(src.get("independent_symmetric_coordinates"),n,f"PL {number}")
        source_rows.append(_dense(parsed,n))
    summed_dense = _dense(summed,n)
    by_source = np.stack(source_rows,axis=0)
    total = np.sum(by_source,axis=0)
    # Relative norm against the true summed amplitudes, with a small absolute floor
    # for cancellation-protected entries. Never discard a small source term.
    scale = max(np.max(np.abs(total)),np.max(np.abs(summed_dense)),1e-30)
    discrepancy = float(np.max(abs(total-summed_dense)))
    require(discrepancy <= 1e-9*scale + 1e-28,
            f"source sum mismatches recorded total (max |difference|={discrepancy:.3e})")
    norm = doc.get("spinor_normalization",{})
    require(isinstance(norm,dict) and norm.get("certified") is False and
            norm.get("gamma_cc_to_master_weyl_factor") is None and
            norm.get("gamma_cc_to_master_weyl_sign") is None,
            "provisional release must explicitly leave GammaCC normalization unresolved")
    return SourceBoundary(model,path,digest(path),mf,summed_dense,by_source,
                          tuple(source_indices),labels,bool(norm["certified"]),doc["status"])


def load_release_manifest(release_dir: Path) -> dict[str,Path]:
    release_dir=Path(release_dir)
    report=read_json(release_dir/"summary.json")
    require(report.get("format")==SOURCE_FORMAT and report.get("status")==RELEASE_STATUS,
            "unsupported fermion-boundary release")
    require(report.get("n_models_verified")==16 and
            report.get("absolute_spinor_normalization_certified") is False,
            "source summary is not the audited provisional 16-model release")
    require(report.get("physical_eft1_workers_must_reject_this_as_certified_input") is True,
            "source summary unexpectedly changed its normalization gate")
    rows=report.get("models")
    require(isinstance(rows,list) and len(rows)==16,"expected exactly 16 model entries")
    out={}
    for item in rows:
        model=normalize_model(item["model"])
        require(model not in out,"duplicate model in source manifest")
        expected=f"{slug(model)}/boundary.json"
        require(item.get("path")==expected,"unexpected model path in source manifest")
        require(item.get("status")==SOURCE_STATUS,"source manifest model failed")
        out[model]=release_dir/expected
    require(set(out)==set(ALL_MODELS),"model inventory not all 16")
    return out


def write_provisional_source(target: Path, source: SourceBoundary) -> None:
    """Write only uncertified muF tensors; NEVER an input for physical C5."""
    target=Path(target)
    target.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(target,
         C_LLSS_formal_muF=source.raw,
         C_LLSS_by_PL_source_formal_muF=source.by_source,
         matchete_PL_source_indices=np.array(source.source_indices,dtype=np.int64))
    metadata={"format":BRIDGE_FORMAT,"model":source.model,
              "status":"FormalLLSSExported_PhysicalNormalizationUncertified",
              "source_boundary_path":str(source.path),"source_boundary_sha256":source.hash,
              "mu_f_gev":source.mu_f_gev,"n_heavy_real":len(source.labels),
              "source_scalar_real_labels":list(source.labels),
              "PL_source_indices":list(source.source_indices),
              "gamma_cc_weyl_normalization_certified":source.normalization_certified,
              "eft1_muS_running_included":False,
              "source_field_order":"1-based Higgs 1..4; heavy real 5..(4+n)",
              "source_tensor_shape":"(flavor_p,flavor_q,lepton_su2_i,lepton_su2_j,heavy_a,heavy_b)",
              "full_physical_C5_computed":False,
              "note":"No GammaCC factor or EFT1 RG evolution is applied. Only a formal Matchete-source polynomial."}
    target.with_suffix(".json").write_text(json.dumps(metadata,indent=2,allow_nan=False)+"\n",encoding="utf-8")


def _load_certificate(meta: dict, endpoint_path: Path, source: SourceBoundary) -> float:
    cert=meta.get("normalization_certificate")
    require(isinstance(cert,dict),"independent GammaCC/Weyl normalization certificate missing")
    require(cert.get("status")=="independent_signed_amplitude_verified",
            "GammaCC/Weyl sign and factor have not been independently verified")
    require(cert.get("source_boundary_sha256")==source.hash,
            "normalization certificate is not tied to this source release")
    require(cert.get("master_operator_convention")==CONVENTION,
            "spinor factor pertains to a different Wilson normalization")
    factor = cert.get("gamma_cc_to_master_weyl_signed_factor")
    require(isinstance(factor,(int,float)) and not isinstance(factor,bool) and
            math.isfinite(float(factor)) and factor!=0,
            "explicit signed GammaCC/Weyl factor required; never assume +/-1")
    name=cert.get("evidence_file")
    require(isinstance(name,str) and Path(name).name==name and name and name not in (".",".."),
            "normalization evidence must be an adjacent file")
    p=endpoint_path.parent/name
    require(p.is_file(),"normalization evidence file absent")
    require(cert.get("evidence_sha256")==digest(p),"normalization evidence hash mismatch")
    return float(factor)


def _strict_tensors_at_muS(ep: dict, arrays: dict, source: SourceBoundary) -> InputSet:
    meta_path=ep["__path"]
    require(ep.get("format")==ENDPOINT_FORMAT,"unsupported EFT1 muS endpoint format")
    require(normalize_model(ep.get("model",""))==source.model,"endpoint model mismatch")
    require(ep.get("source_boundary_sha256")==source.hash,"endpoint boundary hash mismatch")
    require(ep.get("source_scalar_real_labels")==list(source.labels),
            "endpoint source field ordering differs; explicit map required")
    require(ep.get("renormalization_scheme")=="MSbar", "EFT1 endpoint must use MSbar")
    require(ep.get("tensor_convention")==CONVENTION,"mismatched Weinberg normalization")
    mf=float(ep.get("mu_f_gev",float("nan")))
    ms=float(ep.get("mu_s_gev",float("nan")))
    require(math.isfinite(mf) and math.isfinite(ms) and 0<ms<=mf and
            abs(mf/source.mu_f_gev-1)<1e-11,"endpoint scale mismatch")
    mass_origin=ep.get("scalar_mass_origin")
    require(mass_origin in ("unbroken_electroweak","EWSB_resummed"),
            "real endpoint must declare scalar mass/EFT truncation")
    ev=ep.get("eft1_evolution",{})
    require(isinstance(ev,dict) and ev.get("status")=="renormalized_full_EFT1_to_muS" and
            ev.get("same_muS_wilson_quartic_mass_C5") is True and
            ev.get("no_separate_scalar_threshold") is True and
            ev.get("C_LLSS_used_in_bubble_order")=="hbar0" and
            ev.get("C5_EFT1_includes_running_once") is True,
            "missing certified, same-scale EFT1 endpoint/power-counting handoff")
    factor=_load_certificate(ep,meta_path,source)
    n=len(source.labels)
    required={"source_to_matching_real_U","C_LLSS_muF_matching",
              "C_LLSS_muS_hbar0","lambda_HHSS_muS","mass_squared_gev2_muS","C5_EFT1_muS"}
    require(required.issubset(arrays),f"endpoint NPZ missing {sorted(required-set(arrays))}")
    U=np.asarray(arrays["source_to_matching_real_U"])
    require(U.shape==(n,n) and np.isrealobj(U) and np.isfinite(U).all(),
            "explicit source-to-matching real orthogonal basis map required")
    require(np.allclose(U.T@U,np.eye(n),rtol=_ORTHO_RTOL,atol=_ORTHO_RTOL),
            "source-to-matching transformation not orthogonal")
    # s_source = U @ s_matching, so C_matching = U.T @ C_source @ U.
    expected=np.einsum("fgijab,ak,bl->fgijkl",factor*source.raw,U,U,optimize=True)
    boundary=np.asarray(arrays["C_LLSS_muF_matching"],dtype=np.complex128)
    require(boundary.shape==expected.shape and np.isfinite(boundary).all(),
            "muF tensor has wrong shape/nonfinite entries")
    scale=max(float(np.max(abs(expected))),1e-30)
    error=float(np.max(abs(boundary-expected)))
    require(error<=1e-9*scale+1e-28,
            f"muF tensor differs from signed source boundary after basis rotation ({error:.3e})")
    C=np.asarray(arrays["C_LLSS_muS_hbar0"],dtype=complex)
    q=np.asarray(arrays["lambda_HHSS_muS"])
    mass2=np.asarray(arrays["mass_squared_gev2_muS"])
    c5=np.asarray(arrays["C5_EFT1_muS"],complex)
    check_tensors(C,q,n)
    EigenBasis.from_mass2(mass2)
    require(c5.shape==(3,3) and np.isfinite(c5).all() and
            np.allclose(c5,c5.T,rtol=1e-10,atol=1e-27),
            "inherited C5_EFT1(muS) must be finite, complex symmetric 3x3")
    channels=arrays.get("lambda_HHSS_channels_muS")
    names=tuple(ep.get("quartic_channel_names",[]))
    require(channels is not None and isinstance(names,tuple) and len(names)>0,
            "all independent quartic channels required for physical-input matching")
    channels=np.asarray(channels)
    require(channels.ndim==5 and channels.shape[1:]==q.shape and len(names)==len(channels)
            and len(set(names))==len(names) and all(isinstance(x,str) and x for x in names),
            "quartic channel labels/shapes mismatch")
    for ch in channels:
        check_tensors(C,ch,n)
    require(np.allclose(np.sum(channels,axis=0),q,rtol=1e-10,atol=1e-12*max(np.max(abs(q)),1e-30)),
            "independent quartic channels do not reconstruct complete portal tensor")
    ref=float(ep.get("reference_scale_gev",ms))
    require(math.isfinite(ref) and ref>0,"invalid matching reference scale")
    return InputSet(source.model,mf,ms,ref,mass2,C,q,c5,
       {"source":"existing fermion-first release + externally evidenced EFT1 muS endpoint",
        "source_boundary_file_sha256":source.hash,"signed_spinor_factor":factor,
        "external_normalization_evidence_sha256":ep["normalization_certificate"]["evidence_sha256"],
        "endpoint_npz_sha256":ep["__npz_sha256"],
        "independent_full_scalar_threshold_amplitude_certified":False},
       False,mass_origin,channels,names)


def load_eft1_endpoint(path: Path, source: SourceBoundary) -> InputSet:
    path=Path(path)
    meta=read_json(path)
    name=meta.get("tensor_npz")
    require(isinstance(name,str) and name and Path(name).name==name and name not in (".",".."),
            "endpoint tensor NPZ must be adjacent to JSON")
    npz_path=path.parent/name
    require(npz_path.is_file(),f"endpoint NPZ not found: {npz_path}")
    with np.load(npz_path,allow_pickle=False) as z:
        arr={key:np.array(z[key]) for key in z.files}
    meta["__path"]=path
    meta["__npz_sha256"]=digest(npz_path)
    return _strict_tensors_at_muS(meta,arr,source)
