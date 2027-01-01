"""Independent validation calculations: ward and synthetic.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations
import sys as _v59_sys

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

from itertools import permutations
import math
import numpy as np
from validation.rge.wilson.basis import ModelBasis
from validation.rge.wilson.basis import spin_generators
from validation.rge.wilson.basis import symmetrize
import hashlib
from pathlib import Path
from validation.rge.wilson.basis import build_basis
from validation.rge.wilson.basis import symmetry_residual

# synthetic_invariants reference
def invariant_two_doublets(d1:int,d2:int,*,bar_first:bool=False,
                           bar_second:bool=False)->np.ndarray:
    """Return invariant T_{ijab} for 2x2xd1xd2, symmetric in i,j.

    The first two axes are identical SU2 doublets, with both *unbarred*.
    The last two axes have the requested anti-representations. The nullspace
    is determined by the generator Ward identities and exchange symmetry;
    non-unique/null topology fails rather than selecting a guessed CG.
    """
    dims=(2,2,d1,d2);n=math.prod(dims)
    gs=spin_generators(2)
    a=spin_generators(d1);b=spin_generators(d2)
    mat=[]
    for g in range(3):
        ta=(-a[g].conj() if bar_first else a[g])
        tb=(-b[g].conj() if bar_second else b[g])
        cols=[]
        for col in range(n):
            x=np.zeros(n,complex);x[col]=1;x=x.reshape(dims)
            y=(np.einsum('ki,kjab->ijab',gs[g],x,optimize=True)
               +np.einsum('kj,ikab->ijab',gs[g],x,optimize=True)
               +np.einsum('ca,ijcb->ijab',ta,x,optimize=True)
               +np.einsum('cb,ijac->ijab',tb,x,optimize=True))
            cols.append(y.ravel())
        mat.append(np.stack(cols,axis=1))
    cols=[]
    for col in range(n):
        x=np.zeros(n,complex);x[col]=1;x=x.reshape(dims)
        cols.append((x-x.swapaxes(0,1)).ravel())
    mat.append(np.stack(cols,axis=1))
    A=np.concatenate(mat,axis=0)
    _,ss,vh=np.linalg.svd(A,full_matrices=False)
    rank=int(np.count_nonzero(ss>max(ss[0],1)*1e-10))
    if rank!=n-1:raise RuntimeError(f'Blocked_NonuniqueSyntheticInvariant: dims {dims}, nullity {n-rank}')
    z=vh.conj().T[:,-1].reshape(dims)
    z/=np.linalg.norm(z)
    if np.max(abs(A@z.ravel()))>1e-9:raise RuntimeError('Blocked_SyntheticInvariantWard')
    # Fix a deterministic convention, not a physical source phase.
    pivot=np.argmax(np.abs(z))
    z=z*np.exp(-1j*np.angle(z.ravel()[pivot]))
    return z


def _complex_real_map(d:int,*,conjugated:bool)->np.ndarray:
    """Map one complex species to its 2*d real components."""
    out=np.zeros((d,2*d),complex)
    for j in range(d):
        out[j,2*j]=1/math.sqrt(2)
        out[j,2*j+1]=(-1j if conjugated else 1j)/math.sqrt(2)
    return out


def synthetic_invariants_synthetic_llss(basis:ModelBasis,flavour:np.ndarray)->np.ndarray:
    """Gauge-singlet LL S1† S2 source in real-scalars, all 3x3 flavours."""
    if np.shape(flavour)!=(3,3) or not np.allclose(flavour,np.asarray(flavour).T):
        raise ValueError('Require symmetric three-family seed')
    d1,d2,_=basis.dims
    T=invariant_two_doublets(d1,d2,bar_first=True)
    A=_complex_real_map(d1,conjugated=True)
    B=_complex_real_map(d2,conjugated=False)
    pair=np.einsum('ijab,aA,bB->ijAB',T,A,B,optimize=True)
    c=np.zeros((basis.nf,basis.nf,basis.ns,basis.ns),complex)
    for p in range(3):
        for q in range(3):
            for i in range(2):
                for j in range(2):
                    f,h=basis.leptons[p][i],basis.leptons[q][j]
                    c[f,h,4:4+2*d1,4+2*d1:]+=flavour[p,q]*pair[i,j]
    return symmetrize(c)


def synthetic_portal(basis:ModelBasis,strength:float)->np.ndarray:
    """Real quartic for gauge singlet H H S1 S2† + h.c., 4! convention."""
    d1,d2,_=basis.dims
    T=invariant_two_doublets(d1,d2,bar_second=True)
    H=_complex_real_map(2,conjugated=False)
    A=_complex_real_map(d1,conjugated=False)
    B=_complex_real_map(d2,conjugated=True)
    L=np.einsum('ijab,iI,jJ,aA,bB->IJAB',T,H,H,A,B,optimize=True)
    raw=np.zeros((basis.ns,)*4,complex)
    raw[:4,:4,4:4+2*d1,4+2*d1:]=float(strength)*L
    lam=np.zeros_like(raw)
    for p in permutations(range(4)):
        lam+=raw.transpose(p)+raw.conj().transpose(p)
    if np.max(abs(lam.imag))>1e-10:raise RuntimeError('Blocked_PortalNotReal')
    return lam.real

# ward_singlet_v7 reference
ward_singlet_v7_synthetic_llss = synthetic_invariants_synthetic_llss

STATUS='WardProjectedBoundaryDiagnosticOnly'


def sha256(path: Path) -> str:
    hasher=hashlib.sha256()
    with Path(path).open('rb') as fh:
        for block in iter(lambda:fh.read(1024*1024),b''):
            hasher.update(block)
    return hasher.hexdigest()


def _gauge_norm(c:np.ndarray,basis) -> dict[str,float]:
    """Max Frobenius Ward numerator / Frobenius tensor norm per group."""
    denom=float(np.linalg.norm(c))
    if denom<=1e-100:
        return {key:0. for key in ('SU2','U1','SU3')}
    out={}
    for name,gens in basis.generators().items():
        val=0.
        for tf,ts in gens:
            ward=(np.einsum('ki,kjab->ijab',tf,c,optimize=True)
                 +np.einsum('kj,ikab->ijab',tf,c,optimize=True)
                 +np.einsum('ca,ijcb->ijab',ts,c,optimize=True)
                 +np.einsum('cb,ijac->ijab',ts,c,optimize=True))
            val=max(val,float(np.linalg.norm(ward))/denom)
        out[name]=val
    return out


def project_a4_boundary(initial:np.ndarray, *, model:str='A_-4',
                        min_kept_fraction:float=1e-8) -> tuple[np.ndarray,dict]:
    """Orthogonal projection ONLY of the LLSS block of A(-4).

    Invariant template basis: six symmetric flavour combinations, each with
    unique SU(2) coupling for the A singlet-triplet scalar representations.
    Projection coefficients may depend on the unknown native basis; results
    are explicitly diagnostic and must never be counted as genuine SMEFT.
    """
    if model!='A_-4':
        raise ValueError('v7 projection authorised only for A_-4; other source maps unresolved')
    basis=build_basis(model)
    c=np.asarray(initial,np.complex128)
    shape=(basis.nf,basis.nf,basis.ns,basis.ns)
    if c.shape!=shape or not np.isfinite(c).all():
        raise ValueError('Bad canonical full Wilson boundary geometry/nonfinite input')
    if symmetry_residual(c)>max(1e-24,1e-9*float(np.max(np.abs(c)))):
        raise ValueError('Input lacks declared fermion/scalar exchange symmetry')
    ls=[i for pair in basis.leptons for i in pair]
    hs=list(range(4,basis.ns))
    ix=np.ix_(ls,ls,hs,hs)
    source=np.asarray(c[ix],complex)
    norm=float(np.linalg.norm(source))
    if norm<1e-100:
        raise ValueError('Zero LLSS source: cannot infer nontrivial Ward projection')
    # Use the established synthetic invariant *as an algebraic basis*, not as
    # a replacement source or as a physical coupling normalization.
    modes=[]
    for p in range(3):
        for q in range(p,3):
            flavour=np.zeros((3,3),complex)
            flavour[p,q]=flavour[q,p]=1.
            t=ward_singlet_v7_synthetic_llss(basis,flavour)
            modes.append((p,q,np.asarray(t[ix],complex)))
    replacement=np.zeros_like(source)
    components=[]
    for p,q,t in modes:
        tnorm=float(np.vdot(t,t).real)
        if tnorm<=1e-80: raise RuntimeError('Invariant template has zero norm')
        coef=np.vdot(t,source)/tnorm
        replacement+=coef*t
        components.append({'flavour_pair':[p+1,q+1],
                           'template_coefficient':{'real':float(coef.real),'imag':float(coef.imag)},
                           'contribution_norm':float(abs(coef)*np.sqrt(tnorm))})
    kept=float(np.linalg.norm(replacement))
    removed=float(np.linalg.norm(source-replacement))
    fraction=kept/norm
    if fraction<min_kept_fraction:
        raise ValueError(f'Ward invariant projection nearly zero: kept_fraction={fraction:.4g}')
    result=c.copy();result[ix]=replacement
    # Only the original LLSS block is replaced; all other fermion and
    # scalar sectors, including independently present hard C5, are unchanged.
    outside=c.copy();outside[ix]=0
    other_norm=float(np.linalg.norm(outside))
    restored_ward=_gauge_norm(result,basis)
    if max(restored_ward.values())>1e-9:
        raise ValueError('Projected boundary still violates a gauge Ward identity; '
                         f'other_blocks_norm={other_norm:.6g}; ward={restored_ward}')
    proj_check=0.
    for _,_,t in modes:
        proj_check=max(proj_check,float(abs(np.vdot(t,source-replacement))
                                     /max(np.linalg.norm(t)*norm,1e-100)))
    if proj_check>1e-10:raise RuntimeError('Projection is not orthogonal to template span')
    after=result.copy();after[ix]=0
    outside_unchanged=bool(np.array_equal(outside,after))
    return result,{
        'format':'t3-ward-projected-A4-boundary-diagnostic-v7',
        'status':STATUS,'model':model,
        'unverified_Matchete_RGBeta_native_scalar_basis_map':True,
        'synthetic_invariant_used_only_as_normalised_linear_basis':True,
        'original_full_tensor_norm':float(np.linalg.norm(c)),
        'original_LLSS_norm':norm,'projected_LLSS_norm':kept,
        'discarded_LLSS_norm':removed,
        'kept_LLSS_frobenius_fraction':fraction,
        'discarded_LLSS_frobenius_fraction':removed/norm,
        'original_Ward':_gauge_norm(c,basis),
        'projected_Ward':restored_ward,
        'orthogonal_projection_residual':proj_check,
        'non_LLSS_tensor_unchanged':outside_unchanged,
        'projection_components':components,
        'not_physical_matching':True,
        'all_fermions_integrated_at_MF':True,
        'both_scalars_remain_active_to_MS':True,
    }


# RunT3EFT1LLSSIsolation independent reference
runt3eft1llssisolation__doc = 'Three-way T3 EFT1 WILSON ablation, on an identical evolved scalar background.\n\nProject path: validation/rge/wilson/ward_and_synthetic.py\n\nCases (all retain UV, renormalisable EFT1, both scalar matching, SMEFT RG):\n    W_FROZEN   seven Wilson beta channels set to zero;\n    LLSS_OFF   only quartic LLSS -> LLHH term removed from scalar_pair beta;\n    W_FULL     unmodified full Wilson evolution.\n\nMain thesis output:\n    a 16x10 heatmap (or selected subset), with five observables and two columns\n    per observable:\n        1) full running compared with W_FROZEN,\n        2) LLSS_OFF compared with W_FROZEN.\n\nThis is NOT the earlier stage-frozen EFT1-off heatmap (which also froze the\nrenormalisable EFT1 background), and is not a certified physical MSbar result.\nIt uses the existing conditional 45-Weyl, 7-slot candidate ADM and identical\nfixed-Yukawa thesis donor inputs in all three cases. No GitHub writes.\n'
#!/usr/bin/env python3

import argparse
import csv
import json
import math
import shutil
import sys
import traceback
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from Reports.plotting.LLSSIsolationReport import (
    CASES, SELECTED_SIX, OBSERVABLES, _percentage, _write_csv,
    _plot_style, _render_heatmaps, _write_long_heatmap_csv,
    _rederive_heatmap_percentages, _write_donor_report,
)

DEFAULT_TABLES = Path("output/parallel_t3/thesis_generalised_tables_v1")
DEFAULT_REFERENCES = Path("output/parallel_t3/A4_Dm2_targeted_fit01")
DEFAULT_OUTPUT = Path("output/parallel_t3/eft1_llss_isolation_v1")
LOOP = 1.0 / (16.0 * math.pi**2)

# The one known stale-source mismatch seen in the existing Batch 1 inputs.
# This is NOT permission to accept arbitrary source or cached-beta changes.
ALLOWED_CACHED_BATCH1_SOURCE_MISMATCH = (
    "RGE/running/rgbeta/RunGeneralT3QuadraticRGBeta.wl",
)


def make_cached_batch1_verifier(original_verifier, audit: dict):
    """Use existing Batch 1 exported beta JSONs, with an explicit source-only exception.

    This invokes the repository's original verifier with strict_sources=False.
    It still verifies the cached UV and EFT1 export SHA256, mandatory portal
    checks, model identities, and that every recorded source file exists.
    Only the specific changed Mathematica source above may differ. All
    other required-for-B-reuse source mismatches remain hard errors.
    """
    def verified(root, batch_root, model, record, uv_path, eft_path, *, strict_sources=True):
        result = original_verifier(
            root, batch_root, model, record, uv_path, eft_path, strict_sources=False
        )
        observed = result["local_sources"]
        mismatched = {
            path: item for path, item in observed.items()
            if item["required_for_B_reuse"] and not item["same_as_batch1"]
        }
        disallowed = sorted(set(mismatched) - set(ALLOWED_CACHED_BATCH1_SOURCE_MISMATCH))
        if disallowed:
            raise ValueError(
                f"{model}: unapproved Batch 1 source mismatches: {disallowed}. "
                "Only the explicitly identified RGBeta Wolfram driver may differ."
            )
        audit["cached_batch1_export_hashes_verified"] = True
        audit["batch1_source_mismatches"] = {
            path: {"current_sha256": item["sha256"],
                   "batch1_sha256": item["batch1_sha256"]}
            for path, item in mismatched.items()
        }
        audit["batch1_source_mismatch_accepted_for_exploratory_use"] = bool(mismatched)
        return result
    return verified


def llss_to_llhh_quartic_source(c: np.ndarray, lam: np.ndarray, basis) -> np.ndarray:
    """Return ONLY [lambda_HHSS C_LLSS] in 16pi^2 beta_C's LLHH block.

    The heavy scalars are 4:ns, Higgs real components 0:4, and SM leptons
    are the three explicit SU(2) doublets in basis.leptons.  The original
    scalar_pair equation contains 0.5*(lambda_abcd*C_ijcd + a<->b).
    We remove just its LLSS -> LLHH quartic source; all other tensor entries
    and all seven other contributions remain unmodified.
    """
    c = np.asarray(c, dtype=np.complex128)
    lam = np.asarray(lam, dtype=float)
    expected = (basis.nf, basis.nf, basis.ns, basis.ns)
    if c.shape != expected or lam.shape != (basis.ns,) * 4:
        raise ValueError("LLSS ablation: tensor/background basis mismatch")
    if basis.ns <= 4 or tuple(basis.higgs) != (0, 1, 2, 3):
        raise ValueError("LLSS ablation: expected first four real scalars to be Higgs")
    leptons = [f for pair in basis.leptons for f in pair]
    if len(leptons) != 6 or len(set(leptons)) != 6:
        raise ValueError("LLSS ablation: expected three complete lepton doublets")
    H = list(basis.higgs)
    S = list(range(4, basis.ns))
    cab = c[np.ix_(leptons, leptons, S, S)]
    q = lam[np.ix_(H, H, S, S)]
    block = np.einsum("abAB,ijAB->ijab", q, cab, optimize=True)
    block = 0.5 * (block + block.swapaxes(2, 3))
    result = np.zeros_like(c)
    result[np.ix_(leptons, leptons, H, H)] = block
    return result


def make_llss_off_beta(original_beta, basis, *, capture=None, projector=None):
    """Remove only the LLSS quartic source of the LLHH Wilson beta.

    This subtraction is made inside the ODE right-hand side at EACH time,
    using the evolving C_LLSS and lambda_HHSS.  It does not subtract a fixed
    post-hoc logarithm and does not freeze C_LLSS self-running.
    """
    calls = 0

    def beta_isolated(c, y, lam, gauge=(), **kwargs):
        nonlocal calls
        channels, tag = original_beta(c, y, lam, gauge, **kwargs)
        if "scalar_pair" not in channels:
            raise RuntimeError("Required scalar_pair channel missing")
        source = llss_to_llhh_quartic_source(c, lam, basis)
        if channels["scalar_pair"].shape != source.shape:
            raise RuntimeError("Unexpected scalar_pair beta tensor shape")
        channels = dict(channels)
        channels["scalar_pair"] = channels["scalar_pair"] - source
        calls += 1
        if capture is not None:
            capture["rhs_calls"] = calls
            if "beta_LLSS_to_C5_initial" not in capture and projector is not None:
                c5, residual = projector(source, basis)
                capture["beta_LLSS_to_C5_initial"] = np.asarray(c5, complex).copy()
                capture["source_projection_absolute_residual_initial"] = float(residual)
                capture["source_full_tensor_norm_initial"] = float(np.linalg.norm(source))
        return channels, tag + "+LLSS_to_LLHH_quartic_source_removed"

    return beta_isolated


def norm(matrix) -> float:
    return float(np.linalg.norm(np.asarray(matrix, dtype=complex)))


def _read_c5_arrays(root: Path, token: str, model: str) -> dict:
    from validation.rge.background.contracts import tag

    slug = tag(model)
    wpath = root / "output/parallel_t3/rough_wilson" / token / slug / "wilson_at_MS.npz"
    mpath = root / "output/parallel_t3/rough_results" / token / slug / "C5_smeft_at_MS.npz"
    lpath = root / "output/parallel_t3/rough_results" / token / slug / "C5_smeft_low.npz"
    with np.load(wpath, allow_pickle=False) as data:
        c5_eft1 = np.asarray(data["C5_EFT1_ms"], complex).copy()
    with np.load(mpath, allow_pickle=False) as data:
        c5_match = np.asarray(data["C5_scalar_bubble_MS"], complex).copy()
        c5_smeft_ms = np.asarray(data["C5_SMEFT_MS"], complex).copy()
    with np.load(lpath, allow_pickle=False) as data:
        c5_low = np.asarray(data["C5_SMEFT_low"], complex).copy()
    matrices = {"eft1": c5_eft1, "match": c5_match,
                "smeft_ms": c5_smeft_ms, "low": c5_low}
    for name, value in matrices.items():
        if value.shape != (3, 3) or not np.isfinite(value).all():
            raise RuntimeError(f"Bad {name} C5 matrix in {model}/{token}")
    if not np.allclose(c5_eft1 + c5_match, c5_smeft_ms, rtol=1e-7, atol=1e-23):
        raise RuntimeError("C5 threshold bookkeeping mismatch; additional hard source? ")
    return matrices


def _finite_ratio(num: float, den: float):
    return (float(num) / float(den)) if den > 0 else None


def _cosine(a: np.ndarray, b: np.ndarray):
    den = norm(a) * norm(b)
    if den == 0:
        return None
    return float(np.vdot(a, b).real / den)


def summarize_model(case_data: dict, initial_beta=None, mf=1e5, ms=1e3) -> tuple[dict, dict]:
    frozen, removed, full = (case_data[k]["matrices"] for k in CASES)
    d_llss = full["eft1"] - removed["eft1"]
    d_all = full["eft1"] - frozen["eft1"]
    log_estimate = (math.log(ms / mf) * LOOP * initial_beta
                    if initial_beta is not None else None)
    result = {
        "C5_LLSS_effect_norm_GeVinv": norm(d_llss),
        "C5_all_Wilson_effect_norm_GeVinv": norm(d_all),
        "LLSS_fraction_norm": _finite_ratio(norm(d_llss), norm(d_all)),
        "LLSS_all_Wilson_alignment_cosine": _cosine(d_llss, d_all),
        "C5_LLSS_over_scalar_matching": _finite_ratio(norm(d_llss), norm(full["match"])),
        "C5_running_over_matching": _finite_ratio(norm(full["eft1"]), norm(full["match"])),
        "C5_LLSS_leading_log_estimate_norm_GeVinv":
            norm(log_estimate) if log_estimate is not None else None,
        "leading_log_vs_exact_LLSS_relative_matrix_residual":
            _finite_ratio(norm(log_estimate - d_llss), norm(d_llss))
            if log_estimate is not None else None,
        "matching_change_LLSS_off_relative":
            _finite_ratio(norm(full["match"] - removed["match"]), norm(full["match"])),
        "matching_change_W_frozen_relative":
            _finite_ratio(norm(full["match"] - frozen["match"]), norm(full["match"])),
    }
    for label in CASES:
        result[f"C5_EFT1_{label}_norm_GeVinv"] = norm(case_data[label]["matrices"]["eft1"])
        result[f"C5_matching_{label}_norm_GeVinv"] = norm(case_data[label]["matrices"]["match"])
        result[f"C5_SMEFT_MS_{label}_norm_GeVinv"] = norm(case_data[label]["matrices"]["smeft_ms"])
        result[f"chi2_{label}"] = case_data[label]["chi2"]
    for observable in OBSERVABLES:
        val_full = case_data["W_FULL"]["observables"].get(observable)
        val_frozen = case_data["W_FROZEN"]["observables"].get(observable)
        val_off = case_data["LLSS_OFF"]["observables"].get(observable)
        result[f"{observable}_W_FULL"] = val_full
        result[f"{observable}_W_FROZEN"] = val_frozen
        result[f"{observable}_LLSS_OFF"] = val_off
        result[f"{observable}_pct_vs_W_FROZEN"] = _percentage(val_full, val_frozen)
        result[f"{observable}_pct_LLSS_OFF_vs_W_FROZEN"] = _percentage(val_off, val_frozen)
        # Same denominator makes the difference equal to the isolated LLSS
        # effect on this observable, measured relative to frozen Wilson running.
        full_pct = result[f"{observable}_pct_vs_W_FROZEN"]
        off_pct = result[f"{observable}_pct_LLSS_OFF_vs_W_FROZEN"]
        result[f"{observable}_pct_LLSS_effect_vs_W_FROZEN"] = (
            full_pct - off_pct if full_pct is not None and off_pct is not None else None
        )
    matrices = {
        "C5_effect_LLSS": d_llss,
        "C5_effect_all_Wilson": d_all,
    }
    for case in CASES:
        for name, value in case_data[case]["matrices"].items():
            matrices[f"C5_{name}_{case}"] = value
    if log_estimate is not None:
        matrices["C5_LLSS_leading_log_estimate"] = log_estimate
    return result, matrices


def _frozen_wilson_beta(c,y,lam,gauge=(),*,variant='fonseca_eq22_six_term',**kwargs):
    """Seven exact zero beta channels, keeping tensor geometry and threshold code."""
    from validation.rge.wilson.workflow import SYMMETRIC_TERMS
    return ({name:np.zeros_like(c,dtype=np.complex128) for name in SYMMETRIC_TERMS},
            'exactly_frozen_EFT1_Wilson_beta')


def _cleanup(root,token):
    if not (isinstance(token,str) and token.startswith('fit16_')
            and len(token)==16 and token[6:].isalnum()):
        raise ValueError('Unsafe scratch token')
    for part in ('background','rough_inputs','rough_wilson','rough_results','fit16_adapted'):
        p=root/'output/parallel_t3'/part/token
        if p.is_dir() and p.name==token: shutil.rmtree(p)



def _run_one_model(root, model, reference, x, cfg, provenance, *, solver, steps,
                   batch1, keep_trial_files, debug, reuse_cached_batch1=False):
    from validation.matching.RoughEvaluation import FreshAll16Evaluator
    from validation.rge.background import runner as background_runner
    from validation.matching.scalar import benchmark_inputs as builder_module
    from validation.matching.scalar import rough_adapter as preflight_module
    from validation.matching import ReferenceContracts as numerics_module
    from validation.rge.wilson import workflow
    from validation.rge.wilson import WilsonContracts as rough_stream2
    from validation.rge.wilson.basis import build_basis
    from validation.matching.RoughEvaluation import (
        corrected_quartic_unit_tensors, consistent_project_c5,
        exploratory_preflight, exploratory_rough_case)

    basis = build_basis(model)
    outcomes = {}
    capture = {}
    for case in CASES:
        evaluator = FreshAll16Evaluator(
            root, model, cfg, batch1=batch1,
            gamma_factor=float(provenance["gamma_factor_assumed"]),
            mu_low=float(provenance["mu_low_gev"]), vev=float(cfg["vev_GeV"]),
            reduced_potential=True, mass_bilinears=provenance["mass_bilinears"],
            wilson_solver=solver, wilson_steps=steps, keep_trial_files=True)
        trial_token = None
        print(f"{reference} | {model} | {case}", flush=True)
        try:
            with ExitStack() as stack:
                stack.enter_context(patch.object(builder_module, "quartic_unit_tensors", corrected_quartic_unit_tensors))
                stack.enter_context(patch.object(workflow, "project_c5", consistent_project_c5))
                stack.enter_context(patch.object(rough_stream2, "project_c5", consistent_project_c5))
                stack.enter_context(patch.object(preflight_module, "preflight_pair", exploratory_preflight))
                stack.enter_context(patch.object(numerics_module, "run_rough_case", exploratory_rough_case))
                if reuse_cached_batch1:
                    if case == CASES[0]:
                        print("  EXPLORATORY CACHED BATCH1: source hash exception for "
                              + ALLOWED_CACHED_BATCH1_SOURCE_MISMATCH[0] + "; "
                              "UV/EFT1 cached-beta SHA256 checks remain active", flush=True)
                    verifier = make_cached_batch1_verifier(
                        background_runner.verify_batch1_provenance, capture
                    )
                    stack.enter_context(patch.object(
                        background_runner, "verify_batch1_provenance", verifier))
                if case == "W_FROZEN":
                    stack.enter_context(patch.object(workflow, "beta", _frozen_wilson_beta))
                elif case == "LLSS_OFF":
                    original_beta = workflow.beta
                    isolated = make_llss_off_beta(original_beta, basis, capture=capture,
                                                 projector=consistent_project_c5)
                    stack.enter_context(patch.object(workflow, "beta", isolated))
                trial = evaluator(np.asarray(x, float).copy())
                trial_token = trial.meta.get("scratch_token")
            if not trial_token:
                raise RuntimeError("Expected trial-owned files for C5 extraction")
            matrices = _read_c5_arrays(root, trial_token, model)
            outcomes[case] = {
                "matrices": matrices, "chi2": float(trial.chi2),
                "observables": trial.observables, "meta": trial.meta,
            }
        finally:
            if trial_token and not keep_trial_files:
                _cleanup(root, trial_token)
    return outcomes, capture


def main(argv=None):
    p = argparse.ArgumentParser(description=runt3eft1llssisolation__doc)
    p.add_argument("--reference", choices=("A_-4", "D_-2"), default="A_-4")
    p.add_argument("--models", nargs="+", help="Subset, e.g. A_+0 B_+1 C_+1 D_-2 E_+0 E_-4")
    p.add_argument("--selected-six", action="store_true", help="Run exactly the six comparison models")
    p.add_argument("--tables", type=Path, default=DEFAULT_TABLES)
    p.add_argument("--reference-results", type=Path, default=DEFAULT_REFERENCES)
    p.add_argument("--batch1", default="output/batch1_general_contract/batch1_native_v1")
    p.add_argument("--reuse-cached-batch1", action="store_true",
                   help="Exploratory use of existing hashed UV/EFT1 beta exports despite "
                        "the known RunGeneralT3QuadraticRGBeta.wl source mismatch; "
                        "still verifies cached beta JSON SHA256 and other source hashes")
    p.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    p.add_argument("--keep-trial-files", action="store_true")
    p.add_argument("--debug", action="store_true")
    p.add_argument("--figure-width", type=float, default=16.0)
    p.add_argument("--row-height", type=float, default=0.48)
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("--axis-label-fontsize", type=float, default=12.0)
    p.add_argument("--bottom-tick-fontsize", type=float, default=10.0)
    p.add_argument("--top-tick-fontsize", type=float, default=13.0)
    p.add_argument("--y-tick-fontsize", type=float, default=11.0)
    p.add_argument("--cell-fontsize", type=float, default=8.0)
    p.add_argument("--colorbar-fontsize", type=float, default=10.0)
    p.add_argument("--plot-only", type=Path, metavar="EXISTING_RESULTS_DIR",
                   help="Replot saved three-way CSV with common frozen denominator; does not rerun physics")
    args = p.parse_args(argv)
    try:
        style = _plot_style(args)
    except ValueError as exc:
        p.error(str(exc))

    if args.plot_only is not None:
        source = (ROOT / args.plot_only).resolve()
        out = (ROOT / args.output).resolve()
        owned_root = (ROOT / "output/parallel_t3").resolve()
        if out == owned_root or owned_root not in out.parents or out.exists():
            p.error("--output must be a NEW directory under output/parallel_t3")
        src_csv = source / "all16_three_way.csv"
        if not src_csv.is_file():
            p.error(f"--plot-only requires an existing all16_three_way.csv: {src_csv}")
        with src_csv.open(newline="", encoding="utf-8-sig") as f:
            imported = list(csv.DictReader(f))
        from validation.matching.RoughEvaluation import all_models
        inventory = tuple(all_models())
        rows = _rederive_heatmap_percentages(imported)
        out.mkdir(parents=True)
        _write_csv(out / "all16_three_way.csv", rows)
        _write_csv(out / "selected6_three_way.csv", [r for r in rows if r["model"] in SELECTED_SIX])
        _write_long_heatmap_csv(out / "csv" / "all16_heatmap_long.csv", rows, inventory)
        _write_long_heatmap_csv(out / "csv" / "selected6_heatmap_long.csv", rows, SELECTED_SIX)
        source_meta = source / "provenance.json"
        provenance = json.loads(source_meta.read_text(encoding="utf-8-sig")) if source_meta.is_file() else {}
        ref = provenance.get("reference", "unknown")
        _render_heatmaps(out, rows, inventory, "all16", style=style)
        _render_heatmaps(out, rows, SELECTED_SIX, "selected6", style=style)
        _write_donor_report(out, rows, inventory, ref, style)
        (out / "provenance.json").write_text(json.dumps({
            "replot_of": str(source), "reference": ref,
            "physics_recomputed": False,
            "plot_style": style,
            "comparison_1": "100*(O_W_FULL-O_W_FROZEN)/O_W_FROZEN",
            "comparison_2": "100*(O_LLSS_OFF-O_W_FROZEN)/O_W_FROZEN",
            "original_physics_status": provenance.get("status"),
        }, indent=2) + "\n", encoding="utf-8")
        (out / "summary.json").write_text(json.dumps({
            "models_in_input": len(rows),
            "models_valid": sum(r.get("status") == "VALID_EXPLORATORY" for r in rows),
            "plot_only": True,
        }, indent=2) + "\n", encoding="utf-8")
        print(f"Replotted common-denominator EFT1 heatmaps from {source} to {out}", flush=True)
        return 0

    from validation.matching.RoughEvaluation import (
        BENCHMARK, all_models, read_json, save_json)
    from validation.matching.RoughEvaluation import load_reference

    if args.selected_six and args.models:
        p.error("Use --selected-six OR --models")
    inventory = tuple(all_models())
    models = SELECTED_SIX if args.selected_six else tuple(args.models or inventory)
    if not models or len(set(models)) != len(models) or any(m not in inventory for m in models):
        p.error("Unknown or duplicate model in --models")
    tables = (ROOT / args.tables).resolve()
    refs = (ROOT / args.reference_results).resolve()
    out = (ROOT / args.output).resolve()
    owned_root = (ROOT / "output/parallel_t3").resolve()
    if out == owned_root or owned_root not in out.parents or out.exists():
        p.error("--output must be a NEW directory under output/parallel_t3")
    provenance_path = tables / "provenance.json"
    if not provenance_path.is_file() or not (tables / "results.json").is_file():
        p.error("Missing existing 32-case tables and provenance")
    provenance = read_json(provenance_path)
    if args.reference not in provenance.get("reference_benchmarks", {}):
        p.error("Reference donor not present in baseline provenance")
    donor = load_reference(args.reference, [refs])
    if str(donor["source"]) != provenance["reference_benchmarks"][args.reference]["result_json"]:
        p.error("Donor Yukawas do not match baseline provenance")
    cfg = read_json(ROOT / BENCHMARK)
    mf = float(cfg["scales_GeV"]["F"])
    ms = float(cfg["scales_GeV"]["S"])
    solver = provenance["wilson_solver"]
    steps = int(provenance["wilson_steps"])
    if solver not in ("RK2", "DOP853") or steps < 2:
        p.error("Unsupported solver/steps in source baseline")

    out.mkdir(parents=True)
    meta = {
        "status": "CONDITIONAL_NOT_PHYSICAL_MSbar", "reference": args.reference,
        "models_requested": list(models), "modes": list(CASES),
        "scope": "one-loop candidate 45-Weyl seven-slot tensor Wilson beta",
        "all_three_keep_renormalisable_EFT1_running": True,
        "all_three_keep_UV_F_matching_scalar_matching_SMEFT_running": True,
        "W_FROZEN": "freeze all seven EFT1 Wilson beta terms only",
        "LLSS_OFF": "subtract lambda_HHSS C_LLSS source from scalar_pair beta LLHH block at every RHS call",
        "W_FULL": "unmodified full Wilson beta",
        "heatmap_definition_vs_frozen": "100*(W_FULL - W_FROZEN)/W_FROZEN",
        "heatmap_definition_mixing_off_vs_frozen": "100*(LLSS_OFF - W_FROZEN)/W_FROZEN",
        "heatmap_columns": [
            {"observable": observable, "comparisons": ["running vs frozen", "mixing off vs frozen"]}
            for observable in OBSERVABLES
        ],
        "not_same_as_original_EFT1_off_heatmap": True,
        "no_posthoc_leading_log_added": True,
        "all_heavy_fermions_out_before_EFT1": True,
        "all_scalars_out_together_after_EFT1": True,
        "benchmark_scales_GeV": {"F": mf, "S": ms},
        "conditional_approximations": ["source-to-Weyl normalization uncertified",
            "full scalar tensor and candidate ADM not independently certified",
            "fermion hard one-loop C5 assumed zero", "reduced scalar potential"],
        "source_tables": str(tables), "reference_donor": str(donor["source"]),
        "wilson_solver": solver, "wilson_steps": steps,
        "reuse_cached_batch1": bool(args.reuse_cached_batch1),
        "plot_style": style,
        "allowed_changed_source_for_cached_batch1": (
            list(ALLOWED_CACHED_BATCH1_SOURCE_MISMATCH) if args.reuse_cached_batch1 else []
        ),
        "cached_beta_hash_validation_retained": True,
        "cached_input_interpretation": (
            "Saved Batch 1 UV/EFT1 beta functions are reused and are NOT regenerated from current Wolfram source"
            if args.reuse_cached_batch1 else "Require full Batch 1 source identity"
        ),
    }
    save_json(out / "provenance.json", meta)
    rows = []
    for model in models:
        row = {"reference": args.reference, "model": model, "status": "BLOCKED", "error": ""}
        try:
            outcomes, capture = _run_one_model(ROOT, model, args.reference, donor["x"],
                                                cfg, provenance, solver=solver, steps=steps,
                                                batch1=args.batch1,
                                                keep_trial_files=args.keep_trial_files,
                                                debug=args.debug,
                                                reuse_cached_batch1=args.reuse_cached_batch1)
            estimate = capture.get("beta_LLSS_to_C5_initial")
            summary, matrices = summarize_model(outcomes, estimate, mf, ms)
            row.update(summary)
            row["LLSS_beta_projection_residual_initial"] = capture.get(
                "source_projection_absolute_residual_initial")
            row["LLSS_source_tensor_norm_initial"] = capture.get("source_full_tensor_norm_initial")
            row["LLSS_ablation_rhs_calls"] = capture.get("rhs_calls")
            row["cached_batch1_export_hashes_verified"] = capture.get(
                "cached_batch1_export_hashes_verified", None)
            row["batch1_source_mismatches_json"] = json.dumps(
                capture.get("batch1_source_mismatches", {}), sort_keys=True)
            row["batch1_source_mismatch_accepted_for_exploratory_use"] = capture.get(
                "batch1_source_mismatch_accepted_for_exploratory_use", False)
            row["status"] = "VALID_EXPLORATORY"
            np.savez_compressed(out / f"{model}_C5_three_cases.npz", **matrices)
            save_json(out / f"{model}_observables.json", {
                "model": model, "reference": args.reference,
                "status": row["status"],
                "cases": {k: {"observables": v["observables"], "chi2": v["chi2"],
                               "meta": {key: value for key, value in v["meta"].items()
                                        if key != "scratch_token"}}
                          for k, v in outcomes.items()},
            })
        except Exception as exc:
            row["error"] = f"{type(exc).__name__}: {exc}"
            if args.debug:
                (out / f"{model}_error.txt").write_text(traceback.format_exc(), encoding="utf-8")
            print(f"BLOCKED {model}: {row['error']}", flush=True)
        rows.append(row)
        _write_csv(out / "all16_three_way.csv", rows)
        _write_csv(out / "selected6_three_way.csv", [r for r in rows if r["model"] in SELECTED_SIX])
        save_json(out / "summary.json", {
            "models_requested": len(models),
            "models_completed": sum(r["status"] == "VALID_EXPLORATORY" for r in rows),
            "models_blocked": [r["model"] for r in rows if r["status"] != "VALID_EXPLORATORY"],
            "reference": args.reference,
            "heatmap_interpretation": {
                "running vs frozen": "all EFT1 Wilson-running effects relative to zero Wilson beta",
                "mixing off vs frozen": "all other EFT1 Wilson-running effects with LLSS-to-C5 quartic source disabled, relative to the same frozen baseline",
                "column difference": "LLSS contribution to observable, normalised by the frozen observable",
            },
            "interpretation": "LLSS_fraction_norm close to 1 AND alignment_cosine close to 1 indicates LLSS source dominance, within candidate ADM",
        })
        print(f"DONE {model}: {row['status']}", flush=True)
    _write_long_heatmap_csv(out / "csv" / "all16_heatmap_long.csv", rows, inventory)
    _write_long_heatmap_csv(out / "csv" / "selected6_heatmap_long.csv", rows, SELECTED_SIX)
    _render_heatmaps(out, rows, inventory, "all16", style=style)
    _render_heatmaps(out, rows, SELECTED_SIX, "selected6", style=style)
    _write_donor_report(out, rows, inventory, args.reference, style)
    completed = sum(r["status"] == "VALID_EXPLORATORY" for r in rows)
    print(f"Three-way EFT1 Wilson isolation {completed}/{len(models)}; outputs: {out}", flush=True)
    return 0 if completed == len(models) else 1



def _v59_entry_RunT3EFT1LLSSIsolation():
    raise SystemExit(main())

