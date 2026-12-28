"""Independent validation calculations: one loop bookkeeping.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import math
from typing import Mapping
import numpy as np
from math import isfinite
from math import log
from math import pi
from typing import Sequence

# strict_one_loop_batch2 reference
strict_one_loop_batch2_LOOP = 16.0 * math.pi**2
DEFAULT_ADM = 'fonseca_eq22_six_term'
SCOPE = 'strict_one_loop_included_topologies_not_complete_physical_matching'


def first_order_endpoint(tree: np.ndarray, hard: np.ndarray,
                         beta_channels: Mapping[str,np.ndarray], log_ratio: float
                         ) -> tuple[np.ndarray,dict[str,np.ndarray]]:
    """Pure full-tensor O(hbar) composition; never evolve O(hbar) hard once more.

    beta_channels are 16*pi**2*dC/dln(mu) evaluated ONLY at tree level.
    All arrays have the same tensor shape; no operator is projected/discarded.
    """
    tree=np.asarray(tree,complex)
    hard=np.asarray(hard,complex)
    if tree.ndim != 4 or tree.shape!=hard.shape or tree.shape[0]!=tree.shape[1] or tree.shape[2]!=tree.shape[3]:
        raise ValueError('Expected matching full psi2phi2 tree and hard tensors')
    if not np.isfinite(log_ratio) or not log_ratio < 0:
        raise ValueError('Need finite descending EFT1 logarithm ln(MS/MF)<0')
    if not np.isfinite(tree).all() or not np.isfinite(hard).all():
        raise ValueError('Nonfinite tree or hard Wilson')
    if not beta_channels:
        raise ValueError('Missing the complete candidate ADM channel inventory')
    changes={}
    for name, arr in beta_channels.items():
        if not isinstance(name,str) or not name or name in changes:
            raise ValueError('Invalid/duplicate beta channel name')
        beta=np.asarray(arr,complex)
        if beta.shape!=tree.shape or not np.isfinite(beta).all():
            raise ValueError(f'Incorrect ADM channel {name}')
        changes[name]=(log_ratio/strict_one_loop_batch2_LOOP)*beta
    total=sum(changes.values(), np.zeros_like(tree))
    strict=tree+hard+total
    if not np.isfinite(strict).all():
        raise FloatingPointError('Nonfinite strict one-loop Wilson')
    return strict,changes


def _norm(x:np.ndarray)->float:
    return float(np.linalg.norm(x))


def construct_strict_eft1(case, hard_c5:np.ndarray, *,
                          adm_variant:str=DEFAULT_ADM) -> tuple[dict,dict]:
    """Construct the one-loop-truncated full EFT1 Wilson endpoint.

    case is the *actual* Batch-1 MF input with its sourced hard triangle.
    The tree-level coefficient is reconstructed by removing ONLY its known
    Weinberg seed, leaving every LLSS component unchanged.
    """
    from validation.rge.wilson.adm import beta, SYMMETRIC_TERMS
    from validation.rge.wilson.coordinates import (
        embed_c5, project_c5, symmetry_residual)
    from validation.rge.wilson.ward_and_synthetic import _gauge_norm

    m_f=float(case.mf)
    m_s=float(case.ms)
    if not 0<m_s<m_f:
        raise ValueError('Incorrect EFT order MF>MS')
    hard_c5=np.asarray(hard_c5,complex)
    if hard_c5.shape!=(3,3) or not np.isfinite(hard_c5).all():
        raise ValueError('Hard MF contribution must be finite 3x3')
    if not np.allclose(hard_c5,hard_c5.T,rtol=1e-10,atol=1e-25):
        raise ValueError('Hard Weinberg coefficient must be complex symmetric')
    c_f=np.asarray(case.initial,complex)
    h=embed_c5(hard_c5,case.basis)
    c0=c_f-h
    c5_before,_=project_c5(c_f,case.basis)
    c5_tree,_=project_c5(c0,case.basis)
    if _norm(c5_before-hard_c5)>max(1e-23,1e-9*_norm(hard_c5)):
        raise ValueError('Batch-1 input MF hard boundary does not match stored hard C5')
    if _norm(c5_tree)>max(1e-23,1e-9*_norm(hard_c5)):
        raise ValueError('Reconstructed MF tree has a separate unrecognized Weinberg seed')
    if symmetry_residual(c0)>max(1e-24,1e-10*np.max(abs(c0))):
        raise ValueError('Reconstructed tree violates Wilson exchange symmetry')
    args=case.background.at(math.log(m_f))
    parts,backend=beta(c0,*args,variant=adm_variant)
    if set(parts)!=set(SYMMETRIC_TERMS):
        raise ValueError('ADM channel inventory changed')
    strict,changes=first_order_endpoint(c0,h,parts,math.log(m_s/m_f))
    gauges=_gauge_norm(strict,case.basis)
    if max(gauges.values())>1e-7:
        raise ValueError('Strict first-order endpoint violates gauge Ward identity '+str(gauges))
    c5_run=np.zeros((3,3),complex)
    channels={}
    for key in SYMMETRIC_TERMS:
        value,_res=project_c5(changes[key],case.basis)
        channels[key]=value
        c5_run+=value
    c5_strict,projection_residual=project_c5(strict,case.basis)
    c5_pred=c5_tree+hard_c5+c5_run
    if _norm(c5_strict-c5_pred)>max(1e-23,1e-9*_norm(c5_strict)):
        raise ValueError('Strict one-loop projection differs from hard + seven-channel running')
    data={'C_psi2phi2_tree0_mf':c0,
          'C_psi2phi2_hard_one_loop_mf':h,
          'C_psi2phi2_ms_strict_1loop':strict,
          'C5_MF_hard_fermion_triangle':hard_c5,
          'C5_MF_tree0':c5_tree,
          'C5_EFT1_strict_running_delta':c5_run,
          'C5_EFT1_MS_strict':c5_strict}
    for key,val in channels.items():
        data['C5_EFT1_strict_running_'+key]=val
    manifest={
        'mode':'strict_one_loop', 'scope':SCOPE,
        'mf_gev':m_f,'ms_gev':m_s,'log_ms_over_mf':math.log(m_s/m_f),
        'beta_model':adm_variant,'beta_backend':backend,
        'formula':'C0_MF + C_hard1_MF + log(MS/MF)/(16pi2)*beta(C0_MF)',
        'C0_is_MF_LLSS_from_B_without_one_loop_hard':True,
        'F_hard_C5_included_once':True,
        'F_hard_not_evolved_as_order_zero':True,
        'EFT1_renormalisable_running_background_order':'MF_frozen_for_strict_first_order_Wilson',
        'SMEFT_running_after_scalar_threshold':'existing_RGE_improved_SM_Weinberg',
        'C5_strict_vs_explicit_terms_relative':_norm(c5_strict-c5_pred)/max(_norm(c5_strict),1e-100),
        'C5_projection_residual':float(projection_residual),
        'ward_relative':gauges,
        'C5_norms':{k:_norm(data[k]) for k in (
            'C5_MF_hard_fermion_triangle','C5_EFT1_strict_running_delta','C5_EFT1_MS_strict')},
        'incomplete_finite_F_matching':True,'incomplete_finite_S_matching':True,
        'unverified_full_ADM':True,'physical_C5_certified':False}
    return data,manifest

# matching_soft_subtraction_batch5 reference
matching_soft_subtraction_batch5_SCHEMA='t3-f-triangle-UV-minus-EFT1-soft-and-native-pole-ledger-batch5-v1'
matching_soft_subtraction_batch5_LOOP=1/(16*pi*pi)
SCALE_MULTIPLIERS=(0.5,1.,2.)


def _rel(a,b):
    return float(np.linalg.norm(np.asarray(a)-np.asarray(b)) /
                 max(np.linalg.norm(np.asarray(b)),1e-100))


def _finite_symmetric(a,name):
    x=np.asarray(a,complex)
    if x.shape!=(3,3) or not np.isfinite(x).all() or not np.allclose(
            x,x.T,rtol=1e-10,atol=1e-24):
        raise ValueError(name+': require finite complex symmetric 3x3')
    return (x+x.T)/2


def native_laurent_from_evaluated(per_kernel_and_fermion:np.ndarray,
                                   masses:np.ndarray,mu:float)->dict:
    """Undo the 1+ln(mu^2/Mk^2) multiplier on each native PL source kernel.

    Batch 4's native per-kernel numbers already contain one hbar factor.
    The exact pole=constant=log kernel identities are verified in Batch 4;
    this is only their *numerical reconstruction* and does not drop poles.
    """
    p=np.asarray(per_kernel_and_fermion,complex)
    m=np.asarray(masses,float)
    if (p.ndim!=4 or p.shape[1:]!=(3,3,3) or p.shape[0]<1 or
            m.shape!=(3,) or not np.isfinite(p).all() or
            not np.isfinite(m).all() or np.min(m)<=0 or not isfinite(mu) or mu<=0):
        raise ValueError('Unexpected native kernel/flavour/fermion geometry')
    factor=1+2*np.log(mu/m)
    if np.min(abs(factor))<=0.05:
        raise ValueError('Cannot invert a nearly vanishing native finite multiplier')
    k=p/factor[np.newaxis,:,np.newaxis,np.newaxis]
    poles=k.sum(axis=(0,1))
    logs=np.einsum('kfij,f->ij',k,2*np.log(mu/m),optimize=True)
    finite=p.sum(axis=(0,1))
    if _rel(poles+logs,finite)>1e-12:
        raise ValueError('Native Laurent pole/constant/log decomposition failed')
    for z in (poles,logs,finite):_finite_symmetric(z,'native Laurent')
    return {'per_native_kernel_and_fermion_constant':k,
            'pole_residue':poles,'finite_constant':poles.copy(),
            'finite_scale_log':logs,'formal_pole_dropped':finite,
            'lambda_epsilon_pole_removed_physically':False,
            'native_finite_is_MSbar_hard':False}


def triangle_soft_ledger(c_by_fermion:np.ndarray,masses:np.ndarray,
                         quartic_hhss:np.ndarray,mass_squared:np.ndarray,
                         matching_scale:float=1e5,*,multipliers=SCALE_MULTIPLIERS,
                         projection_tolerance:float=1e-7)->dict:
    """Evaluate exact UV and EFT1 soft loop in the SAME tensor convention.

    Existing hard_matching.py defines w=C_LLSS lambda/(2*16pi2),
    kh=1+ln(mu^2/Mk^2), ks=-B0bar(m_a2,m_b2;mu),
    k_full=triangle_ratio(Mk^2,m_a2,m_b2).

    Exact UV minus renormalized EFT1 soft includes higher-dimensional terms.
    The mass-independent local hard dim5 coefficient is *not* replaced by them.
    Changing mu here changes only the SUBTRACTION scale in the kernel; it is
    not a second heavy-fermion threshold and it does not rerun couplings.
    """
    from validation.conventions.completeness.hard_matching import (
        evaluate_hard_scalar_channel,weinberg_tensor)
    from Numerical.matching.ScalarMatching import master_weinberg_template

    if not np.allclose(weinberg_tensor(),2*master_weinberg_template(),atol=1e-14):
        raise ValueError('Hard-to-master Weinberg normalization changed')
    mf=float(matching_scale)
    if not isfinite(mf) or mf<=0:raise ValueError('Invalid physical fermion threshold')
    multipliers=tuple(float(x) for x in multipliers)
    if (not multipliers or len(set(multipliers))!=len(multipliers) or
            any(not isfinite(x) or x<=0 for x in multipliers) or 1. not in multipliers):
        raise ValueError('Need unique positive scales including common MF')
    from_c = np.asarray(c_by_fermion,complex)
    masses=np.asarray(masses,float)
    quartic_hhss=np.asarray(quartic_hhss,float)
    mass_squared=np.asarray(mass_squared,float)
    if from_c.ndim!=7 or from_c.shape[:5]!=(3,3,3,2,2) or masses.shape!=(3,):
        raise ValueError('Exactly three heavy mass eigenstates and full LLSS tensor required')
    n=from_c.shape[-1]
    if (from_c.shape[-2]!=n or quartic_hhss.shape!=(4,4,n,n) or
            mass_squared.shape!=(n,n) or not np.isfinite(from_c).all()):
        raise ValueError('Complete heavy scalar dimensions missing')
    result={}
    for factor in multipliers:
        scale=mf*factor
        # Equal mu_f,mu_s in this call selects a single common logarithmic
        # renormalization scale; the scalar masses remain the IR regulator.
        r=evaluate_hard_scalar_channel(
            from_c,masses,quartic_hhss,mass_squared,scale,scale,
            C_total_muF=from_c.sum(axis=0),projection_tolerance=projection_tolerance)
        if not r['projection_passed']:
            raise ValueError(f'Full triangle Weinberg projection failed at scale factor {factor}: {r["residuals"]}')
        mat={key:2*np.asarray(a,complex) for key,a in r['matrices'].items()}
        for key in mat:mat[key]=_finite_symmetric(mat[key],key)
        if _rel(mat['hard_muF']+mat['scalar_threshold_muS']+
                mat['higher_dimension_remainder'],mat['full_triangle'])>1e-8:
            raise ValueError('Analytic full-minus-soft exact triangle closure failed')
        # C_hard_full_minus_soft is a finite mass-dependent object and is not
        # matched as a local dimension-five coefficient.
        pole=np.zeros((3,3),complex)
        for row in r['per_pair_terms']:
            z=row['projected_C5_base_not_independently_gauge_invariant']
            pole += 2*(np.asarray(z['real'])+1j*np.asarray(z['imag']))
        pole=_finite_symmetric(pole,'EFT1 scalar bubble pole base')
        # EFT1 bubble = -w * B0, whose UV pole is -w/epsilon_bar.
        if abs(factor-1.)<1e-14:
            base_pole=pole
            terms=r['per_pair_terms']
        result[factor]={
            'scale_gev':scale,
            'hard_local_dim5':mat['hard_muF'],
            'EFT1_soft_finite':mat['scalar_threshold_muS'],
            'full_UV_triangle':mat['full_triangle'],
            'exact_UV_minus_soft':mat['full_triangle']-mat['scalar_threshold_muS'],
            'power_suppressed_dim7plus_remainder':mat['higher_dimension_remainder'],
            'hard_local_plus_soft':mat['hard_muF']+mat['scalar_threshold_muS'],
            'scalar_RGE_log_at_equal_scales':mat['eft1_scalar_log'],
            'eft_soft_1over_epsilon_pole':-pole,
            'projection_residuals':r['residuals'],
        }
    ref=result[1.]
    max_scale_variation=max(_rel(s['hard_local_plus_soft'],ref['hard_local_plus_soft'])
                             for s in result.values())
    max_full_variation=max(_rel(s['full_UV_triangle'],ref['full_UV_triangle'])
                            for s in result.values())
    max_exact_variation=max(_rel(s['exact_UV_minus_soft']+s['EFT1_soft_finite'],
                             ref['full_UV_triangle']) for s in result.values())
    if max(max_scale_variation,max_full_variation,max_exact_variation)>2e-8:
        raise ValueError('UV/soft matching scale cancellation failed')
    # Ratio of dimension-7+ corrections is useful but *never* used to change C5.
    ratio=_rel(ref['power_suppressed_dim7plus_remainder'],ref['full_UV_triangle'])
    return {'schema':matching_soft_subtraction_batch5_SCHEMA,'scales':result,
            'matching_scale_cancellation_relative':max_scale_variation,
            'full_UV_scale_invariance_relative':max_full_variation,
            'UV_minus_EFT1_soft_exact_closure_relative':max_exact_variation,
            'dimension7plus_relative_to_full_triangle':ratio,
            'eft_soft_pole_at_MF':-base_pole,
            'fermion_count':len(masses),
            'heavy_scalar_real_count':n,
            'scalar_pairs_evaluated':len(terms),
            'mass_eigenvalues_squared_gev2':np.linalg.eigvalsh(mass_squared),
            'source_one_loop_formula_verified':'hard_matching.py original full massive triangle + B0bar',
            'massive_remainder_inserted_in_dim5':False,
            'full_one_loop_matching_certified':False}


def comparison_with_native(triangle:dict,native:dict)->dict:
    """Numerical Laurent-pole comparison; never assert native UV status."""
    r=triangle['scales'][1.]
    n=_finite_symmetric(native['formal_pole_dropped'],'native formal coefficient')
    pole=_finite_symmetric(native['pole_residue'],'native raw pole')
    eft=_finite_symmetric(triangle['eft_soft_pole_at_MF'],'EFT1 soft pole')
    tri=_finite_symmetric(r['hard_local_dim5'],'analytic hard local')
    soft=_finite_symmetric(r['EFT1_soft_finite'],'EFT1 soft finite')
    hypo=_finite_symmetric(n-soft,'hypothetical native UV minus EFT soft')
    residual=pole+eft
    # This pole test is informative, NOT a mandatory cancellation: the source
    # is Matchete MatchedEFT and its counterterms are not reconstructed.
    return {'hypothetical_hard_MF':hypo,
            'native_finite_formal_MF':n,
            'EFT1_soft_finite_at_MF':soft,
            'native_raw_pole_residue':pole,
            'analytic_EFT1_soft_pole_residue':eft,
            'unaccounted_pole_or_counterterm_residual':residual,
            'native_vs_analytic_hard_relative':_rel(n,tri),
            'pole_cancellation_relative':float(np.linalg.norm(residual)/max(
                np.linalg.norm(pole),np.linalg.norm(eft),1e-100)),
            'hypothesis_not_certified_reason':(
                'Matchete F-only MatchedEFT raw Laurent output is not established '
                'as an unsubtracted UV amplitude; EFT1 soft and UV counterterms '
                'must be independently identified before this subtraction is physical'),
            'hypothesis_is_MSbar_hard':False,
            'counterterms_applied':False,
            'missing_hard_operator_topologies_completed':False}

# msbar_counterterm_batch6 reference
msbar_counterterm_batch6_LOOP = 16.0 * pi**2
msbar_counterterm_batch6_SCHEMA = 't3-eft1-explicit-scalar-MSbar-CT-native-pole-scale-closure-batch6-v1'
SCENARIOS = ('analytic_triangle', 'native_formal', 'native_as_UV_minus_soft_hypothesis')
ADM_CHANNELS = (
    'yukawa_wavefunction', 'scalar_pair', 'mixed_yukawa_gauge',
    'crossed_yukawa', 'conjugate_coefficient_yukawa',
    'scalar_anomalous_dimension', 'fermion_anomalous_dimension')
SCALE_FACTORS = (0.5, 1.0, 2.0)


def relative(a: np.ndarray, b: np.ndarray) -> float:
    x, y = np.asarray(a), np.asarray(b)
    return float(np.linalg.norm(x-y) / max(float(np.linalg.norm(y)), 1e-100))


def symmetric3(data: np.ndarray, name: str) -> np.ndarray:
    x = np.asarray(data, complex)
    if (x.shape != (3, 3) or not np.isfinite(x).all() or
            relative(x, x.T) > 1e-9):
        raise ValueError(f'{name}: expected finite complex symmetric 3x3')
    return (x + x.T) / 2


def source_scalar_counterterm(c_by_fermion: np.ndarray,
                              quartic_channels: np.ndarray,
                              names: Sequence[str]) -> dict:
    """Compute the EFT1 LLHH divergent scalar bubble and its MSbar CT.

    The pole is mass-independent. All scalar basis rotations cancel between C
    and lambda; using the saved canonical real basis is therefore equivalent
    to summing scalar mass eigenstates. No epsilon pole is formally dropped.

    Returns [quartic_channel,heavy_fermion,flavour,flavour] pole coefficients
    multiplying 1/epsbar. Every full scalar index is contracted, no S1 or S2
    projection or scalar-eigenstate decoupling occurs at MF.
    """
    from Numerical.matching.ScalarMatching import master_weinberg_template

    c = np.asarray(c_by_fermion, complex)
    q = np.asarray(quartic_channels, float)
    names = tuple(names)
    if (c.ndim != 7 or c.shape[:5] != (3, 3, 3, 2, 2) or
            c.shape[-1] != c.shape[-2] or c.shape[-1] not in (8, 12)):
        raise ValueError('Need exactly three fermions and both scalar multiplets')
    n = c.shape[-1]
    if (q.ndim != 5 or q.shape != (len(names), 4, 4, n, n) or
            len(names) == 0 or len(names) != len(set(names)) or
            any(not isinstance(x, str) or not x for x in names)):
        raise ValueError('Source quartic channels must cover the same full scalar basis')
    if not all(np.isfinite(z).all() for z in (c, q)):
        raise ValueError('Nonfinite scalar counterterm input')
    if (not np.allclose(c, c.transpose(0, 2, 1, 4, 3, 5, 6), rtol=1e-9, atol=1e-23)
            or not np.allclose(c, c.swapaxes(-1, -2), rtol=1e-9, atol=1e-23)):
        raise ValueError('Tree LLSS lepton/scalar pair exchange fails')
    if (not np.allclose(q, q.swapaxes(1, 2), rtol=1e-10, atol=1e-12)
            or not np.allclose(q, q.swapaxes(-1, -2), rtol=1e-10, atol=1e-12)):
        raise ValueError('Quartic HHSS pair exchange fails')
    t = master_weinberg_template()
    # [channel, F, flavour, flavour, Lweak, Lweak, Hreal, Hreal]
    amps = np.einsum('kfgijab,xABab->xkfgijAB', c, q, optimize=True)
    amp_scale = 1. / (2. * msbar_counterterm_batch6_LOOP)
    c5_ct = amp_scale * np.einsum('xkfgijAB,ijAB->xkfg',
              amps, t.conj(), optimize=True) / np.vdot(t, t)
    if not np.isfinite(c5_ct).all():
        raise ValueError('Counterterm contraction nonfinite')
    c5 = c5_ct.sum(axis=(0, 1))
    if relative(c5, c5.T) > 1e-8:
        raise ValueError('Total C5 counterterm is not flavour symmetric')
    c5 = symmetric3(c5, 'total EFT1 scalar C5 CT')
    # Per-source projections may be non-singlets. Their sum, not a forced
    # projection of the full Wilson, is the supplied physical tensor test.
    residue = amps.sum(axis=(0, 1)) * amp_scale
    fitted = np.einsum('fg,ijAB->fgijAB', c5, t, optimize=True)
    pure = relative(residue, fitted)
    return {
        'CT_per_channel_per_heavy': c5_ct,
        'CT_per_channel': c5_ct.sum(axis=1),
        'CT_per_heavy': c5_ct.sum(axis=0),
        'CT_scalar_LLHH': c5,
        'EFT1_soft_bare_pole': -c5,
        'EFT1_MSbar_counterterm_pole': c5,
        'renormalized_soft_pole': np.zeros((3, 3), complex),
        'projected_tensor_purity_residual': pure,
        'channel_names': names,
        'scalar_components_active_at_MF': n,
        'fermions_removed_together_at_MF': 3,
        'counterterm_origin': 'actual_EFT1_LLSS_HHSS_scalar_bubble_B0_UV_pole',
        'sign_convention': 'EFT1 bubble pole -C*lambda/(2*16pi2); MSbar CT +same',
    }


def candidate_adm_counterterms(strict: Mapping[str, np.ndarray],
                               log_ms_over_mf: float) -> dict:
    """Compare EFT1 source scalar CT to one-loop *candidate* ADM residues.

    For the declared d=4-2epsilon convention, the residue of a one-loop
    operator MSbar counterterm from a beta channel is beta_C/(2*16pi**2).
    The saved strict evolution is Delta C = beta_C * ln(MS/MF)/(16pi**2),
    so the residue is Delta C/[2 ln(MS/MF)]. NOT a UV native CT.
    """
    L = float(log_ms_over_mf)
    if not isfinite(L) or L >= -1e-5:
        raise ValueError('Require actual descending EFT1 scale interval')
    pieces = {}
    for name in ADM_CHANNELS:
        key = 'C5_EFT1_strict_running_' + name
        if key not in strict:
            raise ValueError('Missing saved full-tensor ADM source channel ' + key)
        pieces[name] = symmetric3(np.asarray(strict[key], complex) / (2*L), key)
    combined = sum(pieces.values(), np.zeros((3, 3), complex))
    actual = symmetric3(strict['C5_EFT1_strict_running_delta'], 'running delta')
    if relative(combined, actual / (2*L)) > 1e-9:
        raise ValueError('Seven-channel candidate ADM residue reassembly failed')
    return {'CT_per_ADM_channel': pieces,
            'CT_candidate_total_7channel': symmetric3(combined, 'candidate ADM total CT'),
            'CT_candidate_scalar_pair': pieces['scalar_pair'],
            'counterterm_origin': 'candidate_ADM_beta_over_2epsilonbar_from_saved_Batch2',
            'native_UV_counterterm_calculated': False}


def native_pole_by_quartic(kernel_constant: np.ndarray,
                           quartic_labels: Sequence[str]) -> dict[str, np.ndarray]:
    """Do not infer a quartic map: retain original Matchete source labels."""
    arr = np.asarray(kernel_constant, complex)
    labels = tuple(quartic_labels)
    if (arr.ndim != 4 or arr.shape[1:] != (3, 3, 3) or
            len(labels) != len(arr) or not np.isfinite(arr).all()):
        raise ValueError('Native Laurent kernel/source metadata shape mismatch')
    out = {}
    for label, coeff in zip(labels, arr):
        if not isinstance(label, str) or not label.startswith('lambda'):
            raise ValueError('Native source quartic name absent')
        out.setdefault(label, np.zeros((3, 3), complex))
        out[label] += coeff.sum(axis=0)
    for k in out:
        out[k] = symmetric3(out[k], k)
    if relative(sum(out.values(), np.zeros((3, 3), complex)), arr.sum(axis=(0, 1))) > 1e-10:
        raise ValueError('Native Laurent grouping by original quartic omitted a source')
    return out


def matching_scale_scenarios(*,
    native_constant_by_kernel_fermion: np.ndarray,
    masses_gev: np.ndarray, c5_analytic_hard_mf: np.ndarray,
    c5_native_formal_mf: np.ndarray, c5_running_delta_mf_to_ms: np.ndarray,
    c5_scalar_bubble_ms: np.ndarray,
    soft_finite: Mapping[float, np.ndarray],
    mu_f: float = 1e5, mu_s: float = 1e3,
    factors: Sequence[float] = SCALE_FACTORS) -> dict:
    """Compose three transparent strict one-loop subtractions, not new thresholds.

    Match-scale variation holds the numerical UV couplings fixed. At mu=mu_F
    analytic_triangle reproduces Batch 2, native_formal reproduces Batch 4,
    and native_as_UV_minus_soft_hypothesis reproduces Batch 5. Only the
    source-triangle hard+soft scale relation is a derived loop identity.
    """
    k = np.asarray(native_constant_by_kernel_fermion, complex)
    mf, ms = float(mu_f), float(mu_s)
    m = np.asarray(masses_gev, float)
    factors = tuple(float(f) for f in factors)
    if (k.ndim != 4 or k.shape[1:] != (3, 3, 3) or m.shape != (3,) or
            np.any(m <= 0) or not np.isfinite(k).all() or not 0 < ms < mf or
            not factors or len(set(factors)) != len(factors) or 1. not in factors or
            any(not isfinite(f) or mf*f <= ms for f in factors)):
        raise ValueError('Matching-scale scan requires one MF, one MS, all three F')
    ah = symmetric3(c5_analytic_hard_mf, 'analytic MF hard')
    nh = symmetric3(c5_native_formal_mf, 'native formal MF hard')
    running = symmetric3(c5_running_delta_mf_to_ms, 'strict EFT1 running')
    bubble = symmetric3(c5_scalar_bubble_ms, 'MS scalar bubble')
    logarithms = np.log(mf / m)
    n0 = np.einsum('kfij,f->ij', k, (1. + 2*logarithms), optimize=True)
    if relative(n0, nh) > 1e-10:
        raise ValueError('Native MF finite source differs from Laurent coefficients')
    root_log = log(ms/mf)
    rows = {}
    for f in factors:
        sf = symmetric3(soft_finite[f], 'soft finite matching scale')
        dlog = log(f)
        n = symmetric3(nh + 2*dlog*k.sum(axis=(0,1)), 'native matching-scale log')
        # The analytic slope is fixed by the actual scalar-bubble MSbar CT
        # (passed through its identity with the analytic matching amplitude).
        a = symmetric3(ah + 2*dlog*analytic_ct_from_soft(soft_finite, factors),
                       'analytic matching-scale log')
        r = symmetric3(running * (log(ms/(mf*f))/root_log), 'EFT1 running at scan scale')
        choices = {
            'analytic_triangle': a,
            'native_formal': n,
            'native_as_UV_minus_soft_hypothesis': n - sf,
        }
        rows[f] = {name: {
            'hard_boundary_MF_renormalization_scale': symmetric3(z, name),
            'EFT1_running_strict_at_MS': r,
            'scalar_bubble_at_MS': bubble,
            'C5_SMEFT_MS': symmetric3(z+r+bubble, name + ' final MS'),
        } for name,z in choices.items()}
    return {'scales': rows, 'native_one_loop_slope': symmetric3(2*k.sum(axis=(0,1)), 'native slope'),
            'strict_EFT1_running_slope': symmetric3(running/root_log, 'EFT1 beta')}


def analytic_ct_from_soft(soft: Mapping[float, np.ndarray],
                          factors: Sequence[float]) -> np.ndarray:
    """Recover analytic hard log slope solely from the *evaluated* B0 finite.

    As B0bar(mu) changes by +2ln f, C5_soft(mu) changes by -2ln f*CT.
    Thus CT = -[soft(f)-soft(1)]/[2ln(f)], entirely independent of native.
    """
    ss = symmetric3(soft[1.], 'soft at MF')
    estimates = []
    for f in factors:
        if f == 1.: continue
        x = symmetric3(soft[f], 'soft matching-scale sample')
        estimates.append(-(x-ss)/(2*log(f)))
    if not estimates:
        raise ValueError('Need matching-scale samples away from MF')
    base = estimates[0]
    if any(relative(v, base)>1e-8 for v in estimates[1:]):
        raise ValueError('EFT1 finite scalar B0 scale slope inconsistent')
    return symmetric3(base, 'analytical B0-derived EFT1 CT')
