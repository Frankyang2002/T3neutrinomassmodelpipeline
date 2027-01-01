"""All-F-at-one-scale hard LLHH matching: conditional scalar-quartic triangle.

Convention is that of validation/matching/scalar/joint_scalar_source.py (checked on
GitHub main 2c29e5ba, 2026-11-02):
    delta_C5_soft = -project[sum_ab C_LLss_ab lambda_HHss_ab B0bar]/(2*16pi^2).

The hard dim-5 local term for a heavy *mass eigenstate* k, with its separately
normalized tree LLss tensor C_k, is
    C5_hard(muF) = project[sum_k,ab C_k lambda (1+ln(muF^2/Mk^2))]
                   /(2*16pi^2).
This follows by subtracting the EFT1 soft massless-heavy-propagator region from
an explicit one-loop scalar-scalar-heavy-fermion triangle. It is only one
operator topology, not complete matching for the most general UV Lagrangian.

The full zero-external-momentum UV triangle, without a heavy-mass expansion,
is also evaluated. Its difference from the dim-5 EFT result is ONE LOOP but
higher order in mS^2/MF^2 (dimension 7 and above), not a two-loop correction.
No physical C5 is certified without an independently normalized per-k tree
boundary, full UV operator/vertex coverage and complete one-loop subtraction.
"""
from __future__ import annotations
import sys as _v59_sys

from math import isfinite, log, log1p, pi
from typing import Any, Mapping, Sequence
import numpy as np

LOOP = 16.0 * pi**2


def b0bar(a: float, b: float, mu: float) -> float:
    """MSbar scalar B0(0;a,b;mu^2), mass squared a,b positive."""
    a, b, mu = float(a), float(b), float(mu)
    if not all(map(isfinite, (a, b, mu))) or min(a, b, mu) <= 0:
        raise ValueError('Positive finite scalar mass squares and mu required')
    mean = (a+b)/2
    d = (a-b)/(a+b)
    if abs(d) < 1e-3:
        d2 = d*d
        return -log(mean / (mu*mu)) + d2/6 + d2*d2/20 + d2**3/42
    return 1.0-(a*log(a/(mu*mu))-b*log(b/(mu*mu)))/(a-b)


def _f(r: float) -> float:
    x = r-1.0
    if abs(x) < 1e-5:
        if x == 0: return -1.0
        return -(1+x)*log1p(x)/x
    return r*log(r)/(1-r)


def _df(r: float) -> float:
    x = r-1.0
    if abs(x) < 1e-4:
        return -0.5+x/3-x*x/4+x**3/5-x**4/6+x**5/7
    return (log(r)+1-r)/(1-r)**2


def triangle_ratio(M2: float, a: float, b: float) -> float:
    """Full UV triangle / (C_k lambda /2LOOP).

    K=(F(a/M2)-F(b/M2))/(a/M2-b/M2), F(r)=r ln r/(1-r).
    This is the EXACT zero-momentum three-propagator kernel for one massive
    fermion and two real scalar propagators, once the LLss-tree convention is
    fixed. Analytically K -> -1/2 when all three masses coincide, and
    K -> 1+ln(mS^2/M2) when both scalar masses are small and equal.
    """
    M2,a,b=map(float,(M2,a,b))
    if min(M2,a,b)<=0 or not all(map(isfinite,(M2,a,b))):
        raise ValueError('Mass squares must be positive finite')
    x,y=a/M2,b/M2
    if abs(x-y) > 1e-5*max(x,y,1e-100):
        return (_f(x)-_f(y))/(x-y)
    # An integral of the derivative is the exact divided difference. Avoid
    # subtracting nearly equal logarithms for coincident scalar eigenvalues.
    nodes,weights=np.polynomial.legendre.leggauss(32)
    vals=[_df(0.5*((1-t)*x+(1+t)*y)) for t in nodes]
    return float(0.5*np.dot(weights,vals))


def weinberg_tensor() -> np.ndarray:
    eps=np.array([[0.,1.],[-1.,0.]],complex)
    h=np.array([[1.,1j,0.,0.],[0.,0.,1.,1j]],complex)/(2**0.5)
    v=eps@h
    t=np.einsum('ia,jb->ijab',v,v)
    return (t+t.swapaxes(2,3))/2


def project(amplitude: np.ndarray) -> tuple[np.ndarray,float]:
    a=np.asarray(amplitude,dtype=complex)
    if a.shape!=(3,3,2,2,4,4): raise ValueError('Unexpected LLHH shape')
    t=weinberg_tensor()
    c=np.einsum('fgijAB,ijAB->fg',a,t.conj(),optimize=True)/np.vdot(t,t)
    rest=a-np.einsum('fg,ijAB->fgijAB',c,t,optimize=True)
    rel=float(np.linalg.norm(rest)/max(np.linalg.norm(a),1e-300))
    sym=float(np.linalg.norm(c-c.T)/max(np.linalg.norm(c),1e-300))
    if sym>1e-9: raise ValueError('C5 projection is not flavour symmetric')
    return (c+c.T)/2,rel


def _finite_array(x: Any, name: str, *, complex_ok: bool = True) -> np.ndarray:
    a=np.asarray(x,dtype=complex if complex_ok else float)
    if not np.isfinite(a).all(): raise ValueError(name+' non-finite')
    return a


def evaluate_hard_scalar_channel(
    C_by_fermion: np.ndarray, fermion_masses_gev: np.ndarray,
    lambda_hhss: np.ndarray, scalar_mass_squared_gev2: np.ndarray,
    mu_f_gev: float, mu_s_gev: float, *, projection_tolerance: float=1e-8,
    C_total_muF: np.ndarray | None = None,
    lambda_channels: np.ndarray | None = None,
    channel_names: tuple[str, ...] | None = None,
) -> dict:
    """Compute separate one-loop hard, scalar RGE log, joint soft and full UV triangle.

    Inputs MUST be physical-mass-eigenstate contributions to the LLSS tree
    boundary, not copies of the total tensor. Both heavy scalar multiplets
    appear in one real mass matrix; no scalar or fermion is thresholded alone.
    Fermions are all matched together at muF; Mk only labels terms in a sum.

    No claimed physical input normalization is supplied by this function.
    The returned ``dim5_sum`` excludes any other six RGE terms or different
    hard topologies, and ``higher_dimension_remainder`` is not silently
    promoted to a SMEFT dimension-five coefficient.
    """
    c=_finite_array(C_by_fermion,'C_by_fermion')
    ms=_finite_array(scalar_mass_squared_gev2,'scalar mass squared',complex_ok=False)
    q=_finite_array(lambda_hhss,'lambda_HHSS',complex_ok=False)
    masses=_finite_array(fermion_masses_gev,'fermion masses',complex_ok=False)
    mu_f,mu_s=float(mu_f_gev),float(mu_s_gev)
    if not all(map(isfinite,(mu_f,mu_s))) or not mu_f>=mu_s>0:
        raise ValueError('Require one muF >= one muS > 0')
    if c.ndim!=7 or c.shape[1:5]!=(3,3,2,2):
        raise ValueError('C_by_fermion must be (k,3,3,2,2,n,n)')
    k,n=c.shape[0],c.shape[-1]
    if c.shape[-2]!=n or ms.shape!=(n,n) or q.shape!=(4,4,n,n) or masses.shape!=(k,):
        raise ValueError('Inconsistent complete scalar/fermion tensor dimensions')
    if k<1 or n<2 or np.any(masses<=0): raise ValueError('Empty/invalid masses')
    if not np.allclose(c,c.transpose(0,2,1,4,3,5,6),rtol=1e-9,atol=1e-15):
        raise ValueError('LLSS lepton exchange symmetry failed')
    if not np.allclose(c,c.swapaxes(-1,-2),rtol=1e-9,atol=1e-15):
        raise ValueError('LLSS scalar exchange symmetry failed')
    if not np.allclose(q,q.swapaxes(0,1),rtol=1e-9,atol=1e-15) or not np.allclose(q,q.swapaxes(2,3),rtol=1e-9,atol=1e-15):
        raise ValueError('HHSS tensor symmetry failed')
    if not np.allclose(ms,ms.T,rtol=1e-12,atol=1e-10):
        raise ValueError('Scalar mass2 must be real symmetric')
    if lambda_channels is not None:
        qc=_finite_array(lambda_channels,'lambda_HHSS channels',complex_ok=False)
        if qc.ndim!=5 or qc.shape[1:]!=q.shape or not np.allclose(qc.sum(axis=0),q,rtol=1e-11,atol=1e-14):
            raise ValueError('Independent quartic channels must exactly sum to lambda_HHSS')
        if channel_names is None or len(channel_names)!=len(qc) or len(set(channel_names))!=len(qc):
            raise ValueError('Unique named quartic channel required for every tensor')
    elif channel_names:
        raise ValueError('Quartic channel names require channel tensors')
    if C_total_muF is not None:
        total=_finite_array(C_total_muF,'C_total_muF')
        if total.shape!=c.shape[1:] or not np.allclose(total,c.sum(axis=0),rtol=1e-10,atol=1e-15):
            raise ValueError('Per-fermion LLSS sources do not sum to source total')
    ms_e,U=np.linalg.eigh(ms)
    if np.min(ms_e)<=0: raise ValueError('Tachyonic heavy scalar eigenstate')
    cr=np.einsum('kfgijab,ac,bd->kfgijcd',c,U,U,optimize=True)
    qr=np.einsum('ABab,ac,bd->ABcd',q,U,U,optimize=True)
    hard=np.zeros((3,3,2,2,4,4),complex)
    soft=np.zeros_like(hard)
    full=np.zeros_like(hard)
    rg=np.zeros_like(hard)
    terms=[]
    for kk,m in enumerate(masses):
        for a in range(n):
            for b in range(a,n):
                mult=1 if a==b else 2
                w=mult*np.einsum('fgij,AB->fgijAB',cr[kk,...,a,b],qr[...,a,b],optimize=True)/(2*LOOP)
                kh=1+2*log(mu_f/m)
                ks=-b0bar(ms_e[a],ms_e[b],mu_s)
                kf=triangle_ratio(m*m,ms_e[a],ms_e[b])
                kr=2*log(mu_s/mu_f)
                hard+=w*kh
                soft+=w*ks
                full+=w*kf
                rg+=w*kr
                projected_w,projected_residual=project(w)
                terms.append({'projected_C5_base_not_independently_gauge_invariant':
                              {'real':projected_w.real.tolist(),'imag':projected_w.imag.tolist()},
                              'individual_projection_residual':projected_residual,
                              'kernels_apply_to_full_complex_base_without_conjugation':True,
                              'fermion':kk,'scalar_pair':[a,b],'multiplicity':mult,
                              'mass_f_gev':float(m),'mass_scalar_pair_gev':
                              [float(ms_e[a]**.5),float(ms_e[b]**.5)],
                              'hard_kernel':float(kh),'soft_kernel':float(ks),
                              'full_triangle_kernel':float(kf),
                              'rg_scalar_log_kernel':float(kr),
                              'hard_amplitude_frobenius_gev_inv':float(np.linalg.norm(w*kh))})
    arrays={name:project(v) for name,v in {'hard_muF':hard,'eft1_scalar_log':rg,
             'scalar_threshold_muS':soft,'dim5_sum':hard+rg+soft,
             'full_triangle':full,'higher_dimension_remainder':full-hard-rg-soft}.items()}
    max_res=max(r for _,r in arrays.values())
    # The higher-dimensional remainder need not be exactly pure Weinberg when
    # EWSB-split masses were supplied. Such residuals cannot be forced to zero.
    out={key:value for key,(value,_) in arrays.items()}
    channels={}
    if lambda_channels is not None:
        for label,tensor in zip(channel_names,lambda_channels):
            part=evaluate_hard_scalar_channel(c,masses,tensor,ms,mu_f,mu_s,
                projection_tolerance=projection_tolerance,C_total_muF=c.sum(axis=0))
            channels[label]={'matrices':part['matrices'],
                             'projection_residuals':part['residuals'],
                             'physical_C5_certified':False}
        for key in out:
            if not np.allclose(sum((v['matrices'][key] for v in channels.values()),
                                   np.zeros((3,3),complex)),out[key],rtol=1e-9,atol=1e-18):
                raise AssertionError('Quartic-source sum failed for '+key)
    return {'matrices':out,'quartic_channels':channels,'residuals':{key:r for key,(_,r) in arrays.items()},
            'projection_passed':bool(max_res<=projection_tolerance),
            'mass_hierarchy_max_scalar_over_min_fermion':float(np.sqrt(max(ms_e))/min(masses)),
            'dimension_five_truncation':True,'all_fermions_one_muF':True,
            'both_scalars_one_muS':True, 'per_pair_terms':terms,
            'physical_C5_certified':False,
            'complete_hard_one_loop_matching_certified':False,
            'other_six_EFT1_RGE_sources_included':False,
            'higher_dimension_remainder_loop_order':1,
            'higher_dimension_remainder_promoted_to_dim5':False,
            'normalization_requirement': 'independent signed GammaCC-to-Weyl factor and per-fermion tree LLSS tensors'}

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


# inventory independent reference
inventory__doc = "Auditable all-16 T3 operator/contribution ledger, fail closed.\n\nThis inventory separates CODE IMPLEMENTATION from PHYSICAL CERTIFICATION.\nRun with python -B -m validation.matching.fermion.hard_matching --all\n--output-dir output/general_observable/lo_certification_completeness/audit_01.\nAn optional independently prepared hard-input directory is supported.\nGitHub read-only snapshot: 2c29e5ba2c0350b7e9be292e02ceb8bc7c52c0d3,\n2026-11-02. A checked-in module's presence does not certify its source mapping.\n"
import argparse
import csv
import json
from collections import Counter
from hashlib import sha1
from pathlib import Path
from typing import Any

import numpy as np


MODEL_ALPHAS={'A':(-4,-2,0),'B':(-3,-1,1),'C':(-3,-1,1),
              'D':(-2,0,2),'E':(-4,-2,0,2)}
ALL_MODELS=tuple(f'{c}_{x:+d}' if x>=0 else f'{c}_{x}'
                 for c,vs in MODEL_ALPHAS.items() for x in vs)
GIT_COMMIT='2c29e5ba2c0350b7e9be292e02ceb8bc7c52c0d3'
SEQ='UV -> ALL heavy BSM fermions together at muF -> EFT1(H,S1,S2,SM fermions) -> BOTH heavy scalar multiplets together at muS -> SMEFT'
STATUSES={'INCLUDED','ZERO_BY_SYMMETRY','HIGHER_ORDER','MISSING','UNRESOLVED'}
SOURCES={
    'tree':'validation/matching/fermion/MixedFermionThreshold.py',
    'tree_report':'validation/matching/scalar/adapter.py',
    'seven':'validation/rge/wilson/FixedOrderWilsonReference.py',
    'seven_source':'validation/rge/wilson/MasterBoundary.py',
    'bubble':'validation/matching/scalar/joint_scalar_source.py',
    'bubble_adapter':'validation/matching/scalar/adapter.py',
    'direct':'validation/direct_uv/core.py',
    'hard_raw':'validation/matching/fermion/NativeLaurent.py',
    'hard_matchete':'validation/matching/fermion/MixedFermionThreshold.py',
    'matched_scalar_bridge':'validation/matching/scalar/adapter.py',
    'uv':'Lagrangian/interactions/T3Topology.wl',
    'uv_builder':'Lagrangian/model/LagrangianBuilder.wl',
    'uv_catalog':'Lagrangian/model/T3ModelCatalog.wl',
    'quartic':'Lagrangian/interactions/ScalarPotential.wl',
}
# Git blob IDs fetched via the GitHub connector on 2026-11-02. Only paths
# actually verified are pinned; no fabricated hash for the rest.
BLOBS={
 'validation/rge/workflows/RunGeneralT3FermionFirstEFT1Tree.py':'44d9d1dcd1dbf3d1a04b2d10680e60487a4004fb',
 'validation/rge/workflows/RunGeneralT3FermionFirstEFT1OneLoop.py':'3df9f231de5df211d3bc30e0df472291f8e8815a',
 'validation/matching/fermion/NativeLaurent.py':'5a1267f07c5aa7dc4d6f13412573374200917af9',
 'validation/matching/scalar/joint_scalar_source.py':'b2afc8c71b0adc0d0783995e0ea65513e622b712',
 'validation/matching/scalar/adapter.py':'7a8653772c9e8725744599aefc216695b5d34944',
 'validation/matching/scalar/adapter.py':'6929de2aabbd2e69b382db239f558add06059e69',
 'validation/direct_uv/core.py':'abbf261fbf2ca2561482d3e53b84452d1654610e',
 'Lagrangian/interactions/T3Topology.wl':'a45a099a8b766cbad0114a0559cb0bcb80895649',
 'Lagrangian/interactions/ScalarPotential.wl':'58f5bbef2688f9e87a1b8992bca11076ee254437',
 'Lagrangian/interactions/GeneralScalarOperators.wl':'7b5cda73830be1717eb543c6c5d1d99a3dec1dd3',
 'Lagrangian/model/LagrangianBuilder.wl':'98d549cda503b751380dc10c4a56212e5312ccd8',
 'Lagrangian/model/T3ModelCatalog.wl':'9a6c47e10fc83d9480f08353682151180c9fbb4a',
 'Lagrangian/model/T3Fields.wl':'65467ede6ef06a7743e3ca2878debf777dc94507',
}

# Status means "this contribution is represented by code or a mathematical
# proof"; the independent physical_certified field is ALWAYS false unless
# determined from explicitly sourced certificates. We never auto-promote.
ENTRIES=(
 ('EXTRA_NEUTRAL_SCALAR_CONJUGATE_YUKAWA','UNRESOLVED','uv','Additional independent Yukawa exists ONLY if scalar S1 or S2 has Y=0; construction is opt-in via T3_EXPERIMENTAL_GENERAL_FERMIONS, so its contribution to LLSS and one-loop mass must be audited.'),
 ('GENERAL_SCALAR_PORTAL_CHANNEL_CLOSURE','UNRESOLVED','quartic','Extra renormalizable scalar quartics are gated behind environment flags; no justified default zero for symmetry-allowed HHSS couplings.'),
 ('GENERAL_HEAVY_FERMION_FLAVOUR_MASS','UNRESOLVED','uv_builder','Builder explicitly does not certify general off-diagonal flavour mass matrices.'),
 ('TREE_LLSS','INCLUDED','tree','All heavy fermions eliminated at a common muF; formal LLSS tree boundary exists, signed master-Weyl normalization unresolved.'),
 ('TREE_LLHH','ZERO_BY_SYMMETRY','tree','Exact inert Z2 forbids a lepton-Higgs-BSM-fermion Yukawa; no direct Weinberg tree seesaw in the specified T3 UV.'),
 ('ODD_SCALAR_DIM5_LLHS','ZERO_BY_SYMMETRY','uv','One Z2-odd scalar with SM-even external leptons/Higgs is Z2-odd.'),
 ('TREE_LLSS_ALL_SCALAR_PAIRS','UNRESOLVED','tree_report','All saved PL sources retained, but independent completeness of every symmetry-allowed LLSS scalar/SU2 structure is not certified.'),
 ('F_THRESHOLD_HARD_LLHH','MISSING','hard_raw','One-loop hard Weinberg term is allowed, generally nonzero; B_-1/C_-1 raw hard poles/logs exist but no fully subtracted, signed, projected C5 for all 16.'),
 ('F_THRESHOLD_HARD_SCALAR_TRIANGLE_DIM5','UNRESOLVED','bubble','Conditional per-fermion mass eigenstate universal hard kernel added by this batch; physical per-species LLSS tensors/normalization not supplied.'),
 ('F_THRESHOLD_OTHER_HARD_TOPOLOGIES','UNRESOLVED','hard_matchete','Exhaustive UV one-loop operator/counterterm reduction including other Yukawa and gauge topologies not certified.'),
 ('F_THRESHOLD_ONE_LOOP_LLSS','HIGHER_ORDER','tree','One-loop correction to LLSS needs another scalar loop to produce C5 when inert scalars have no VEV: two loops in neutrino mass.'),
 ('EFT1_SEVEN_TERM_C5_MIXING','INCLUDED','seven','Seven-term one-loop master Wilson source implemented; numerical full source/coupling dictionary and signed normalization remain conditional.'),
 ('EFT1_SCALAR_C5_LOG','INCLUDED','seven','A scalar-pair one-loop C_LLSS*lambda contribution; only once in EFT1 logarithmic evolution.'),
 ('EFT1_LLSS_ONE_LOOP_SELF_RUNNING_IN_BUBBLE','HIGHER_ORDER','seven','A one-loop beta correction to tree LLSS inserted into an already one-loop bubble is two loops.'),
 ('JOINT_SCALAR_FINITE_BUBBLE','INCLUDED','bubble','All eigenstate pairs, both scalar multiplets integrated together at one muS; finite B0bar and complex flavour preserved.'),
 ('JOINT_SCALAR_OTHER_OPERATOR_INSERTIONS','UNRESOLVED','bubble','Finite matching of all possible independent EFT1 dimension-five sources and field/counterterm effects not fully certified.'),
 ('DIRECT_UV_ONE_LOOP_P0','INCLUDED','direct','Independent unexpanded one-loop Weyl/real-scalar mass eigenstate kernel; source vertex mapping provisional.'),
 ('ONE_LOOP_HIGHER_DIMENSION_POWER_TERMS','UNRESOLVED','direct','Order mS^2/MF^2 times one-loop is NOT higher-loop; exact triangle kernel available conditionally, but full higher-dimensional EFT basis uncomputed.'),
 ('SMEFT_RUNNING_ON_ONE_LOOP_C5','HIGHER_ORDER','seven','One-loop SMEFT running applied to an O(hbar) Weinberg boundary changes fixed-order mass at O(hbar^2).'),
 ('DOUBLE_COUNT_SCALAR_BUBBLE_LOG','UNRESOLVED','bubble','The EFT1 scalar beta must cancel explicit muS derivative of the joint bubble; certification requires common normalization and all RGE terms.'),
 ('GAUGE_FLAVOUR_COUNTERTERM_WARD','UNRESOLVED','hard_matchete','Wavefunction and scheme/counterterm cancellations are not certified for all sixteen physical inputs.'),
)


def _git_blob(path: Path) -> str | None:
    if not path.is_file(): return None
    content=path.read_bytes()
    return sha1(f'blob {len(content)}\0'.encode()+content).hexdigest()


def source_audit(root: Path) -> dict[str,dict[str,Any]]:
    result={}
    for label,path in SOURCES.items():
        historical_path = {
            "tree": "validation/rge/workflows/RunGeneralT3FermionFirstEFT1Tree.py",
            "hard_matchete": "validation/rge/workflows/RunGeneralT3FermionFirstEFT1OneLoop.py",
        }.get(label, path)
        expect=BLOBS.get(historical_path)
        actual=_git_blob(Path(root)/path)
        result[label]={'path':path,'present_locally':actual is not None,
                       'local_git_blob_sha':actual,'github_snapshot_blob_sha':expect,
                       'github_snapshot_source_path':historical_path,
                       'snapshot_agreement':None if expect is None or actual is None else expect==actual}
    return result


def build_ledger(root: Path | None = None) -> dict[str,Any]:
    audit=source_audit(root) if root is not None else {}
    rows=[]
    for model in ALL_MODELS:
        alpha=int(model.split('_')[1])
        ys1=alpha/2
        ys2=(alpha+2)/2
        for code,status,source,reason in ENTRIES:
            if code=='EXTRA_NEUTRAL_SCALAR_CONJUGATE_YUKAWA' and ys1 != 0 and ys2 != 0:
                status='ZERO_BY_SYMMETRY'
                reason='Hypercharge forbids the opposite-complex-scalar extra Yukawa for this model: neither scalar has Y=0.'
            rec={'model':model,'contribution':code,'status':status,
                 'source_path':SOURCES[source],
                 'quantum_numbers':{'Y_S1':ys1,'Y_S2':ys2,'Y_F':(alpha+1)/2},
                 'basis':'full complex 3x3; both scalar multiplets',
                 'source_supported_reason':reason,'physical_certified':False,
                 'implementation_state': ('conditional_numerical_hard_kernel_new' if code=='F_THRESHOLD_HARD_SCALAR_TRIANGLE_DIM5'
                     else 'source_algorithm_present' if status=='INCLUDED'
                     else 'not_newly_implemented'),
                 'external_blockers':(['signed GammaCC-to-Weyl normalization','full UV/EFT1 operator closure']
                                      if status in ('UNRESOLVED','MISSING') else [])}
            if source in audit: rec['local_source_audit']=audit[source]
            # Only the two models have a verified hard-LLHH *raw factorisation*
            # path. Never infer that physical renormalized C5 is obtained.
            if code=='F_THRESHOLD_HARD_LLHH':
                rec['raw_hard_pole_log_factorization_available']=model in ('B_-1','C_-1')
            rows.append(rec)
    counts=Counter(x['status'] for x in rows)
    return {'format':'t3-leading-one-loop-all16-contribution-ledger-v1',
            'repository_commit_readonly_snapshot':GIT_COMMIT,
            'eft_sequence':SEQ,'models':list(ALL_MODELS),'n_models':len(ALL_MODELS),
            'n_contributions_per_model':len(ENTRIES),'n_rows':len(rows),
            'status_counts':dict(sorted(counts.items())),
            'fully_physics_complete':False,'physical_C5_certified':False,
            'different_loop_order_not_inferred_from_small_coefficient':True,
            'notes':['Included means algorithmically present, never independently physical-certified.',
                     'Unresolved does not imply zero.',
                     'Exact one-loop mS^2/MF^2-suppressed terms are retained as separately tagged triangle remainder, not called two loops.',
                     'A full one-loop neutrino mass is not the same as a dimension-five leading-power EFT truncation.'],
            'sources':audit,'rows':rows}


# Ledger report command (JSON/CSV and optional conditional hard kernel).
ROOT=Path(__file__).resolve().parents[3]
OUTPUT_PREFIX=Path('output/general_observable/lo_certification_completeness')


def tag(model: str) -> str: return model.replace('-','m').replace('+','p')


def encode(a: np.ndarray) -> dict:
    z=np.asarray(a,dtype=complex)
    return {'real':z.real.tolist(),'imag':z.imag.tolist()}


def compute_conditional(model: str, directory: Path) -> dict:
    p=directory/(tag(model)+'.json')
    if not p.is_file(): return {'model':model,'status':'MISSING_INPUT','physical_C5_certified':False,
                                'missing_input':str(p)}
    d=json.loads(p.read_text(encoding='utf-8'))
    if d.get('model')!=model or d.get('tensor_convention')!='T3_REAL_LLSS_HHSS_WEINBERG_v1' or d.get('scheme')!='MSbar':
        raise ValueError(f'{model}: explicit model, tensor convention and MSbar are mandatory')
    npz=p.parent/d.get('tensor_npz','')
    if npz.parent!=p.parent or not npz.is_file():
        raise ValueError(f'{model}: NPZ must be adjacent and named explicitly')
    with np.load(npz,allow_pickle=False) as z:
        required=('C_LLSS_by_fermion','fermion_masses_gev','lambda_HHSS','scalar_mass_squared_gev2','C_LLSS_total_muF')
        if not set(required).issubset(z.files):
            raise ValueError(f'{model}: missing required arrays {sorted(set(required)-set(z.files))}')
        expected_n=12 if model.startswith('E_') else 8
        if z['scalar_mass_squared_gev2'].shape!=(expected_n,expected_n):
            raise ValueError(f'{model}: expected {expected_n} real scalar coordinates covering BOTH multiplets')
        r=evaluate_hard_scalar_channel(z['C_LLSS_by_fermion'],z['fermion_masses_gev'],
              z['lambda_HHSS'],z['scalar_mass_squared_gev2'],float(d['mu_f_gev']),
              float(d['mu_s_gev']),C_total_muF=z['C_LLSS_total_muF'],
              lambda_channels=z['lambda_HHSS_channels'] if 'lambda_HHSS_channels' in z.files else None,
              channel_names=tuple(d.get('quartic_channel_names',[])))
    out={k:v for k,v in r.items() if k not in ('matrices','per_pair_terms','quartic_channels')}
    out.update({'model':model,'status':'CONDITIONAL_NUMERICAL_NOT_PHYSICS_CERTIFIED',
                'input_provenance':d.get('provenance'),
                'source_normalization_certified':bool(d.get('source_normalization_certified',False)),
                'matrices':{k:encode(v) for k,v in r['matrices'].items()},
                'individual_kernel_terms':r['per_pair_terms'],
                'quartic_channels':{name:{'matrices':{k:encode(v) for k,v in item['matrices'].items()},
                                        'projection_residuals':item['projection_residuals'],
                                        'physical_C5_certified':False}
                                    for name,item in r['quartic_channels'].items()}})
    # Even supplied assertions cannot establish independently verified matching.
    out['physical_C5_certified']=False
    return out


def ensure_owned_output(path:Path) -> None:
    path=path.resolve()
    owned=(ROOT/OUTPUT_PREFIX).resolve()
    if path==owned or owned not in path.parents:
        raise ValueError(f'Output restricted to descendant of {owned}')
    if path.exists(): raise FileExistsError('Output already exists; use a new run name: '+str(path))
    path.mkdir(parents=True,exist_ok=False)


def main(argv: list[str] | None=None) -> int:
    p=argparse.ArgumentParser(description=inventory__doc)
    p.add_argument('--all',action='store_true',help='Generate all 16 rows per contribution')
    p.add_argument('--model',choices=ALL_MODELS,help='Optional single model')
    p.add_argument('--hard-input-dir',type=Path,help='Optional independently prepared mass-eigenstate tensor inputs')
    p.add_argument('--output-dir',type=Path,required=True,help='Fresh owned output directory')
    p.add_argument('--check-only',action='store_true')
    a=p.parse_args(argv)
    if not a.all and a.model is None: p.error('Specify --all or --model')
    if a.all and a.model is not None: p.error('--all and --model cannot be combined')
    target=a.output_dir if a.output_dir.is_absolute() else ROOT/a.output_dir
    allowed=(ROOT/OUTPUT_PREFIX).resolve()
    if target.resolve()==allowed or allowed not in target.resolve().parents:
        p.error('Output outside exclusive ownership or not under a NEW child directory')
    ledger=build_ledger(ROOT)
    selected=list(ALL_MODELS) if a.all else [a.model]
    ledger['rows']=[row for row in ledger['rows'] if row['model'] in selected]
    ledger['models']=selected
    ledger['n_models']=len(selected)
    ledger['n_rows']=len(ledger['rows'])
    from collections import Counter
    ledger['status_counts']=dict(Counter(r['status'] for r in ledger['rows']))
    hard={}
    if a.hard_input_dir:
        source=a.hard_input_dir if a.hard_input_dir.is_absolute() else ROOT/a.hard_input_dir
        for model in selected:
            hard[model]=compute_conditional(model,source)
        ledger['conditional_hard_numerical_available']=sum(r['status'].startswith('CONDITIONAL') for r in hard.values())
    if a.check_only:
        print(json.dumps({'n_models':len(selected),'n_rows':len(ledger['rows']),
                          'hard_counts':{m:v['status'] for m,v in hard.items()}},indent=2))
        return 0
    ensure_owned_output(target)
    (target/'ledger.json').write_text(json.dumps(ledger,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    with (target/'ledger.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=['model','contribution','status','implementation_state',
                                    'physical_certified','source_path','source_supported_reason','external_blockers'])
        w.writeheader()
        for r in ledger['rows']:
            w.writerow({key:json.dumps(r[key]) if key=='external_blockers' else r[key] for key in w.fieldnames})
    if a.hard_input_dir:
        (target/'conditional_hard').mkdir()
        for model,val in hard.items():
            (target/'conditional_hard'/(tag(model)+'.json')).write_text(json.dumps(val,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    summary={'model_count':len(selected),'row_count':len(ledger['rows']),
             'status_counts':ledger['status_counts'],'physical_full_one_loop_certified':False,
             'conditional_hard_numerical_statuses':{m:v['status'] for m,v in hard.items()},
             'eft_sequence':ledger['eft_sequence']}
    (target/'summary.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'output':str(target),'summary':summary},indent=2))
    return 0



def _v59_entry_inventory():
    raise SystemExit(main())

