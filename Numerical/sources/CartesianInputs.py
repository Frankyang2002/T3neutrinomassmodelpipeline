"""Compact Cartesian input formats and endpoint construction; preserve restricted matching conventions."""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from Numerical.matching.mass_basis.ScalarMassBasis import normalize_model
from Numerical.sources.Endpoint import W_FORMAT, B_FORMAT, W_CONVENTION, Q_CONVENTION, digest, _write_npz

# Compact Cartesian input preparation (same conditional conventions).
def prepare(config, directory):
    """Evaluate the compact UV/fermion input through the common scalar-EFT endpoint."""
    from common.T3Model import MIXED, SPECIAL
    from Numerical.running.Cartesian import matrix, scalar_flow
    from Numerical.matching.mass_basis.ScalarMassBasis import dimensions, from_parameters, scalar_labels
    from Numerical.running.Wilson import TensorBasis, Couplings, evolve, c5_projection, light_flow
    from Numerical.matching.ScalarMatching import _assign_hhss_full
    from Numerical.matching.FermionMatching import (NATIVE_HHSS, NATIVE_TREE, native_tree_factor, native_portal, boundary, match_triangle, triangle_threshold_parts)
    config = Path(config)
    cfg = json.loads(config.read_text(encoding='utf-8-sig'))
    from hashlib import sha256
    point_fingerprint=sha256(json.dumps({k:v for k,v in cfg.items() if k!='finite_fermion_llss_source'},
                                    sort_keys=True,separators=(',',':')).encode()).hexdigest()
    model = normalize_model(cfg['model'])
    from Numerical.running.Cartesian import FORMAT, evolve_uv
    high = cfg['format']==FORMAT
    if high:
        if any(k in cfg for k in ('scalar_self_ms','higgs_mass2_mf_gev2','sm_at_ms')):
            raise ValueError('UV inputs must use a single UV boundary')
        if cfg.get('eft1_flow','dynamic_scalar')!='dynamic_scalar':
            raise ValueError('UV mode requires dynamic_scalar')
        cfg['eft1_flow'] = 'dynamic_scalar'
    elif any(k in cfg for k in ('mu_uv_gev','sm_at_uv','scalar_self_uv',
                                 'additional_quartics_uv','higgs_mass2_uv_gev2')):
        raise ValueError('UV inputs require the Cartesian UV format')
    legacy = cfg['format']=='B_-1-quartic-only-v1' and model=='B_-1'
    native_hhss = cfg['format'] == NATIVE_HHSS
    native = native_hhss or cfg['format'] == NATIVE_TREE
    if native:
        native_tree_factor(model)
    if not high and not legacy and not native and cfg['format'] != 'T3-cartesian-quartic-v1':
        raise ValueError('Expected T3-cartesian-quartic-v1')
    majorana = model in MIXED
    key_mass = 'majorana_masses_gev' if majorana else 'dirac_masses_gev'
    matrix_uv=None
    if 'heavy_mass_matrix_gev' in cfg:
        if any(k in cfg for k in ('majorana_masses_gev','dirac_masses_gev')):
            raise ValueError('Use one heavy mass representation at the UV or fermion matching scale')
        raw = cfg['heavy_mass_matrix_gev']
        k = len(raw['real'])
        matrix_uv = matrix(raw,(k,k))
        if not k:
            raise ValueError('Empty heavy mass matrix')
        # Singular values here check the hierarchy. The full matrix runs to MF.
        cfg[key_mass] = np.linalg.svd(matrix_uv,compute_uv=False).tolist()
    if key_mass not in cfg or ('dirac_masses_gev' if majorana else 'majorana_masses_gev') in cfg:
        raise ValueError(f'{model} requires {key_mass}')
    mf, ms = float(cfg['mu_f_gev']), float(cfg['mu_s_gev'])
    masses = np.asarray(cfg[key_mass],float)
    if (not np.isfinite([mf,ms]).all() or not mf>ms>0 or masses.ndim!=1 or
            not masses.size or not np.isfinite(masses).all() or np.min(masses)<=ms):
        raise ValueError('Require MF > MS > 0 and all fermion masses above MS')
    y = matrix(cfg['Y'],(2,3,len(masses)))
    if native_hhss != ('native_portal' in cfg):
        raise ValueError('native_portal requires T3-native-PL-HHSS-v1 and vice versa')
    general_quartics='quartic_basis_coefficients' in cfg
    if general_quartics:
        if native or legacy or any(k in cfg for k in ('lambda5','lambdaT3','native_portal',
                             'scalar_self_ms','scalar_self_uv','additional_quartics_uv')):
            raise ValueError('Invariant quartics replace all legacy portal/self coordinates')
        lam=np.zeros((2,2)) if dimensions(model)[0]==2 else 0.
    elif native_hhss:
        if 'lambda5' in cfg or 'lambdaT3' in cfg:
            raise ValueError('Do not combine native and Cartesian portals')
        hhss = native_portal(model,cfg['native_portal'])
        lam = np.zeros((2,2)) if dimensions(model)[0]==2 else 0.
    elif dimensions(model)[0] == 2:
        lam = matrix(cfg['lambda5'],(2,2))
        if 'lambdaT3' in cfg or not np.array_equal(lam,lam.T):
            raise ValueError('Expected only a complex symmetric lambda5')
        if not majorana and np.any(lam.diagonal()):
            raise ValueError('Charged fermion models require zero diagonal lambda5')
    else:
        lam = complex(*cfg['lambdaT3'])
        if 'lambda5' in cfg or not np.isfinite(lam):
            raise ValueError('Expected only a finite complex lambdaT3')
    mu = complex(*cfg['scalar_mixing_gev2'])
    if model not in SPECIAL and mu != 0:
        raise ValueError('Forbidden scalar bilinear')
    mass = from_parameters(model,*cfg['scalar_diagonal_gev2'],
                           mu_sq=mu if model in SPECIAL else None)
    m2 = np.linalg.eigvalsh(mass.mass2_canonical_gev2)
    if m2[0]<=0 or m2[-1]>=min(masses)**2:
        raise ValueError('Scalar masses must be positive and below every heavy fermion')
    extra = matrix(cfg['YConj'],(3,len(masses))) if 'YConj' in cfg else None
    rotation_audit=None
    if not high and matrix_uv is not None:
        from Numerical.matching.mass_basis.FermionMassBasis import diagonalize
        original=np.concatenate((y,extra[None]),axis=0) if extra is not None else y
        masses,rotated,residual=diagonalize(model,matrix_uv,original)
        y=rotated[:2]
        extra=rotated[2] if len(rotated)==3 else None
        rotation_audit=dict(mass_rotation_residual=residual,masses_mf_gev=masses.tolist(),
                            convention='F^T MF Fc or F^T MF F/2')
    tree,q = boundary(y,masses,lam,model,native,extra)
    if native_hhss:
        _assign_hhss_full(q,hhss)
    if general_quartics:
        from Numerical.running.Cartesian import general_quartic_tensor
        q=general_quartic_tensor(model,cfg['quartic_basis_coefficients'])
    ns = tree.shape[-1]
    basis = TensorBasis(6,ns,((0,1),(2,3),(4,5)),(0,1,2,3))
    point = Couplings(np.zeros((6,6,ns),complex),q,())
    # The legacy quartic-only path uses a zero light background.
    scale = float(np.max(abs(tree)))
    matching = cfg.get('fermion_matching','t3_triangle' if high else 'tree')
    if matching not in ('tree','t3_triangle'):
        raise ValueError('Unknown fermion_matching')
    initial = tree.copy()
    diagnostic = {}
    origin = 'C_tree + log(MS/MF)*beta_tree/(16*pi^2)'
    flow = cfg.get('eft1_flow','quartic_only')
    reference=cfg.get('strict_reference_scale','MS')
    if reference not in ('MF','MS') or (reference=='MF' and flow!='dynamic_scalar'):
        raise ValueError('strict_reference_scale MF requires dynamic_scalar; otherwise use MS')
    m_ms = mass.mass2_canonical_gev2
    snapshots = {} if rotation_audit is None else dict(
        heavy_mass_matrix_mf=matrix_uv, heavy_masses_mf=masses,
        yukawa_mass_basis_mf=rotated)
    if flow!='dynamic_scalar' and ('scalar_self_ms' in cfg or 'higgs_mass2_mf_gev2' in cfg):
        raise ValueError('Scalar running inputs require dynamic_scalar')
    audit = None
    if high:
        cfg,rotated,masses,q,m_ms,at,snapshots,audit = evolve_uv(
            cfg,model,q,m_ms,y,extra,masses,mf,ms)
        y,extra = rotated[:2],rotated[2] if len(rotated)==3 else None
        tree,_ = boundary(y,masses,lam,model,False,extra)
        initial = tree.copy()
    elif flow=='dynamic_scalar':
        q,m_ms,at,scalar_snapshots = scalar_flow(model,q,m_ms,cfg,mf,ms)
        snapshots.update(scalar_snapshots)
        ev = np.linalg.eigvalsh(m_ms)
        if ev[0]<=0 or ev[-1]>=min(masses)**2:
            raise ValueError('Evolved scalar masses violate the required hierarchy')
    finite_audit=None
    if 'finite_fermion_llss_source' in cfg:
        from Numerical.matching.FermionMatching import load_llss_loop_boundary
        path=Path(cfg['finite_fermion_llss_source'])
        if not path.is_absolute():path=config.parent/path
        n=tree.shape[-1]-4
        tree6=tree[:,:,4:,4:].reshape(3,2,3,2,n,n).transpose(0,2,1,3,4,5)
        loop,finite_audit=load_llss_loop_boundary(path,model,tree6,mf,scalar_labels(model),has_extra=extra is not None)
        if finite_audit['renormalisable_input_sha256']!=point_fingerprint:
            raise ValueError('Finite LLSS source is not bound to the current renormalisable input')
        from Numerical.running.Cartesian import scalar_gauge_data,PAULI
        from Numerical.running.Wilson import gauge_ward_residual
        loop_master=loop.transpose(0,2,1,3,4,5).reshape(6,6,n,n)
        generators,_=scalar_gauge_data(model)
        ward=max(gauge_ward_residual(loop_master,
            np.kron(np.eye(3),PAULI[k]/2 if k<3 else -np.eye(2)/2),g[4:,4:])
            for k,g in enumerate(generators))
        if ward>1e-9:raise ValueError('Finite LLSS source violates electroweak gauge invariance')
        finite_audit['gauge_ward_residual']=ward
        initial[:,:,4:,4:]+=loop_master
        origin+=' + external finite LLSS(MF)'
    q_ref,m_ref=(snapshots['quartic_real_full_mf'],snapshots['mass_squared_full_mf'][4:,4:]
                 ) if reference=='MF' else (q,m_ms)
    if matching == 't3_triangle':
        hard,uv = match_triangle(y,masses,model,native,extra,q_ref,m_ref,mf)
        parts=triangle_threshold_parts(y,masses,model,native,extra,q_ref,m_ref,mf,ms)
        if parts['closure_residual']>1e-10:
            raise ValueError('Fixed-background T3 triangle hard/RG/scalar cancellation failed')
        initial[:,:,:4,:4] = hard
        diagnostic = dict(C5_hard_MF=c5_projection(initial,basis),
                          C5_UV_exact=uv[0],C5_UV_leading=uv[1],
                          C5_triangle_per_fermion_hard=parts['per_fermion']['hard'],
                          C5_triangle_per_fermion_running=parts['per_fermion']['running'],
                          C5_triangle_per_fermion_scalar=parts['per_fermion']['scalar'],
                          C5_triangle_per_fermion_exact=parts['per_fermion']['exact'],
                          C5_triangle_per_fermion_leading=parts['per_fermion']['leading'],
                          triangle_closure_residual=np.array(parts['closure_residual']),
                          triangle_max_mass_ratio=np.array(parts['max_scalar_to_fermion_mass_ratio']),
                          triangle_fermion_masses_gev=masses.copy())
        origin += ' + C_hard_T3(MF)'
    if flow=='dynamic_scalar':
        strict_initial = initial.copy()
        if matching=='t3_triangle':
            hard,_ = match_triangle(y,masses,model,native,extra,at(np.log(mf))[1],m_ms,mf,hard_only=True)
            initial[:,:,:4,:4] = hard
            diagnostic['C5_hard_strict_reference'] = diagnostic['C5_hard_MF']
            diagnostic['C5_hard_MF'] = c5_projection(initial,basis)
        origin += f' ({reference} reference couplings and masses)'
        result = light_flow(model,tree,initial,q,cfg,mf,ms,at,strict_initial,
                            strict_reference=reference)
    elif flow == 'light_sm':
        result = light_flow(model,tree,initial,q,cfg,mf,ms)
    elif flow == 'quartic_only':
        result = evolve(basis,initial,mf,ms,[ms,mf],[point,point],points=2,
                        rtol=1e-10,atol=max(scale*1e-17,1e-100))
        if diagnostic or finite_audit:
            # Strict order excludes beta acting on the one-loop boundary.
            beta_tree = np.einsum('ijab,ABab->ijAB',tree,q,optimize=True)
            result['fixed_order_full'] = initial + np.log(ms/mf)*beta_tree/(16*np.pi**2)
    else:
        raise ValueError('Expected eft1_flow dynamic_scalar, light_sm or quartic_only')
    key = model+'-'+flow.replace('_','-')+':'+digest(config)
    common = dict(model=model, matching_context_id=key, matched_seed_id=key,
                  lagrangian_source_id=key, scheme='MSbar', units='GeV',
                  mu_f_gev=mf,mu_s_gev=ms,synthetic_fixture=True)
    labels = scalar_labels(model)
    frame = model+':canonical_interleaved'
    w = dict(common,format=W_FORMAT,tensor_npz='wilson_at_MS.npz',
             canonical_wilson_convention=W_CONVENTION,scalar_basis_id=frame,
             scalar_source_real_labels=labels,lepton_indices=[[0,1],[2,3],[4,5]],
             higgs_source_indices=list(range(4)),heavy_source_indices=list(range(4,ns)),
             wilson_evolved_to_ms=True,includes_eft1_weinberg=True,
             legacy_direct_llss_to_c5_log_added=False,strict_1loop_endpoint_at_ms=True,
             strict_1loop_origin=origin,strict_background_reference=reference,fermion_matching=matching,
             independent_conjugate_vertex=extra is not None,
             relative_y2_sign=-1 if native and model=='B_-1' else 1,
             fermion_input_format=cfg['format'], native_PL_factor=native_tree_factor(model) if native else None,
             eft1_flow=flow,eft1_solver=result['solver'])
    if finite_audit:
        w['finite_fermion_llss']=finite_audit
    if general_quartics:
        from Numerical.running.Cartesian import quartic_singlet_count,QUARTIC_BASIS_VERSION
        w['scalar_quartic_basis']={'version':QUARTIC_BASIS_VERSION,
            'HHSS_dimension':quartic_singlet_count(model,2),'SSSS_dimension':quartic_singlet_count(model,0),
            'native_dictionary_certified':False}
    if audit:
        w['uv_running'] = audit
    if rotation_audit:
        w['fermion_mass_rotation_mf']=rotation_audit
    b = dict(common,format=B_FORMAT,tensor_npz='background.npz',
             quartic_potential_convention=Q_CONVENTION,quartic_inventory_status='full_tensor',
             wilson_scalar_basis_id=frame,background_scalar_basis_id=frame,
             scalar_background_real_labels=labels,single_common_scalar_threshold=True,
             scalar_mass_origin='synthetic_algebra_only',strict_background_reference=reference,sm_couplings_at_ms=cfg['sm_at_ms'])
    b['apply_scalar_potential_threshold']=cfg.get('apply_scalar_potential_threshold',False)
    if type(b['apply_scalar_potential_threshold']) is not bool:
        raise ValueError('apply_scalar_potential_threshold must be boolean')
    arrays = dict(mass_squared_gev2_ms=m_ms,**snapshots,
                  R_wilson_from_background=np.eye(ns-4),quartic_real_full_ms=q)
    for k in ('ye','yu','yd'):
        arrays[k] = matrix(cfg[k],(3,3))
    if finite_audit:
        diagnostic['C_LLSS_finite_MF']=loop
    wp = _write_npz(directory/'wilson.json',w,dict(C_psi2phi2_ms=result['final'],
        C_psi2phi2_tree_mf=tree,C_psi2phi2_ms_strict_1loop=result['fixed_order_full'],
        C5_EFT1_ms=c5_projection(result['final'],basis),**diagnostic))
    return wp,_write_npz(directory/'background.json',b,arrays)
