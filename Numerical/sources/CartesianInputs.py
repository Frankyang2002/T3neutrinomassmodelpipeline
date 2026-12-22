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
    from Numerical.matching.FermionMatching import (NATIVE_HHSS, NATIVE_TREE, native_tree_factor, native_portal, boundary, match_triangle)
    config = Path(config)
    cfg = json.loads(config.read_text(encoding='utf-8-sig'))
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
    if 'heavy_mass_matrix_gev' in cfg:
        if not high or any(k in cfg for k in ('majorana_masses_gev','dirac_masses_gev')):
            raise ValueError('Use one heavy mass representation at the UV scale')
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
    if native_hhss:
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
    tree,q = boundary(y,masses,lam,model,native,extra)
    if native_hhss:
        _assign_hhss_full(q,hhss)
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
    m_ms = mass.mass2_canonical_gev2
    snapshots = {}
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
        q,m_ms,at,snapshots = scalar_flow(model,q,m_ms,cfg,mf,ms)
        ev = np.linalg.eigvalsh(m_ms)
        if ev[0]<=0 or ev[-1]>=min(masses)**2:
            raise ValueError('Evolved scalar masses violate the required hierarchy')
    if matching == 't3_triangle':
        hard,uv = match_triangle(y,masses,model,native,extra,q,m_ms,mf)
        initial[:,:,:4,:4] = hard
        diagnostic = dict(C5_hard_MF=c5_projection(initial,basis),
                          C5_UV_exact=uv[0],C5_UV_leading=uv[1])
        origin += ' + C_hard_T3(MF)'
    if flow=='dynamic_scalar':
        strict_initial = initial.copy()
        if matching=='t3_triangle':
            hard,_ = match_triangle(y,masses,model,native,extra,at(np.log(mf))[1],m_ms,mf,hard_only=True)
            initial[:,:,:4,:4] = hard
            diagnostic['C5_hard_strict_reference'] = diagnostic['C5_hard_MF']
            diagnostic['C5_hard_MF'] = c5_projection(initial,basis)
        origin += ' (MS couplings, evolved MS masses)'
        result = light_flow(model,tree,initial,q,cfg,mf,ms,at,strict_initial)
    elif flow == 'light_sm':
        result = light_flow(model,tree,initial,q,cfg,mf,ms)
    elif flow == 'quartic_only':
        result = evolve(basis,initial,mf,ms,[ms,mf],[point,point],points=2,
                        rtol=1e-10,atol=max(scale*1e-17,1e-100))
        if diagnostic:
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
             strict_1loop_origin=origin,fermion_matching=matching,
             independent_conjugate_vertex=extra is not None,
             relative_y2_sign=-1 if native and model=='B_-1' else 1,
             fermion_input_format=cfg['format'], native_PL_factor=native_tree_factor(model) if native else None,
             eft1_flow=flow,eft1_solver=result['solver'])
    if audit:
        w['uv_running'] = audit
    b = dict(common,format=B_FORMAT,tensor_npz='background.npz',
             quartic_potential_convention=Q_CONVENTION,quartic_inventory_status='full_tensor',
             wilson_scalar_basis_id=frame,background_scalar_basis_id=frame,
             scalar_background_real_labels=labels,single_common_scalar_threshold=True,
             scalar_mass_origin='synthetic_algebra_only',sm_couplings_at_ms=cfg['sm_at_ms'])
    arrays = dict(mass_squared_gev2_ms=m_ms,**snapshots,
                  R_wilson_from_background=np.eye(ns-4),quartic_real_full_ms=q)
    for k in ('ye','yu','yd'):
        arrays[k] = matrix(cfg[k],(3,3))
    wp = _write_npz(directory/'wilson.json',w,dict(C_psi2phi2_ms=result['final'],
        C_psi2phi2_tree_mf=tree,C_psi2phi2_ms_strict_1loop=result['fixed_order_full'],
        C5_EFT1_ms=c5_projection(result['final'],basis),**diagnostic))
    return wp,_write_npz(directory/'background.json',b,arrays)
