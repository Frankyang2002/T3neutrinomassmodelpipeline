"""Regression of the reorganised numerical interfaces; no native kernel required."""
from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace
import unittest

import numpy as np

from Numerical.optimisation.FullStudy import _load_models
from Numerical.optimisation.ScanConfig import build_uv_state_from_config
from Numerical.State import pack_uv_state, pack_intermediate_scalar_state
from Numerical.running import run_uv_segment, run_intermediate_scalar_segment
from Numerical.Pipeline import build_intermediate_scalar_boundary, run_renormalisable_t3_trajectory
from dataclasses import replace
from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis, SelfBilinearMassBasis, quadratic_kind, quadratic_mass_hessian
from Numerical.running.Wilson import (
    evolve_explicit_gamma, evolve_real_linear, encode_sparse_matrix, REAL_LINEAR_FORMAT, EQUATION, BASIS,
)

ROOT = Path(__file__).resolve().parents[1]

from tests.test_workflow_layout import assert_current_destination

CONVENTION = '16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g'


def make_payload(state, stage, model):
    pack = pack_uv_state if stage == 'UV' else pack_intermediate_scalar_state
    _, layout = pack(state)
    rep = state.representation
    # Synthetic, non-zero beta for every packed coupling. This is an
    # analytic ODE/layout regression, NOT a physical RGBeta beta function.
    metadata = {'SharedScalar': False, 'dS1': rep.d_s1, 'dS2': rep.d_s2,
                'dF': rep.d_f, 'alpha': rep.alpha, 'ReportBetaConvention': CONVENTION,
                'GeneralScalarStage': stage, 'GeneralScalarModel': model}
    if stage == 'EFT1':
        metadata.update(IntegratedField='F', ActiveBSMFields=['S1','S2'])
    return dict(format='general-t3-quadratic-rgbeta-experimental-v1',
                status='SuccessCandidateMassBeta', metadata=metadata,
                report_betas={k:'0.125*'+k for k in layout.names})


def run_all16():
    result = {}
    manifest = json.loads((ROOT/'docs/general_scalar_trial_operator_manifest.json').read_text())
    families = {(1,3,2):'A',(2,2,1):'B',(2,2,3):'C',(3,1,2):'D',(3,3,2):'E'}
    for name, dims, path in _load_models():
        raw = json.loads(path.read_text())
        raw.setdefault('scan',{'bindings':{}})
        state = build_uv_state_from_config(SimpleNamespace(raw=raw),{}).validated()
        family=families[dims[:3]]
        model=f'{family}_{dims[3]:+d}'
        start=state.mu_gev
        eft0=build_intermediate_scalar_boundary(replace(state,mu_gev=start/10))
        trajectory=run_renormalisable_t3_trajectory(
            state, make_payload(state,'UV',model), make_payload(eft0,'EFT1',model),
            mu_fermion_threshold_gev=start/10, mu_scalar_threshold_gev=start/100,
            uv_save_scales_gev=np.geomspace(start,start/10,5),
            eft1_save_scales_gev=np.geomspace(start/10,start/100,5))
        uv,eft=trajectory.uv,trajectory.eft1
        factor=np.exp(.125*np.log(.1)/(16*np.pi**2))
        np.testing.assert_allclose(uv.final_vector,uv.initial_vector*factor,rtol=1e-8,atol=1e-10)
        np.testing.assert_allclose(eft.final_vector,eft.initial_vector*factor,rtol=1e-8,atol=1e-10)
        assert not {'MF','y1','y2'}.intersection(eft.layout.names)
        kind=quadratic_kind(manifest,model)
        spectrum=quadratic_mass_hessian(manifest,model,3.e6,4.e6,0j if kind=='none' else 2e4+7e3j)
        result[model]={'uv_names':list(uv.layout.names),'eft_names':list(eft.layout.names),
                       'uv_scales':uv.mu_gev.tolist(),'eft_scales':eft.mu_gev.tolist(),
                       'uv_trajectory':uv.y.tolist(),'eft_trajectory':eft.y.tolist(),
                       'uv_nfev':uv.nfev,'eft_nfev':eft.nfev}
    return result


class NumericalConsolidationTests(unittest.TestCase):
    def test_all16_uv_to_scalar_eft(self):
        self.assertEqual(len(run_all16()),16)

    def test_single_mass_basis_module(self):
        for dim in (1,3):
            for mu in (0j,500+600j,-700+20j):
                basis=SelfBilinearMassBasis.build('S1',dim,2.3e6,mu)
                rng=np.random.default_rng(dim)
                re,im=rng.normal(size=(2,dim))
                self.assertTrue(np.isclose(basis.potential_old(basis.fields(re,im)),
                                           basis.potential_mass_basis(re,im),rtol=2e-13))
        for model in ('B_-1','C_-1'):
            basis=MixedDoubletMassBasis.build(model,3e6,4e6,20e3+70e3j)
            basis.verify()
            x=np.array([.2+.3j,.4-.1j]);y=np.array([-.3+.5j,.2+.7j])
            s1,s2=basis.original_fields(x,y)
            self.assertTrue(np.isclose(basis.old_potential(s1,s2),basis.new_potential(x,y),rtol=2e-13))

    def test_quadratic_potential_common_hessian_all16(self):
        from common.T3Model import ALL_MODELS
        from Numerical.matching.mass_basis.ScalarMassBasis import (
            dimensions, special_kind, quadratic_tensors, interleaved_real_hessian,
            real_quadratic_hessian, from_parameters, invariant_metric, EPS,
            analytic_mass_squared,
        )
        manifest = json.loads((ROOT/'docs/general_scalar_trial_operator_manifest.json').read_text())
        rng = np.random.default_rng(181)
        for model in ALL_MODELS:
            d1, d2, _ = dimensions(model)
            kind = special_kind(model)
            for mu in [0j, 7e3+2e4j, -1e4+4e3j] if kind != 'ordinary' else [0j]:
                n = d1+d2
                for convention in ('native_cartesian','spherical_potential'):
                    A, B = quadratic_tensors(model, 3e5, 5e5, mu, convention=convention)
                    H = real_quadratic_hessian(A, B)
                    H_interleaved = interleaved_real_hessian(A, B)
                    for _ in range(4):
                        z = (rng.normal(size=n)+1j*rng.normal(size=n))/np.sqrt(2)
                        s1,s2 = z[:d1],z[d1:]
                        potential = 3e5*np.vdot(s1,s1).real+5e5*np.vdot(s2,s2).real
                        if kind == 'mixed_doublets':
                            potential += 2*np.real(mu*np.vdot(s1,EPS@s2.conj()))
                        elif kind != 'ordinary':
                            chosen = s1 if kind=='self_s1' else s2
                            metric = -np.eye(len(chosen)) if convention=='native_cartesian' else invariant_metric(len(chosen))
                            potential += 2*np.real(mu*(chosen.conj()@metric@chosen.conj()))
                        grouped = np.sqrt(2)*np.r_[z.real,z.imag]
                        interleaved = np.sqrt(2)*np.column_stack((z.real,z.imag)).ravel()
                        np.testing.assert_allclose(.5*grouped@H@grouped,potential,rtol=2e-14)
                        np.testing.assert_allclose(.5*interleaved@H_interleaved@interleaved,potential,rtol=2e-14)
                    np.testing.assert_allclose(np.linalg.eigvalsh(H),analytic_mass_squared(
                        manifest,model,3e5,5e5,mu),rtol=2e-13,atol=1e-8)
                adapter = from_parameters(model,3e5,5e5,mu if kind!='ordinary' else None)
                values, rotation = adapter.physical_eigenbasis()
                np.testing.assert_allclose(rotation.T@rotation,np.eye(2*n),atol=2e-13)
                np.testing.assert_allclose(rotation.T@adapter.mass2_canonical_gev2@rotation,
                                           np.diag(values),rtol=2e-13,atol=1e-8)
            if kind=='ordinary':
                with self.assertRaises(ValueError):
                    from_parameters(model,3e5,5e5,1j)
            else:
                with self.assertRaises(ValueError):
                    from_parameters(model,3e5,5e5,1e6+1e6j)

    def test_joint_scalar_bubble_covariance_all16(self):
        from common.T3Model import ALL_MODELS
        from Numerical.matching.mass_basis.ScalarMassBasis import special_kind, from_parameters
        from Numerical.matching.ScalarMatching import bubble_amplitude, rotate_llss, LOOP
        rng = np.random.default_rng(991)
        nodes, weights = np.polynomial.legendre.leggauss(64)
        x, w = (nodes+1)/2, weights/2
        for model in ALL_MODELS:
            mu = 2e4+7e4j if special_kind(model)!='ordinary' else None
            adapter = from_parameters(model,3e5,5e5,mu)
            H = adapter.mass2_canonical_gev2
            n = len(H)
            c = rng.normal(size=(3,3,2,2,n,n))+1j*rng.normal(size=(3,3,2,2,n,n))
            c = (c+c.swapaxes(-1,-2))/2
            q = rng.normal(size=(4,4,n,n))
            q = (q+q.swapaxes(0,1))/2
            q = (q+q.swapaxes(2,3))/2
            scale = 1100.
            amp = bubble_amplitude(c,q,H,scale,detailed=False)["amplitude"]
            # Independent Feynman parameter integral for the spectral kernel.
            masses,U = adapter.physical_eigenbasis()
            B = -np.einsum('k,kab->ab',w,np.log(
                ((1-x[:,None,None])*masses[None,:,None]+x[:,None,None]*masses[None,None,:])/scale**2))
            cm = rotate_llss(c,U)
            qm = np.einsum('ABab,ak,bl->ABkl',q,U,U,optimize=True)
            reference = -np.einsum('fgijab,ABab,ab->fgijAB',cm,qm,B,optimize=True)/(2*LOOP)
            np.testing.assert_allclose(amp,reference,atol=2e-14,rtol=2e-12)
            # A common arbitrary orthogonal real-field coordinate change
            # must not alter the amplitude, even in degenerate multiplets.
            R,_ = np.linalg.qr(rng.normal(size=(n,n)))
            rotated = bubble_amplitude(rotate_llss(c,R),
                        np.einsum('ABab,ak,bl->ABkl',q,R,R,optimize=True),
                        R.T@H@R,scale,detailed=False)["amplitude"]
            np.testing.assert_allclose(amp,rotated,atol=2e-14,rtol=2e-12)

    def test_real_linear_gamma_preserves_conjugate_term(self):
        mu_f,mu_s=1000.,100.
        A=encode_sparse_matrix(np.array([[.3+0j]]))
        B=encode_sparse_matrix(np.array([[.7+0j]]))
        gamma=dict(format=REAL_LINEAR_FORMAT,equation=EQUATION,basis=BASIS,model='A_-4',
                   ordered_tensor_sha256='synthetic',closure_includes_zero_boundary_components=True,
                   conjugate_term_included=True,mu_S_gev=mu_s,coordinates=['c'],
                   samples=[dict(mu_gev=x,A=A,B=B) for x in (mu_s,mu_f)])
        result=evolve_real_linear(['c'],np.array([2+3j]),gamma,model='A_-4',
                                  tensor_sha256='synthetic',mu_f=mu_f)
        ln=np.log(mu_s/mu_f)/(16*np.pi**2)
        np.testing.assert_allclose(result['trajectory_real'][-1],[2*np.exp((.3+.7)*ln)])
        np.testing.assert_allclose(result['trajectory_imag'][-1],[3*np.exp((.3-.7)*ln)])
        self.assertFalse(result['physical_eft1_wilson_rge_certified'])

    def test_removed_paths_and_val_ownership(self):
        moves=json.loads((ROOT/'docs/NUMERICAL_SOURCE_MOVES.json').read_text())
        engine=json.loads((ROOT/'docs/NUMERICAL_ENGINE_MOVES.json').read_text())
        research=json.loads((ROOT/'docs/NUMERICAL_RESEARCH_MOVES.json').read_text())
        retired=json.loads((ROOT/'docs/NUMERICAL_RETIREMENTS.json').read_text())
        final=json.loads((ROOT/'docs/NUMERICAL_FINAL_MOVES.json').read_text())
        matching=json.loads((ROOT/'docs/MATCHING_MOVES.json').read_text())
        def assert_destination(new):
            if new:
                dest=matching.get(new,new)
                for name in ([dest] if isinstance(dest,str) else dest):
                    assert_current_destination(name)
        for old,new in moves.items():
            self.assertFalse((ROOT/old).exists(),old)
            new=research.get(engine.get(new,new),engine.get(new,new))
            if new in retired:
                self.assertFalse((ROOT/new).exists(),new)
                new=retired[new]['replacement']
                if new:
                    new=final.get(new,{'replacement':new})['replacement']
                    assert_destination(new)
            else:
                new=final.get(new,{'replacement':new})['replacement']
                assert_destination(new)
        source=(ROOT/'Numerical/running/IVP.py').read_text()
        self.assertEqual(source.count('_scipy_solve_ivp('),1)



class ThresholdPhysicsTests(unittest.TestCase):
    def test_degenerate_majorana_mass_basis(self):
        from Numerical.matching.mass_basis.FermionMassBasis import positive_takagi, diagonalize
        rng=np.random.default_rng(123)
        def unitary(k):
            return np.linalg.qr(rng.normal(size=(k,k))+1j*rng.normal(size=(k,k)))[0]
        for k in (1,2,3,5):
            for spectrum in (np.full(k,1e5), 1e5*(1+np.arange(k)*1e-12),
                             np.linspace(1e5,2e5,k)):
                u=unitary(k)
                m=u.conj()@np.diag(spectrum)@u.conj().T
                y=rng.normal(size=(2,3,k))+1j*rng.normal(size=(2,3,k))
                masses,r,residual=positive_takagi(m)
                np.testing.assert_allclose(masses,spectrum,rtol=2e-12)
                np.testing.assert_allclose(r.conj().T@r,np.eye(k),atol=2e-12)
                np.testing.assert_allclose(r.T@m@r,np.diag(masses),atol=2e-9)
                for model in ('B_-1','C_-1'):
                    d,rotated,_=diagonalize(model,m,y)
                    # Nondegenerate and degenerate rotations must reproduce
                    # the inverse mass contraction in the original basis.
                    for i in (0,1):
                        for j in (0,1):
                            np.testing.assert_allclose((rotated[i]/d)@rotated[j].T,
                                y[i]@np.linalg.solve(m,y[j].T),rtol=1e-10,atol=1e-16)
        with self.assertRaises(ValueError): positive_takagi([[1,0],[0,0]])

    def test_triangle_above_and_below_degenerate_propagator_scales(self):
        from Numerical.matching.FermionMatching import triangle_reference
        from scipy.integrate import quad
        for r,s in ((1e-5,2e-5),(.4,2.),(3.,5.),(1.,1.),(1.,3.),(3.,1.)):
            exact,leading=triangle_reference(r,s)
            # Independent rational integral via t=x/(1-x), valid even when r,s>1.
            expected=-quad(lambda x:x/((x+r*(1-x))*(x+s*(1-x))),0,1,
                           epsabs=1e-12,epsrel=2e-12)[0]
            np.testing.assert_allclose(exact,expected,rtol=4e-12,atol=1e-13)
            np.testing.assert_allclose(triangle_reference(s,r),(exact,leading),rtol=1e-13)
        with self.assertRaises(ValueError): triangle_reference(0,1)

    def test_bubble_extreme_scales(self):
        from Numerical.matching.ScalarMatching import b0bar
        from math import log
        for a,b,mu in ((1e300,1e300,1e150),(1e308,1e308,1e154),
                       (1e-300,1e-300,1e-150),(1e-300,1e300,1.),
                       (1e-300,1e-300,1e150)):
            val=b0bar(a,b,mu)
            self.assertTrue(np.isfinite(val))
            expected=2*log(mu)-log(a) if a==b else 1+2*log(mu)-log(b)
            self.assertAlmostEqual(val,expected,places=10)
            self.assertAlmostEqual(val,b0bar(b,a,mu),places=12)

    def test_general_triangle_matching_scale_cancellation_all16(self):
        from Numerical.matching.FermionMatching import boundary,triangle_threshold_parts
        from Numerical.matching.mass_basis.ScalarMassBasis import from_parameters,dimensions
        from common.T3Model import ALL_MODELS,MIXED,SPECIAL,SELF_S1,SELF_S2
        rng=np.random.default_rng(202)
        for model in ALL_MODELS:
            a,_,_=dimensions(model)
            y=(rng.normal(size=(2,3,3))+1j*rng.normal(size=(2,3,3)))*1e-3
            masses=np.array([5000.,8000.,10000.])
            lam=np.array([[.02,.03],[.03,.04]]) if model in MIXED else np.array([[0,.02],[.02,0]]) if a==2 else .02+.01j
            extra=(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))*1e-3 if model in SELF_S1|SELF_S2 else None
            _,q=boundary(y,masses,lam,model,False,extra)
            h=from_parameters(model,2e6,3e6,1e4+2e4j if model in SPECIAL else None).mass2_canonical_gev2
            first=triangle_threshold_parts(y,masses,model,False,extra,q,h,8000.,1500.)
            for mf,ms in ((6000.,1500.),(8000.,2000.),(12000.,1000.)):
                out=triangle_threshold_parts(y,masses,model,False,extra,q,h,mf,ms)
                self.assertLess(out['closure_residual'],1e-12,model)
                np.testing.assert_allclose(out['total']['sequential'],first['total']['leading'],rtol=2e-12,atol=1e-24)
                np.testing.assert_allclose(out['per_fermion']['hard']+out['per_fermion']['running']+
                    out['per_fermion']['scalar'],out['per_fermion']['leading'],rtol=2e-12,atol=1e-24)
                self.assertFalse(out['complete_matching_certified'])
            self.assertGreater(first['power_remainder_relative'],0.)

    def test_arbitrary_heavy_flavour_input_at_mf_all16(self):
        import tempfile
        from examples.NumericalDemo import example
        from Numerical.sources.CartesianInputs import prepare
        from common.T3Model import ALL_MODELS,MIXED,SELF_S1,SELF_S2
        rng=np.random.default_rng(83)
        def unitary():
            return np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))[0]
        def encode(x):
            return dict(real=x.real.tolist(),imag=x.imag.tolist())
        def decode(x):
            return np.array(x['real'])+1j*np.array(x['imag'])
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            for model in ALL_MODELS:
                example(model,root/model/'seed',matched=True)
                cfg=json.loads((root/model/'seed'/'fermion.json').read_text())
                key='majorana_masses_gev' if model in MIXED else 'dirac_masses_gev'
                cfg[key]=[8e4,8e4,1.2e5]
                if model in SELF_S1|SELF_S2:
                    cfg['YConj']=encode(.2*decode(cfg['Y'])[0])
                src=root/model/'diagonal.json';src.write_text(json.dumps(cfg))
                w,_=prepare(src,root/model/'diag')
                u=unitary();v=u if model in MIXED else unitary()
                cfg['heavy_mass_matrix_gev']=encode(u.T@np.diag(cfg.pop(key))@v)
                y=decode(cfg['Y']);cfg['Y']=encode(np.stack([y[0]@u,y[1]@v]))
                if 'YConj' in cfg:
                    cfg['YConj']=encode(decode(cfg['YConj'])@(u if model in SELF_S1 else v))
                src=root/model/'rotated.json';src.write_text(json.dumps(cfg))
                wr,_=prepare(src,root/model/'rotated')
                with np.load(w.parent/'wilson_at_MS.npz') as x,np.load(wr.parent/'wilson_at_MS.npz') as z:
                    for name in ('C_psi2phi2_tree_mf','C5_hard_MF','C5_UV_exact','C5_UV_leading'):
                        np.testing.assert_allclose(x[name],z[name],rtol=3e-11,atol=1e-24,err_msg=model+' '+name)
                self.assertLess(json.loads(wr.read_text())['fermion_mass_rotation_mf']['mass_rotation_residual'],1e-12)

    def test_mf_fixed_order_reference_end_to_end(self):
        from examples.NumericalDemo import example
        from Numerical.sources.CartesianInputs import prepare
        from Numerical.sources.Endpoint import run_case
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            example('D_-2',root/'base',native=True,matched=True,light=True,dynamic=True)
            src=root/'base'/'fermion.json'
            cfg=json.loads(src.read_text())
            cfg['strict_reference_scale']='MF'
            src=root/'mf.json';src.write_text(json.dumps(cfg))
            w,b=prepare(src,root/'inputs')
            report=run_case(wilson_manifest=w,background_manifest=b,output_dir=root/'result',
                            mode='strict_one_loop',match_only=True)
            self.assertEqual(report['rge_bookkeeping']['scalar_threshold_background_reference'],'MF')
            self.assertLess(report['triangle_check']['strict_vs_UV_leading'],1e-11)
            self.assertLess(report['triangle_check']['fixed_background_closure_residual'],1e-12)
            with np.load(b.parent/'background.npz') as z, np.load(root/'result'/'scalar_mass_basis.npz') as out:
                np.testing.assert_allclose(out['mass_squared_eigenvalues_gev2'],
                    np.linalg.eigvalsh(z['mass_squared_full_mf'][4:,4:]))
            self.assertEqual(len(report['triangle_check']['per_fermion']),3)


class AllPhasePhysicsTests(unittest.TestCase):
    def test_complete_scalar_quartic_invariant_space(self):
        from Numerical.running.Cartesian import (invariant_quartic_basis, quartic_singlet_count,
            scalar_gauge_data, general_quartic_tensor, QUARTIC_BASIS_VERSION, quartic_beta,scalar_legs)
        from Numerical.matching.ScalarMatching import scalar_gauge_ward_residuals
        from common.T3Model import ALL_MODELS
        rng=np.random.default_rng(303)
        from Numerical.matching.mass_basis.ScalarMassBasis import dimensions
        archived=json.loads((ROOT/'docs/general_scalar_trial_operator_manifest.json').read_text())['models']
        for model in ALL_MODELS:
            d1,d2,_=dimensions(model)
            # Baseline Hermitian portals/self/cross and complex T3, plus
            # independently catalogued non-Hermitian pairs (two real each).
            baseline=sum(min(2,d) for d in (d1,d2))+2+sum(1+(d==3) for d in (d1,d2))+min(d1,d2)
            self.assertEqual(quartic_singlet_count(model,2)+quartic_singlet_count(model,0),
                baseline+2*archived[model]['extra_quartic_complex_couplings'])
            g,boxes=scalar_gauge_data(model);n=len(g[0]);coeff={'version':QUARTIC_BASIS_VERSION}
            for key,h in (('HHSS',2),('SSSS',0)):
                p,b=invariant_quartic_basis(model,h)
                self.assertEqual(len(p),quartic_singlet_count(model,h))
                flat=b.reshape(len(b),-1)
                np.testing.assert_allclose(flat@flat.T,np.eye(len(b)),atol=2e-12)
                for t in b:
                    self.assertTrue(scalar_gauge_ward_residuals(t,np.eye(n-4),g)['passed'])
                coeff[key]=rng.normal(size=len(b)).tolist()
            q=general_quartic_tensor(model,coeff)
            dq=quartic_beta(q,scalar_legs(model,.36,.65,.5),boxes,.36,.65,.2)
            self.assertTrue(scalar_gauge_ward_residuals(dq,np.eye(n-4),g)['passed'])

    def test_scalar_effective_potential_divided_difference(self):
        from Numerical.matching.ScalarMatching import scalar_potential_threshold,_assign_hhss_full
        from scipy.integrate import quad
        rng=np.random.default_rng(17)
        n=4;m=np.array([2.,3.,5.,7.])*1e6
        a=rng.normal(size=(n,n));a=(a+a.T)/2
        q=np.zeros((n+4,)*4);_assign_hhss_full(q,np.einsum('AB,ab->ABab',np.eye(4),a))
        scale=1500.;result=scalar_potential_threshold(q,np.diag(m),scale)
        # Feynman-parameter integral for the divided difference, independent of B0bar.
        ex=sum(a[i,j]**2*quad(lambda x:np.log((x*m[i]+(1-x)*m[j])/scale**2),0,1)[0]
               for i,j in np.ndindex(n,n))/(32*np.pi**2)
        self.assertAlmostEqual(result['delta_lambdaH'],ex,places=13)
        ep=np.sum(m*(np.log(m/scale**2)-1)*a.diagonal())/(32*np.pi**2)
        self.assertAlmostEqual(result['delta_higgs_mass2_gev2'],ep,places=7)
        # Change matching scale: derivative cancels the heavy contribution to the beta.
        h=1e-4
        r1=scalar_potential_threshold(q,np.diag(m),scale*np.exp(h))
        r2=scalar_potential_threshold(q,np.diag(m),scale*np.exp(-h))
        self.assertAlmostEqual((r1['delta_lambdaH']-r2['delta_lambdaH'])/(2*h),
                               -np.sum(a*a)/(16*np.pi**2),places=10)
        np.testing.assert_allclose((r1['delta_higgs_mass2_gev2']-r2['delta_higgs_mass2_gev2'])/(2*h),
            -np.dot(m,a.diagonal())/(16*np.pi**2),rtol=1e-8)
        u=np.linalg.qr(rng.normal(size=(n,n)))[0]
        qr=np.zeros_like(q);_assign_hhss_full(qr,np.einsum('AB,ab->ABab',np.eye(4),u.T@a@u))
        rotated=scalar_potential_threshold(qr,u.T@np.diag(m)@u,scale)
        for key in ('delta_lambdaH','delta_higgs_mass2_gev2'):
            np.testing.assert_allclose(rotated[key],result[key],rtol=1e-12)

    def test_scalar_EFT_ll_sector_against_master_all16(self):
        from Numerical.running.Cartesian import (dimensions,scalar_gauge_data,invariant_quartic_basis,H,PAULI,O4)
        from Numerical.running.WilsonBeta import six_term_beta_total,Couplings,light_beta
        from Numerical.running.Wilson import gauge_ward_residual
        from Numerical.matching.FermionMatching import boundary
        from Numerical.matching.ScalarMatching import master_weinberg_template
        from common.T3Model import ALL_MODELS
        rng=np.random.default_rng(4);zero=np.zeros((3,3))
        for model in ALL_MODELS:
            a,_,_=dimensions(model)
            y=(rng.normal(size=(2,3,3))+1j*rng.normal(size=(2,3,3)))*.1
            c,q=boundary(y,np.array([1.,2.,3.]),np.zeros((2,2)) if a==2 else 0.,model)
            g,_=scalar_gauge_data(model);n=len(g[0])
            ye=(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))*.1
            for h in (2,0):
                _,b=invariant_quartic_basis(model,h);q+=np.einsum('k,kabcd->abcd',rng.normal(size=len(b))*.1,b)
            k=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3));k+=k.T.copy()
            c[:,:,:4,:4]=np.einsum('pq,ijab->piqjab',k,master_weinberg_template()).reshape(6,6,4,4)
            full=np.zeros((9,9,n,n),complex);full[:6,:6]=c
            vertex=np.zeros((9,9,n),complex)
            vertex[:6,6:,:4]=np.einsum('pr,ia->pira',ye.conj(),H.conj()).reshape(6,3,4)
            vertex[6:,:6]=vertex[:6,6:].swapaxes(0,1)
            pairs=[]
            for i in range(4):
                tf=np.zeros((9,9),complex)
                tf[:6,:6]=np.kron(np.eye(3),PAULI[i]/2 if i<3 else -np.eye(2)/2)
                if i==3:tf[6:,6:]=np.eye(3)
                pairs.append((tf,g[i]))
            qh=q.copy();qh[:4,:4,:4,:4]=.25*O4
            ref=six_term_beta_total(full,Couplings(vertex,qh,((.36,pairs[3:]),(.65,pairs[:3]))))
            red=light_beta(c,q,model,.36,.65,.25,ye,zero,zero)
            self.assertLess(np.linalg.norm(red-ref[:6,:6])/np.linalg.norm(red),1e-12)
            self.assertLess(np.linalg.norm(ref[6:])/np.linalg.norm(ref),1e-12)
            for tf,ts in pairs:self.assertLess(gauge_ward_residual(ref,tf,ts),1e-12)

    def test_complex_bilinear_rephase_full_quartic_and_yukawas(self):
        from Numerical.matching.FermionMatching import (boundary,real_bilinear_phase_coordinates,triangle_threshold_parts)
        from Numerical.matching.mass_basis.ScalarMassBasis import dimensions,from_parameters
        from Numerical.running.Cartesian import invariant_quartic_basis
        from common.T3Model import SPECIAL,SELF_S1,SELF_S2
        rng=np.random.default_rng(8)
        for model in sorted(SPECIAL):
            a,_,_=dimensions(model);m=np.array([1e4,2e4,3e4])
            y=(rng.normal(size=(2,3,3))+1j*rng.normal(size=(2,3,3)))*.02
            extra=.1*y[0] if model in SELF_S1|SELF_S2 else None
            _,q=boundary(y,m,np.zeros((2,2)) if a==2 else 0.,model,False,extra)
            for h in (2,0):
                _,b=invariant_quartic_basis(model,h)
                q+=np.einsum('k,kabcd->abcd',rng.normal(size=len(b))*.01,b)
            mu=2e4-3e4j;h=from_parameters(model,2e6,3e6,mu).mass2_canonical_gev2
            x=real_bilinear_phase_coordinates(model,mu,y,extra,q)
            r=x['original_from_rephased'][4:,4:]
            hr=from_parameters(model,2e6,3e6,x['mu_sq_real']).mass2_canonical_gev2
            np.testing.assert_allclose(r.T@h@r,hr,atol=1e-8)
            aa=triangle_threshold_parts(y,m,model,False,extra,q,h,2e4,1e3)['total']['exact']
            bb=triangle_threshold_parts(x['Y'],m,model,False,x['YConj'],x['quartic'],hr,2e4,1e3)['total']['exact']
            np.testing.assert_allclose(aa,bb,rtol=1e-11,atol=1e-24)

    def test_declared_finite_llss_changes_resummed_not_strict_C5(self):
        import tempfile,hashlib
        from Numerical.sources.CartesianInputs import prepare
        from Numerical.sources.Endpoint import run_case
        from Numerical.matching.mass_basis.ScalarMassBasis import scalar_labels
        from Numerical.matching.FermionMatching import UncertifiedMatchingError,subtract_llss_regions
        from examples.NumericalDemo import example
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);model='D_-2'
            example(model,root/'seed',matched=True)
            cfg=json.loads((root/'seed'/'fermion.json').read_text())
            w,b=prepare(root/'seed'/'fermion.json',root/'baseline')
            with np.load(w.parent/'wilson_at_MS.npz') as z:
                n=z['C_psi2phi2_tree_mf'].shape[-1]-4
                tree=z['C_psi2phi2_tree_mf'][:,:,4:,4:].reshape(3,2,3,2,n,n).transpose(0,2,1,3,4,5)
            pole=.01*tree;zero=np.zeros_like(tree)
            with self.assertRaises(UncertifiedMatchingError):
                subtract_llss_regions(tree,pole,zero,zero,zero,zero,zero)
            data=root/'regions.npz'
            np.savez(data,tree=tree,uv_pole=pole,uv_finite=.05*tree,eft_pole=.5*pole,
                     eft_finite=.01*tree,counterterm_pole=-.5*pole,counterterm_finite=zero)
            meta={'format':'t3-llss-renormalised-regions-v1','model':model,'scheme':'MSbar',
                'canonical_weyl_normalization':True,'loop_factor_included':True,
                'all_heavy_fermions_integrated_together':True,'both_scalar_multiplets_retained':True,
                'eft1_soft_subtraction_complete':True,'counterterms_included':True,
                'operator_normalization_verified':True,'yukawa_inventory':'y1_y2',
                'scalar_labels':scalar_labels(model),'mu_f_gev':cfg['mu_f_gev'],
                'tensor_npz':data.name,'tensor_npz_sha256':hashlib.sha256(data.read_bytes()).hexdigest(),
                'renormalisable_input_sha256':hashlib.sha256(json.dumps(cfg,sort_keys=True,separators=(',',':')).encode()).hexdigest()}
            p=root/'regions.json';p.write_text(json.dumps(meta))
            cfg['finite_fermion_llss_source']=p.name
            src=root/'point.json';src.write_text(json.dumps(cfg))
            wr,br=prepare(src,root/'with_loop')
            for mode in ('strict_one_loop','rge_improved'):
                x=run_case(wilson_manifest=w,background_manifest=b,output_dir=root/(mode+'0'),mode=mode,match_only=True)
                z=run_case(wilson_manifest=wr,background_manifest=br,output_dir=root/(mode+'1'),mode=mode,match_only=True)
                with np.load(root/(mode+'0')/'C5_smeft_at_MS.npz') as first,np.load(root/(mode+'1')/'C5_smeft_at_MS.npz') as second:
                    a,b_ = first['C5_SMEFT_MS'],second['C5_SMEFT_MS']
                    relative=np.linalg.norm(a-b_)/np.linalg.norm(a)
                if mode=='strict_one_loop': self.assertLess(relative,1e-12)
                else:self.assertGreater(relative,.001)
                self.assertFalse(z['finite_fermion_llss']['complete_native_matching_certified'])

if __name__=='__main__':
    unittest.main()
