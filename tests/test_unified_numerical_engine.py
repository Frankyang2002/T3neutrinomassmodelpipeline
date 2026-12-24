"""Tests of the common IVP and conditional source-driven sequential engine."""
from pathlib import Path
import json
from types import SimpleNamespace
from dataclasses import replace
import unittest
import numpy as np
from Numerical.Pipeline import (run_sequential, run_fermion_first, run_renormalisable_t3_trajectory,
                                continue_with_weinberg_running, run_with_endpoint_c5, FermionMatchedBoundary,
                                ScalarMatchingBackground)
from Numerical.running.Wilson import TensorBasis, Couplings
from Numerical.matching.ScalarMatching import master_weinberg_template
from Numerical.Pipeline import build_intermediate_scalar_boundary, build_final_sm_boundary
from Numerical.optimisation.ScanConfig import build_uv_state_from_config
from Numerical.running import integrate_log_ivp
from tests.test_numerical_consolidation import make_payload
from Numerical.optimisation.FullStudy import _load_models


class UnifiedNumericalTests(unittest.TestCase):
    def test_ivp_real_and_complex(self):
        for z in (2., 2.+3j):
            sol=integrate_log_ivp(lambda t, y: .1*y,(np.log(100.),np.log(10.)),
                                  np.array([z]),rtol=1e-11,atol=1e-13)
            self.assertTrue(sol.success)
            np.testing.assert_allclose(sol.y[:, -1], z*np.exp(.1*np.log(.1)),rtol=1e-10)

    def test_scheduler_orders_and_stops_at_failed_boundary(self):
        calls=[]
        def uv(initial,a,b):
            calls.append(("UV",a,b))
            return initial+1
        def match_f(result,scale):
            calls.append(("F",scale))
            return result+1,"boundary"
        def scalar(post_f,a,b):
            calls.append(("EFT1",a,b))
            return post_f+1
        stages=run_fermion_first(0,mu_uv=1000.,mu_f=100.,mu_s=10.,
            run_uv=uv,match_at_f=match_f,run_eft1=scalar)
        self.assertEqual(calls,[("UV",1000.,100.),("F",100.),("EFT1",100.,10.)])
        self.assertEqual((stages.uv,stages.post_f,stages.boundary,stages.eft1),
                         (1,2,"boundary",3))
        calls.clear()
        with self.assertRaises(ValueError):
            run_fermion_first(0,mu_uv=1000.,mu_f=10.,mu_s=100.,
                run_uv=uv,match_at_f=match_f,run_eft1=scalar)
        self.assertEqual(calls,[])
        def reject(result,scale):
            raise ValueError("incompatible F source")
        with self.assertRaises(ValueError):
            run_fermion_first(0,mu_uv=1000.,mu_f=100.,mu_s=10.,
                run_uv=uv,match_at_f=reject,run_eft1=scalar)
        self.assertEqual(calls,[("UV",1000.,100.)])

    def test_sequential_source_driven(self):
        _, dims, path=next(x for x in _load_models() if x[1]==(2,2,1,-1))
        raw=json.loads(path.read_text());raw.setdefault('scan',{'bindings':{}})
        state=build_uv_state_from_config(SimpleNamespace(raw=raw),{}).validated()
        mf,ms=state.mu_gev/10,state.mu_gev/100
        low=ms/10
        eft0=build_intermediate_scalar_boundary(replace(state,mu_gev=mf))
        uv=make_payload(state,'UV','B_-1')
        eft=make_payload(eft0,'EFT1','B_-1')
        basis=TensorBasis(6,12,((0,1),(2,3),(4,5)),(0,1,2,3))
        C=np.zeros((6,6,12,12),complex)
        # Pure nonzero Weinberg seed plus a quartic HH interaction drives it.
        M=np.diag([1e-13,2e-13,3e-13])
        template=master_weinberg_template()
        for f in range(3):
            for g in range(3):
                for i in range(2):
                    for j in range(2):
                        C[2*f+i,2*g+j,:4,:4]=M[f,g]*template[i,j]
        q=np.zeros((12,)*4)
        # Gauge-invariant nonzero Higgs radial quartic in real components.
        eye=np.eye(4)
        q[:4,:4,:4,:4]=.02*(np.einsum('ab,cd->abcd',eye,eye)+np.einsum('ac,bd->abcd',eye,eye)+np.einsum('ad,bc->abcd',eye,eye))
        couplings=Couplings(np.zeros((6,6,12),complex),q,())
        order=[]
        def match_f(uv_state):
            order.append('F')
            return FermionMatchedBoundary(build_intermediate_scalar_boundary(uv_state),basis,C,'synthetic F source')
        def samples(traj,boundary):
            order.append('EFT1')
            return [ms,mf],[couplings,couplings]
        def match_s(eft_state,boundary):
            order.append('S')
            return ScalarMatchingBackground(np.eye(8)*eft_state.mS1Sq,np.eye(8),
                build_final_sm_boundary(eft_state),'synthetic scalar source')
        out=run_sequential(initial_state=state,uv_rgbeta_payload=uv,eft1_rgbeta_payload=eft,
            mu_f=mf,mu_s=ms,mu_low=low,match_fermions=match_f,
            eft1_couplings=samples,scalar_background=match_s,save_points=3)
        self.assertEqual(order,['F','EFT1','S'])
        self.assertEqual(out.scalar_matching['scalar_components_removed'],8)
        self.assertTrue(out.smeft.solver_success)
        self.assertFalse(out.wilson_running['beta_physics_certified'])
        self.assertTrue(np.linalg.norm(out.wilson_running['final']-C)>0)
        self.assertTrue(np.linalg.norm(out.smeft.K)>0)
        self.assertIn('conditional',out.status)
        self.assertLess(out.observables.takagi_residual,1e-7)

        # An already-matched coefficient at MS must not trigger another
        # scalar bubble or Wilson RGE. Same inputs and power counting yield
        # exactly the same renormalisable and final SMEFT arrays.
        trajectory=run_renormalisable_t3_trajectory(state,uv,eft,
            mu_fermion_threshold_gev=mf,mu_scalar_threshold_gev=ms,
            uv_save_scales_gev=np.geomspace(state.mu_gev,mf,3),
            eft1_save_scales_gev=np.geomspace(mf,ms,3))
        np.testing.assert_array_equal(trajectory.uv.y,out.uv.y)
        np.testing.assert_array_equal(trajectory.eft1.y,out.scalar_eft.y)
        c5=out.scalar_matching["c5_smeft_at_ms"]
        continued=continue_with_weinberg_running(trajectory,c5,low)
        np.testing.assert_array_equal(continued.weinberg.K,out.smeft.K)
        np.testing.assert_array_equal(continued.c5_at_scalar_threshold,c5)
        evaluated=[]
        def final_source(trajectory):
            evaluated.append(trajectory.mu_scalar_threshold_gev)
            return c5
        endpoint=run_with_endpoint_c5(state,uv,eft,mu_f=mf,mu_s=ms,mu_low=low,
            c5_at_ms=final_source,uv_save_scales_gev=np.geomspace(state.mu_gev,mf,3),
            eft1_save_scales_gev=np.geomspace(mf,ms,3))
        self.assertEqual(evaluated,[ms])
        np.testing.assert_array_equal(endpoint.weinberg.K,out.smeft.K)

        # Actual saved-EFT1 endpoint route, identical Wilson and scalar input.
        from tempfile import TemporaryDirectory
        from examples.NumericalDemo import make_fixture
        from Numerical.sources.Endpoint import _write_npz, run_case
        with TemporaryDirectory() as directory:
            root=Path(directory)
            wp,bp=make_fixture("B_-1",root)
            w,b=(json.loads(p.read_text()) for p in (wp,bp))
            for meta in (w,b):
                meta.update(mu_f_gev=mf,mu_s_gev=ms)
            b.pop("quartic_channel_names",None)
            sm=trajectory.final_sm_boundary.sm
            b["sm_couplings_at_ms"]={k:getattr(sm,k) for k in ("gY","g2","g3","lambdaH")}
            _write_npz(wp,w,{"C_psi2phi2_ms":out.wilson_running["final"]})
            _write_npz(bp,b,dict(mass_squared_gev2_ms=np.eye(8)*trajectory.eft1.final_state.mS1Sq,
                R_wilson_from_background=np.eye(8),quartic_real_full_ms=q,
                ye=sm.ye,yu=sm.yu,yd=sm.yd))
            rep=run_case(wilson_manifest=wp,background_manifest=bp,
                         output_dir=root/"continued",mu_low=low)
            with np.load(root/"continued"/"C5_smeft_at_MS.npz") as z:
                np.testing.assert_array_equal(z["C5_SMEFT_MS"],c5)
            with np.load(root/"continued"/"C5_smeft_low.npz") as z:
                np.testing.assert_array_equal(z["C5_SMEFT_low"],out.smeft.K)
            self.assertEqual(rep["input_stage"],"supplied_EFT1_endpoint_at_MS")
            self.assertFalse(rep["rge_bookkeeping"]["old_LLSS_to_C5_direct_leading_log_added_again"])

if __name__=='__main__': unittest.main()
