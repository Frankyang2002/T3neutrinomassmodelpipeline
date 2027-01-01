"""Ivp regression checks."""
from __future__ import annotations

# Unified numerical engine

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
from tests.lagrangian.test_threshold_physics import make_payload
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
        from Numerical.interfaces.Endpoint import _write_npz, run_case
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

# Numerical retirement

"""Tests of consolidated matching interfaces and retired source ownership.

All fixtures here are synthetic algebra checks, not physical matching evidence.
"""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np

from Numerical.matching.FermionMatching import (
    assemble_fermion_boundary, UncertifiedMatchingError,
    embed_formal_source, SourceBridgeError,
)
from common.T3Model import ALL_MODELS
from examples.NumericalDemo import make_fixture
from Numerical.Pipeline import run_case
from Numerical.interfaces.OperatorBasis import scalar_basis


class NumericalRetirementTests(unittest.TestCase):
    def test_f_boundary_requires_finite_source(self):
        tree = np.ones((3,3,2,2,8,8), complex)*1e-14
        finite = .03j*tree
        incomplete = assemble_fermion_boundary('B_-1', tree)
        self.assertFalse(incomplete.complete_one_loop)
        with self.assertRaises(UncertifiedMatchingError):
            _ = incomplete.total
        with self.assertRaises(UncertifiedMatchingError):
            assemble_fermion_boundary('B_-1', tree, finite_one_loop=finite)
        provenance = dict(
            status='FiniteRenormalisedUVMinusEFT1',
            all_heavy_fermions_integrated_together=True,
            both_scalar_multiplets_retained=True,
            eft1_soft_subtraction_complete=True,
            counterterms_included=True,
            operator_normalization_verified=True,
            restricted_y1_y2_only=True,
            conjugate_scalar_yukawas_absent=True,
            source_sha256='a'*64,
        )
        with self.assertRaises(UncertifiedMatchingError):
            assemble_fermion_boundary('B_-1', tree, finite_one_loop=finite,
                provenance={**provenance,'source_type':'raw_matchete_laurent'})
        result=assemble_fermion_boundary('B_-1',tree,finite_one_loop=finite,
                                          provenance=provenance)
        np.testing.assert_array_equal(result.total, tree+finite)
        self.assertFalse(result.tree.flags.writeable)

    def test_formal_embedding_all16_is_not_a_certificate(self):
        fermions=[f'L[{g},{i}]' for g in (1,2,3) for i in (1,2)]
        for model in ALL_MODELS:
            n=scalar_basis(model).total_dimension-4
            scalar=['H[1,R]','H[1,I]','H[2,R]','H[2,I]']+[f'heavy[{i}]' for i in range(n)]
            raw=np.ones((3,3,2,2,n,n),complex)*(2e-14+1e-14j)
            embedded,meta=embed_formal_source(raw,model=model,fermion_labels=fermions,
                scalar_labels=scalar,heavy_source_from_target=np.eye(n),spinor_signed_factor=-2.)
            np.testing.assert_array_equal(embedded[:,:,4:,4:],-2*raw.transpose(0,2,1,3,4,5).reshape(6,6,n,n))
            self.assertFalse(meta['claimed_physical_master_boundary'])
            with self.assertRaises(SourceBridgeError):
                embed_formal_source(raw,model=model,fermion_labels=fermions,
                    scalar_labels=scalar,heavy_source_from_target=2*np.eye(n),spinor_signed_factor=-2.)

    def test_two_threshold_endpoint_contract(self):
        # Both scalar multiplets removed in one scalar-threshold call,
        # and the inherited EFT1 coefficient added only once.
        with TemporaryDirectory() as d:
            root=Path(d)
            for model in ALL_MODELS:
                w,b=make_fixture(model,root/model)
                for mode in ('strict_one_loop','rge_improved'):
                    out=root/model/mode
                    rep=run_case(wilson_manifest=w,background_manifest=b,output_dir=out,
                                 mode=mode,match_only=True)
                    self.assertTrue(rep['single_scalar_threshold'])
                    self.assertEqual(rep['scalar_eigenstates_integrated_out'],
                                     scalar_basis(model).total_dimension-4)
                    self.assertFalse(rep['rge_bookkeeping']['old_LLSS_to_C5_direct_leading_log_added_again'])
                    with np.load(out/'C5_smeft_at_MS.npz') as z:
                        np.testing.assert_allclose(z['C5_SMEFT_MS'],
                            z['C5_EFT1_MS']+z['C5_scalar_bubble_MS']+z['C5_independent_finite_MS'],
                            rtol=1e-13,atol=1e-28)

# Final numerical layout

"""Regression tests for the organised numerical package and relocated data."""
import ast
import hashlib
import json
from pathlib import Path
import unittest

from common.T3Model import ALL_MODELS, identify_t3_class
from Numerical import Pipeline, running as Running, Config
from Numerical.optimisation import BenchmarkSearch
from Numerical.matching import FermionMatching
from Numerical.running import Wilson
from Numerical.optimisation.FullStudy import _load_models
from examples.NumericalDemo import example

ROOT = Path(__file__).resolve().parents[2]


class FinalNumericalLayoutTests(unittest.TestCase):

    def test_single_ivp_backend_and_workflow_ownership(self):
        # Only IVP imports the SciPy IVP backend. Other modules call it.
        for p in (ROOT/'Numerical').rglob('*.py'):
            imports = [n for n in ast.walk(ast.parse(p.read_text())) if isinstance(n, ast.ImportFrom)
                       and n.module == 'scipy.integrate' and any(a.name == 'solve_ivp' for a in n.names)]
            self.assertEqual(len(imports), int(p.name == 'IVP.py'), str(p))
        self.assertIs(Wilson.solve_ivp, Running.integrate_log_ivp)
        self.assertEqual(Pipeline.prepare.__module__, 'Numerical.interfaces.Endpoint')
        self.assertEqual(Pipeline.evaluate_endpoint.__module__, 'Numerical.Pipeline')
        self.assertFalse((ROOT/'Numerical/sources').exists())
        self.assertEqual(example.__module__, 'examples.NumericalDemo')
        self.assertEqual(FermionMatching.assemble_fermion_boundary.__module__, 'Numerical.matching.FermionMatching')

    def test_preserved_frozen_inputs_and_project_paths(self):
        manifest = json.loads((ROOT/'configs/benchmarks/benchmark_manifest.json').read_text())
        rows = _load_models()
        self.assertEqual({f"{identify_t3_class(*dims[:3])}_{dims[3]:+d}" for _, dims, _ in rows}, set(ALL_MODELS))
        for row in manifest['models']:
            p = ROOT/row['config_path']
            self.assertEqual(hashlib.sha256(p.read_bytes()).hexdigest(), row['sha256'])
        self.assertEqual(Config.GENERATED_NUMERICAL_CONFIG_DIR, ROOT/'output/configs/numerical_generated')
        self.assertEqual(BenchmarkSearch._resolve_target_path({}), ROOT/'configs/targets/nufit_6_1_ic24_no.json')


# Synthetic two-stage, conjugate-linear reference IVP (not physical T3).


import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
try:
    from validation.conventions.convention_ledger import obs,synthetic_matrix,encode
except ModuleNotFoundError:
    from validation.conventions.convention_ledger import obs, synthetic_matrix, encode


def pack(m):return np.r_[m.real.flatten(),m.imag.flatten()]
def unpack(y):return y[:9].reshape(3,3)+1j*y[9:].reshape(3,3)

def integration(initial,scale=1.0,phase=1.0+0j,channels=(1.0,1.0)):
    """Stage I: C'=a C + b C* + k D ; D'=u D + v D* + w C.
    Stage II: C'=c C + d C*; matching C+= C- + 0.3 D-.
    All coefficients synthetic, all rates real except pure imaginary mixing.
    """
    c,d=initial
    c=scale*phase*channels[0]*c
    d=scale*phase*channels[1]*d
    def rhs(t,y):
        x=unpack(y[:18]);z=unpack(y[18:])
        dx=(-0.12+0.03j)*x + (0.04-0.01j)*x.conj()+0.2*z
        dz=0.05*x + (-0.17+0.04j)*z+(0.02+0.03j)*z.conj()
        return np.r_[pack(dx),pack(dz)]
    result=solve_ivp(rhs,(0,1.7),np.r_[pack(c),pack(d)],rtol=1e-11,atol=1e-12,dense_output=True)
    if not result.success:raise RuntimeError(result.message)
    cs=unpack(result.y[:18,-1]);ds=unpack(result.y[18:,-1]);matched=cs+0.3*ds
    def rhs2(t,y):
        x=unpack(y)
        return pack(-0.21*x + (0.07+0.02j)*x.conj())
    result2=solve_ivp(rhs2,(1.7,3),pack(matched),rtol=1e-11,atol=1e-12)
    if not result2.success:raise RuntimeError(result2.message)
    return [c,cs,matched,unpack(result2.y[:,-1])]


def run_synthetic_coupled_ivp_regression(out,seed=8301,n=16):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    cases=[]
    for i in range(n):
        x=(synthetic_matrix(seed+i),synthetic_matrix(seed+100+i))
        reference=integration(x)
        real=integration(x,scale=-2.4)
        complex_rescale=integration(x,phase=0.6+0.9j)
        unequal=integration(x,channels=(1.8,0.75))
        errors=[];angle_error=[];ratio_error=[];stage_errors=[]
        for a,b in zip(reference,real):
            errors.append(float(np.linalg.norm(b+2.4*a)))
            oa,ob=obs(a),obs(b)
            angle_error.append(float(np.max(np.abs(np.array(oa['sin2_angles'])-ob['sin2_angles']))))
            ratio_error.append(float(np.max(np.abs(np.array(oa['ratios'])-ob['ratios']))))
        for j in range(1,len(reference)):
            p=np.linalg.norm(reference[j])/np.linalg.norm(reference[j-1])
            q=np.linalg.norm(real[j])/np.linalg.norm(real[j-1])
            stage_errors.append(float(abs(p-q)))
        complex_obstruction=float(np.linalg.norm(complex_rescale[-1]-(0.6+0.9j)*reference[-1]))
        different_channel_flavour=float(np.max(np.abs(np.asarray(obs(unequal[-1])['sin2_angles'])-obs(reference[-1])['sin2_angles'])))
        assert max(errors)<1e-8
        assert max(angle_error)<1e-8
        assert max(ratio_error)<1e-8
        assert max(stage_errors)<1e-12
        assert complex_obstruction>1e-6
        cases.append({'id':i,'common_real_state_error_max':max(errors),
         'common_real_angles_error_max':max(angle_error),
         'common_real_ratios_error_max':max(ratio_error),
         'stage_norm_ratio_error_max':max(stage_errors),
         'complex_rescaling_state_obstruction':complex_obstruction,
         'unequal_channel_angle_shift':different_channel_flavour,
         'source':'independent synthetic two-stage real-linear coupled IVP'})
    output={'format':'worker3-synthetic-coupled-ivp-v1','count':n,'pass':True,
      'physical_t3_ivp':False,'production_ode_rerun':False,'cases':cases}
    (out/'coupled_ivp_regression.json').write_text(json.dumps(output,indent=2))
    return output


class SyntheticCoupledIVPTests(unittest.TestCase):
    def test_all_sixteen_synthetic_cases(self):
        import tempfile
        with tempfile.TemporaryDirectory() as folder:
            result = run_synthetic_coupled_ivp_regression(folder)
            self.assertEqual(result["count"], 16)
            self.assertTrue(result["pass"])
            self.assertFalse(result["physical_t3_ivp"])


class ConsolidatedValidationDispatchTests(unittest.TestCase):
    def test_registry_native_and_python_entrypoints(self):
        from validation.__main__ import registry, background_commands
        from common.T3Model import ALL_MODELS
        from pathlib import Path
        entries = registry()
        self.assertIn("direct_uv/source-charge-audit", entries)
        self.assertIn("direct_uv/RunT3DirectOneLoop", entries)
        self.assertIn("native/rgbeta/ExportGeneralUVBetas.wl", entries)
        for name, command in entries.items():
            if command[0] == "wolframscript":
                self.assertTrue(Path(command[2]).is_file(), name)
        self.assertNotIn("native/rgbeta/RGBetaNativeAccess.wl", entries)
        cases = tuple(ALL_MODELS)
        self.assertEqual(len(cases), 16)
        plans = background_commands("uv", cases, Path("output"), summary=True)
        self.assertEqual(len(plans), 33)
        self.assertIn("CoupledA0UVRunning", plans[1] if cases[0] == "A_+0" else next(x for x in plans if "CoupledA0UVRunning" in x))
        self.assertIn("--summary", plans[-1])
        self.assertRaises(ValueError, background_commands, "uv", ("A_-4",), Path("output"), summary=True)
        eft = background_commands("eft1", ("A_-4",), Path("output"))
        self.assertEqual(eft[0][3:7], ("1", "3", "2", "m4"))
        self.assertIn("validation.rge.background.IntermediateEFTRunning", eft[1])

class ValidationConsolidationRegressionTests(unittest.TestCase):
    """Dispatch and source contracts after the final consolidation."""
    def test_native_modes_use_fresh_process_and_existing_driver(self):
        from validation.__main__ import registry, NATIVE_ACTION_MODES, NATIVE_GEOMETRY_MODES, NATIVE_COMPONENT_MODES
        from pathlib import Path
        entries = registry()
        for directory, modes in (("matchete", NATIVE_ACTION_MODES), ("rgbeta", NATIVE_GEOMETRY_MODES)):
            for mode, old in modes.items():
                command = entries[f"native/{directory}/{old}"]
                self.assertEqual(command[0:2], ("wolframscript", "-file"))
                self.assertEqual(command[-1], mode)
                self.assertTrue(Path(command[2]).is_file())
                self.assertFalse(Path(command[2]).with_name(old).exists())
        for old, (driver, mode) in NATIVE_COMPONENT_MODES.items():
            command = entries[old]
            self.assertTrue(Path(command[2]).as_posix().endswith(driver))
            self.assertEqual(command[-1], mode)

    def test_consolidated_mass_basis_source_paths_and_direct_catalogue(self):
        from validation.matching.scalar import MassBasisValidation as mass
        from validation.matching.fermion import MixedFermionThreshold as fermion
        from validation.direct_uv import runner, certification
        from common.T3Model import ALL_MODELS
        self.assertIs(fermion.prepare_model, mass.prepare_model)
        self.assertEqual(mass.ROTATION_OUTPUT, mass.INPUT)
        self.assertNotEqual(mass.ROTATION_INPUT, mass.INPUT)
        self.assertIsNot(mass.run_model, mass.run_rotation)
        self.assertEqual(tuple(x[0] for x in runner.models()), tuple(ALL_MODELS))
        self.assertEqual(list(runner.models()), list(certification.all_models()))
        self.assertIsNot(runner.run, runner.run_component)

    def test_independent_bilinear_and_mass_closure_contracts(self):
        from validation.matching.scalar import bc_mass_checks as checks
        from validation.rge import VerifyT3BCSU2Basis as su2
        self.assertIs(su2.previous, checks)
        self.assertIsNot(checks.audit, checks.audit_bilinear)
        with self.assertRaisesRegex(ValueError, "mixed bilinear map"):
            checks.bilinear_require(False, "negative control")
        with self.assertRaisesRegex(ValueError, "scalar mass closure"):
            checks.require(False, "negative control")
