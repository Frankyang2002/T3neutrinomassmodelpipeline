"""Validation regression checks."""
from __future__ import annotations

# Workflow layout

"""Relocation and consolidation checks, independent of external Wolfram tools."""
import ast
import json
from pathlib import Path
import re
import subprocess
import unittest
from unittest.mock import patch

from tests.lagrangian.test_matching_contracts import balanced_wolfram

ROOT = Path(__file__).resolve().parents[2]
class WorkflowLayoutTests(unittest.TestCase):



    def test_current_workflow_index(self):
        for link in re.findall(r'\]\(([^)]+)\)', (ROOT/"docs/WORKFLOW_INDEX.md").read_text()):
            self.assertTrue((ROOT/"docs"/link).is_file(), link)

    def test_common_compiler(self):
        from validation.matching.NativeCoefficients import compile_coefficient
        from validation.matching.NativeCoefficients import compile_coefficient as old
        self.assertIs(compile_coefficient, old)
        self.assertEqual(eval(compile_coefficient("Coupling[MF, {}, 0]^2"), {"__builtins__": {}}, {"MF": 3}), 9)
        with self.assertRaises(ValueError):
            compile_coefficient("__import__(os)")

    def test_native_capture(self):
        from Lagrangian.matching.Runner import _run_native_captured
        with patch("Lagrangian.matching.Runner.subprocess.run", return_value=subprocess.CompletedProcess(["native"], 17, b"ok\xff", b"error")) as call:
            result = _run_native_captured(["native"], capture_output=True, timeout=10, check=False)
        self.assertEqual(result.returncode, 17)
        self.assertEqual(result.stdout, "ok\\xff")
        self.assertEqual(result.stderr, "error")
        call.assert_called_once_with(["native"], capture_output=True, timeout=10, check=False)

    def test_conditional_reference_kernel_selection_and_flavour(self):
        """Synthetic inputs only: exercise the retained artifact gate and matrix formula."""
        from tempfile import TemporaryDirectory
        from types import SimpleNamespace
        import numpy as np
        import sympy as sp
        from validation.matching.fermion import reference_kernels as kernels

        y1 = np.array([[1,2j,3],[2,0,1j],[3j,1,2]], dtype=complex) * 1e-4
        y2 = np.array([[2j,1,0],[1,3,2],[0,1j,1]], dtype=complex) * 1e-4
        args = dict(MF=[1.,2.,4.], MS1=3., MS2=5., MS=1e3, lambdaT3=0.2, hbar=0.01)
        inputs = SimpleNamespace(y1=y1, y2=y2, as_config=lambda: {"t3":args})
        mf = sp.Symbol('MF')
        expected = (y1.conj() / np.array(args['MF'])) @ y2.conj().T
        expected = expected + expected.T
        with TemporaryDirectory() as tmp:
            with patch.object(kernels, "ROOT", Path(tmp)):
                with self.assertRaisesRegex(ValueError, "neither own hierarchical"):
                    kernels.matching("A_-4")
                path = Path(tmp)/"output/full/hypercharge/T3_A_alpha_m4/data/final_weinberg_coefficient.json"
                path.parent.mkdir(parents=True)
                path.write_text(json.dumps({"status":"Failed"}))
                with self.assertRaisesRegex(ValueError, "not validated"):
                    kernels.matching("A_-4")
                path.write_text(json.dumps({"status":"Success","scheme":"fixed_order_one_loop_MSbar_hierarchical",
                    "renormalized_hard_threshold":{"status":"Success"},
                    "combined":{"ready_for_physical_majorana_numerics":True},
                    "direct_running_contribution":{"manifestly_symmetric_under_pq":True}}))
                with patch("Lagrangian.matching.coefficients.WeinbergCoefficient.load_hierarchical_majorana_c5",
                           return_value={"hard_kernel":1/mf,"running_kernel":sp.Integer(0)}), \
                     patch("Numerical.interfaces.CoefficientEvaluation.extract_final_c5_inputs", return_value=inputs):
                    obj, selected, kind = kernels.matching("A_-4")
                    self.assertIsInstance(obj, kernels.MatchedKernel)
                    self.assertEqual(selected, path)
                    self.assertEqual(kind, "hierarchical-hard-plus-direct")
                    np.testing.assert_allclose(obj.evaluate(None,None),expected,rtol=1e-15,atol=1e-22)
                path.unlink()
                legacy = Path(tmp)/"output/hypercharge/T3_A_alpha_m4/data/c5_coefficient.txt"
                legacy.parent.mkdir(parents=True)
                legacy.write_text("synthetic")
                with patch("Lagrangian.matching.coefficients.WeinbergCoefficient.parse_matchete_c5", return_value=1/mf), \
                     patch("Lagrangian.matching.coefficients.WeinbergCoefficient.extract_one_generation_loop_kernel", return_value=1/mf), \
                     patch("Numerical.interfaces.CoefficientEvaluation.extract_final_c5_inputs", return_value=inputs):
                    obj, selected, kind = kernels.matching("A_-4")
                    self.assertIsInstance(obj, kernels.LegacyKernel)
                    self.assertEqual(selected, legacy)
                    self.assertEqual(kind, "legacy-common-scale")
                    np.testing.assert_allclose(obj.evaluate(None,None),expected,rtol=1e-15,atol=1e-22)

    def test_hierarchical_reference_requires_every_readiness_field(self):
        from tempfile import TemporaryDirectory
        from copy import deepcopy
        from validation.matching.fermion.reference_kernels import verify_hierarchical_artifact
        good = {"status":"Success","scheme":"fixed_order_one_loop_MSbar_hierarchical",
                "renormalized_hard_threshold":{"status":"Success"},
                "combined":{"ready_for_physical_majorana_numerics":True},
                "direct_running_contribution":{"manifestly_symmetric_under_pq":True}}
        with TemporaryDirectory() as tmp:
            p = Path(tmp)/"coefficient.json"
            p.write_text(json.dumps(good))
            verify_hierarchical_artifact(p)
            for key in good:
                for bad in (None,False,{},[]):
                    row = deepcopy(good)
                    row[key] = bad
                    p.write_text(json.dumps(row))
                    with self.subTest(key=key,bad=bad), self.assertRaisesRegex(ValueError,"not validated"):
                        verify_hierarchical_artifact(p)


    def test_merged_exact_four_spinor_witness(self):
        from validation.conventions.spinor.spinors import four_spinor_probe
        evidence = ROOT / "tests/fixtures/spinor/exact_weyl_algebra.json"
        result = four_spinor_probe()
        self.assertEqual(result, json.loads(evidence.read_text(encoding="utf-8")))
        self.assertFalse(result["physical_source_certified"])

    def test_conditional_d2_rotation_and_frozen_wilson(self):
        import numpy as np
        from validation.matching.scalar.PhysicalClosureReference import triplet_rotation
        from validation.matching.scalar.PhysicalClosureReference import corrected_portal
        from validation.rge.wilson.ward_and_synthetic import _frozen_wilson_beta
        from validation.rge.wilson.workflow import SYMMETRIC_TERMS
        r = triplet_rotation()
        np.testing.assert_allclose(r.T @ r, np.eye(8), atol=1e-14)
        q = corrected_portal(12)
        self.assertGreater(np.linalg.norm(q), 0)
        for k in (1, 2, 3):
            np.testing.assert_allclose(q, q.swapaxes(0,k), atol=1e-14)
        c = np.ones((2,2,2,2), dtype=complex)
        terms, status = _frozen_wilson_beta(c, None, None)
        self.assertEqual(set(terms), set(SYMMETRIC_TERMS))
        self.assertEqual(status, "exactly_frozen_EFT1_Wilson_beta")
        for value in terms.values():
            np.testing.assert_array_equal(value, np.zeros_like(c))

    def test_general_validation_inventory_all16(self):
        """One parameterised source/inventory and independent SU(2) trace check."""
        from fractions import Fraction
        from common.T3Model import ALL_MODELS, CLASS_DIMS, model_label, long_name
        from Lagrangian.model.SymbolicStudy import audit, predict
        from validation.direct_uv.runner import models
        from validation.conventions.group_theory.TripletIntertwiner import C2, T2
        from common.T3Model import su2_quadratic_casimir_from_dimension
        inventory = audit()
        direct = dict(models())
        self.assertEqual(set(direct), set(ALL_MODELS))
        self.assertEqual(set(inventory["models"]), set(ALL_MODELS))
        self.assertEqual(inventory["quadratic_slots"], 8)
        for model in ALL_MODELS:
            with self.subTest(model=model):
                label, alpha = model.split("_")
                self.assertEqual(direct[model], long_name(model_label(*CLASS_DIMS[label], int(alpha))))
                self.assertTrue((ROOT / "configs/benchmarks" /
                                 (direct[model] + ".json")).is_file())
                dims = [int(x) for x in re.search(r"dS1_(\d+)_dS2_(\d+)_dF_(\d+)", direct[model]).groups()]
                row = inventory["models"][model]
                self.assertEqual(predict(*dims[:2], row["alpha"]), row["holomorphic_mass_operators"])
                for d in dims:
                    # Explicit trace of T3^2 in the weight basis; no assumed
                    # quadratic-Casimir formula for the independent check.
                    index = sum(Fraction(d - 1 - 2*k, 2)**2 for k in range(d))
                    self.assertEqual(index, T2(d))
                    self.assertEqual(3*index/d, C2(d))
                    self.assertEqual(3*index/d, su2_quadratic_casimir_from_dimension(d))
        self.assertFalse(inventory["matchete_rgbeta_coupling_map_certified"])
        self.assertFalse(inventory["mass_threshold_matching_completed"])

# Core study layout

"""Structural and synthetic regression checks for the core/study cleanup."""
from pathlib import Path
from tempfile import TemporaryDirectory
import ast
import json
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[2]


class CoreStudyLayoutTests(unittest.TestCase):
    def test_removed_namespaces_and_imports(self):
        removed = {"model", "physics", "t3", "studies"}
        for folder in (*removed, "Reports/studies", "studies/lo_patterns_16",
                       "studies/analysis/comparisons", "studies/analysis/archive_candidates"):
            self.assertFalse((ROOT / folder).exists(), folder)
        for p in ROOT.rglob("*.py"):
            if set(p.relative_to(ROOT).parts) & {"output", "audit", ".git", ".venv", "__pycache__"}:
                continue
            for node in ast.walk(ast.parse(p.read_text(encoding="utf-8-sig"))):
                if isinstance(node, ast.ImportFrom) and node.module and not node.level:
                    self.assertNotIn(node.module.split(".")[0], removed, p)
                elif isinstance(node, ast.Import):
                    for alias in node.names:
                        self.assertNotIn(alias.name.split(".")[0], removed, p)

    def test_merged_observable_stage(self):
        from Numerical.observables.Neutrinos import (calculate_neutrino_observables,
            run_neutrino_observables_stage)
        mass = np.diag([1e-12, 8e-12, 5e-11])
        with TemporaryDirectory() as temp:
            root = Path(temp)
            f = root / "mass.json"
            f.write_text(json.dumps({"real": mass.tolist(), "imag": np.zeros((3,3)).tolist()}))
            result = run_neutrino_observables_stage(f, root, ordering="NO")
            ref = calculate_neutrino_observables(mass, ordering="NO")
            np.testing.assert_array_equal(result["MassesEV"], ref.masses_ev)
            self.assertTrue((root / result["NeutrinoObservablesFile"]).is_file())

    def test_extracted_fit_reference(self):
        from validation.matching.RoughEvaluation import load_reference, YUKAWA_SCALE
        from validation.matching.fermion.reference_kernels import reference_with_lambda
        with TemporaryDirectory() as temp:
            base = Path(temp)
            for name, score, passed in (("a", 2, True), ("b", 1, True), ("c", 0, False)):
                folder = base / name / "A_-4"
                folder.mkdir(parents=True)
                (folder / "result.json").write_text(json.dumps({
                    "best": {"chi2": score, "UV_y1": np.eye(3).tolist(), "UV_y2": np.eye(3).tolist()},
                    "verification": {"passed": passed}}))
            best = load_reference("A_-4", [base / x for x in ("a","b","c")])
            self.assertEqual(best["original_chi2"], 1)
            np.testing.assert_array_equal(best["x"], np.tile(np.eye(3).ravel(), 2) / YUKAWA_SCALE)
        cfg = {"base_state": {"ordinary": {"lambdaT3": {"real": 3.0, "imag": 0.0}}}}
        result = reference_with_lambda(cfg, 2.0)
        self.assertEqual(result["base_state"]["ordinary"]["lambdaT3"]["real"], 6.0)
        self.assertEqual(cfg["base_state"]["ordinary"]["lambdaT3"]["real"], 3.0)

    def test_relocated_direct_uv_model_inventory(self):
        from validation.direct_uv.runner import ROOT as runner_root, models
        from validation.direct_uv.runner import ROOT as builder_root
        self.assertEqual(runner_root, ROOT)
        self.assertEqual(builder_root, ROOT)
        entries = list(models())
        self.assertEqual(len(entries), 16)
        self.assertEqual(len({short for short, _ in entries}), 16)
        for _, key in entries:
            self.assertTrue((ROOT / 'configs' / 'benchmarks' / (key + '.json')).is_file())

    def test_retained_pilot_benchmark_interface(self):
        from validation.rge.background.contracts import read_benchmark
        from validation.rge.background.contracts import real_yukawas
        from validation.rge.background.contracts import encode_matrix
        from Numerical.observables.OscillationLikelihood import resolve_oscillation_target_path
        cfg = read_benchmark(ROOT / 'tests/fixtures/t3_thesis_A4_Dm2_pilot.json')
        for model in ('A_-4', 'D_-2'):
            for matrix, key in zip(real_yukawas(cfg, model), ('y1_UV_times_1e4', 'y2_UV_times_1e4')):
                np.testing.assert_array_equal(matrix, np.asarray(cfg['models'][model][key]) * 1e-4)
                self.assertEqual(encode_matrix(matrix)[0][0], {'real': matrix[0, 0], 'imag': 0.})
        target = resolve_oscillation_target_path(cfg['fitting']['target'], ROOT)
        self.assertEqual(target, ROOT / 'configs' / 'targets' / 'nufit_6_1_ic24_no.json')
        self.assertTrue(target.is_file())

# Research consolidation

"""Regression gates for consolidating conditional research entrypoints.

These checks use mock workflow orchestration and synthetic native tensors, not
fresh native Matchete/RGBeta evidence or claims of full physical matching.
"""

import contextlib
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from validation.rge.background import runner as batch
from validation.direct_uv import ReviewNativeMajoranaLoop as majorana


def encoded(array):
    value = np.asarray(array, dtype=complex)
    return {'shape': list(value.shape), 'real_flat': value.real.ravel().tolist(),
            'imag_flat': value.imag.ravel().tolist()}


def native_fixture(spec):
    # Exact full-index portal identity with two independent invariants.
    unit = np.einsum('ij,ab->ijab', np.eye(2), np.eye(2))
    p = np.einsum('ib,ja->ijab', np.eye(2), np.eye(2))
    q = (unit - p / 2) / (np.sqrt(3) / 2)
    shape = (2, 3, 2) if spec.d_f == 3 else (2, 2)
    y1, y2 = np.zeros(shape), np.zeros(shape)
    if spec.d_f == 3:
        y1[0, 1, 0] = 3 ** (-.25)
        y2[0, 1, 1] = -3 ** (-.25)
    else:
        y1[0, 0] = y2[0, 1] = 1
    mix = np.zeros((2,)*4)
    mix[1, 1, 0, 1] = -2 / np.sqrt(3)
    tensors = {'T3Y1CG': y1, 'T3Y2CG': y2, 'T3MixCG': mix}
    projections = {'mixing_S1_S2bar': mix[1, 1]}
    for k in ('1', '2'):
        for j, tensor in [('1', p), ('2', q)]:
            tensors['T3HiggsPortal'+k+'CGInv'+j] = tensor
            projections['S'+k+'Inv'+j] = tensor[1, 1]
    return {'format': spec.native_format, 'model': spec.model,
            'status': spec.native_status, 'native_lagrangian_validated': True,
            'physical_source_certified': False,
            'native_checks': {str(i): True for i in range(8)},
            'native_mass_term': {'coefficients': ['-1/2'],
                                 'terms_inputform': ['T3BSMd3']},
            'native_action_terms': {key: {'coefficients': ['1']} for key in
                ('S1Inv1','S1Inv2','S2Inv1','S2Inv2','mixing','mixing_hc','y1','y2','y1_hc','y2_hc')},
            'restricted_environment': {'effective': {key: '0' for key in
                ('T3_EXPERIMENTAL_GENERAL_FERMIONS','T3_EXPERIMENTAL_GENERAL_QUADRATICS',
                 'T3_EXPERIMENTAL_GENERAL_QUARTICS','T3_EXPERIMENTAL_FLAVOR_MASSES')}},
            'source_sha256': {},
            'native_tensors': {key: encoded(value) for key, value in tensors.items()},
            'native_H0_projection': {key: encoded(value) for key, value in projections.items()},
            'exact_native_identity_portal_map': {'full_four_index_proof': True,
                'Inv1_coefficient': '1/2', 'Inv2_coefficient': 'Sqrt[3]/2'}}


class NativeLoopTests(unittest.TestCase):
    def test_native_portals_and_cg_by_model(self):
        for spec in majorana.SPECS.values():
            with self.subTest(model=spec.model):
                native = native_fixture(spec)
                a, b, mix, info = majorana.verify_source(native, Path('.'), spec=spec)
                self.assertAlmostEqual(mix.real, -2/np.sqrt(3))
                self.assertAlmostEqual(a.real, 1 if spec.d_f == 1 else 3**(-.25))
                self.assertAlmostEqual(b.real, 1 if spec.d_f == 1 else -3**(-.25))
                self.assertAlmostEqual(info['portal_identity_map']['S1']['Inv1'], .5)
                native['exact_native_identity_portal_map']['Inv1_coefficient'] = '1'
                with self.assertRaisesRegex(ValueError, 'portal identity'):
                    majorana.verify_source(native, Path('.'), spec=spec)

    def test_triplet_requires_adjoint_mass_and_neutral_axis(self):
        spec = majorana.SPECS['C_-1']
        native = native_fixture(spec)
        native['native_mass_term']['terms_inputform'] = ['wrong']
        with self.assertRaisesRegex(ValueError, 'adjoint'):
            majorana.verify_source(native, Path('.'), spec=spec)
        native = native_fixture(spec)
        native['native_tensors']['T3Y1CG']['real_flat'][0] = 1
        with self.assertRaisesRegex(ValueError, 'Cartesian'):
            majorana.verify_source(native, Path('.'), spec=spec)

    def test_report_shape_and_conditional_status(self):
        for spec in majorana.SPECS.values():
            with self.subTest(model=spec.model):
                a,b,mix,info = majorana.verify_source(native_fixture(spec), Path('.'), spec=spec)
                source = majorana.read_json(Path(spec.frozen))
                result = majorana.evaluate(source,(a,b,mix),portal='benchmark-identity',
                    masses='benchmark-diagonal',portal_map=info['portal_identity_map'],spec=spec)
                self.assertFalse(result['physical_source_certified'])
                self.assertEqual('physical_charged_triplet_loop_channels' in result, spec.d_f==3)
                mass = majorana.decode(result['neutrino_mass_matrix_eV'])
                np.testing.assert_allclose(mass, mass.T)
                self.assertGreater(np.linalg.norm(mass),0)


class SourceBenchmarkTests(unittest.TestCase):
    def test_run_ids_formats_and_resume_isolation(self):
        with TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            root=Path(tmp)
            builder=root/'validation/matching/scalar/benchmark_inputs.py'
            builder.parent.mkdir(parents=True)
            builder.touch()
            for mode in batch.MODES.values():
                with self.subTest(mode=mode.run_id):
                    def stub(project,out,model,**kw):
                        self.assertIs(kw['mode'],mode)
                        return {'status':mode.complete_status}
                    with patch.object(batch,'runsourceauditedbenchmark__run_one',side_effect=stub) as call:
                        report=batch.execute(root,mode=mode,models=['A_-4'])
                        self.assertEqual(report['format'],mode.format)
                        self.assertEqual(report['complete_count'],1)
                        self.assertFalse(report['candidate_ADM_certified'])
                        self.assertEqual('hard_fermion_triangle_one_loop_subset_included' in report,mode.hard_triangle)
                        self.assertEqual('comparison_to_v2' in report,mode.hard_triangle)
                        batch.execute(root,mode=mode,models=['A_-4'],resume=True)
                        self.assertEqual(call.call_count,1)
                    other=batch.MODES['hard-triangle' if not mode.hard_triangle else 'source-audited']
                    with self.assertRaises(FileExistsError):
                        batch.execute(root,mode=other,output=mode.output,models=['A_-4'],resume=True)

    def test_hard_boundary_injected_only_in_triangle_mode(self):
        for mode in batch.MODES.values():
            with self.subTest(mode=mode.run_id), TemporaryDirectory() as tmp:
                root=Path(tmp)
                with patch.object(batch.builder,'build_model',return_value={'status':'synthetic'}),                      patch.object(batch,'_update_boundary',return_value=({}, {'ward':{}})),                      patch.object(batch,'_update_mass',return_value={}),                      patch.object(batch,'install_hard_boundary',return_value={}) as hard,                      patch.object(batch,'assert_source_rgbeta_definition',return_value={}),                      patch.object(batch,'_preflight_source_case',return_value=(None,{'MF_quartic_Ward':{},'MS_quartic_Ward':{}})) as pre:
                    result=batch.runsourceauditedbenchmark__run_one(root,root,'A_-4',mode=mode,tol=1e-7,
                        steps=2,rtol=1e-6,atol=1e-21,gamma_factor=1,skip_ode=True)
                    self.assertEqual(result['status'],'BOUNDARY_ONLY')
                    self.assertEqual(hard.call_count,int(mode.hard_triangle))
                    self.assertIs(pre.call_args.kwargs['mode'],mode)

# Subsystem consolidation

"""Regression of retained conditional reference adapter and archive contract."""
import json
from pathlib import Path
import unittest
from unittest.mock import patch
import numpy as np

from validation.rge.wilson import workflow as adm
from Numerical.running import WilsonBeta


class SubsystemTests(unittest.TestCase):
    def test_adapter_uses_canonical_variants(self):
        # Symmetric, finite synthetic real-scalar data. Not a certification.
        rng=np.random.default_rng(197)
        c=rng.normal(size=(2,2,2,2))+1j*rng.normal(size=(2,2,2,2))
        c=(c+c.swapaxes(0,1)+c.swapaxes(2,3)+c.transpose(1,0,3,2))/4
        y=rng.normal(size=(2,2,2))+1j*rng.normal(size=(2,2,2))
        y=(y+y.swapaxes(0,1))/2
        lam=np.ones((2,)*4)*.12
        obj=WilsonBeta.Couplings(y,lam,())
        for variant,kernel in (
            ('source_v1_unstarred',WilsonBeta.master_beta),
            ('ward_covariant_candidate',WilsonBeta.candidate_beta),
            ('fonseca_eq22_six_term',WilsonBeta.six_term_beta),
        ):
            with self.subTest(variant=variant):
                got,backend=adm.beta(c,y,lam,variant=variant)
                expected=kernel(c,obj)
                self.assertEqual(backend,'existing_repository_matrix_free_engine')
                self.assertEqual(set(got),set(expected))
                for key in got:np.testing.assert_array_equal(got[key],expected[key])
        self.assertFalse(hasattr(adm,'_fallback'))

# Research

from pathlib import Path
from types import SimpleNamespace
from common.PipelineCLI import build_argument_parser, resolve_pipeline_plan
from Numerical.optimisation.FullStudy import _load_models
from Numerical.optimisation import Fit as opt
from Lagrangian.model import SymbolicStudy as symbolic
from RGE.running.rgbeta import GenerateQuarticRegistry as basis
from validation.lagrangian import UVScalarValidation as manifest
import json

def test_threshold_order():
    parser = build_argument_parser()
    for shared, scalars in [(False, ("S1","S2")), (True, ("S",))]:
        plan = resolve_pipeline_plan(parser, parser.parse_args([]), shared_scalar_mode=shared)
        assert plan.threshold_plan == (("F",), scalars)
        assert plan.threshold_scales == ("MF","MS")

def test_inputs(tmp_path):
    assert len(_load_models()) == 16
    symbolic.self_test()
    symbolic.fingerprint()
    assert manifest.render() == manifest.WL_PATH.read_text(encoding="utf8")
    basis.generate(json.loads(basis.MANIFEST.read_text(encoding="utf8")), tmp_path)
    assert {p.name for p in tmp_path.iterdir()} == {"QuarticRegistry.json"}
    for path in tmp_path.iterdir():
        assert path.read_text(encoding="utf8") == (basis.OUTPUT/path.name).read_text(encoding="utf8")

def test_optimizer_on_toy_residual():
    def residual(p):
        return SimpleNamespace(whitened_residual=[p["Y"]-.3], observable_names=["x"],
                               prediction=[p["Y"]], ordering="NO")
    recorder = opt.EvaluationRecorder(evaluator=residual, observable_names=["x"],
                                      parameters=[opt.OptimizerParameter("Y",0,1)])
    _, ranked = opt.estimate_local_sensitivities(recorder,[.8])
    fit, _ = opt.optimise_reduced_least_squares(recorder,[.8],ranked,active_count=1)
    assert fit.success and abs(fit.x[0]-.3)<1e-5

