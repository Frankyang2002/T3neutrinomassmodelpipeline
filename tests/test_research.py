from pathlib import Path
from types import SimpleNamespace
from common.PipelineCLI import build_argument_parser, resolve_pipeline_plan
from Numerical.optimisation.FullStudy import _load_models
from Numerical.optimisation import Fit as opt
from Lagrangian.model import SymbolicStudy as symbolic
from RGE.general import GenerateGeneralT3RGBetaBasis as basis
from validation.lagrangian import GenerateGeneralScalarWLManifest as manifest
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
    assert len(list(tmp_path.glob("*.wl"))) == 16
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
