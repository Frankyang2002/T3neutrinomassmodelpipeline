"""Independent validation calculations: bc mass checks.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations
import sys as _v59_sys

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import json
import math
from pathlib import Path
from typing import Any
from typing import Callable
from typing import Mapping
import numpy as np
from Numerical.matching.mass_basis.ScalarMassBasis import load_manifest
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import DEFAULT_MANIFEST
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import RunningMassSample
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import scalar_spectrum
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import ordered_mass_events
from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import find_mass_crossings

# VerifyT3BCFullScalarMassClosure reference
MODELS = ("B_-1", "C_-1")
STAGES = ("UV", "EFT1")
NAMES = ("mHSq", "mS1Sq", "mS2Sq", "muT3GeneralS1S2")
FORMAT = "workstream-b-bc-full-scalar-mass-live-rgbeta-v1"
verifyt3bc_full_scalar_mass_closure_STATUS = "LiveHiggsAndMixedScalarMassBetasExtractedNotPhysicalCertificate"
CONVENTION = "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g"
LOOP = 16.0 * math.pi**2
SCALE = 1.0e5  # finite-difference mass-squared step, GeV^2


def require(ok: bool, reason: str) -> None:
    if not ok:
        raise ValueError("B/C complete scalar mass closure: " + reason)


def read_payload(path: Path) -> dict[str, Any]:
    require(path.is_file(), f"missing live beta export: {path}")
    obj = json.loads(path.read_text(encoding="utf-8-sig"))
    require(isinstance(obj, dict), f"invalid report object: {path}")
    return obj


def check_payload(data: Mapping[str, Any], model: str, stage: str) -> dict[str, str]:
    require(data.get("format") == FORMAT and data.get("status") == verifyt3bc_full_scalar_mass_closure_STATUS,
            f"{model}/{stage}: unknown live RGBeta export format/status")
    require(data.get("model") == model and data.get("stage") == stage,
            f"{model}/{stage}: model or stage differs")
    require(data.get("registered_mass_symbols") == list(NAMES),
            f"{model}/{stage}: mass registry does not contain exactly four couplings")
    require(data.get("physical_mapping_certified") is False and
            data.get("mass_eigenstate_threshold_matching_performed") is False,
            f"{model}/{stage}: false physical certification")
    meta = data.get("metadata")
    require(isinstance(meta, dict), f"{model}/{stage}: missing metadata")
    for k, v in {
        "SharedScalar": False, "dS1": 2, "dS2": 2,
        "dF": 1 if model == "B_-1" else 3, "alpha": -1,
        "GeneralScalarModel": model, "GeneralScalarStage": stage,
        "HiggsScalarMassSymbol": "mHSq", "RegisteredQuarticCount": 7,
        "MassBetaParameters": list(NAMES), "ReportBetaConvention": CONVENTION,
        "PhysicalMatcheteRGBetaMassBasisCertified": False,
        "DimensionlessCouplingsRunInThisReport": False,
        "FullRenormalizableMassSectorClosed": "PendingIndependentVerification",
    }.items():
        require(meta.get(k) == v, f"{model}/{stage}: invalid native metadata {k}")
    betas = data.get("report_betas")
    require(isinstance(betas, dict) and set(betas) == set(NAMES),
            f"{model}/{stage}: incomplete mass beta inventory")
    for name, expr in betas.items():
        require(isinstance(expr, str) and bool(expr.strip()) and
                not any(x in expr for x in ("BetaTerm[", "$Failed", "Missing[", "Indeterminate")),
                f"{model}/{stage}: unresolved {name} beta")
    require("mHSq" in betas["mHSq"] and
            "mS1Sq" in betas["mHSq"] and "mS2Sq" in betas["mHSq"],
            f"{model}/{stage}: Higgs beta is missing its mass or portal contributions")
    require("mHSq" in betas["mS1Sq"] and "mHSq" in betas["mS2Sq"],
            f"{model}/{stage}: scalar beta missing Higgs portal back-reaction")
    return dict(betas)


def benchmark_environment(model: str, stage: str) -> dict[str, Any]:
    """Deterministic illustrative parameters, NOT a fitted benchmark."""
    h = np.diag([1.1e-5, 0.0065, 0.94]).astype(complex)
    d = np.diag([2.4e-5, 0.00055, 0.024]).astype(complex)
    e = np.diag([2.9e-6, 0.00059, 0.0102]).astype(complex)
    z: dict[str, Any] = {
        "gY": 0.36, "g2": 0.65, "g3": 1.12,
        "yu": h, "yd": d, "ye": e,
        "lambdaH": 0.26, "lambdaS1": 0.22, "lambdaS2": 0.24,
        "lambdaH1": 0.07, "lambdaH2": 0.05, "lambda12": 0.025,
        "lambdaT3": 0.012 + 0.003j,
        "lambdaH1Adj": 0.035, "lambdaH2Adj": -0.018,
        "lambda12Adj": 0.015,
        "lambdaHHdagS2S2": 0.009 - 0.004j,
        "lambdaHHdagS1barS1bar": -0.007 + 0.003j,
        "lambdaS1bar2S2bar2": 0.011 + 0.004j,
        "lambdaS1barS2S2bar2": 0.006 - 0.002j,
        "lambdaS1S1bar2S2bar": -0.005 + 0.003j,
        "lambdaHHdagS1barS2barCross": 0.009 + 0.007j,
        "lambdaT3GeneralQ110101I1": -0.013 + 0.005j,
        "mHSq": -7800., "mS1Sq": 1.44e6, "mS2Sq": 1.96e6,
        "muT3GeneralS1S2": 4200. + 3100.j,
    }
    if stage == "UV":
        z.update({
            "MF": np.diag([750., 980., 1200.]).astype(complex),
            "y1": np.array([[0.08, 0.012, 0.0], [0.004, 0.065, 0.013],
                             [0., 0.008, 0.045]], dtype=complex),
            "y2": np.array([[0.045, -0.003, 0.001], [0.007, 0.075, 0.0],
                             [0.001, 0.003, 0.052]], dtype=complex),
        })
    return z


def real_vector(env: Mapping[str, Any]) -> np.ndarray:
    mu = complex(env[NAMES[-1]])
    return np.array([float(env[x]) for x in NAMES[:3]] + [mu.real, mu.imag], dtype=float)


def set_mass_vector(env: Mapping[str, Any], vector: np.ndarray) -> dict[str, Any]:
    x = np.asarray(vector, dtype=float)
    require(x.shape == (5,) and np.all(np.isfinite(x)), "invalid five-real mass vector")
    result = dict(env)
    for i, name in enumerate(NAMES[:3]):
        result[name] = float(x[i])
    result[NAMES[-1]] = complex(x[3], x[4])
    return result


def evaluate_mass_vector(betas: Mapping[str, str], env: Mapping[str, Any],
                         evaluator: Callable[[str, Mapping[str, Any]], Any] | None = None) -> np.ndarray:
    if evaluator is None:
        from Numerical.running import evaluate_inputform_expression
        evaluator = evaluate_inputform_expression
    values = {name: evaluator(betas[name], env) for name in NAMES}
    out: list[float] = []
    for name in NAMES[:3]:
        z = complex(values[name])
        require(math.isfinite(z.real) and math.isfinite(z.imag) and
                abs(z.imag) < 1e-8 * max(1.0, abs(z.real)),
                f"nonreal or nonfinite diagonal mass beta {name}")
        out.append(z.real)
    mu = complex(values[NAMES[-1]])
    require(math.isfinite(mu.real) and math.isfinite(mu.imag), "invalid mixed mass beta")
    out.extend([mu.real, mu.imag])
    return np.asarray(out, dtype=float)


def affine_mass_closure(betas: Mapping[str, str], env: Mapping[str, Any],
                        evaluator: Callable[[str, Mapping[str, Any]], Any] | None = None) -> dict[str, Any]:
    """Check beta(x)=A x+b at fixed dimensionless couplings and fermion masses."""
    def f(x: np.ndarray) -> np.ndarray:
        return evaluate_mass_vector(betas, set_mass_vector(env, x), evaluator)
    zero = np.zeros(5)
    b = f(zero)
    a = np.column_stack([(f(SCALE*np.eye(5)[i])-b)/SCALE for i in range(5)])
    rng = np.random.default_rng(32421)
    residuals = []
    for v in (real_vector(env), rng.normal(size=5)*SCALE,
              rng.normal(size=5)*SCALE, -real_vector(env)):
        actual = f(v)
        predicted = a @ v + b
        res = float(np.max(np.abs(actual-predicted)))
        residuals.append(res)
        require(res < 2e-7*max(1.0,float(np.max(np.abs(actual))),
                                 float(np.max(np.abs(predicted)))),
                f"non-affine mass beta; max residual={res}")
    require(np.all(np.isfinite(a)) and np.all(np.isfinite(b)),
            "nonfinite mass anomalous-dimension matrix")
    # Trace-free SU(2) adjoint portals cannot source the singlet Higgs mass
    # from an identity-proportional heavy-doublet mass.
    for i, value in ((a[0,1],4*env["lambdaH1"]),
                     (a[0,2],4*env["lambdaH2"]),
                     (a[1,0],4*env["lambdaH1"]),
                     (a[2,0],4*env["lambdaH2"])):
        require(abs(i-value)<2e-7*max(1.,abs(value)),
                f"Higgs-doublet portal coefficient mismatch: {i} != {value}")

    # Restrict all extra complex B/C quartics, y1/y2 and mixed mass to zero;
    # independently verify the canonical 1-loop SM+two-doublet Higgs beta.
    sm = dict(env)
    for k in ("lambdaHHdagS2S2","lambdaHHdagS1barS1bar",
              "lambdaS1bar2S2bar2","lambdaS1barS2S2bar2",
              "lambdaS1S1bar2S2bar","lambdaHHdagS1barS2barCross",
              "lambdaT3GeneralQ110101I1","lambdaT3"):
        sm[k] = 0j
    sm[NAMES[-1]] = 0j
    if "y1" in sm:
        sm["y1"] = np.zeros((3,3), dtype=complex)
        sm["y2"] = np.zeros((3,3), dtype=complex)
    ref = (
        (6*sm["lambdaH"]-4.5*sm["g2"]**2-1.5*sm["gY"]**2
         + 6*np.real(np.trace(sm["yu"] @ sm["yu"].conj().T))
         + 6*np.real(np.trace(sm["yd"] @ sm["yd"].conj().T))
         + 2*np.real(np.trace(sm["ye"] @ sm["ye"].conj().T)))*sm["mHSq"]
        + 4*sm["lambdaH1"]*sm["mS1Sq"]
        + 4*sm["lambdaH2"]*sm["mS2Sq"])
    obtained = evaluate_mass_vector(betas, sm, evaluator)[0]
    require(abs(ref-obtained) < 2e-7*max(1.,abs(ref)),
            f"SM+two-doublet Higgs beta fails: live={obtained}, reference={ref}")

    # Optional illustrative mass-only flow, with all dimensionless couplings
    # and MF held constant. This is NOT full one-loop coupled RG running.
    from scipy.linalg import expm
    t = math.log(1000./1500.)
    aug = np.zeros((6,6))
    aug[:5,:5] = a/LOOP
    aug[:5,5] = b/LOOP
    start = real_vector(env)
    final = (expm(t*aug) @ np.r_[start,1.])[:5]
    return {
        "beta_mass_vector_gev2_per_16pi2": f(start).tolist(),
        "affine_beta_matrix_5_by_5": a.tolist(),
        "affine_source_gev2": b.tolist(),
        "affine_residual_max": max(residuals),
        "independent_zero_mixing_higgs_beta": {"live": obtained,"reference": float(ref)},
        "mass_only_frozen_dimensionless_step": {
            "from_scale_gev": 1500., "to_scale_gev": 1000.,
            "initial_mass_vector_gev2": start.tolist(),
            "final_mass_vector_gev2": final.tolist(),
            "dimensionless_running_included": False,
            "fermion_threshold_matching_included": False,
        },
    }


def audit(directory: Path,
          evaluator: Callable[[str, Mapping[str, Any]], Any] | None = None) -> dict[str, Any]:
    results = {}
    for model in MODELS:
        stages = {}
        for stage in STAGES:
            stem = model.replace("_-", "_m").replace("_+", "_p")
            path = directory / f"{stem}_{stage.lower()}_full_mass_v1.json"
            payload = read_payload(path)
            betas = check_payload(payload,model,stage)
            stages[stage] = affine_mass_closure(betas,benchmark_environment(model,stage),evaluator)
        results[model] = stages
    return {
        "status": "LiveFullFiveRealMassSectorAffineClosureCheckedFrozenCouplingsNotPhysicalMatching",
        "models":results,
        "renormalizable_scalar_mass_parameters": list(NAMES),
        "five_real_mass_components": True,
        "physical_matchete_rgbeta_phase_certified": False,
        "dimensionless_couplings_run": False,
        "mass_eigenstate_threshold_matching_performed": False,
        "neutrino_mass_prediction_performed": False,
    }


def verifyt3bc_full_scalar_mass_closure_main() -> int:
    p = argparse.ArgumentParser(description='Workstream B: validate LIVE B/C(-1) one-loop 5-real-scalar-mass closure.\n\nThis is a renormalisable mass-sector diagnostic. Dimensionless couplings are\nheld fixed in the optional short RG step; thresholds and physical C5 are NOT\ncomputed. Source is the opt-in RGBeta Wolfram runner, NOT an inferred beta.\n\nFrom the project root:\n  python -X utf8 -m validation.matching.scalar.bc_mass_checks VerifyT3BCFullScalarMassClosure     --directory output/audits/workstream_b_bc_full_mass     --output output/audits/workstream_b_bc_full_mass/closure_v1.json\n')
    p.add_argument("--directory",type=Path,default=Path("output/audits/workstream_b_bc_full_mass"))
    p.add_argument("--output",type=Path,default=Path("output/audits/workstream_b_bc_full_mass/closure_v1.json"))
    args = p.parse_args()
    require(not args.output.exists(),"refusing to overwrite an existing closure report")
    result = audit(args.directory)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    for model in MODELS:
        for stage in STAGES:
            r = result["models"][model][stage]
            print(model,stage,"Higgs beta (16pi²) =",r["beta_mass_vector_gev2_per_16pi2"][0],
                  "mass closure residual =",r["affine_residual_max"])
    print(result["status"])
    return 0

# AuditGeneralT3MassCrossings reference
ROOT=Path(__file__).resolve().parents[3]
SOURCE_ROOT=(ROOT/'output/studies/general_scalar_extended/'
             'continuous_full_scalar/continuous_v1')
audit_generalt3_mass_crossings_STATUS='CandidateMassThresholdAuditNoMatching'


def complex_pair(x: Any) -> complex:
    if not isinstance(x,dict) or set(x)!= {'real','imag'}:
        raise ValueError('Expected explicit {real,imag} complex coefficient')
    return complex(float(x['real']),float(x['imag']))


def scalar_trajectory(rows: Any) -> list[RunningMassSample]:
    if not isinstance(rows,list) or len(rows)<2:
        raise ValueError('Missing sampled scalar RG trajectory')
    return [RunningMassSample(
        mu_gev=float(r['mu_gev']),
        m_s1_sq_gev2=float(r['mS1Sq_gev2']),
        m_s2_sq_gev2=float(r['mS2Sq_gev2']),
        mu2_gev2=complex_pair(r['mu2_gev2']),
    ) for r in rows]


def audit_record(data: Mapping, manifest: Mapping) -> dict:
    if data.get('format')!='t3-continuous-general-scalar-candidate-v1' or \
       data.get('status')!='CandidateContinuousUVFermionThresholdEFT1Integrated':
        raise ValueError('Input not an existing continuous-v1 candidate report')
    model=data['model']
    if model not in manifest['models']:
        raise ValueError('Input model missing from 16-model manifest')
    uv=scalar_trajectory(data['uv_trajectory'])
    eft=scalar_trajectory(data['eft1_trajectory'])
    # This saved file contains the heavy F masses at the grouped F boundary,
    # but not their continuously evolving UV Takagi masses. No UV fermion
    # crossing is inferred from these endpoint masses alone.
    state=data['uv_fermion_threshold_state']
    fermion_masses=data['heavy_fermion_threshold_masses_gev']
    spec=scalar_spectrum(model,float(state['mS1Sq']),float(state['mS2Sq']),
                         complex_pair(data['quadratic_mu2_at_fermion_threshold_gev2']),
                         manifest=manifest)
    try:
        events=[dict(particle=e.particle,kind=e.kind,mass_gev=e.mass_gev,
                     real_dof=e.real_dof,status=e.status)
                for e in ordered_mass_events(spec,fermion_masses)]
        at_f='positive'
    except ValueError as err:
        events=[]
        at_f='blocked_nonpositive_spectrum: '+str(err)
    result={
       'model':model,'status':audit_generalt3_mass_crossings_STATUS,
       'quadratic_kind':spec.kind,
       'at_grouped_F_mass_order':events,
       'grouped_F_spectrum_status':at_f,
       'uv_scalar_crossings':[vars(x) for x in find_mass_crossings(model,uv,manifest=manifest)],
       'eft1_scalar_crossings':[vars(x) for x in find_mass_crossings(model,eft,manifest=manifest)],
       'uv_fermion_crossings_available':False,
       'physical_mass_basis_certified':False,
       'finite_matching_applied':False,
       'note':'Scalar crossings are candidate unbroken-phase quadratic mu=M(mu) diagnostics within saved stages. They do not change the legacy F-first EFT sequence or integrate any matching.',
    }
    return result


def audit_generalt3_mass_crossings_main() -> int:
    p=argparse.ArgumentParser(description='Read-only audit of existing 16-model candidate scalar RG trajectory reports.\n\nThe report is a numerical threshold-scheduling diagnostic, NOT an EFT runner.\nIt does not use or guess finite matching coefficients or modify source reports.\n\nRun from repo root:\n  python -m validation.matching.scalar.bc_mass_checks AuditGeneralT3MassCrossings --all\n  python -m validation.matching.scalar.bc_mass_checks AuditGeneralT3MassCrossings --model B_-1\n')
    choice=p.add_mutually_exclusive_group(required=True)
    choice.add_argument('--all',action='store_true')
    choice.add_argument('--model')
    p.add_argument('--source-root',type=Path,default=SOURCE_ROOT)
    p.add_argument('--output',type=Path,default=None,
                   help='New report JSON path; existing output is never overwritten')
    a=p.parse_args()
    manifest=load_manifest(DEFAULT_MANIFEST)
    selected=tuple(manifest['models']) if a.all else (a.model,)
    if any(m not in manifest['models'] for m in selected):
        p.error('Unknown ordinary T3 model')
    results=[]
    for model in selected:
        path=a.source_root/model.replace('+','p').replace('-','m')/'continuous_trajectory.json'
        if not path.is_file():
            results.append({'model':model,'status':'MissingSavedContinuousTrajectory',
                            'source':str(path)})
            continue
        try:
            results.append(audit_record(json.loads(path.read_text(encoding='utf-8-sig')),
                                        manifest))
        except (ValueError,KeyError,TypeError,RuntimeError) as error:
            results.append({'model':model,'status':'Blocked','reason':str(error),
                            'source':str(path)})
    output=a.output or (a.source_root/'workstream_d_threshold_audit_v1/audit_summary.json')
    if output.exists():
        p.error('Refusing to overwrite existing output: '+str(output))
    output.parent.mkdir(parents=True,exist_ok=True)
    payload={'format':'general-t3-mass-crossing-audit-v1',
             'physical_matching_certified':False,'source_root':str(a.source_root),
             'models':results}
    temporary=output.with_name(output.name+'.tmp')
    temporary.write_text(json.dumps(payload,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    temporary.replace(output)
    for item in results:
        print(item['model'],item['status'])
    print('New candidate threshold audit:',output)
    return 2 if any(x['status']!=audit_generalt3_mass_crossings_STATUS for x in results) else 0


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('VerifyT3BCFullScalarMassClosure', 'AuditGeneralT3MassCrossings', 'bilinear-map')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.matching.scalar.bc_mass_checks <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'bilinear-map':
        return bilinear_main()
    if check == 'VerifyT3BCFullScalarMassClosure':
        raise SystemExit(verifyt3bc_full_scalar_mass_closure_main())
    elif check == 'AuditGeneralT3MassCrossings':
        raise SystemExit(audit_generalt3_mass_crossings_main())
    return 0

# Independent native mixed bilinear action/CG map (not the running mass closure).
import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[3]
MODELS = ("B_-1", "C_-1")
EPS = sp.Matrix([[0, 1], [-1, 0]])
EPS_NUM = np.array(EPS.tolist(), dtype=complex)
MAT_FORMAT = "t3-bc-live-mixed-matchete-bilinear-v1"
RGB_FORMAT = "t3-bc-live-mixed-rgbeta-bilinear-v1"
COUPLING_M = "lambdaT3ExtraM000101I1"
COUPLING_R = "muT3GeneralS1S2"


def bilinear_require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError("B/C live mixed bilinear map: " + message)


def parse_component(text: str) -> sp.Expr:
    bilinear_require(isinstance(text, str) and len(text) < 100,
            "Invalid native CG component")
    bilinear_require(re.fullmatch(r"[0-9\s+*/().,\[\]^\-A-Za-z]+", text) is not None,
            "Unsupported native CG expression")
    tokens = set(re.findall(r"[A-Za-z][A-Za-z0-9]*", text))
    bilinear_require(tokens <= {"Sqrt", "sqrt", "Rational", "Power", "I", "Pi", "pi"},
            "Unrecognized native CG symbols: " + str(tokens))
    converted = text.replace("[", "(").replace("]", ")").replace("^", "**")
    value = sp.sympify(converted, locals={"Sqrt": sp.sqrt, "sqrt": sp.sqrt, "Rational": sp.Rational,
                  "Power": sp.Pow, "I": sp.I, "Pi": sp.pi})
    bilinear_require(not value.free_symbols and value.is_finite is True,
            "Native CG component is not a finite constant")
    return sp.simplify(value)


def read_json(path: Path) -> dict:
    bilinear_require(path.is_file(), "Missing live result: " + str(path))
    document = json.loads(path.read_text(encoding="utf-8-sig"))
    bilinear_require(isinstance(document, dict), "Malformed live report: " + str(path))
    return document


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_source(root: Path) -> dict:
    paths = (
        "Lagrangian/interactions/ScalarPotential.wl",
        "RGE/running/rgbeta/RunBetaFunctions.wl",
        "RGE/running/rgbeta/T3RGBetaModel.wl",
    )
    contents = {}
    for p in paths:
        q = root / p
        bilinear_require(q.is_file(), "Missing source: " + p)
        contents[p] = q.read_text(encoding="utf-8-sig")
    a, b, c = (contents[p] for p in paths)
    bilinear_require('"Expression" -> PlusHc[contribution]' in a and
            'contribution = coupling[] product' in a and
            'DefineCoupling[coupling, SelfConjugate -> False]' in a,
            "Matchete source bilinear/HC convention changed")
    bilinear_require(re.search(r'AddScalarMass\[muT3GeneralS1S2,\s*\{Bar\s*@\s*S1,\s*Bar\s*@\s*S2\}', b),
            "RGBeta mixed scalar mass fields changed")
    bilinear_require('GroupInvariant -> (eps[SU2L @ fund,#1,#2] &)' in b and
            'SelfConjugate -> False' in b,
            "RGBeta mixed scalar mass invariant/H.c. changed")
    bilinear_require('T3RGBetaBuildEFT1[' in c and 'T3RGBetaAddScalarMasses[dS1, dS2]' in c,
            "RGBeta EFT1 scalar mass builder changed")
    return {p: sha(root / p) for p in paths}


def check_matchete(payload: dict, model: str) -> sp.Matrix:
    bilinear_require(payload.get("format") == MAT_FORMAT and
            payload.get("physical_mapping_certified") is False,
            "Wrong Matchete report version or certification state")
    rows = payload.get("models", {})
    bilinear_require(set(rows) == set(MODELS), "Incomplete Matchete model collection")
    item = rows[model]
    bilinear_require(item.get("model") == model and
            item.get("status") == "LiveMatcheteMixedBilinearCGCaptured" and
            item.get("counts") == [0,0,0,1,0,1] and
            item.get("matchete_coupling") == COUPLING_M and
            item.get("matchete_cg") == "T3ExtraCGM000101I1" and
            item.get("tensor_accessor") == "Matchete`GetCGTensor" and
            item.get("cg_present_in_actual_plus_hc_expression") is True and
            item.get("physical_mapping_certified") is False,
            model + ": Matchete native source contract incomplete")
    raw = item.get("cg_components_inputform")
    bilinear_require(isinstance(raw, list) and len(raw) == 2 and
            all(isinstance(x,list) and len(x)==2 for x in raw),
            model + ": Matchete CG is not 2x2")
    return sp.Matrix([[parse_component(x) for x in row] for row in raw])


def check_rgbeta(payload: dict, model: str) -> dict:
    bilinear_require(payload.get("format") == RGB_FORMAT and
            payload.get("physical_mapping_certified") is False,
            "Wrong RGBeta report version or certification state")
    rows = payload.get("models", {})
    bilinear_require(set(rows) == set(MODELS), "Incomplete RGBeta model collection")
    item = rows[model]
    bilinear_require(item.get("model") == model and
            item.get("status") == "LiveRGBetaMixedBilinearRegisteredAndLamDetected" and
            item.get("rgbeta_mass_symbol") == COUPLING_R and
            item.get("rgbeta_fields") == ["Bar[S1]", "Bar[S2]"] and
            item.get("rgbeta_self_conjugate") is False and
            item.get("rgbeta_unique_permutations") == 12 and
            item.get("native_lam_symbol") == "RGBeta`PackageScope`Lam" and
            item.get("native_massive_lam_evaluated") is True and
            item.get("native_lam_mass_sparse_array_rules_count",0) > 0 and
            item.get("native_rgbeta_epsilon_component_phase_verified") is False and
            item.get("physical_mapping_certified") is False,
            model + ": RGBeta native source contract incomplete")
    coefficient = item.get("rgbeta_mass_coupling_function_inputform", "")
    bilinear_require(isinstance(coefficient, str),
            model + ": native scalar-mass coupling is not a string")
    # RGBeta's AddScalarMass first constructs 24*(1/Sqrt[2])^2=12.
    # In the installed RGBeta Package/GroupsAndIndices.m,
    #   Matrix[m_][] = m
    # so evaluating the *nullary* registered Coupling function gives
    #   12*muT3GeneralS1S2,
    # NOT the unevaluated 12*Matrix[muT3GeneralS1S2][].
    # Retain an exact contract (including the factor, sign and symbol),
    # allowing only Wolfram's optional explicit Global` qualifier.
    compact = "".join(coefficient.split())
    bilinear_require(re.fullmatch(r"12\*(?:Global`)?muT3GeneralS1S2", compact) is not None,
            model + ": evaluated native mass-tensor normalization/symbol "
                    "is not exactly +12*muT3GeneralS1S2; observed: "
                    + repr(coefficient))
    invariant = ''.join(item.get("rgbeta_invariant_inputform", "").split())
    bilinear_require(invariant in ("eps[SU2L[fund],i,j]", "eps[SU2L@fund,i,j]"),
            model + ": native epsilon invariant changed")
    bilinear_require(item.get("rgbeta_potential_convention") ==
            "+muR * eps * Bar[S1] Bar[S2] + h.c.; - sign in Lagrangian",
            model + ": RGBeta source sign convention changed")
    return {"evaluated_mass_coupling_function_inputform": coefficient,
            "internal_real_tensor_factor": 12,
            "distinct_massive_Lam_arrangements": 12,
            "massive_Lam_witness_count": item["native_lam_mass_sparse_array_rules_count"],
            "physical_complex_potential_prefactor_under_package_convention": 1,
            "native_epsilon_component_phase_verified": False}


def bilinear(z1: np.ndarray, z2: np.ndarray, tensor: np.ndarray) -> complex:
    return complex(np.einsum("i,ij,j->", np.conjugate(z1), tensor,
                                   np.conjugate(z2)))


def hessian_numeric(func, step: float = 1.e-3) -> np.ndarray:
    result = np.empty((8,8), dtype=float)
    e = np.eye(8)*step
    for i in range(8):
        for j in range(8):
            result[i,j] = (func(e[i]+e[j])-func(e[i]-e[j])-
                           func(-e[i]+e[j])+func(-e[i]-e[j])) / (4*step*step)
    return result


def check_equivalence(mat_tensor: sp.Matrix, k: sp.Expr) -> dict:
    mat = np.array(mat_tensor.evalf().tolist(), dtype=complex)
    factor = complex(k.evalf())
    rng = np.random.default_rng(20261031)
    max_poly = max_hessian = max_mass_rotation = 0.0
    negative_conj = negative_factor = 0.0
    for _ in range(24):
        mu_m = complex(*rng.uniform(-1.0,1.0,size=2))
        mu_r = -factor * mu_m  # SAME holomorphic S1dag S2dag orientation
        m1 = float(rng.uniform(2,3))
        m2 = float(rng.uniform(4,5))
        v1 = rng.normal(size=2)+1j*rng.normal(size=2)
        v2 = rng.normal(size=2)+1j*rng.normal(size=2)
        poly = bilinear(v1,v2,mat)
        rgb_poly = bilinear(v1,v2,EPS_NUM)
        lmat = 2*np.real(mu_m*poly)
        vrgb = 2*np.real(mu_r*rgb_poly)
        scale = max(1.0,abs(lmat),abs(vrgb))
        max_poly = max(max_poly,abs(lmat+vrgb)/scale)
        wrong_conj = 2*np.real(-factor*mu_m.conjugate()*rgb_poly)
        wrong_factor = 2*np.real(-2*factor*mu_m*rgb_poly)
        negative_conj = max(negative_conj,abs(lmat+wrong_conj)/scale)
        negative_factor = max(negative_factor,abs(lmat+wrong_factor)/scale)
        def potential(q, mode):
            z=(q[:4]+1j*q[4:])/np.sqrt(2.0)
            s1,s2=z[:2],z[2:]
            diag = m1*np.vdot(s1,s1).real + m2*np.vdot(s2,s2).real
            if mode == "mat":
                return float(diag-2*np.real(mu_m*bilinear(s1,s2,mat)))
            return float(diag+2*np.real(mu_r*bilinear(s1,s2,EPS_NUM)))
        hm = hessian_numeric(lambda q:potential(q,"mat"))
        hr = hessian_numeric(lambda q:potential(q,"rgb"))
        max_hessian=max(max_hessian,float(np.max(np.abs(hm-hr))))
        eig=np.linalg.eigvalsh(hr)
        avg=(m1+m2)/2
        split=np.sqrt(((m1-m2)/2)**2+abs(mu_r)**2)
        expected=np.sort(np.array([avg-split]*4+[avg+split]*4))
        max_mass_rotation=max(max_mass_rotation,
                              float(np.max(abs(eig-expected))))
    bilinear_require(max_poly < 1e-12, "Matchete + RGBeta potential sign/prefactor disagrees")
    bilinear_require(max_hessian < 1e-8, "Independent real mass Hessians disagree")
    bilinear_require(max_mass_rotation < 1e-8, "Mixed scalar spectrum/basis discrepancy")
    bilinear_require(negative_conj > 1.e-3 and negative_factor > 1.e-3,
            "Conjugation/factor-two negative controls are not discriminating")
    return {"max_action_relative_residual":max_poly,
            "max_real_hessian_difference":max_hessian,
            "max_mass_eigenvalue_residual":max_mass_rotation,
            "wrong_complex_conjugation_negative_control":negative_conj,
            "wrong_factor_two_negative_control":negative_factor,
            "numerical_trials":24}


def audit_bilinear(mat_payload:dict, rgb_payload:dict, root:Path=ROOT) -> dict:
    provenance=check_source(root)
    for report,name in ((mat_payload,"Matchete"),(rgb_payload,"RGBeta")):
        actual = report.get("source_sha256")
        expected_paths = (("Lagrangian/interactions/ScalarPotential.wl",)
                          if name=="Matchete" else
                          ("RGE/running/rgbeta/RunBetaFunctions.wl",
                           "RGE/running/rgbeta/T3RGBetaModel.wl"))
        bilinear_require(isinstance(actual,dict) and set(actual)==set(expected_paths),
                name+": missing native source digests")
        for filename in expected_paths:
            bilinear_require(actual[filename]==provenance[filename],
                    name+": source changed since native probe: "+filename)
    rows=[]
    for model in MODELS:
        tensor=check_matchete(mat_payload,model)
        rgbmeta=check_rgbeta(rgb_payload,model)
        ratio=sp.simplify(tensor[0,1])
        bilinear_require(ratio != 0 and ratio.is_zero is False,
                model+": Matchete CG epsilon factor vanished")
        bilinear_require(all(sp.simplify(x)==0 for x in (tensor-ratio*EPS)),
                model+": live CG tensor not proportional to declared epsilon")
        tests=check_equivalence(tensor,ratio)
        rows.append({"model":model,
            "native_matchete_registered_cg":[[str(tensor[i,j]) for j in range(2)] for i in range(2)],
            "matchete_over_declared_epsilon_exact":str(ratio),
            "conditional_mu_rgbeta_over_mu_matchete_exact":str(-ratio),
            "conditional_mu_matchete_over_mu_rgbeta_exact":str(-1/ratio),
            "requires_conjugation_under_same_holomorphic_field_word":False,
            "holomorphic_field_order":["S1dag","S2dag"],
            "basis_rotation":"(S1, epsilon * conjugate(S2)) = U (X,Y)",
            "rgbeta_mass_meta":rgbmeta,
            "tests":tests,
            "physical_mapping_certified":False})
    bilinear_require(sp.simplify(parse_component(rows[0]["matchete_over_declared_epsilon_exact"])-
                            parse_component(rows[1]["matchete_over_declared_epsilon_exact"]))==0,
            "B/C live Matchete mixed CG phase is unexpectedly different")
    return {"format":"t3-bc-independent-mixed-bilinear-convention-audit-v1",
        "status":"NativeSourceAndSameComponentActionMapCheckedConditionalNotPhysicalCertificate",
        "models":rows,
        "source_sha256":provenance,
        "assumptions":[
           "Canonical RGBeta component epsilon_12=+1 aligned with Matchete labeled components",
           "RGBeta -V sign and massive Lam/4! internal tensor reconstruction",
           "Matchete extra operator enters +PlusHc with no factor 1/2"],
        "limitations":[
           "No independently live-verified RGBeta epsilon component-phase map",
           "No full Matchete-RGBeta kinetic/generator intertwiner certificate",
           "No native full mass-basis Matchete matching for these running values",
           "No Workstream A final operator-basis certificate supplied"],
        "live_matchete_cg_tensor_checked":True,
        "live_rgbeta_massive_lam_symbol_detected":True,
        "cross_tool_same_component_action_identity_checked":True,
        "physical_mapping_certified":False,
        "production_modified":False}


def bilinear_main(argv:list[str]|None=None)->int:
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--matchete",type=Path,required=True)
    p.add_argument("--rgbeta",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--root",type=Path,default=ROOT)
    args=p.parse_args(argv)
    bilinear_require(args.output!=args.matchete and args.output!=args.rgbeta,
            "Output must not replace native evidence")
    bilinear_require(not args.output.exists(), "Refusing to overwrite existing audit report")
    result=audit_bilinear(read_json(args.matchete),read_json(args.rgbeta),args.root)
    result["live_evidence_sha256"]={str(args.matchete):sha(args.matchete),
                                    str(args.rgbeta):sha(args.rgbeta)}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    for x in result["models"]:
        print(x["model"],"conditional mu_RGB/mu_M =",
              x["conditional_mu_rgbeta_over_mu_matchete_exact"],
              "max action residual =",x["tests"]["max_action_relative_residual"])
    print(result["status"])
    return 0




# AnalyzeT3BCMatchingConventions independent reference
analyzet3bcmatchingconventions__doc = 'Independent B/C signed-map, spectral comparison and saved-pilot convention checks.\nHistorical fitting and batch orchestration are archived; no physical C5 certification is implied.\n'



import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
from typing import Any, Callable

import numpy as np

from typing import Mapping
import re

# Exact saved-pilot contract, retained for independent convention checks.
MODELS = ('B_-1', 'C_-1')

CASES = {
    'small_uv_running_5e-9': ('output/studies/lambda_5e-9_refit', True, 5e-9),
    'small_uv_frozen_5e-9': ('output/studies/fermion_start_lambda_comparison/5e-9', False, 5e-9),
    'large_uv_frozen_0p5': ('output/studies/fermion_start_lambda_comparison/0p5', False, 0.5),
}

REPORT_FORMAT = 't3-historical-bc-general-scalar-paired-pilot-v1'

def _pilot_require(ok: bool, msg: str) -> None:
    if not ok:
        raise ValueError('General scalar B/C pilot: ' + msg)

def safe_tag(model: str) -> str:
    _pilot_require(model in MODELS, 'unsupported B/C model')
    return model.replace('-', 'm')

def parse_run_id(value: str) -> str:
    _pilot_require(bool(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,63}', value or '')),
            'run ID must be 1–64 alphanumeric/_/- characters')
    return value

def _three_by_three_complex(raw:dict, name:str) -> np.ndarray:
    _pilot_require(isinstance(raw,dict) and set(raw)=={'real','imag'},
            name+': missing complex 3x3 matrix')
    r=np.asarray(raw['real'],dtype=float);i=np.asarray(raw['imag'],dtype=float)
    _pilot_require(r.shape==(3,3) and i.shape==(3,3) and
            np.isfinite(r).all() and np.isfinite(i).all(),
            name+': bad complex matrix')
    return r+1j*i

ROOT = Path(__file__).resolve().parents[3]

# Saved zero-boundary pilot input contract only.
SCALES = {'UV': (1.0e7, 1.0e5), 'EFT1': (1.0e5, 1.0e3)}

REGISTRY = ROOT / 'RGE/running/rgbeta/QuarticRegistry.json'

BETA_DIR = ROOT / 'output/general_t3_quadratic_eft1'

DIRECT = {
    'lambdaHHdagS2S2': 'lambdaT3ExtraQ020020I1',
    'lambdaHHdagS1barS1bar': 'lambdaT3ExtraQ020200I1',
}

def _zero_require(ok: bool, reason: str) -> None:
    if not ok:
        raise ValueError('Batch 7 zero-boundary benchmark: ' + reason)

def digest(path: Path) -> str:
    _zero_require(path.is_file(), 'missing provenance file '+str(path))
    return sha256(path.read_bytes()).hexdigest()

def relpath(path: Path) -> str:
    try:
        return path.resolve().relative_to(ROOT.resolve()).as_posix()
    except ValueError:
        return str(path.resolve()).replace('\\', '/')

def complex_json(z: complex) -> dict[str,float]:
    z=complex(z)
    _zero_require(np.isfinite([z.real,z.imag]).all(), 'nonfinite complex scalar')
    return {'real':float(z.real),'imag':float(z.imag)}

def complex_of(value: Mapping[str,float]) -> complex:
    _zero_require(isinstance(value, dict) and set(value)=={'real','imag'},
            'invalid complex JSON object')
    return complex(float(value['real']),float(value['imag']))

def beta_path(model: str, stage: str, folder: Path = BETA_DIR) -> Path:
    _zero_require(model in MODELS and stage in SCALES, 'unsupported model/stage')
    tag=model.replace('-','m').replace('+','p')
    return folder / f'{tag}_{stage.lower()}_quadratic_live_rgbeta.json'

OUTPUT = ROOT / 'output/studies/general_scalar_extended'
EVIDENCE23 = ROOT / 'output/general_t3_stage22/stage23_quartic_prefactor_candidates.json'
EVIDENCE26 = ROOT / 'output/general_t3_stage22/stage26_conditional_quartic_action.json'
analyzet3bcmatchingconventions__FORMAT = 't3-bc-conditional-convention-mixed-one-scale-preview-v1'
MAPS = {'identity_prior_preview': +1, 'stage23_conditional_minus': -1}
VEV_GEV = 246.22


def analyzet3bcmatchingconventions__require(condition: bool, reason: str) -> None:
    if not condition:
        raise ValueError('B/C convention audit: ' + reason)


def finite_float(value: Any, name: str) -> float:
    try:
        out = float(value)
    except (ValueError, TypeError) as exc:
        raise ValueError(f'B/C convention audit: {name} is not numeric') from exc
    analyzet3bcmatchingconventions__require(math.isfinite(out), name + ' nonfinite')
    return out


def check_convention_evidence(stage23: dict, stage26: dict, *, models: tuple[str, ...]) -> dict:
    """Read exact signed 1D direct-C5 blocks; never promote conditional to physical."""
    analyzet3bcmatchingconventions__require(stage23.get('format') == 'stage23-exact-source-prefactors-conditional-signed-maps-v1',
            'unexpected Stage23 report')
    analyzet3bcmatchingconventions__require(stage23.get('source_prefactors_verified') is True and
            stage23.get('global_su2_component_basis_verified') is False and
            stage23.get('signed_physical_coupling_map_certified') is False and
            stage23.get('totals', {}).get('slots') == 50 and
            stage23.get('totals', {}).get('blocks') == 46,
            'Stage23 source/certification contract changed')
    analyzet3bcmatchingconventions__require(stage26.get('format') == 'stage26-conditional-quartic-action-polynomials-v1' and
            stage26.get('source_relative_action_sign_supported') is True and
            stage26.get('signed_polynomial_identity_conditional_verified') is True and
            stage26.get('physical_coupling_mapping_certified') is False and
            stage26.get('models_checked') == 16 and
            stage26.get('slots_checked') == 50,
            'Stage26 conditional action/source contract changed')
    blocks = stage23.get('blocks')
    analyzet3bcmatchingconventions__require(isinstance(blocks, list), 'Stage23 blocks missing')
    selected = {}
    for model in models:
        analyzet3bcmatchingconventions__require(model in MODELS, 'unsupported model')
        selected[model] = {}
        for rgb, match in DIRECT.items():
            hits = [r for r in blocks if r.get('model') == model and
                    r.get('rgbeta_couplings') == [rgb] and
                    r.get('matchete_couplings') == [match]]
            analyzet3bcmatchingconventions__require(len(hits) == 1, f'{model}: missing/ambiguous direct-C5 map for {rgb}')
            record = hits[0]
            analyzet3bcmatchingconventions__require(record.get('block') in ('020020', '020200') and
                    record.get('r_in_m') == [['1']] and
                    record.get('lambda_rgbeta_from_lambda_matchete_if_assumptions_hold') == [['-1']] and
                    record.get('assumed_relative_potential_sign') == '-1' and
                    record.get('component_prefactor_one_ordered_orientation') == '1/4' and
                    record.get('physical_mapping_certified') is False,
                    f'{model}: conditional geometry/sign changed for {rgb}')
            selected[model][rgb] = {'matchete': match, 'block': record['block'],
                                    'geometry_class': record['geometry_class'],
                                    'r_in_m': '1', 'matchete_from_rgbeta_conditional': '-1'}
    return {'signed_map_is_conditional': True,
            'physical_mapping_certified': False, 'direct_blocks': selected}


def relative(reference: np.ndarray, shifted: np.ndarray) -> float:
    a = np.asarray(reference, dtype=complex)
    b = np.asarray(shifted, dtype=complex)
    analyzet3bcmatchingconventions__require(a.shape == b.shape == (3,3), 'invalid C5 shapes')
    n = float(np.linalg.norm(a,'fro'))
    analyzet3bcmatchingconventions__require(math.isfinite(n) and n > 0, 'zero/nonfinite reference C5')
    return float(np.linalg.norm(b-a,'fro')/n)


def decompose_effects(reference: np.ndarray, diagonal: np.ndarray,
                      mixed: np.ndarray, quartic_unmixed: np.ndarray,
                      joint: np.ndarray) -> dict:
    """Exact telescoping decomposition at *one* mapping sign."""
    ref = np.asarray(reference,dtype=complex)
    diag = np.asarray(diagonal,dtype=complex)
    mix = np.asarray(mixed,dtype=complex)
    q0 = np.asarray(quartic_unmixed,dtype=complex)
    combined = np.asarray(joint,dtype=complex)
    analyzet3bcmatchingconventions__require(all(z.shape==(3,3) and np.isfinite(z.real).all() and
                np.isfinite(z.imag).all() and
                np.allclose(z,z.T,rtol=1e-10,atol=1e-17)
                for z in (ref,diag,mix,q0,combined)), 'invalid symmetric C5 matrix')
    scale = float(np.linalg.norm(ref,'fro'))
    analyzet3bcmatchingconventions__require(math.isfinite(scale) and scale>0, 'zero C5 baseline')
    parts = {
        'diagonal_mass_and_lambdaT3_background':diag-ref,
        'generated_mixed_quadratic_at_zero_direct_quartics':mix-diag,
        'direct_quartics_at_unmixed_general_background':q0-diag,
        'quartic_mass_mixing_interference':combined-mix-q0+diag,
    }
    residual = combined-ref-sum(parts.values(),np.zeros((3,3),dtype=complex))
    residual_norm=float(np.linalg.norm(residual,'fro')/scale)
    analyzet3bcmatchingconventions__require(residual_norm<2e-10, 'C5 decomposition closure failed')
    return {
        'relative_total':float(np.linalg.norm(combined-ref,'fro')/scale),
        'relative_background_diagonal':float(np.linalg.norm(parts['diagonal_mass_and_lambdaT3_background'],'fro')/scale),
        'relative_mixing_at_zero_direct_quartics':float(np.linalg.norm(parts['generated_mixed_quadratic_at_zero_direct_quartics'],'fro')/scale),
        'relative_direct_quartics_unmixed':float(np.linalg.norm(parts['direct_quartics_at_unmixed_general_background'],'fro')/scale),
        'relative_quartic_mass_mixing_interference':float(np.linalg.norm(parts['quartic_mass_mixing_interference'],'fro')/scale),
        'relative_direct_quartics_at_actual_mixing':float(np.linalg.norm(combined-mix,'fro')/scale),
        'relative_mixing_at_nonzero_direct_quartics':float(np.linalg.norm(combined-q0,'fro')/scale),
        'telescoping_residual_relative':residual_norm,
        'relative_terms_are_norms_not_additive':True,
    }


def endpoint(scene: dict) -> dict:
    e = scene.get('eft1_end')
    analyzet3bcmatchingconventions__require(isinstance(e,dict) and e.get('mu_gev') == 1000.0,
            'missing 1 TeV EFT1 endpoint')
    m1,m2=finite_float(e.get('mS1Sq_gev2'),'mS1Sq'),finite_float(e.get('mS2Sq_gev2'),'mS2Sq')
    analyzet3bcmatchingconventions__require(min(m1,m2)>0, 'nonpositive diagonal m²')
    mu=complex_of(e.get('quadratic_mu2_gev2'))
    lam=complex_of(e.get('lambdaT3'))
    analyzet3bcmatchingconventions__require(math.isfinite(abs(mu)) and math.isfinite(abs(lam)), 'nonfinite quadratic/topology scalar')
    extra=e.get('reused_quartics')
    analyzet3bcmatchingconventions__require(isinstance(extra,dict) and all(k in extra for k in DIRECT),
            'direct quartics missing at EFT1 endpoint')
    q={k:complex_of(extra[k]) for k in DIRECT}
    return {'m1':m1,'m2':m2,'mu':mu,'lambdaT3':lam,'quartics':q}


def check_pilot_input(report:dict, case:str, model:str, source:dict, *,
                      require_preview:bool) -> dict:
    analyzet3bcmatchingconventions__require(report.get('format') == REPORT_FORMAT and
            report.get('case') == case and report.get('model') == model,
            'Batch9 model/case/status differs')
    analyzet3bcmatchingconventions__require(report.get('historical_fitted_config_sha256') == digest(source['cfg_path']) and
            report.get('historical_fit_record_sha256') == digest(source['fit_path']) and
            report.get('fitted_yukawas_refitted') is False and
            report.get('historical_outputs_overwritten') is False and
            report.get('nonzero_quadratic_c5_computed') is False and
            report.get('matching_with_full_general_scalar_potential_completed') is False and
            report.get('candidate_basis') == 'Native RGBeta, physical Matchete map uncertified',
            'Batch9 provenance or scope flags changed')
    analyzet3bcmatchingconventions__require(report.get('uv_on') == source['uv_on'] and
            report.get('passes_original_fit_screen') == source['fit_accepted'] and
            math.isclose(float(report.get('chi2_fit')),source['chi2'],rel_tol=1e-10,abs_tol=1e-10),
            'historical fit/UV mode changed')
    scenarios=report.get('scenarios',{})
    analyzet3bcmatchingconventions__require(set(('restricted_zero','general_quartics')).issubset(scenarios),
            'Batch9 required paired scenarios absent')
    for name in ('restricted_zero','general_quartics'):
        analyzet3bcmatchingconventions__require(scenarios[name].get('scenario')==name and
                scenarios[name].get('uv_integrated')==source['uv_on'],
                'Batch9 RG mode/provenance changed')
    for k in ('UV','EFT1'):
        f=beta_path(model,k)
        analyzet3bcmatchingconventions__require(report.get('beta_source_sha256',{}).get(relpath(f))==digest(f),
                'Batch9 beta file changed')
    analyzet3bcmatchingconventions__require(report.get('registry_sha256') == digest(REGISTRY),
            'Batch9 scalar registry changed')
    if require_preview:
        preview=report.get('C5_preview')
        analyzet3bcmatchingconventions__require(isinstance(preview,dict) and
                preview.get('status')=='UncertifiedOneScaleDirectQuarticSensitivity' and
                preview.get('c5_comparison_keeps_mu2_zero_by_projection') is True,
                'Batch9 validation preview unavailable')
    return scenarios


def historical_yukawa_fermion(source: dict) -> tuple[np.ndarray,np.ndarray,np.ndarray]:
    conf=source['cfg']['base_state']['ordinary']
    m=_three_by_three_complex(conf['MF'],'MF')
    masses=np.real(np.diag(m))
    analyzet3bcmatchingconventions__require(np.all(masses>0) and np.max(np.abs(m-np.diag(masses)))<1e-8,
            'historical MF is not positive real diagonal')
    y1=_three_by_three_complex(conf['y1'],'y1')
    y2=_three_by_three_complex(conf['y2'],'y2')
    return masses,y1,y2


def make_matchete_evaluator(model: str, source: dict, coefficient: Path) -> Callable[...,np.ndarray]:
    """Evaluate the SAVED candidate Matchete expression with actual scalar U."""
    import mpmath as mp
    from validation.matching.NativeCoefficients import compile_coefficient
    from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis
    analyzet3bcmatchingconventions__require(coefficient.is_file(), 'missing saved Matchete ordered source: '+str(coefficient))
    compiled=compile_coefficient(coefficient.read_text(encoding='utf-8'))
    masses,y1,y2=historical_yukawa_fermion(source)
    mp.mp.dps=55
    heavy=[mp.mpf(str(x)) for x in masses]
    fy1=[[mp.mpc(str(z.real),str(z.imag)) for z in row] for row in y1]
    fy2=[[mp.mpc(str(z.real),str(z.imag)) for z in row] for row in y2]

    def evaluate(scene:dict, quartics:dict[str,complex], *, sign:int,
                 unmixed:bool)->np.ndarray:
        analyzet3bcmatchingconventions__require(sign in (-1,+1), 'map sign must be +/-1')
        mu=0j if unmixed else complex(scene['mu'])
        basis=MixedDoubletMassBasis.build(model,scene['m1'],scene['m2'],mu)
        analyzet3bcmatchingconventions__require(min(basis.eigenvalues_sq)>0 and not basis.degenerate,
                'nonpositive or degenerate mixed scalar mass²; C5 blocked')
        U=basis.U
        env={f'T3MEU{i+1}{j+1}':mp.mpc(str(U[i,j].real),str(U[i,j].imag))
             for i in range(2) for j in range(2)}
        env.update({'MSX':mp.mpf(str(math.sqrt(basis.eigenvalues_sq[0]))),
                    'MSY':mp.mpf(str(math.sqrt(basis.eigenvalues_sq[1]))),
                    'lambdaT3':mp.mpc(str(scene['lambdaT3'].real),str(scene['lambdaT3'].imag)),
                    'hbar':1/(16*mp.pi**2), 'conj':mp.conj, 'sqrt':mp.sqrt, 'log':mp.log})
        for rgb,mat in DIRECT.items():
            z=sign*complex(quartics[rgb])
            env[mat]=mp.mpc(str(z.real),str(z.imag))
        a=[[mp.mpc(0) for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                for k,MF in enumerate(heavy):
                    local=dict(env,MF=MF,y1a=fy1[i][k],y1b=fy1[j][k],
                                     y2a=fy2[i][k],y2b=fy2[j][k])
                    val=eval(compiled,{'__builtins__':{}},local)
                    analyzet3bcmatchingconventions__require(bool(mp.isfinite(val.real) and mp.isfinite(val.imag)),
                            'nonfinite ordered Matchete coefficient')
                    a[i][j]+=val
        C=np.array([[complex(a[i][j]+a[j][i]) for j in range(3)]
                    for i in range(3)],dtype=complex)
        analyzet3bcmatchingconventions__require(np.isfinite(C.real).all() and np.isfinite(C.imag).all() and
                np.allclose(C,C.T,rtol=1e-10,atol=1e-17),
                'nonfinite/non-symmetric evaluated C5')
        return C
    return evaluate


def matrix_json(a:np.ndarray)->dict:
    z=np.asarray(a,dtype=complex)
    return {'real':z.real.tolist(),'imag':z.imag.tolist()}


def model_output(model: str, report:dict, source:dict, evaluate:Callable,
                 *, mixing_scenario:dict|None = None) -> dict:
    scenarios=report['scenarios']
    zero=endpoint(scenarios['restricted_zero'])
    general=endpoint(scenarios['general_quartics'])
    analyzet3bcmatchingconventions__require(zero['mu']==0j,'restricted mixed quadratic nonzero; baseline decomposition blocked')
    no_q={k:0j for k in DIRECT}
    C00=evaluate(zero,no_q,sign=+1,unmixed=True)
    Cdiag=evaluate(general,no_q,sign=+1,unmixed=True)
    Cmixed=evaluate(general,no_q,sign=+1,unmixed=False)
    mappings={}
    for name,sign in MAPS.items():
        Cq_ref=evaluate(zero,general['quartics'],sign=sign,unmixed=True)
        Cq_unmixed=evaluate(general,general['quartics'],sign=sign,unmixed=True)
        Cjoint=evaluate(general,general['quartics'],sign=sign,unmixed=False)
        effects=decompose_effects(C00,Cdiag,Cmixed,Cq_unmixed,Cjoint)
        masses=np.sort(np.linalg.svd(-(VEV_GEV**2)/2*Cjoint,
                                      compute_uv=False))*1.0e9
        mappings[name]={
            'matchete_equals_rgbeta_times':sign,
            'relative_prior_Batch9_unmixed_projection':relative(C00,Cq_ref),
            'effects':effects,
            'C5_one_scale_candidate_gev_minus1':matrix_json(Cjoint),
            'C5_reference_one_scale_gev_minus1':matrix_json(C00),
            'neutrino_takagi_singular_values_eV_from_one_scale_candidate':masses.tolist(),
            'mass_values_not_refitted_or_physically_certified':True,
        }
    previous=report.get('C5_preview',{}).get('epsilon_C5_frobenius_uncertified')
    if previous is not None:
        analyzet3bcmatchingconventions__require(math.isclose(mappings['identity_prior_preview']['relative_prior_Batch9_unmixed_projection'],
                             float(previous),rel_tol=2e-7,abs_tol=2e-9),
                'Batch9 identity unmixed C5 preview did not reproduce')
    additional=None
    if mixing_scenario is not None:
        mixed=endpoint(mixing_scenario)
        additional={
            'candidate_input_mixing_run_endpoint_mu2_over_min_diagonal_m2':float(abs(mixed['mu'])/min(mixed['m1'],mixed['m2'])),
            'mapping_results':{},
        }
        for name,sign in MAPS.items():
            c=evaluate(mixed,mixed['quartics'],sign=sign,unmixed=False)
            comparison=mappings[name]['C5_one_scale_candidate_gev_minus1']
            cprev=np.asarray(comparison['real'])+1j*np.asarray(comparison['imag'])
            additional['mapping_results'][name]={
                'C5_one_scale_candidate_gev_minus1':matrix_json(c),
                'relative_change_from_quartic_only_endpoint':relative(cprev,c),
            }
    return {
        'model':model, 'historical_fit_chi2':source['chi2'],
        'historical_fit_passes_5p86':source['fit_accepted'],
        'initial_scalar_boundary_scale_gev':1e7 if source['uv_on'] else 1e5,
        'zero_endpoint_mu2_over_min_m2':float(abs(zero['mu'])/min(zero['m1'],zero['m2'])),
        'general_endpoint_mu2_over_min_m2':float(abs(general['mu'])/min(general['m1'],general['m2'])),
        'general_endpoint_mu2_gev2':complex_json(general['mu']),
        'actual_candidate_mixed_mass_matrix_used_in_one_scale_expression':True,
        'quartics_used_in_matchete_C5_only':list(DIRECT),
        'mappings':mappings,
        'explicit_mixing_scenario':additional,
        'physical_mixed_C5_certified':False,
        'sequential_eft1_general_C5_performed':False,
        'yukawas_and_MF_frozen_historical_boundary':True,
    }


def check_output(case: str, run_id: str, *, root:Path = ROOT)->Path:
    analyzet3bcmatchingconventions__require(case in CASES, 'unknown historical case')
    tag=parse_run_id(run_id)
    out=(Path(root)/'output/studies/general_scalar_extended'/case/tag)
    analyzet3bcmatchingconventions__require(out.resolve().is_relative_to((Path(root)/'output/studies/general_scalar_extended').resolve()),
            'output path outside isolated general-scalar tree')
    analyzet3bcmatchingconventions__require(not out.exists(), 'output run already exists (choose a NEW --run-id): '+str(out))
    return out


def pilot_path(case:str, source_run_id:str, model:str, *,root:Path=ROOT)->Path:
    parse_run_id(source_run_id)
    return (Path(root)/'output/studies/general_scalar_extended'/case/source_run_id/
            f'{safe_tag(model)}_paired_pilot.json')


def format_summary(case:str,run_id:str,rows:dict,*,mixed_run:bool)->str:
    lines=['# B/C candidate mass-mixed C5 and matching-convention diagnostic','',
           f'Historical study: `{case}`; new run: `{run_id}`','',
           '**Not a physical or sequential EFT1 C5 prediction.** Uses the saved Matchete one-scale ordered expression with candidate RGBeta scalar endpoint values and historical frozen Yukawas/MF.',
           'Two convention hypotheses: prior identity m=r, and Stage23/26 conditional signed map m=-r for the two direct quartic operators. Neither physically certified.','',
           '| Model | Historical fit passes | abs(mu²)/min(diagonal m²) | Identity joint ΔC5 / C5_0 | Conditional-minus joint ΔC5 / C5_0 | Conditional-minus mixing-only |',
           '|---|---|---:|---:|---:|---:|']
    for model,r in rows.items():
        identity=r['mappings']['identity_prior_preview']['effects']
        signed=r['mappings']['stage23_conditional_minus']['effects']
        lines.append(f"| {model} | {'yes' if r['historical_fit_passes_5p86'] else 'NO'} | "
                     f"{r['general_endpoint_mu2_over_min_m2']:.6g} | "
                     f"{identity['relative_total']:.6g} | {signed['relative_total']:.6g} | "
                     f"{signed['relative_mixing_at_zero_direct_quartics']:.6g} |")
    lines+=['','## Per-model decomposition (all norms divided by ||C5_ref||_F)','',
            '| Model | Sign | Background diagonal | Mixing at q=0 | Direct quartics, unmixed | Quartic×mixing interference | Total |',
            '|---|---|---:|---:|---:|---:|---:|']
    for m,r in rows.items():
        for name,h in r['mappings'].items():
            e=h['effects']
            lines.append(f"| {m} | {name} | {e['relative_background_diagonal']:.6g} | "
                         f"{e['relative_mixing_at_zero_direct_quartics']:.6g} | "
                         f"{e['relative_direct_quartics_unmixed']:.6g} | "
                         f"{e['relative_quartic_mass_mixing_interference']:.6g} | "
                         f"{e['relative_total']:.6g} |")
    if mixed_run:
        lines+=['','## Explicit quadratic-mixing scenario', '',
                'Additional input-mixing run is compared to the same signed/identity quartic-only endpoint; its RG-evolved quartics and masses may also differ.',
                '| Model | Map | abs(mu²)/min(m²) | Relative C5 shift vs quartics-only |',
                '|---|---|---:|---:|']
        for m,r in rows.items():
            s=r['explicit_mixing_scenario'];assert s is not None
            for mode,entry in s['mapping_results'].items():
                lines.append(f"| {m} | {mode} | {s['candidate_input_mixing_run_endpoint_mu2_over_min_diagonal_m2']:.6g} | {entry['relative_change_from_quartic_only_endpoint']:.6g} |")
    lines+=['','## Interpretation boundaries','',
            '- The reference C5 omits radiatively regenerated quartics in the zero-input branch, consistent with the Batch9 fixed-order preview. Their endpoint values remain saved upstream.',
            '- Background term includes diagonal scalar masses and lambdaT3 changes. Yukawas/MF remain at saved historical fitted boundary, not RG endpoints.',
            '- The mixed-mass U and eigenmasses are inserted in an **existing** one-scale Matchete coefficient, not a freshly matched general-potential EFT.',
            '- All four decomposition components add as complex matrices, not as their displayed Frobenius norms.',
            '- 1D signed maps are conditionally source-supported; a physical global Matchete/RGBeta field identification and nonzero mixed threshold matching remain unverified.',
            '- Additional five scalar quartics can affect RG evolution but are not directly inserted into this saved one-scale C5 expression.',
            '- Historical results and preceding Batch9 runs remain untouched.', '']
    return '\n'.join(lines)






if __name__ == "__main__":
    raise SystemExit(main())

