"""Independent validation calculations: bc mass checks.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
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
from Numerical.matching.conditional.GeneralT3SpectrumThresholdAdapter import DEFAULT_MANIFEST
from Numerical.matching.conditional.GeneralT3SpectrumThresholdAdapter import RunningMassSample
from Numerical.matching.conditional.GeneralT3SpectrumThresholdAdapter import scalar_spectrum
from Numerical.matching.conditional.GeneralT3SpectrumThresholdAdapter import ordered_mass_events
from Numerical.matching.conditional.GeneralT3SpectrumThresholdAdapter import find_mass_crossings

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
    p = argparse.ArgumentParser(description='Workstream B: validate LIVE B/C(-1) one-loop 5-real-scalar-mass closure.\n\nThis is a renormalisable mass-sector diagnostic. Dimensionless couplings are\nheld fixed in the optional short RG step; thresholds and physical C5 are NOT\ncomputed. Source is the opt-in RGBeta Wolfram runner, NOT an inferred beta.\n\nFrom the project root:\n  python -X utf8 -m validation.matching.bc_mass_checks VerifyT3BCFullScalarMassClosure     --directory output/audits/workstream_b_bc_full_mass     --output output/audits/workstream_b_bc_full_mass/closure_v1.json\n')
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
ROOT=Path(__file__).resolve().parents[2]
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
    p=argparse.ArgumentParser(description='Read-only audit of existing 16-model candidate scalar RG trajectory reports.\n\nThe report is a numerical threshold-scheduling diagnostic, NOT an EFT runner.\nIt does not use or guess finite matching coefficients or modify source reports.\n\nRun from repo root:\n  python -m validation.matching.bc_mass_checks AuditGeneralT3MassCrossings --all\n  python -m validation.matching.bc_mass_checks AuditGeneralT3MassCrossings --model B_-1\n')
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
    checks = ('VerifyT3BCFullScalarMassClosure', 'AuditGeneralT3MassCrossings')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.matching.bc_mass_checks <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'VerifyT3BCFullScalarMassClosure':
        raise SystemExit(verifyt3bc_full_scalar_mass_closure_main())
    elif check == 'AuditGeneralT3MassCrossings':
        raise SystemExit(audit_generalt3_mass_crossings_main())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
