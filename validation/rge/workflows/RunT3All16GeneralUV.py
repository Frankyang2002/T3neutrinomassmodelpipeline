"""Run and check the general T3 one-loop UV stage in RGBeta coordinates."""

from __future__ import annotations


import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from Numerical.running import evaluate_inputform_expression
from Numerical.matching.mass_basis.ScalarMassBasis import quadratic_mass_hessian, quadratic_kind
from Numerical.Pipeline import _encode, _state_values, initial_state
from Numerical.matching.mass_basis.FermionMassBasis import _heavy_mass_basis_data
from Numerical.running import run_uv_segment
from validation.matching.CheckT3All16SignedBaselinePortal import (
    ALL_MODELS, HBAR, MASSES, MU_F, MU_S, read_json, relative, sha,
)
from validation.rge.workflows.RunT3All16CoupledLLSS import indexed_checksum_matches
from validation.matching.workflows.fixed_order_references import BASE_YUKAWA_SCALE, EXTRA_YUKAWA_SCALE, runt3_all16_general_fixed_order_MANIFEST as MANIFEST, PROBE_SEED, runt3_all16_general_fixed_order_ROOT as ROOT

UV_ARCHIVE = Path("output/studies/general_scalar_extended/complete_scalar_symbolic/full16_general_v1")
QUARTIC_REGISTRY = ROOT / "RGE/general/generated/general_rgbeta_quartic_registry.json"
GAUGE = ("gY", "g2", "g3")
DEFAULT_MU_UV = 1e7
MASS_NAME = {
    "none": None, "self_s1": "muT3GeneralS1Sq",
    "self_s2": "muT3GeneralS2Sq", "mixed": "muT3GeneralS1S2",
}


def checked_export(model, directory, registry, manifest):
    tag = model.replace("-", "m").replace("+", "p")
    path = directory/tag/"uv_rgbeta.json"
    status = read_json(path.with_name("status.json"))
    provenance = read_json(path.with_name("provenance.json"))
    if status["model"] != model or provenance["model"] != model:
        raise ValueError(f"{model}: inconsistent UV archive metadata")
    if not indexed_checksum_matches(path, status["sources"]["uv_rgbeta_sha256"]):
        raise ValueError(f"{model}: UV beta export checksum mismatch")
    raw_sources = provenance["source_sha256"]
    if not raw_sources:
        raise ValueError(f"{model}: missing UV beta source checksums")
    for name, expected in raw_sources.items():
        if not indexed_checksum_matches(ROOT/name, expected):
            raise ValueError(f"{model}: archived UV beta source changed: {name}")
    payload = read_json(path)
    betas = payload["report_betas"]
    meta = payload["metadata"]
    extra_q = {entry["name"] for entry in registry["new_rgbeta_symbols"]}
    old_q = {entry["existing_name"] for entry in registry["preexisting_rgbeta_symbols"]}
    named_y = {"self_s1": "y1Conj", "self_s2": "y2Conj"}
    kind = quadratic_kind(manifest, model)
    extra_y = named_y.get(kind)
    bilinear = MASS_NAME[kind]
    checks = (
        payload["status"] == "SuccessCandidateMassBeta",
        meta["GeneralScalarModel"] == model and meta["GeneralScalarStage"] == "UV",
        meta["ReportBetaConvention"] == "16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g",
        set(meta["GeneralScalarNewBetaKeys"]) == extra_q,
        meta["GeneralScalarAdditionalQuartics"] == len(extra_q | old_q) == registry["total_additional_quartics"],
        {key for key in betas if key.startswith("lambdaT3GeneralQ")} == extra_q,
        old_q <= set(betas),
        set(betas) & set(named_y.values()) == ({extra_y} if extra_y else set()),
        meta["QuadraticKind"] == kind and meta["QuadraticMassSymbol"] == bilinear,
        {key for key in betas if key.startswith("muT3General")} == ({bilinear} if bilinear else set()),
        {"mS1Sq", "mS2Sq"} <= set(betas),
        status["stages"]["UV"]["beta_count"] == len(betas),
    )
    if not all(checks):
        raise ValueError(f"{model}: UV beta export disagrees with coupling inventory or convention")
    return payload, {
        "file": path.as_posix(), "sha256": sha(path), "source_sha256": raw_sources,
        "coupling_count": len(betas), "additional_quartics": len(extra_q | old_q),
        "additional_Yukawa": extra_y, "bilinear": bilinear,
    }


def probe_state(model, payload, source, mu_uv):
    rng = np.random.default_rng(PROBE_SEED)
    values = {"MF": np.diag(MASSES)}
    for name in ("y1", "y2", source["additional_Yukawa"]):
        if name is not None:
            size = EXTRA_YUKAWA_SCALE if name.endswith("Conj") else BASE_YUKAWA_SCALE
            values[name] = size*(rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3)))
    found, state = initial_state(payload, mu_uv=mu_uv, mu_f=MU_F, mu_s=MU_S, overrides=_encode(values))
    if model != found or state.representation.majorana_fermion != payload["metadata"]["MajoranaFermion"]:
        raise ValueError(f"{model}: UV representation or fermion type mismatch")
    return state


def dynkin_su2(dimension):
    return Fraction(dimension*(dimension**2-1), 12)


def gauge_coefficients(rep, flavours):
    # Each BSM scalar is complex. A Majorana flavour counts as one
    # two-component fermion, while a vectorlike flavour counts as two.
    bsm_scalars = ((rep.d_s1, Fraction(rep.y_s1)), (rep.d_s2, Fraction(rep.y_s2)))
    scalar_y = sum(Fraction(dim, 3)*y**2 for dim, y in bsm_scalars)
    scalar_weak = sum(dynkin_su2(dim)/3 for dim, _ in bsm_scalars)
    weight = Fraction((2 if rep.majorana_fermion else 4)*flavours, 3)
    return np.array([
        float(Fraction(41, 6) + scalar_y + weight*rep.d_f*Fraction(rep.y_f)**2),
        float(Fraction(-19, 6) + scalar_weak + weight*dynkin_su2(rep.d_f)),
        -7.,
    ])


def gauge_audit(initial, final, payload):
    expected = gauge_coefficients(initial.representation, initial.MF.shape[0])
    a, b = ([getattr(state.sm, name) for name in GAUGE] for state in (initial, final))
    a, b = np.array(a), np.array(b)
    beta_values = np.array([evaluate_inputform_expression(payload["report_betas"][name],
                           dict(zip(GAUGE, a, strict=True))) for name in GAUGE])
    prediction = 1/np.sqrt(a**-2 - 2*HBAR*expected*np.log(final.mu_gev/initial.mu_gev))
    return {
        "beta_coefficients": dict(zip(GAUGE, expected.tolist(), strict=True)),
        "export_vs_Dynkin_indices": relative(beta_values/a**3, expected),
        "endpoint_vs_analytic_gauge_running": relative(b, prediction),
    }


def endpoint_mass_basis(state, extra):
    basis = _heavy_mass_basis_data(state, offdiagonal_atol=1e-12, imaginary_atol=1e-12,
                                   takagi_residual_rtol=1e-10, takagi_residual_atol=1e-12)
    mf = state.MF
    masses = basis.masses_gev
    rotation = basis.rotation
    right = basis.right_rotation
    positive = {"y1": basis.y1, "y2": basis.y2}
    if state.representation.majorana_fermion:
        transformed = rotation.T @ mf @ rotation
        inverse = np.linalg.inv(mf)
        pairs = (("y1", "y2"), ("y1", "y1"), ("y2", "y2"))
    else:
        if right is None:  # Already diagonal and positive.
            right = np.eye(len(masses))
        transformed = rotation.conj().T @ mf @ right
        inverse = np.linalg.inv(mf).T
        pairs = (("y1", "y2"),)
        if extra:
            positive[extra] = state.general_couplings[extra] @ (rotation.conj() if extra == "y1Conj" else right)
            pairs += ((extra, "y2") if extra == "y1Conj" else ("y1", extra),)
    original = {"y1": state.y1, "y2": state.y2, **state.general_couplings}
    error = max(relative(original[a] @ inverse @ original[b].T, (positive[a]/masses) @ positive[b].T)
                for a, b in pairs)
    return {
        "masses_GeV": masses.tolist(),
        "RGBeta_Yukawas_rotated_to_heavy_mass_basis": _encode(positive),
        "check_mass_diagonalisation": relative(transformed, np.diag(masses)),
        "check_tree_flavour_contractions": error,
    }


def run_one(model, initial, payload, source, manifest):
    interval = np.geomspace(initial.mu_gev, MU_F, 9)
    direct = run_uv_segment(initial, payload, MU_F, save_scales_gev=interval, rtol=1e-10, atol=1e-12)
    final = direct.final_state
    middle = run_uv_segment(initial, payload, float(interval[4]), rtol=3e-11, atol=1e-13)
    split = run_uv_segment(middle.final_state, payload, MU_F, rtol=3e-11, atol=1e-13)
    reverse = run_uv_segment(final, payload, initial.mu_gev, rtol=3e-11, atol=1e-13)
    split_error = float(np.max(abs(direct.final_vector - split.final_vector) / np.maximum(1., abs(direct.final_vector))))
    round_trip = float(np.max(abs(direct.initial_vector - reverse.final_vector) / np.maximum(1., abs(direct.initial_vector))))

    gauge = gauge_audit(initial, final, payload)
    heavy = endpoint_mass_basis(final, source["additional_Yukawa"])
    spectra = []
    for index in range(len(interval)):
        point = direct.state_at_index(index)
        quadratic = quadratic_mass_hessian(manifest, model, point.mS1Sq, point.mS2Sq,
                                           point.general_couplings.get(source["bilinear"], 0j))
        eigenvalues = np.array(quadratic["mass_squared_eigenvalues_gev2"])
        if min(eigenvalues) <= 0:
            raise ValueError(f"{model}: nonpositive scalar mass eigenvalue along UV trajectory")
        m_scalar = np.sqrt(eigenvalues)
        m_fermion = np.linalg.svd(point.MF, compute_uv=False)
        if max(m_scalar) >= min(m_fermion):
            raise ValueError(f"{model}: scalar and fermion mass hierarchies overlap along UV trajectory")
        spectra.append({"scale_GeV": point.mu_gev, "scalar_eigenmasses_GeV": m_scalar.tolist(),
                        "fermion_eigenmasses_GeV": np.sort(m_fermion).tolist()})
    checks = {
        "segmented_trajectory": split_error, "reverse_trajectory": round_trip,
        "gauge_beta_field_content": gauge["export_vs_Dynkin_indices"],
        "gauge_integrated": gauge["endpoint_vs_analytic_gauge_running"],
        "heavy_mass_diagonalisation": heavy["check_mass_diagonalisation"],
        "tree_flavour_invariant": heavy["check_tree_flavour_contractions"],
    }
    if max(checks.values()) >= 2e-8:
        raise ValueError(f"{model}: UV trajectory checks failed: {checks}")
    return {
        "checks": checks,
        "source": source,
        "UV_coordinates": "native RGBeta",
        "initial_RGBeta": _state_values(initial),
        "fermion_threshold_RGBeta": _state_values(final),
        "fermion_threshold_mass_basis": heavy,
        "mass_trajectory": spectra,
        "gauge_coefficients": gauge["beta_coefficients"],
        "solver_evaluations": {"direct": direct.nfev, "split": middle.nfev+split.nfev, "reverse": reverse.nfev},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--uv-scale", type=float, default=DEFAULT_MU_UV)
    parser.add_argument("--beta-root", type=Path, default=UV_ARCHIVE)
    parser.add_argument("--model", action="append", choices=ALL_MODELS)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not np.isfinite(args.uv_scale) or args.uv_scale <= MU_F:
        parser.error(f"--uv-scale must be finite and above {MU_F:g} GeV")
    registry, manifest = read_json(QUARTIC_REGISTRY)["models"], read_json(MANIFEST)
    models = tuple(dict.fromkeys(args.model or ALL_MODELS))
    rows = {}
    for model in models:
        try:
            payload, source = checked_export(model, args.beta_root, registry[model], manifest)
            initial = probe_state(model, payload, source, args.uv_scale)
            row = run_one(model, initial, payload, source, manifest)
            rows[model] = {"status": "Passed", **row}
            maximum = max(row["checks"].values())
            print(f"{model}: PASSED; {source['coupling_count']} UV betas; max check {maximum:.3e}", flush=True)
        except (OSError, ValueError, RuntimeError, KeyError) as error:
            rows[model] = {"status": "Failed", "reason": str(error)}
            print(f"{model}: FAILED; {error}", flush=True)
    passed = sum(row["status"] == "Passed" for row in rows.values())
    payload = {
        "requested": len(models), "passed": passed, "failed": len(models)-passed,
        "mu_UV_GeV": args.uv_scale, "mu_F_GeV": MU_F,
        "scope": "Archived one-loop RGBeta UV flow at a complex split-mass probe. The spectra use the archived "
                 "quadratic convention. The endpoint is in RGBeta coordinates. Conversion of the general scalar "
                 "potential to the Matchete threshold convention remains a separate task.",
        "Higgs_quadratic_running_in_export": False,
        "models": rows,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temp = args.output.with_name(args.output.name+".tmp")
    temp.write_text(json.dumps(payload, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    temp.replace(args.output)
    print(f"Report: {args.output}")
    return int(passed != len(models))


if __name__ == "__main__":
    raise SystemExit(main())
