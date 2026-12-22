"""Validated canonical Wilson/coupling sample handoff and diagnostic result serialization.

The historical Batch34 schema and A(-4) synthetic-only authority gate are
preserved. The solver and all candidate beta functions live in running/.
"""
from __future__ import annotations

from math import log
from typing import Any, Mapping
import numpy as np

from Numerical.running.Wilson import (
    TensorBasis, c5_projection, evolve, gauge_ward_residual, interpolate, _encode,
)
from Numerical.running.WilsonBeta import Couplings, TERMS, _finite

COUPLING_FORMAT = "t3-eft1-seven-term-coupling-samples-v1"
RESULT_FORMAT = "t3-a-m4-full-seven-term-wilson-trajectory-v1"

def _complex_matrix(raw, shape, label):
    if isinstance(raw, Mapping):
        if set(raw) != {"real", "imag"}:
            raise ValueError(f"{label}: complex matrix requires real/imag")
        arr = np.asarray(raw["real"], dtype=float)+1j*np.asarray(raw["imag"], dtype=float)
    else:
        arr = np.asarray(raw, dtype=complex)
    if arr.shape != shape:
        raise ValueError(f"{label} expected {shape}, got {arr.shape}")
    return _finite(arr, label)


def load_coupling_samples(payload: Mapping[str,Any], boundary: Any, *,
                          allow_synthetic: bool = False) -> tuple[np.ndarray, list[Couplings]]:
    """Strict Chat B handoff: independent (running) coupling tensors.

    The static generators live in payload['gauge_generators'] and are never
    interpolated. Samples contain independent y,lambda components and g's.
    Input is deliberately separate from Chat A's canonical C boundary.
    """
    from Numerical.sources.MasterBoundary import _read_yukawa, _read_quartic

    if payload.get("format") != COUPLING_FORMAT or payload.get("model") != boundary.model:
        raise ValueError("Missing Batch34 coupling schema or model mismatch")
    if payload.get("scheme") != "MSbar" or payload.get("basis") != "canonical_left_Weyl_real_scalar":
        raise ValueError("Different renormalization/basis convention")
    if payload.get("n_fermions") != boundary.nf or payload.get("n_real_scalars") != boundary.ns:
        raise ValueError("Couplings do not match Chat A full basis")
    if payload.get("authority") not in ("synthetic", "certified"):
        raise ValueError("Couplings require explicit authority")
    if payload["authority"] == "synthetic" and not allow_synthetic:
        raise ValueError("Synthetic running must be explicitly allowed")
    if payload["authority"] == "certified":
        if boundary.authority != "certified" or payload.get("complete_general_EFT1_RGE_verified") is not True:
            raise ValueError("Certified coupling input missing independent verification")
    sectors = payload.get("gauge_generators")
    if not isinstance(sectors, list):
        raise ValueError("Static gauge_generators list is mandatory")
    static = []
    for sector in sectors:
        pairs = []
        for raw in sector.get("generators", []):
            f = _complex_matrix(raw["fermion"], (boundary.nf,boundary.nf), "fermion generator")
            s = _complex_matrix(raw["scalar"], (boundary.ns,boundary.ns), "scalar generator")
            pairs.append((f, s))
        if not pairs or not isinstance(sector.get("name"), str):
            raise ValueError("Each gauge group requires name and complete generator set")
        static.append((sector["name"], tuple(pairs)))
    if len({name for name,_ in static}) != len(static):
        raise ValueError("Duplicate gauge sectors")
    if payload["authority"] == "certified":
        if boundary.nf != 45 or boundary.ns != 12:
            raise ValueError("Physical A(-4) must use complete 45-Weyl, 12-real-scalar basis")
        if {name for name,_ in static} != {"SU3C", "SU2L", "U1Y"}:
            raise ValueError("Complete quark-containing EFT1 requires SU3C, SU2L, U1Y")
        for name,pairs in static:
            if len(pairs) != {"SU3C":8, "SU2L":3, "U1Y":1}[name]:
                raise ValueError("Wrong generator inventory for " + name)
            for tf,ts in pairs:
                if not np.allclose(ts, -ts.T, rtol=1e-10, atol=1e-10) or not np.allclose(ts.real, 0, atol=1e-10):
                    raise ValueError("Real-scalar gauge generators must be imaginary antisymmetric")
                if name == "SU3C" and np.max(np.abs(ts)) > 1e-10:
                    raise ValueError("A(-4) scalars must be SU(3)C singlets")
        # Check that distinct gauge factors commute. This is a necessary
        # representation test, not a substitute for Chat B's Ward proof.
        for k,(name,pp) in enumerate(static):
            for other,qq in static[k+1:]:
                for t0,s0 in pp:
                    for t1,s1 in qq:
                        if not np.allclose(t0@t1,t1@t0,rtol=1e-10,atol=1e-10) or not np.allclose(s0@s1,s1@s0,rtol=1e-10,atol=1e-10):
                            raise ValueError("Different gauge factors must commute")
    rows = payload.get("samples")
    if not isinstance(rows, list) or len(rows) < 2:
        raise ValueError("Coupling samples must be at least two scales; fixed high-scale freezing forbidden")
    scales, samples = [], []
    for row in rows:
        mu = float(row["mu_gev"])
        if not np.isfinite(mu) or mu <= 0:
            raise ValueError("Invalid coupling sample scale")
        g = row.get("gauge_couplings")
        if not isinstance(g, Mapping) or set(g) != {name for name,_ in static}:
            raise ValueError("Gauge couplings must list every static group")
        sectors_at_mu = []
        for name, pairs in static:
            value = float(g[name])
            if not np.isfinite(value) or value < 0:
                raise ValueError("Gauge coupling must be finite/nonnegative")
            sectors_at_mu.append((value, pairs))
        y = _read_yukawa(row["yukawa_components"], boundary.nf, boundary.ns)
        lam = _read_quartic(row["quartic_components"], boundary.ns)
        scales.append(mu)
        samples.append(Couplings(y, lam, tuple(sectors_at_mu)))
    scales = np.asarray(scales)
    if np.any(np.diff(scales) <= 0):
        raise ValueError("Coupling samples must be strictly ascending")
    if scales[0] > boundary.mu_s or scales[-1] < boundary.mu_f:
        raise ValueError("Running-coupling interval does not cover both thresholds")
    if payload.get("couplings_scale_dependent") is not True:
        raise ValueError("Running samples must explicitly declare scale dependence")
    return scales, samples


def run_contracts(boundary_payload: Mapping[str, Any], coupling_payload: Mapping[str,Any], *,
                  allow_synthetic: bool = False, **kwargs) -> dict:
    """Chat A boundary + Chat B trajectory contract, fail-closed on provenance.

    Existing certified-master-Weyl boundary parser supplies the independent
    Matchete-to-Weyl normalization preflight; this module does not redo it.
    """
    from Numerical.sources.MasterBoundary import load_boundary
    context = load_boundary(boundary_payload, allow_synthetic=allow_synthetic)
    decompose = bool(kwargs.pop("source_decomposition", False))
    beta_mode = kwargs.get("beta_mode", "source_v1_unstarred")
    if context.authority == "certified" or coupling_payload.get("authority") == "certified":
        raise ValueError("Physical A(-4) input is blocked: crossed term loop convention "
                         "is not independently certified; use synthetic diagnostics only")
    if context.model != "A_-4":
        raise ValueError("This Batch34 runner is A(-4)-scoped")
    basis = TensorBasis(context.nf, context.ns, context.leptons, context.higgs)
    # The canonical boundary (Chat A) and the full coupling basis (Chat B)
    # must refer to EXACTLY the same fields. A certified 45-Weyl handoff
    # must never silently replace 39 quark/charge-conjugate coordinates with 0.
    fermion_blocks = coupling_payload.get("fermion_field_blocks")
    scalar_blocks = coupling_payload.get("scalar_field_blocks")
    if fermion_blocks is not None:
        seen, names = [], set()
        for entry in fermion_blocks:
            if entry.get("name") in names or not entry.get("name"):
                raise ValueError("Duplicated or empty fermion block name")
            names.add(entry["name"])
            seen.extend(entry.get("indices",[]))
        if sorted(seen) != list(range(1,context.nf+1)):
            raise ValueError("Fermion block map must cover ALL Weyl components once")
    if scalar_blocks is not None and scalar_blocks != boundary_payload.get("scalar_field_blocks"):
        raise ValueError("Chat B scalar index map must match Chat A exactly")
    if coupling_payload.get("authority") == "certified":
        if fermion_blocks is None or scalar_blocks is None:
            raise ValueError("Certified Chat B handoff requires complete fermion/scalar index maps")
    c0 = sum((a for _,a in context.operators), np.zeros((context.nf,context.nf,context.ns,context.ns), complex))
    mu, samples = load_coupling_samples(coupling_payload, context, allow_synthetic=allow_synthetic)
    result = evolve(basis, c0, context.mu_f, context.mu_s, mu, samples, **kwargs)
    result["authority"] = "certified_inputs_unvalidated_physics" if (
        context.authority == "certified" and coupling_payload["authority"] == "certified") else "synthetic"
    result["source_ids"] = [name for name,_ in context.operators]
    result["published_formula_reference"] = (
        "Fonseca-Olgoso-Santiago JHEP07(2026)094 Eq.(22), six non-crossed terms"
        if result["beta_mode"] == "fonseca_eq22_six_term"
        else "arXiv:2512.16890v1 Eq.(4.85), crossed-term convention unresolved")
    result["unverified_loop_convention_blocker"] = True
    result["fermion_field_blocks"] = fermion_blocks or []
    result["scalar_field_blocks"] = boundary_payload.get("scalar_field_blocks",[])
    result["input_certificates"] = dict(context.certificates)
    result["coupling_source_verified"] = bool(coupling_payload.get("complete_general_EFT1_RGE_verified"))
    # This is a direct executable-source comparison with the unmodified
    # validation.rge.FixedOrderWilsonReference.calculate_master_beta, not a claim that its crossed
    # permutation convention is physically correct.
    from copy import copy
    from validation.rge.FixedOrderWilsonReference import calculate_master_beta
    old_context = copy(context)
    at_mf = interpolate(samples,np.log(mu), log(context.mu_f))
    old_context.yukawa, old_context.quartic, old_context.gauge = (
        at_mf.yukawa, at_mf.quartic, at_mf.gauge)
    upstream = calculate_master_beta(old_context,c0)
    calculated = result["beta_initial"]
    if context.authority == "certified":
        checks = {"at_MF":{},"at_MS":{}}
        for target,beta_c,point in (("at_MF",c0,at_mf),("at_MS",result["final"],samples[0])):
            for sector_idx,(g,pairs) in enumerate(point.gauge):
                for index,(tf,theta) in enumerate(pairs):
                    value=gauge_ward_residual(beta_c,tf,theta)
                    checks[target][f"sector{sector_idx}_generator{index}"]=value
                    if value > 2e-7:
                        raise ValueError("Certified Wilson tensor fails gauge Ward closure")
        result["gauge_ward_residuals"] = checks
    result["upstream_reference"] = {
        name: {"max_abs_full_tensor_difference":float(np.max(np.abs(calculated[name]-upstream[name]))),
               "direct_LLHH_projection_upstream":_encode(c5_projection(upstream[name],basis)),
               "direct_LLHH_projection_selected_variant":_encode(c5_projection(calculated[name],basis))}
        for name in TERMS}
    if decompose:
        source_runs = []
        for name,source in context.operators:
            channel = evolve(basis,source,context.mu_f,context.mu_s,mu,samples,
                             **{**kwargs,"points":2})
            source_runs.append((name,channel))
        assembled = sum((run["final"] for _,run in source_runs),np.zeros_like(c0))
        residual = float(np.linalg.norm(assembled-result["final"])/
                         max(np.linalg.norm(result["final"]),1e-300))
        if residual > 10*max(kwargs.get("rtol",1e-8),1e-11):
            raise RuntimeError("Independent source-channel ODEs fail real-linearity check")
        result["source_runs"] = source_runs
        result["source_recomposition_residual"] = residual
    return result


def save_results(result: dict, output_npz: str, summary_json: str) -> None:
    """Persist complete independent coordinates, all seven endpoint beta tensors."""
    import json
    from pathlib import Path
    p, s = Path(output_npz), Path(summary_json)
    if p.exists() or s.exists():
        raise FileExistsError("Refusing to overwrite Batch34 result")
    p.parent.mkdir(parents=True, exist_ok=True)
    s.parent.mkdir(parents=True, exist_ok=True)
    source_arrays = {f"source_{k:03d}_full_C_at_MS_gev_inv":run["final"]
                     for k,(_,run) in enumerate(result.get("source_runs",[]))}
    np.savez_compressed(p, coordinates_1based=result["coordinates"],
        mu_gev=result["scales_gev"],
        complete_symmetric_C_trajectory_gev_inv=result["trajectory"],
        full_C_at_MF_gev_inv=result["initial"], full_C_at_MS_gev_inv=result["final"],
        generated_zero_boundary_indices=result["generated_indices"],
        generated_zero_boundary_coordinates_1based=result["coordinates"][result["generated_indices"]],
        fixed_order_full_C_at_MS=result["fixed_order_full"],
        **{f"beta_{key}_at_MF_16pi2":result["beta_initial"][key] for key in TERMS},
        **{f"beta_{key}_at_MS_16pi2":result["beta_final"][key] for key in TERMS},
        **source_arrays)
    basis = result["basis"]
    order = result["generated_sorted"]
    zz = result["trajectory"][-1]
    report = {
        "format": RESULT_FORMAT,
        "beta_mode": result["beta_mode"],
        "beta_physics_certified": False,
        "anti_linear_term_names": result["anti_linear_term_names"],
        "source_equation_conflict_unresolved": True,
        "status": "SyntheticNumericalClosure_NotPhysicalC5" if result.get("authority") == "synthetic"
                  else "ConditionalVerifiedInputNumericalTransport_RequiresScalarMatching",
        "model": "A_-4", "authority": result.get("authority", "synthetic"),
        "source_ids": result.get("source_ids", []),
        "scheme": "MSbar", "RGE": "16pi2*dC/dlnmu=sum(seven beta terms)",
        "normalization": "L5=C_ijab psi_i psi_j phi_a phi_b + hc; V4=lambda_abcd phi_a phi_b phi_c phi_d/4!",
        "basis": {"n_fermions":basis.nf, "n_real_scalars":basis.ns,
            "lepton_components_1based":(np.asarray(basis.leptons)+1).tolist(),
            "higgs_real_components_1based":(np.asarray(basis.higgs)+1).tolist(),
            "independent_symmetric_coordinates":basis.independent_size,
            "fermion_symmetry":"i<->j", "scalar_symmetry":"a<->b",
            "coordinate_order":"np.triu_indices fermions, then np.triu_indices scalars",
            "fermion_field_blocks":result.get("fermion_field_blocks",[]),
            "scalar_field_blocks":result.get("scalar_field_blocks",[])},
        "mu_F_gev":result["mu_F_gev"], "mu_S_gev":result["mu_S_gev"],
        "input_certificates":result.get("input_certificates",{}),
        "coupling_source_verified":result.get("coupling_source_verified",False),
        "upstream_fixed_order_term_comparison":result.get("upstream_reference",{}),
        "upstream_fixed_order_reference_module":"validation.rge.FixedOrderWilsonReference.calculate_master_beta",
        "upstream_crossed_term_is_two_exchange": True,
        "source_v1_four_exchange_is_not_gauge_covariant": True,
        "candidate_crossed_Cstar_is_not_loop_certified": True,
        "source_decomposition": [{"source_id":name,
            "initial_norm":float(np.linalg.norm(run["initial"])),
            "final_norm":float(np.linalg.norm(run["final"])),
            "induced_LLHH_at_MS":_encode(c5_projection(run["final"],basis)),
            "seven_beta_projections_at_MS":{
                term:_encode(c5_projection(run["beta_final"][term],basis)) for term in TERMS}}
            for name,run in result.get("source_runs",[])],
        "source_recomposition_residual":result.get("source_recomposition_residual"),
        "input_couplings_interpolated_in":"ln(mu)",
        "sample_scales_gev":result["scales_gev"].tolist(),
        "all_seven_terms":list(TERMS),
        "per_sample_beta_projected_16pi2_and_induced_LLHH":result["projections"],
        "per_sample_full_beta_frobenius_norms":result["norms"],
        "per_sample_total_beta_symmetry_residual":result["symmetry_residuals"],
        "gauge_ward_residuals_when_certified":result.get("gauge_ward_residuals",{}),
        "at_MS_induced_LLHH_not_matched_SMEFT_C5":_encode(c5_projection(result["final"],basis)),
        "at_MF_induced_LLHH":_encode(c5_projection(result["initial"],basis)),
        "initial_nonzero_independent_coordinates":result["initial_support_count"],
        "generated_initially_zero_coordinate_count":len(result["generated_indices"]),
        "generated_threshold_gev_inv":result["generated_threshold"],
        "largest_generated": [{"indices_1based":result["coordinates"][i].tolist(),
                                "coefficient_gev_inv": {"real":float(zz[i].real), "imag":float(zz[i].imag)}}
                               for i in order[:30]],
        "anti_linear_per_term_beta_norm_at_MF":{
            key:float(np.linalg.norm(result["beta_initial"][key]))
            for key in result["anti_linear_term_names"]},
        "anti_linear_per_term_beta_norm_at_MS":{
            key:float(np.linalg.norm(result["beta_final"][key]))
            for key in result["anti_linear_term_names"]},
        "conjugate_term_beta_norm_at_MF":float(np.linalg.norm(result["beta_initial"][TERMS[4]])),
        "conjugate_term_beta_norm_at_MS":float(np.linalg.norm(result["beta_final"][TERMS[4]])),
        "fixed_order_full_relative_difference":result["fixed_order_difference_relative"],
        "solver":result["solver"],
        "raw_arrays_npz":p.name,
        "physical_C5_certified":False,
        "hard_scalar_threshold_matching_performed":False,
        "note":"The LLHH projection in EFT1 is not the complete matched SMEFT Wilson coefficient."
    }
    s.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
