"""Join the A(-4) RGBeta UV flow to the signed Matchete threshold benchmark."""

from __future__ import annotations


import argparse
from collections import defaultdict
from dataclasses import replace
import json
from pathlib import Path
import re

import numpy as np
from scipy.integrate import solve_ivp

from Numerical.running import evaluate_inputform_expression
from Numerical.State import pack_uv_state, unpack_uv_state
from research.parallel_t3.background.general_batch1_api import decode_native, encode_native
from research.parallel_t3.complete.a4_direct_hard_soft import (
    fixed_order_same_point, native_cg_identity, portal_coordinate_map, scalar_potential_dictionary,
    split_matchete_sum,
)
from research.parallel_t3.complete.two_model_scalar_coordinate_batch16 import transform_tensor
from research.running import Aminus4EFT1Couplings as eft
from research.running.All16ConditionalFullWilsonTrial import original_scalar_generators
from research.running.BCScalarEFTBackground import beta, gauge_tensors, symmetric_slots
from research.running.T3A4NativeWilsonBridge import native_fermion_mass_basis, spherical_cg
from Numerical.running import _rhs_factory
from validation.matching.CheckT3All16SignedBaselinePortal import HBAR, MU_F, TOL, insist, quartic_tensor, read_json, relative, sha
from validation.matching.CheckT3BCMajoranaScalarKineticBasis import trace_gram
from research.matching.aminus4.RunT3A4DirectHardSoft import A4, SPINOR_ACTION
from research.running.workflows.RunT3All16CoupledLLSS import SM_NAMES, indexed_checksum_matches
from research.orchestration.benchmarks.RunT3All16GeneralEndToEnd import (
    BASELINE_DIR, BC_REUSE_DIR, ENDPOINT_FORMAT, GENERAL_DIR, NATIVE_BASIS,
    assemble_native_endpoint, evolve_matched, four_yukawa_boundary, source_for_model,
)
from research.orchestration.benchmarks.RunT3All16GeneralUV import (
    DEFAULT_MU_UV, GAUGE, MANIFEST, QUARTIC_REGISTRY, ROOT, UV_ARCHIVE, checked_export,
    gauge_audit, gauge_coefficients, probe_state,
)
from research.matching.T3FermionScalarThreshold import cubic_blocks, mass_basis

MODEL = "A_-4"
CG_PATH = ROOT/"output/parallel_t3/a4_live_native/uv_cg_registry.json"
SOURCE_TOL = 1e-10


def signed_scalar_map(f_source, seed, rotation):
    """Reconstruct the native scalar action from signed real and complex directions."""
    dictionary = scalar_potential_dictionary(f_source, seed)
    groups = defaultdict(list)
    for row in seed["ScalarQuarticTerms"]:
        name, = re.findall(r"Coupling\[([^,]+),", row["TermInputForm"])
        groups[name].append(row)
    # Matchete's scalar-quartic seed omits the singlet self product when
    # the two squared fields are stored as powers in the contracted tree.
    term, = (s.removeprefix("+ ") for s in split_matchete_sum(f_source) if "Coupling[lambdaS1Inv1," in s)
    field = r"Field\[NewScalar1, Scalar, \{\}, \{\}\]"
    term, count = re.subn(r"(Bar\["+field+r"\]|"+field+r")\^2", r"\1*\1", term)
    insist(count == 2, "Unexpected singlet self-quartic syntax")
    groups["lambdaS1Inv1"] = [{"TermInputForm": term}]
    columns = {}
    blocks = []
    for row in dictionary["real_sector_maps"].values():
        names = row["native_names"]
        columns.update({name: quartic_tensor(seed, groups[name], 1, 3, name, 1.) for name in names})
        blocks.append((row["reference_names"], names, np.asarray(row["reference_to_native_coefficients"])))
    portal = [quartic_tensor(seed, groups["lambdaT3"], 1, 3, "lambdaT3", z) for z in (1., 1j)]
    native = original_scalar_generators(MODEL)
    reference = eft.gauge_generators()
    gauge_error = max(relative(rotation.T@t@rotation, ref) for group in ("SU2", "U1")
                      for t, ref in zip(native[group], reference[group]["scalar"], strict=True))
    insist(dictionary["real_quartic_rank"] == 8 and gauge_error < TOL, "Incomplete A(-4) scalar map")
    return blocks, columns, portal, dictionary, gauge_error


def higgs_mass_terms(sm, quartics, mh2, m1_sq, m2_sq, dimensions=(1, 3)):
    """One-loop numerators involving the omitted Higgs quadratic coordinate."""
    trace_y = sum(w*np.vdot(sm[name], sm[name]).real for name, w in (("ye", 1), ("yd", 3), ("yu", 3)))
    lam1, lam2 = quartics["lambdaH1"], quartics["lambdaH2"]
    d_h = ((6*sm["lambdaH"] + 2*trace_y - 4.5*sm["g2"]**2 - 1.5*sm["gY"]**2)*mh2
           + 2*dimensions[0]*lam1*m1_sq + 2*dimensions[1]*lam2*m2_sq)
    return np.array([d_h, 4*lam1*mh2, 4*lam2*mh2])


def augment_uv(initial, payload, higgs_uv, *, rtol, neutral_higgs_portal=None, quartic_rhs=None, scalar_rhs=None):
    """Evolve RGBeta couplings with the selected real-field scalar contributions."""
    vector, layout = pack_uv_state(initial)
    component_slots = {}
    if quartic_rhs is not None or scalar_rhs is not None:
        component_slots.update((slot.name, slot) for slot in layout.blocks if slot.name.startswith("lambda"))
    if scalar_rhs is not None:
        component_slots.update((slot.name, slot) for slot in layout.blocks
                               if slot.name in ("mS1Sq", "mS2Sq") or slot.name.startswith("muT3General"))
    if component_slots:
        payload = {**payload, "report_betas": {name: "0" if name in component_slots else expr
                                               for name, expr in payload["report_betas"].items()}}
    original_rhs = _rhs_factory(payload, layout)
    dimensions = (initial.representation.d_s1, initial.representation.d_s2)
    m1, m2, h1, h2 = (layout.block(name).start for name in ("mS1Sq", "mS2Sq", "lambdaH1", "lambdaH2"))
    sm_slots = {name: layout.block(name).start for name in ("gY", "g2", "lambdaH")}
    y_slices = {name: slice(layout.block(name).start, layout.block(name).stop) for name in ("ye", "yd", "yu")}
    if neutral_higgs_portal is not None:
        portal, bilinear, dimension = neutral_higgs_portal
        portal_slot, bilinear_slot = (layout.block(name).start for name in (portal, bilinear))
        portal_slice, bilinear_slice = slice(portal_slot, portal_slot+2), slice(bilinear_slot, bilinear_slot+2)

    def rhs(t, full):
        base = original_rhs(t, full[:-1])
        if component_slots:
            state = unpack_uv_state(full[:-1], layout, mu_gev=float(np.exp(t)))
            if scalar_rhs is not None:
                dh, derivatives = scalar_rhs(state, full[-1])
            else:
                derivatives = quartic_rhs(state)
            insist(derivatives.keys() == component_slots.keys(), "Component beta functions and UV state disagree")
            for name, slot in component_slots.items():
                value = derivatives[name]
                base[slot.start] = HBAR*value.real
                if slot.kind == "complex_scalar":
                    base[slot.start+1] = HBAR*value.imag
            if scalar_rhs is not None:
                return np.r_[base, HBAR*dh]
        # The layout packs Re and Im consecutively. Its real slice norm
        # is exactly Tr(Y Y†), independent of the flavour frame.
        sm = {name: full[loc] for name, loc in sm_slots.items()}
        sm.update({name: full[loc] for name, loc in y_slices.items()})
        d_h, d1, d2 = HBAR*higgs_mass_terms(sm, {"lambdaH1": full[h1], "lambdaH2": full[h2]},
                                            full[-1], full[m1], full[m2], dimensions)
        base[m1] += d1
        base[m2] += d2
        if neutral_higgs_portal is not None:
            # Both fields use the same invariant S†S†. Its real Hessian
            # contracts to 8*dimension*Re(lambda*conj(mu)).
            d_h += HBAR*8*dimension*np.dot(full[portal_slice], full[bilinear_slice])
            base[bilinear_slice] += HBAR*4*full[-1]*full[portal_slice]
        return np.r_[base, d_h]

    out = solve_ivp(rhs, (np.log(initial.mu_gev), np.log(MU_F)), np.r_[vector, higgs_uv],
                    rtol=rtol, atol=rtol*1e-2, method="DOP853")
    insist(out.success and np.isfinite(out.y).all(), f"UV evolution failed: {out.message}")
    return unpack_uv_state(out.y[:-1, -1], layout, mu_gev=MU_F), float(out.y[-1, -1]), out.nfev


def reference_values(state):
    return {name: getattr(state.sm if name in SM_NAMES else state, name) for name in eft.BETA_NAMES}


def native_point(state, mh2, rotation, portal_factor, yukawa_factors, scalar_map, uv_betas, eft_betas):
    values = reference_values(state)
    fermions, _ = native_fermion_mass_basis(encode_native({"MF": state.MF, "y1": state.y1, "y2": state.y2}))
    yukawas = {"y1": fermions.y1/yukawa_factors[0], "y2": fermions.y2/yukawa_factors[1]}
    sm = {name: values[name] for name in SM_NAMES}
    q = transform_tensor(eft.quartic_tensor(values), rotation.T)
    mass = np.diag([mh2]*4 + [state.mS1Sq]*2 + [state.mS2Sq]*6)
    blocks, columns, portal, _, _ = scalar_map
    native_lam = state.lambdaT3/portal_factor
    reconstructed = native_lam.real*portal[0] + native_lam.imag*portal[1]
    for rgb_names, mat_names, rgb_to_mat in blocks:
        coefficients = rgb_to_mat @ np.asarray([values[name] for name in rgb_names])
        for name, coefficient in zip(mat_names, coefficients, strict=True):
            reconstructed += coefficient*columns[name]
    _, dm_eft, dq_eft = beta(sm, mass, q, gauge_tensors(MODEL))
    native_dq = {}
    for name in eft.SCALAR_COUPLINGS:
        native_dq[name] = np.asarray(evaluate_inputform_expression(eft_betas[name], values)).item()
    dq_reference = transform_tensor(eft.quartic_tensor({**values, **native_dq}), rotation.T)

    # In the UV only S1 and S2 have Yukawa vertices with F. The heavy
    # contribution to the scalar mass numerator is {Z_s,m²}-4 Tr_Y(M_F²).
    block = mass_basis(MODEL, cubic_blocks(ROOT, MODEL, yukawas)[0], fermions.masses_gev)[0]
    z = trace_gram(block, np.ones_like(fermions.masses_gev))
    z_m2 = trace_gram(block, fermions.masses_gev**2)
    light_mass = mass[4:, 4:]
    dm_uv = dm_eft.copy()
    dm_uv[4:, 4:] += z@light_mass + light_mass@z - 4*z_m2
    uv_env = {**values, "MF": state.MF, "y1": state.y1, "y2": state.y2}
    d_h, d1, d2 = higgs_mass_terms(sm, values, mh2, state.mS1Sq, state.mS2Sq)
    d_m = np.array([complex(evaluate_inputform_expression(uv_betas[name], uv_env))
                    for name in ("mS1Sq", "mS2Sq")])
    predicted_uv = np.diag([d_h]*4 + [d_m[0]+d1]*2 + [d_m[1]+d2]*6)
    checks = {
        "signed_scalar_potential_reconstruction": relative(q, reconstructed),
        "RGBeta_EFT1_quartic_beta_vs_native_component_RHS": relative(dq_eft, dq_reference),
        "augmented_UV_scalar_mass_beta_vs_native_component_RHS": relative(dm_uv, predicted_uv),
    }
    insist(max(checks.values()) < SOURCE_TOL, f"A(-4) native endpoint checks failed: {checks}")
    _, q_idx, _, _ = symmetric_slots(len(q))
    point = {
        "scalar_basis": NATIVE_BASIS, "fermion_basis": "PositiveDiagonal",
        "mu_F_GeV": state.mu_gev, "fermion_masses_GeV": fermions.masses_gev.tolist(),
        "yukawas": encode_native(yukawas), "sm": encode_native(sm),
        "heavy_scalar_mass_squared_GeV2": light_mass.tolist(),
        "higgs_mass_squared_GeV2": mh2, "quartic_tensor_symmetric_entries": q[q_idx].tolist(),
    }
    return point, checks


def checked_beta_pair(model, beta_root):
    registry = read_json(QUARTIC_REGISTRY)["models"][model]
    manifest = read_json(MANIFEST)
    uv, source = checked_export(model, beta_root, registry, manifest)
    path = Path(source["file"]).with_name("eft1_rgbeta.json")
    status = read_json(path.with_name("status.json"))
    insist(indexed_checksum_matches(path, status["sources"]["eft1_rgbeta_sha256"]), f"{model} EFT1 export checksum changed")
    eft_report = read_json(path)
    metadata = eft_report["metadata"]
    insist(metadata["GeneralScalarModel"] == model and metadata["GeneralScalarStage"] == "EFT1"
           and metadata["ReportBetaConvention"] == uv["metadata"]["ReportBetaConvention"],
           f"{model} EFT1 export metadata disagrees with UV")
    return uv, eft_report["report_betas"], source, path


def solve_uv_probe(initial, uv, args, *, neutral_higgs_portal=None, quartic_rhs=None, scalar_rhs=None):
    # Preserve the reference g_i at the fermion scale. In particular the
    # threshold benchmark's g3=1.06 must not be applied directly at 10^7 GeV.
    gauge_at_f = {name: getattr(initial.sm, name) for name in GAUGE}
    squared_inverse = (np.array(list(gauge_at_f.values()))**-2
                       - 2*HBAR*gauge_coefficients(initial.representation, 3)*np.log(args.uv_scale/MU_F))
    insist(min(squared_inverse) > 0, "The requested UV gauge benchmark crosses a one-loop pole")
    gauge_at_uv = dict(zip(GAUGE, 1/np.sqrt(squared_inverse), strict=True))
    initial = replace(initial, sm=replace(initial.sm, **gauge_at_uv),
                      y1=initial.y1*args.yukawa_factor, y2=initial.y2*args.yukawa_factor)
    options = {"neutral_higgs_portal": neutral_higgs_portal, "quartic_rhs": quartic_rhs, "scalar_rhs": scalar_rhs}
    final, mh2, nfev = augment_uv(initial, uv, args.higgs_mass_squared_uv, rtol=1e-10, **options)
    tight, tight_h, n_tight = augment_uv(initial, uv, args.higgs_mass_squared_uv, rtol=3e-12, **options)
    values = np.r_[pack_uv_state(final)[0], mh2]
    refined = np.r_[pack_uv_state(tight)[0], tight_h]
    convergence = float(np.max(abs(refined-values)/np.maximum(1., abs(values))))
    insist(convergence < 2e-8, "Augmented UV solve did not converge")
    gauge = gauge_audit(initial, final, uv)
    gauge["endpoint_vs_requested_gauges"] = relative(np.array([getattr(final.sm, name) for name in GAUGE]),
                                                    np.array(list(gauge_at_f.values())))
    insist(gauge["endpoint_vs_analytic_gauge_running"] < 2e-8 and gauge["export_vs_Dynkin_indices"] < TOL,
           "Augmented UV gauge trajectory failed")
    insist(gauge["endpoint_vs_requested_gauges"] < 2e-8, "Augmented UV boundary gauge target was missed")
    return initial, final, mh2, {
        "UV_yukawa_factor": args.yukawa_factor, "UV_solver_evaluations": [nfev, n_tight],
        "UV_gauge_input": gauge_at_uv, "target_gauge_at_muF": gauge_at_f,
        "UV_checks": {"solver_convergence": convergence, "gauge": gauge},
    }


def coordinates():
    paths = {
        "tree": A4/"A_EFT1_tree_contracted.txt",
        "wilson_seed": A4/"data/eft1_after_F_wilson_seed.json",
        "scalar_seed": A4/"data/eft1_after_F_scalar_quartic_seed.json",
        "UV_CG_registry": CG_PATH, "spinor_action": SPINOR_ACTION,
    }
    tree = read_json(paths["wilson_seed"])
    seed = read_json(paths["scalar_seed"])
    cgs = read_json(CG_PATH)
    cg, portal = portal_coordinate_map(tree, seed)
    rotation = np.eye(12)
    rotation[6:, 6:] = cg.real_s2_cartesian_from_spherical
    scalar_map = signed_scalar_map(paths["tree"].read_text(encoding="utf-8-sig"), seed, rotation)
    components, _ = native_cg_identity(cgs, tree)
    y1_cg, y2_cg = (components[name] for name in ("G1", "G2"))
    epsilon = np.array([[0., 1.], [-1., 0.]])
    ref_y2 = np.einsum("ih,ijc->jhc", epsilon, spherical_cg())
    y2_factor = np.linalg.norm(y2_cg)/np.linalg.norm(ref_y2)
    y2_rotated = np.einsum("ijc,cs->ijs", y2_cg.conj(), cg.cartesian_from_spherical.conj())
    vertex_error = max(relative(y1_cg.conj(), epsilon), relative(y2_rotated, y2_factor*ref_y2))
    insist(vertex_error < TOL, "A(-4) signed Yukawa basis failed")
    portal_factor = portal["lambda_reference_over_lambda_native"]
    checks = {"scalar_gauge_intertwiner": scalar_map[-1], "Yukawa_vertex": vertex_error,
              "native_scalar_dictionary": scalar_map[-2], "topology_portal": portal}
    return (rotation, portal_factor, (1., y2_factor), scalar_map), (tree, seed, cgs), paths, checks


def signed_uv_channel(state, mu_s, tree, seed, cgs):
    rgbeta_values = encode_native({**reference_values(state), "MF": state.MF, "y1": state.y1, "y2": state.y2})
    direct = fixed_order_same_point(
        {"model": MODEL, "scale_GeV": MU_F, "all_heavy_fermions_to_integrate_out_together": True,
         "native_uv_rgbeta_couplings_at_muF": rgbeta_values},
        {"model": MODEL, "scale_GeV": mu_s, "both_heavy_scalar_multiplets_to_integrate_out_together": True},
        tree, seed, cgs, read_json(SPINOR_ACTION), rgbeta_inputs=True)
    return (decode_native(direct["signed_symmetric_coefficients_GeVinv"]["direct_UV_leading_power"]),
            direct["hierarchy_sweep"][0]["exact_UV_relative_residual"])


def strict_c5(result):
    matrix = result["strict_C5_at_muS_GeVinv"]
    return np.asarray(matrix["real"]) + 1j*np.asarray(matrix["imag"])


def run(args):
    uv, eft_betas, source, path = checked_beta_pair(MODEL, args.beta_root)
    insist(set(eft_betas) == eft.BETA_NAMES, "Incomplete A(-4) EFT1 beta inventory")
    initial = probe_state(MODEL, uv, source, args.uv_scale)
    initial, final, mh2, evolution = solve_uv_probe(initial, uv, args)
    scalar_maps, inputs, paths, checks = coordinates()
    maps = (*scalar_maps, uv["report_betas"], eft_betas)
    _, initial_checks = native_point(initial, args.higgs_mass_squared_uv, *maps)
    point, final_checks = native_point(final, mh2, *maps)
    evolution["UV_checks"].update(initial_component_checks=initial_checks, muF_component_checks=final_checks)

    boundary, matching = assemble_native_endpoint(MODEL, point)
    indexed = source_for_model(MODEL, args.baseline_indexed_dir, GENERAL_DIR, (BC_REUSE_DIR,))
    four, native = four_yukawa_boundary(MODEL, indexed, boundary)
    run_result = evolve_matched(MODEL, boundary, four, args.low_scale)
    native_c5, power_error = signed_uv_channel(final, run_result["mu_S_GeV"], *inputs)
    strict_error = relative(native_c5, strict_c5(run_result))
    insist(strict_error < SOURCE_TOL, "Joined A(-4) result differs from signed UV component channel")
    return {
        "input_endpoint_format": ENDPOINT_FORMAT,
        "model": MODEL, "status": "Passed", "mu_UV_GeV": args.uv_scale, "mu_F_GeV": MU_F,
        "higgs_mass_squared_UV_GeV2": args.higgs_mass_squared_uv,
        "higgs_mass_squared_muF_GeV2": mh2,
        **evolution,
        "UV_beta_source": source, "source_sha256": {name: sha(p) for name, p in {**paths, "EFT1_RGBeta": path}.items()},
        "coordinate_checks": checks,
        "strict_vs_signed_UV_channel": strict_error,
        "exact_UV_power_correction_relative": power_error,
        "models": {MODEL: {"status": "Passed", "input_endpoint": point, **run_result,
                           "quartic_and_gauge_matching": matching, "indexed_LLSS": native}},
        "scope": "A(-4) in the declared signed RGBeta/Matchete reference and Weyl frame with explicit UV Higgs "
                 "mass, finite heavy-fermion and scalar thresholds, and SMEFT running. The high-scale inputs are "
                 "a benchmark. The independent strict check is leading power at one loop.",
    }


def parse_args(description, *, beta_root=UV_ARCHIVE, models=None, component_option=False):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--higgs-mass-squared-uv", type=float, required=True,
                        help="Coefficient of +H†H in the UV potential in GeV²")
    parser.add_argument("--uv-scale", type=float, default=DEFAULT_MU_UV)
    parser.add_argument("--yukawa-factor", type=float, default=.2,
                        help="Common rescaling of the reference UV Yukawa probe")
    parser.add_argument("--low-scale", type=float, default=91.1876)
    parser.add_argument("--beta-root", type=Path, default=beta_root)
    parser.add_argument("--baseline-indexed-dir", type=Path, default=BASELINE_DIR)
    parser.add_argument("--output", type=Path, required=True)
    if models is not None:
        parser.add_argument("--model", choices=models, action="append", help="Repeat to select models. Defaults to all listed models.")
    if component_option:
        parser.add_argument("--component-quartics", action="store_true",
                            help="Use real-field quartic beta functions and report the difference from native RGBeta")
    args = parser.parse_args()
    if not (np.isfinite([args.higgs_mass_squared_uv, args.uv_scale, args.yukawa_factor, args.low_scale]).all()
            and 0 < args.low_scale < MU_F < args.uv_scale and args.yukawa_factor > 0):
        parser.error("Expected finite UV inputs, an ordered set of running scales and a positive Yukawa factor")
    return args


def write_report(report, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_name(output.name+".tmp")
    temporary.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    temporary.replace(output)
    model = report["model"]
    row = report["models"][model]
    print(f"{model}: PASSED; mH^2(muF) {report['higgs_mass_squared_muF_GeV2']:.7g} GeV^2; "
          f"muS {row['mu_S_GeV']:.7g} GeV; signed strict residual {report['strict_vs_signed_UV_channel']:.3e}")
    print(f"Report: {output}")


def main():
    args = parse_args(__doc__)
    write_report(run(args), args.output)


if __name__ == "__main__":
    main()
