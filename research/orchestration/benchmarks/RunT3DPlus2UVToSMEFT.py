"""Join the D(+2) RGBeta UV evolution to the signed Matchete threshold pipeline."""

from __future__ import annotations


from dataclasses import replace
from pathlib import Path

import numpy as np

from Numerical.running import evaluate_inputform_expression
from Numerical.State import T3Representation
from research.parallel_t3.background.general_batch1_api import decode_native, encode_native
from research.parallel_t3.complete.two_model_scalar_coordinate_batch16 import transform_tensor
from research.running.All16ConditionalFullWilsonTrial import original_scalar_generators
from research.running.BCScalarEFTBackground import symmetric_slots
from validation.matching.CheckT3All16SignedBaselinePortal import MU_F, TOL, archived_data_dir, insist, quartic_tensor, read_json, relative, sha
from research.matching.aminus4.RunT3A4UVToSMEFT import (
    MODEL as A4_MODEL, SOURCE_TOL, checked_beta_pair, coordinates, native_point, parse_args,
    reference_values, signed_uv_channel, solve_uv_probe, strict_c5, write_report,
)
from research.running.workflows.RunT3All16CoupledLLSS import SM_NAMES
from research.orchestration.benchmarks.RunT3All16GeneralEndToEnd import (
    BC_REUSE_DIR, ENDPOINT_FORMAT, GENERAL_DIR, assemble_native_endpoint, evolve_matched,
    four_yukawa_boundary, source_for_model,
)
from research.orchestration.benchmarks.RunT3All16GeneralFixedOrder import numerator
from research.orchestration.benchmarks.RunT3All16GeneralUV import ROOT, endpoint_mass_basis, probe_state
from research.matching.T3FermionScalarThreshold import cubic_blocks

MODEL = "D_+2"
BETA_ROOT = Path("output/parallel_t3/all16_rgbeta_triplet_refresh")
D_REPRESENTATION = T3Representation(3, 1, 2, 2)
A_REPRESENTATION = T3Representation(1, 3, 2, -4)
SWAPPED_NAMES = ("y1", "y2", "mS1Sq", "mS2Sq", "lambdaS1", "lambdaS2", "lambdaS1Adj", "lambdaS2Adj",
                 "lambdaH1", "lambdaH2", "lambdaH1Adj", "lambdaH2Adj")
SWAP = str.maketrans("12", "21")


def exchanged_name(name):
    return name.translate(SWAP) if name in SWAPPED_NAMES else name


def exchanged_value(name, value):
    if name == "MF":
        return np.asarray(value).T
    if name in {"lambdaH1Adj", "lambdaH2Adj"} and value is not None:
        return -value
    return value


def exchange_state(state, representation):
    # S1_D = (S2_A)*, S2_D = (S1_A)*. Exchange the Dirac Weyl legs,
    # which transposes MF. A conjugated triplet reverses its adjoint current.
    changes = {name: exchanged_value(name, getattr(state, exchanged_name(name))) for name in (*SWAPPED_NAMES, "MF")}
    return replace(state, representation=representation, **changes).validated()


def beta_covariance(state, mapped, d_betas, a_betas):
    a_env = {**reference_values(mapped), "MF": mapped.MF, "y1": mapped.y1, "y2": mapped.y2}
    d_env = {name: getattr(state.sm if name in SM_NAMES else state, name)
             for name in set(d_betas) | {"MF", "y1", "y2"}}
    insist({exchanged_name(name) for name in d_betas} == set(a_betas), "A(-4)/D(+2) beta inventories disagree")
    result = {}
    for name, expression in d_betas.items():
        direct = evaluate_inputform_expression(expression, d_env)
        reference = evaluate_inputform_expression(a_betas[exchanged_name(name)], a_env)
        result[name] = relative(np.asarray(direct), np.asarray(exchanged_value(name, reference)))
    worst = max(result, key=result.get)
    insist(result[worst] < SOURCE_TOL, f"{MODEL} beta covariance at {state.mu_gev:g} GeV failed for {worst}: {result[worst]:.3e}")
    return result


def native_intertwiner(a_seed):
    # Interleaved Re/Im basis: move the triplet to the first block and
    # conjugate both complex scalars. The Higgs and lepton frames stay fixed.
    heavy = np.diag([1., -1.]*4)[[2, 3, 4, 5, 6, 7, 0, 1]]
    rotation = np.eye(12)
    rotation[4:, 4:] = heavy
    gauges_a, gauges_d = (original_scalar_generators(model) for model in (A4_MODEL, MODEL))
    gauge_error = max(relative(rotation @ a @ rotation.T, d) for group in ("SU2", "U1")
                      for a, d in zip(gauges_a[group], gauges_d[group], strict=True))
    unit = {name: np.eye(3) for name in ("y1", "y2")}
    a_vertices, a_sources = cubic_blocks(ROOT, A4_MODEL, unit)
    d_vertices, d_sources = cubic_blocks(ROOT, MODEL, unit)
    weak = np.array([[0., -1.], [1., 0.]])
    # Both Weyl legs use the same orthogonal weak matrix, preserving the mass.
    vertex_error = max(relative(np.einsum("prka,kj,ia->prji", a, weak, heavy), d)
                       for a, d in zip(reversed(a_vertices), d_vertices, strict=True))
    seed_path = archived_data_dir(MODEL)/"eft1_after_F_scalar_quartic_seed.json"
    d_seed = read_json(seed_path)

    def portal(seed, dims, z):
        terms = [row for row in seed["ScalarQuarticTerms"] if "Coupling[lambdaT3," in row["TermInputForm"]]
        insist(len(terms) == 2, "Expected both signed portal orientations")
        return quartic_tensor(seed, terms, *dims, "lambdaT3", z)

    portal_error = max(relative(transform_tensor(portal(a_seed, (1, 3), phase), rotation.T),
                                portal(d_seed, (3, 1), phase)) for phase in (1., 1j))
    checks = {"gauge_generators": gauge_error, "signed_Weyl_vertices": vertex_error, "signed_complex_portal": portal_error}
    insist(max(checks.values()) < TOL, f"{MODEL} native field exchange failed: {checks}")
    return rotation, checks, {**a_sources, **d_sources, "D_native_quartic_seed": sha(seed_path)}


def endpoint_from_exchange(state, a_point, rotation, a_yukawa_factors):
    heavy = rotation[4:, 4:]
    _, q_idx, _, q_slot = symmetric_slots(len(rotation))
    a_quartic = np.asarray(a_point["quartic_tensor_symmetric_entries"])[q_slot]
    d_quartic = transform_tensor(a_quartic, rotation.T)
    d_mass = heavy @ np.asarray(a_point["heavy_scalar_mass_squared_GeV2"]) @ heavy.T

    diagonal = endpoint_mass_basis(state, None)
    unscaled = diagonal["RGBeta_Yukawas_rotated_to_heavy_mass_basis"]
    d_yukawas = {name: decode_native(unscaled[name])/normalization for name, normalization
                 in zip(("y1", "y2"), reversed(a_yukawa_factors), strict=True)}
    masses = np.asarray(diagonal["masses_GeV"])
    d_tree, _ = numerator(MODEL, d_yukawas, masses=masses)
    a_yukawas = {name: decode_native(value) for name, value in a_point["yukawas"].items()}
    a_tree, _ = numerator(A4_MODEL, a_yukawas, masses=a_point["fermion_masses_GeV"])
    error = relative(d_tree, heavy @ a_tree @ heavy.T)
    insist(error < TOL and relative(masses, np.asarray(a_point["fermion_masses_GeV"])) < TOL,
           f"{MODEL} signed mass-label-resolved tree exchange failed: {error:.3e}")
    return {**a_point, "fermion_masses_GeV": masses.tolist(), "yukawas": encode_native(d_yukawas),
            "heavy_scalar_mass_squared_GeV2": d_mass.tolist(), "quartic_tensor_symmetric_entries": d_quartic[q_idx].tolist()}, error


def run(args):
    a_uv, a_eft, a_source, a_path = checked_beta_pair(A4_MODEL, args.beta_root)
    d_uv, d_eft, d_source, d_path = checked_beta_pair(MODEL, args.beta_root)
    a_initial = probe_state(A4_MODEL, a_uv, a_source, args.uv_scale)
    initial, final, mh2, evolution = solve_uv_probe(exchange_state(a_initial, D_REPRESENTATION), d_uv, args)
    a_final = exchange_state(final, A_REPRESENTATION)
    scalar_maps, inputs, paths, a_checks = coordinates()
    rotation, map_checks, map_sources = native_intertwiner(inputs[1])
    maps = (*scalar_maps, a_uv["report_betas"], a_eft)
    for name, state, higgs in (("UV", initial, args.higgs_mass_squared_uv), ("muF", final, mh2)):
        mapped = exchange_state(state, A_REPRESENTATION)
        uv_cov = beta_covariance(state, mapped, d_uv["report_betas"], a_uv["report_betas"])
        eft_cov = beta_covariance(state, mapped, d_eft, a_eft)
        a_point, component_checks = native_point(mapped, higgs, *maps)
        evolution["UV_checks"][name] = {"UV_beta_exchange": uv_cov, "EFT1_beta_exchange": eft_cov,
                                          "A4_component_checks": component_checks}
    point, tree_error = endpoint_from_exchange(final, a_point, rotation, scalar_maps[2])
    map_checks["per_mass_signed_tree"] = tree_error
    boundary, matching = assemble_native_endpoint(MODEL, point)
    indexed = source_for_model(MODEL, args.baseline_indexed_dir, GENERAL_DIR, (BC_REUSE_DIR,))
    four, native = four_yukawa_boundary(MODEL, indexed, boundary)
    result = evolve_matched(MODEL, boundary, four, args.low_scale)
    direct, power_error = signed_uv_channel(a_final, result["mu_S_GeV"], *inputs)
    strict_error = relative(direct, strict_c5(result))
    insist(strict_error < SOURCE_TOL, f"{MODEL}: strict matching disagrees with the signed conjugate UV channel")
    sources = {name: sha(path) for name, path in {**paths, "A_EFT1_RGBeta": a_path, "D_EFT1_RGBeta": d_path}.items()}
    return {
        "input_endpoint_format": ENDPOINT_FORMAT, "model": MODEL, "status": "Passed",
        "mu_UV_GeV": args.uv_scale, "mu_F_GeV": MU_F, "higgs_mass_squared_UV_GeV2": args.higgs_mass_squared_uv,
        "higgs_mass_squared_muF_GeV2": mh2, **evolution,
        "UV_beta_source": d_source, "A4_reference_beta_source": a_source, "source_sha256": {**sources, **map_sources},
        "coordinate_checks": {"A4_reference": a_checks, "field_exchange": map_checks},
        "strict_vs_signed_UV_channel": strict_error, "exact_UV_power_correction_relative": power_error,
        "models": {MODEL: {"status": "Passed", "input_endpoint": point, **result,
                           "quartic_and_gauge_matching": matching, "indexed_LLSS": native}},
        "scope": "D(+2) high-scale benchmark with its own RGBeta flow and finite thresholds. The signed reference "
                 "is the charge-conjugate A(-4) component action. The strict comparison holds at leading power.",
    }


def main():
    args = parse_args(__doc__, beta_root=BETA_ROOT)
    write_report(run(args), args.output)


if __name__ == "__main__":
    main()
