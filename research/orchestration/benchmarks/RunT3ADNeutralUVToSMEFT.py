"""Run the joined UV-to-SMEFT benchmark for the four neutral-scalar A/D models."""

from __future__ import annotations


from dataclasses import replace
from itertools import permutations
import json

import numpy as np

from Numerical.running import evaluate_inputform_expression
from Numerical.State import pack_uv_state
from Numerical.matching.mass_basis.ScalarMassBasis import _metric, analytic_mass_squared
from research.parallel_t3.background.general_batch1_api import decode_native, encode_native
from research.parallel_t3.complete.two_model_scalar_coordinate_batch16 import transform_tensor
from research.running import Aminus4EFT1Couplings as eft
from research.running.BCScalarEFTBackground import beta, gauge_tensors, symmetric_slots
from validation.matching.CheckT3All16SignedBaselinePortal import MU_F, REPRESENTATIONS, TOL, insist, read_json, relative, sha
from validation.matching.CheckT3BCMajoranaScalarKineticBasis import trace_gram
from research.matching.aminus4.RunT3A4UVToSMEFT import (
    SOURCE_TOL, checked_beta_pair, coordinates, higgs_mass_terms, parse_args, solve_uv_probe,
)
from research.running.workflows.RunT3All16CoupledLLSS import SM_NAMES
from research.orchestration.benchmarks.RunT3All16GeneralEndToEnd import (
    BC_REUSE_DIR, ENDPOINT_FORMAT, GENERAL_DIR, NATIVE_BASIS, assemble_native_endpoint, evolve_matched,
    four_yukawa_boundary, source_for_model,
)
from research.orchestration.benchmarks.RunT3All16GeneralFixedOrder import TENSORS, action_tensor, field_maps
from research.orchestration.benchmarks.RunT3All16GeneralUV import MANIFEST, ROOT, endpoint_mass_basis, probe_state
from research.orchestration.benchmarks.RunT3DPlus2UVToSMEFT import BETA_ROOT, exchanged_name, exchanged_value, native_intertwiner
from research.matching.T3FermionScalarThreshold import cubic_blocks, mass_basis

MODELS = ("A_+0", "A_-2", "D_-2", "D_+0")
QUARTIC_COUNTS = (
    ("000211", "000400", "001300", "110200", "021010"),
    ("001102", "000004", "000013", "110002", "020101"),
)
PERMUTATIONS = tuple(permutations(range(4)))


def complex_quartic_direction(left, right):
    raw = np.einsum("ij,kl->ijkl", left, right)
    # 24 derivatives and a second contribution from the Hermitian conjugate.
    return 2*sum(raw.transpose(order) for order in PERMUTATIONS)


def state_values(state):
    _, layout = pack_uv_state(state)
    return {name: state.general_couplings[name] if name in state.general_couplings
            else getattr(state.sm if name in SM_NAMES else state, name) for name in layout.names}


def map_native_quartic_directions(model, fields, extras):
    if not extras:
        return {}
    records = read_json(TENSORS)["models"][model]["tensors"]
    groups = {}
    for name, column in extras.items():
        key, _ = name.replace("General", "Extra").rsplit("I", 1)
        groups.setdefault(key, {})[name] = column
    matches = {}
    for key, columns in groups.items():
        native = [row for row in records if row["symbol"].rsplit("I", 1)[0] == key]
        insist(len(native) == len(columns), f"{model}: native quartic count changed in {key}")
        aligned = np.column_stack([action_tensor(row, fields, v)[0].ravel() for row in native for v in (1., 1j)])
        target = np.column_stack([direction.ravel() for col in columns.values() for direction in (col.real, -col.imag)])
        mapping, _, rank, _ = np.linalg.lstsq(aligned, target, rcond=None)
        error = relative(aligned@mapping, target)
        insist(rank == target.shape[1] and error < TOL, f"{model}: signed native map failed for {key}")
        matches[key] = {"native_symbols": [row["symbol"] for row in native], "RGBeta_symbols": list(columns),
                        "RGBeta_to_Matchete": mapping.tolist(), "residual": error}
    return matches


def component_potential(model, scalar_maps, exchange):
    d1, d2, _ = REPRESENTATIONS[model[0]]
    neutral = 1 if model.endswith("+0") else 2
    offset, dimension = (4, d1) if neutral == 1 else (4+2*d1, d2)
    a_rotation, _, a_yukawa_factors, _ = scalar_maps
    if dimension == 3:
        z = a_rotation[6::2, 6::2] + 1j*a_rotation[7::2, 6::2]
        metric = z.conj() @ _metric(3) @ z.conj().T
        insist(relative(metric, -np.eye(3)) < TOL, "Unexpected triplet singlet-metric phase")
    metric_sign = 1 if dimension == 1 else -1
    is_a = model[0] == "A"

    def ordinary(values):
        if not is_a:
            values = {name: exchanged_value(name, values[exchanged_name(name)]) for name in eft.SCALAR_COUPLINGS}
        q = transform_tensor(eft.quartic_tensor({**sm_zeros, **values}), a_rotation.T)
        return q if is_a else transform_tensor(q, exchange.T)

    sm_zeros = {name: np.zeros((3, 3)) if name in ("ye", "yd", "yu") else 0.
                for name in eft.BETA_NAMES-set(eft.SCALAR_COUPLINGS)}
    base_names = {name if is_a else exchanged_name(name) for name in eft.SCALAR_COUPLINGS}
    base = dict.fromkeys(base_names, 0.)
    fields = field_maps(model)
    s, other = fields[f"S{neutral}"], fields[f"S{3-neutral}"]
    holomorphic = metric_sign*s.conj().T @ s.conj()
    singlet_norm = s.conj().T @ s
    partner_norm = other.conj().T @ other
    higgs = fields["H"]
    flip = np.eye(12)
    flip[offset:offset+2*dimension, offset:offset+2*dimension] = np.diag([metric_sign, -metric_sign]*dimension)
    re_portal = ordinary({**base, "lambdaT3": 1.})
    im_portal = ordinary({**base, "lambdaT3": 1j})
    # The new portal contains H†H†, and flips only the neutral leg of the
    # Hermitian conjugate of the ordinary HH portal.
    extra_portal = transform_tensor(re_portal, flip.T) + 1j*transform_tensor(im_portal, flip.T)
    columns = (
        complex_quartic_direction(holomorphic, partner_norm),
        complex_quartic_direction(holomorphic, holomorphic),
        complex_quartic_direction(holomorphic, singlet_norm),
        complex_quartic_direction(holomorphic, higgs.conj().T @ higgs),
        extra_portal,
    )
    counts = QUARTIC_COUNTS[neutral-1]
    extras = dict(zip((f"lambdaT3GeneralQ{code}I1" for code in counts), columns, strict=True))
    bilinear = f"muT3GeneralS{neutral}Sq"
    extra_yukawa = f"y{neutral}Conj"
    higgs_portal = f"lambdaT3GeneralQ{counts[3]}I1"
    y_factors = dict(zip(("y1", "y2"), a_yukawa_factors if is_a else a_yukawa_factors[::-1], strict=True))
    y_factors[extra_yukawa] = metric_sign*y_factors[f"y{neutral}"]

    def mass(values, mh2):
        diagonal = [mh2]*4 + [np.real(values["mS1Sq"])]*(2*d1) + [np.real(values["mS2Sq"])]*(2*d2)
        return np.diag(diagonal) + 4*(values[bilinear]*holomorphic).real

    def quartic(values):
        return ordinary({name: values[name] for name in base_names}) + sum(
            (values[name]*column).real for name, column in extras.items())

    matches = map_native_quartic_directions(model, fields, extras)
    return mass, quartic, base_names | set(extras), y_factors, (higgs_portal, bilinear, dimension), matches


def endpoint(model, state, mh2, potential, uv, eft1, quartic_flow=None):
    mass, quartic, names, y_factors, neutral_portal, _ = potential
    values = state_values(state)
    sm = {name: values[name] for name in SM_NAMES}
    d1, d2, _ = REPRESENTATIONS[model[0]]
    d_h, d_s1, d_s2 = higgs_mass_terms(sm, values, mh2, state.mS1Sq, state.mS2Sq, (d1, d2))
    feedback = {"mS1Sq": d_s1, "mS2Sq": d_s2}
    bilinear_value = 0j
    if neutral_portal is not None:
        extra_portal, bilinear, dimension = neutral_portal
        bilinear_value = values[bilinear]
        d_h += 8*dimension*(values[extra_portal]*bilinear_value.conjugate()).real
        feedback[bilinear] = 4*mh2*values[extra_portal]
    insist(set(eft1) == names | set(SM_NAMES) | set(feedback),
           f"{model}: scalar EFT beta inventory disagrees with the component map")
    current_m, q = mass(values, mh2), quartic(values)
    _, dm, dq = beta(sm, current_m, q, gauge_tensors(model))
    d_m_eft = {name: evaluate_inputform_expression(eft1[name], values) for name in feedback}
    d_q_eft = {name: evaluate_inputform_expression(eft1[name], values) for name in names}
    d_m_uv = {name: evaluate_inputform_expression(uv[name], values) for name in feedback}

    extra_yukawa, = set(y_factors)-{"y1", "y2"} or {None}
    frame = endpoint_mass_basis(state, extra_yukawa)
    masses = np.asarray(frame["masses_GeV"])
    y = {name: decode_native(frame["RGBeta_Yukawas_rotated_to_heavy_mass_basis"][name])/factor
         for name, factor in y_factors.items()}
    block = mass_basis(model, cubic_blocks(ROOT, model, y)[0], masses)[0]
    gram = trace_gram(block, np.ones_like(masses))
    gram_mass = trace_gram(block, masses**2)
    light = current_m[4:, 4:]
    dm_uv = dm.copy()
    dm_uv[4:, 4:] += gram@light + light@gram - 4*gram_mass
    expected_mass = analytic_mass_squared(read_json(MANIFEST), model, state.mS1Sq, state.mS2Sq, bilinear_value)
    checks = {
        "scalar_mass_spectrum": relative(np.linalg.eigvalsh(light), expected_mass),
        "EFT1_mass_numerators": relative(dm, mass({name: d_m_eft[name]+shift for name, shift in feedback.items()}, d_h)),
        "UV_mass_numerators": relative(dm_uv, mass({name: d_m_uv[name]+shift for name, shift in feedback.items()}, d_h)),
        "heavy_mass_diagonalisation": frame["check_mass_diagonalisation"],
        "tree_flavour_contractions": frame["check_tree_flavour_contractions"],
    }
    native_eft1 = relative(dq, quartic(d_q_eft))
    if quartic_flow is None:
        checks["EFT1_quartic_numerators"] = native_eft1
    else:
        checks["EFT1_quartic_component_span"] = quartic_flow.project(dq)[1]
    insist(max(checks.values()) < SOURCE_TOL, f"{model}: scalar/additional Yukawa component checks failed: {checks}")
    if quartic_flow is not None:
        d_q_uv = {name: evaluate_inputform_expression(uv[name], values) for name in names}
        checks["diagnostic_EFT1_quartics_vs_RGBeta"] = native_eft1
        checks["diagnostic_UV_quartics_vs_RGBeta"] = relative(quartic(quartic_flow(state)), quartic(d_q_uv))
    _, q_idx, _, _ = symmetric_slots(len(q))
    return {
        "scalar_basis": NATIVE_BASIS, "fermion_basis": "PositiveDiagonal", "mu_F_GeV": state.mu_gev,
        "fermion_masses_GeV": masses.tolist(), "yukawas": encode_native(y), "sm": encode_native(sm),
        "heavy_scalar_mass_squared_GeV2": light.tolist(), "higgs_mass_squared_GeV2": mh2,
        "quartic_tensor_symmetric_entries": q[q_idx].tolist(),
    }, checks


def run_model(model, args, potential, *, beta_pair=None, quartic_flow=None):
    uv, eft1, source, eft_path = beta_pair if beta_pair is not None else checked_beta_pair(model, args.beta_root)
    *_, neutral_portal, quartic_maps = potential
    seed = probe_state(model, uv, source, args.uv_scale)
    extra = source["additional_Yukawa"]
    if extra is not None:
        seed = replace(seed, general_couplings={**seed.general_couplings,
                                               extra: args.yukawa_factor*seed.general_couplings[extra]})
    initial, final, mh2, evolution = solve_uv_probe(seed, uv, args, neutral_higgs_portal=neutral_portal,
                                                 quartic_rhs=quartic_flow)
    _, checks_start = endpoint(model, initial, args.higgs_mass_squared_uv, potential, uv["report_betas"], eft1, quartic_flow)
    point, checks_end = endpoint(model, final, mh2, potential, uv["report_betas"], eft1, quartic_flow)
    evolution["UV_checks"].update(UV_component_checks=checks_start, muF_component_checks=checks_end)
    boundary, matching = assemble_native_endpoint(model, point)
    indexed = source_for_model(model, args.baseline_indexed_dir, GENERAL_DIR, (BC_REUSE_DIR,))
    four, native = four_yukawa_boundary(model, indexed, boundary)
    result = evolve_matched(model, boundary, four, args.low_scale)
    return {
        "status": "Passed", "input_endpoint": point, **result, **evolution,
        "UV_quartic_beta_source": "RealFieldComponents" if quartic_flow is not None else "RGBeta",
        "higgs_mass_squared_muF_GeV2": mh2, "UV_beta_source": source, "EFT1_RGBeta_sha256": sha(eft_path),
        "extra_quartic_native_maps": quartic_maps, "quartic_and_gauge_matching": matching, "indexed_LLSS": native,
    }


def run_batch(args, models, build_potential, reference_checks, source_hashes, scope, benchmark=run_model):
    rows = {}
    for model in dict.fromkeys(args.model or models):
        print(f"{model}: joining UV, fermion and scalar thresholds, and SMEFT", flush=True)
        try:
            row = benchmark(model, args, build_potential(model))
            rows[model] = row
            error = row["checks"]["strict_one_loop_vs_same_point_radial_UV"]
            print(f"{model}: PASSED; muS {row['mu_S_GeV']:.7g} GeV; strict UV residual {error:.3e}", flush=True)
        except (OSError, KeyError, ValueError, RuntimeError) as exc:
            rows[model] = {"status": "Failed", "reason": str(exc)}
            print(f"{model}: FAILED; {exc}", flush=True)
    passed = sum(row["status"] == "Passed" for row in rows.values())
    report = {
        "input_endpoint_format": ENDPOINT_FORMAT, "requested": len(rows), "passed": passed, "failed": len(rows)-passed,
        "mu_UV_GeV": args.uv_scale, "mu_F_GeV": MU_F, "low_scale_GeV": args.low_scale,
        "higgs_mass_squared_UV_GeV2": args.higgs_mass_squared_uv,
        "reference_component_checks": reference_checks, "source_sha256": source_hashes, "scope": scope,
        "models": rows,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_name(args.output.name+".tmp")
    temporary.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    temporary.replace(args.output)
    print(f"Report: {args.output}")
    return int(passed != len(rows))


def main():
    args = parse_args(__doc__, beta_root=BETA_ROOT, models=MODELS)
    scalar_maps, inputs, paths, scalar_checks = coordinates()
    exchange, exchange_checks, exchange_sources = native_intertwiner(inputs[1])
    hashes = {name: sha(path) for name, path in {**paths, "native_extra_quartics": TENSORS}.items()}
    return run_batch(
        args, MODELS, lambda model: component_potential(model, scalar_maps, exchange),
        {"A4": scalar_checks, "A4_to_Dplus2": exchange_checks}, {**hashes, **exchange_sources},
        "High-scale neutral A/D benchmarks with independent conjugate Yukawas and complex scalar mass and "
        "quartic couplings. The strict C5 check is against the leading-power UV radial result at the same point.",
    )


if __name__ == "__main__":
    raise SystemExit(main())
