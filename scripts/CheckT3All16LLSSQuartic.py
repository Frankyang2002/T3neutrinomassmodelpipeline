"""Audit scalar-quartic and gauge one-loop LLSS matching in all 16 baseline archives."""

from __future__ import annotations

import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from Numerical.parallel_t3.complete.a4_direct_hard_soft import _direct_uv_integrals
from Numerical.parallel_t3.threshold.matching import b0bar
from Numerical.running.All16ConditionalFullWilsonTrial import original_scalar_generators
from Numerical.running.Aminus4EFT1Couplings import su2_generators
from RGE.running.intermediate.GeneralEFT1SevenTermFlow import gauge_ward_residual
from RGE.running.intermediate.GeneralEFT1SixTermReferenceCandidate import Couplings, six_term_beta_total
from scripts.CheckT3All16SignedBaselinePortal import (
    ALL_MODELS, COUPLING, EPSILON, HBAR, INDEX, MASSES, MU_F, MU_S, REPRESENTATIONS,
    SCALAR_SQUARES, TOL, archived_data_dir, encode, insist, matrix,
    original_basis, portal_tensor, quartic_tensor, read_json, relative, sha, tensor,
)
from scripts.RunT3BCMajoranaLLSSQuarticAudit import llss, select_part, stripped

PARTS = ("constant", "pole", "log")
CHIRALITIES = ("PL", "PR")


def common_mass_four_yukawa_count(rows):
    """Count finite terms whose two Yukawa flavour lines share a single unindexed MF."""
    count = 0
    for row in rows:
        if select_part(row) != "constant":
            continue
        factors = COUPLING.findall(row)
        labels = {index for _, name, args in factors if name in {"y1", "y2"}
                  for index, kind in INDEX.findall(args) if kind == "NFlavor"}
        masses = [(bar, args) for bar, name, args in factors if name == "MF"]
        insist(len(labels) == 2 and masses == [("", "")],
               "Unexpected heavy-flavour routing in the archived four-Yukawa source")
        count += 1
    return count


def classes(rows):
    """Classify the baseline source by coupling monomial and Laurent part."""
    grouped = defaultdict(list)
    for row in rows:
        names = Counter(name for _, name, _ in COUPLING.findall(stripped(row)))
        quartics = [name for name in names if name.startswith("lambda")]
        gauges = [name for name in names if name in {"gL", "gY"}]
        y = names["y1"] + names["y2"]
        if quartics:
            channel, = quartics
            insist(y == 2 and names[channel] == 1 and not gauges, f"Unknown quartic sector {names}")
        elif gauges:
            channel, = gauges
            insist(y == 2 and names[channel] == 1 and f"Coupling[{channel}, {{}}, 0]^2" in row,
                   f"Unknown gauge sector {names}")
        else:
            channel = "four_Yukawa"
            insist(y == 4, f"Unknown Yukawa sector {names}")
        insist(set(names) <= {"y1", "y2", "MF", channel} and names["MF"] >= 1,
               f"Unknown couplings {names}")
        grouped[channel].append(row)
    inventory = {}
    for channel, terms in grouped.items():
        parts = {part: Counter(stripped(row) for row in terms if select_part(row) == part)
                 for part in PARTS}
        insist(parts["pole"] == parts["log"] and parts["pole"], f"{channel}: unpaired pole/log")
        inventory[channel] = {part: sum(terms.values()) for part, terms in parts.items()}
    return grouped, inventory


def potential_channels(seed):
    """Group native potential directions with four heavy-scalar legs."""
    channels = defaultdict(list)
    for row in seed["ScalarQuarticTerms"]:
        term = row["TermInputForm"]
        if "Field[H," in term:
            continue
        names = {name for _, name, _ in COUPLING.findall(term)}
        name, = names
        channels[name].append(row)
    return channels


def native_two_yukawa(terms, channel, registry, basis, values, tree_shape):
    grouped = {(chi, part): np.zeros(tree_shape, complex) for chi in CHIRALITIES for part in PARTS}
    for row in terms:
        part = select_part(row)
        chi, value = tensor(row, registry, basis, values, part,
                            insertion_name=channel, insertion_value=1.0)
        grouped[chi, part] += value[:, :, :, 4:, 4:]
    return grouped


def sum_heavy(weight, coefficient):
    return np.einsum("r,rijab->ijab", weight, coefficient)


def bubble_response(portal, finite, bubble):
    response = -0.5 * HBAR * np.einsum("ABab,ijab,ab->ijAB", portal, finite, bubble, optimize=True)
    scale = 0.5 * HBAR * np.linalg.norm(portal) * np.linalg.norm(finite) * np.max(abs(bubble))
    # A vanishing portal projection can leave roundoff-sized components.
    zero = bool(np.linalg.norm(response) <= 64 * np.finfo(float).eps * scale)
    c5 = np.zeros((3, 3), complex) if zero else matrix(response)
    return {
        "C5_scalar_bubble_response_GeVinv_per_unit_coupling": encode(c5),
        "C5_scalar_bubble_response_zero_at_roundoff": zero,
    }


def gauge_audit(model, grouped, registry, basis, values, tree, portal, bubble):
    """Check the archived gauge slope against the UV and EFT1 beta difference."""
    scalars = original_scalar_generators(model)
    fermions = {
        "SU2": tuple(np.kron(np.eye(3), t) for t in su2_generators(2)),
        "U1": (-0.5 * np.eye(6),),
    }
    size = tree.shape[-1]
    log_weights = 2 * np.log(MU_F / MASSES)
    norm = np.linalg.norm(tree)
    gauge = {}
    for channel, group, casimir_l in (("gL", "SU2", 3 / 4), ("gY", "U1", 1 / 4)):
        native = native_two_yukawa(grouped.get(channel, ()), channel, registry, basis, values, tree.shape)
        pairs = tuple((t, theta[4:, 4:]) for t, theta in zip(fermions[group], scalars[group]))
        inputs = Couplings(np.zeros((6, 6, size)), np.zeros((size,) * 4), ((1.0, pairs),))
        # Each UV Yukawa has -3(C_L+C_F); MF has -6 C_F.
        # The heavy Casimir cancels in d(Y1 MF^-1 Y2)/d ln mu, leaving -6 C_L.
        beta_difference = np.stack([six_term_beta_total(c, inputs) + 6 * casimir_l * c for c in tree])
        pole = native["PL", "pole"]
        const = native["PL", "constant"]
        log = native["PL", "log"]
        checks = {
            "tree_Ward_identity": max(gauge_ward_residual(c, *p) for c in tree for p in pairs),
            "native_PL_PR_in_tree_norm": max(
                float(np.linalg.norm(native["PL", part] - native["PR", part].conj()) / norm)
                for part in PARTS
            ),
            "matching_log_slope_vs_EFT1_minus_UV_in_tree_norm": float(np.linalg.norm(2 * log - beta_difference) / norm),
            "native_constant_vs_pole_over_three_in_tree_norm": float(np.linalg.norm(const - pole / 3) / norm),
        }
        insist(max(checks.values()) < TOL, f"{model}/{channel}: {checks}")
        finite = HBAR * (sum_heavy(1 / MASSES, const) + sum_heavy(log_weights / MASSES, log))
        gauge[channel] = {
            "checks": checks,
            "archive_channel_present": channel in grouped,
            "finite_LLSS_norm_GeVinv_per_unit_gauge_squared": float(np.linalg.norm(finite)),
            **bubble_response(portal, finite, bubble),
        }
    return gauge


def audit(model, values):
    data = archived_data_dir(model)
    tree_path = data / "eft1_after_F_tree_inputform.txt"
    loop_path = data / "eft1_after_F_one_loop_inputform.txt"
    wilson_path = data / "eft1_after_F_wilson_seed.json"
    potential_path = data / "eft1_after_F_scalar_quartic_seed.json"
    wilson, potential = read_json(wilson_path), read_json(potential_path)
    for seed in (wilson, potential):
        insist(seed["IntegratedFields"] == ["F"] and seed["ActiveHeavyFields"] == ["S1", "S2"],
               f"{model}: expected both scalars active after the fermion threshold")
    registry = {row["Name"]: row for row in (*potential["CGRegistry"], *wilson["CGRegistry"])}
    registry.setdefault(EPSILON["Name"], EPSILON)
    registry = list(registry.values())
    tree_rows = llss(tree_path, loop=False)
    loop_rows = llss(loop_path, loop=True)
    grouped, inventory = classes(loop_rows)
    channels = potential_channels(potential)
    insist({name for name in grouped if name.startswith("lambda")} <= channels.keys(),
           f"{model}: a source quartic is missing from the potential")
    basis = original_basis(model)
    d1, d2, _ = REPRESENTATIONS[model[0]]
    species = np.repeat(np.arange(2), (2 * d1, 2 * d2))
    size = basis.total_dimension - 4
    trees = {chi: np.zeros((len(MASSES), 6, 6, size, size), complex) for chi in CHIRALITIES}
    for row in tree_rows:
        chi, value = tensor(row, registry, basis, values, "tree")
        trees[chi] += value[:, :, :, 4:, 4:]
    tree = trees["PL"]
    tree_chirality = relative(tree, trees["PR"].conj())
    insist(tree_chirality < TOL and np.linalg.norm(tree) > 0, f"{model}: unexpected tree operator")

    masses_sq = SCALAR_SQUARES[species]
    radial = np.array([[[_direct_uv_integrals(a, b, mass)[1] for b in SCALAR_SQUARES]
                        for a in SCALAR_SQUARES] for mass in MASSES])[:, species[:, None], species[None, :]]
    mu_inv = 1 / MASSES
    tree_weighted = sum_heavy(mu_inv, tree)
    portal = portal_tensor(potential, d1, d2)[:4, :4, 4:, 4:]
    bubble_s = np.array([[b0bar(a, b, MU_S) for b in masses_sq] for a in masses_sq])
    checked = {}
    zero_channels = {}
    for name, rows in channels.items():
        quartic = quartic_tensor(potential, rows, d1, d2, name, 1.0)[4:, 4:, 4:, 4:]
        pair = 0.5 * np.einsum("abcd,rijcd->rijab", quartic, tree, optimize=True)
        if name not in grouped:
            scale = np.linalg.norm(tree) * np.linalg.norm(quartic)
            insist(scale > 0, f"{model}/{name}: trivial potential or tree control")
            residual = float(np.linalg.norm(pair) / scale)
            insist(residual < TOL, f"{model}/{name}: missing source with nonzero action ({residual})")
            zero_channels[name] = residual
            continue
        native = native_two_yukawa(grouped[name], name, registry, basis, values, tree.shape)
        direct = -0.5 * HBAR * np.einsum("abcd,rijcd,rcd->ijab", quartic, tree, radial, optimize=True)

        def soft(scale):
            b = np.array([[b0bar(a, b, scale) for b in masses_sq] for a in masses_sq])
            return -0.5 * HBAR * np.einsum("abcd,ijcd,cd->ijab", quartic, tree_weighted, b, optimize=True)

        def hard(scale):
            logs = 2 * np.log(scale / MASSES)
            return HBAR * (sum_heavy(mu_inv, native["PL", "constant"])
                           + sum_heavy(mu_inv * logs, native["PL", "log"]))

        finite = hard(MU_F)
        varied = 1.31 * MU_F
        predicted_finite = HBAR * sum_heavy(mu_inv * (1 + 2 * np.log(MU_F / MASSES)), pair)
        checks = {
            "native_vs_signed_quartic_action": max(relative(native["PL", part], pair) for part in PARTS),
            "native_PL_PR": max(relative(native["PL", part], native["PR", part].conj()) for part in PARTS),
            "hard_plus_soft_vs_UV_radial_leading_power": relative(finite + soft(MU_F), direct),
            "independent_F_matching_scale_variation": relative(hard(varied) + soft(varied), direct),
            "finite_boundary_vs_signed_kernel": relative(finite, predicted_finite),
        }
        insist(max(checks.values()) < TOL, f"{model}/{name}: {checks}")
        checked[name] = {
            "checks": checks,
            "finite_LLSS_norm_GeVinv_per_unit_quartic": float(np.linalg.norm(finite)),
            "finite_LLSS_over_tree_at_unit_quartic": float(np.linalg.norm(finite) / np.linalg.norm(tree_weighted)),
            **bubble_response(portal, finite, bubble_s),
        }

    return {
        "tree_terms": len(tree_rows),
        "one_loop_terms": len(loop_rows),
        "tree_PL_PR_residual": tree_chirality,
        "pole_log_pairs": sum(channel["pole"] for channel in inventory.values()),
        "archive_counts_by_channel": inventory,
        "finite_four_Yukawa_terms_with_two_flavour_labels_and_unindexed_MF":
            common_mass_four_yukawa_count(grouped["four_Yukawa"]),
        "matched_quartics": checked,
        "gauge": gauge_audit(model, grouped, registry, basis, values, tree, portal, bubble_s),
        "quartics_with_zero_tree_action": zero_channels,
        "source_sha256": {path.name: sha(path) for path in (tree_path, loop_path, wilson_path, potential_path)},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rng = np.random.default_rng(42)
    values = {
        name: 0.15 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        for name in ("y1", "y2")
    }
    models = {}
    for model in ALL_MODELS:
        row = audit(model, values)
        models[model] = row
        max_error = max(x["checks"]["hard_plus_soft_vs_UV_radial_leading_power"]
                        for x in row["matched_quartics"].values())
        max_gauge = max(x["checks"]["matching_log_slope_vs_EFT1_minus_UV_in_tree_norm"]
                        for x in row["gauge"].values())
        print(f"{model}: {row['pole_log_pairs']} pole/log pairs, "
              f"{len(row['matched_quartics'])} finite quartics, "
              f"{len(row['quartics_with_zero_tree_action'])} zero actions, "
              f"quartic UV residual {max_error:.3e}; gauge slope residual {max_gauge:.3e}")
    report = {
        "status": "All16ArchivedLLSSScalarQuarticAndGaugeAuditPassed",
        "scope": "Original scalar coordinates with a diagonal fixed background and one unit quartic at a time. "
                 "The quartic UV radial integral shares the source tree group tensors. The gauge log is "
                 "checked using the UV and EFT1 gauge beta functions and the archive finite constant is "
                 "checked against its pole. The four-Yukawa checks cover exact archive pole/log "
                 "pairing and the common-MF source routing. The displayed C5 response inserts "
                 "the finite one-loop LLSS boundary into a one-loop scalar bubble, which is a selected "
                 "two-loop contribution to C5 at fixed order.",
        "probe": {
            "fermion_masses_GeV": MASSES.tolist(),
            "scalar_masses_GeV": np.sqrt(SCALAR_SQUARES).tolist(),
            "mu_F_GeV": MU_F,
            "mu_S_GeV": MU_S,
            "yukawas": {name: encode(value) for name, value in values.items()},
        },
        "models": models,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Report: {args.output}")


if __name__ == "__main__":
    main()
