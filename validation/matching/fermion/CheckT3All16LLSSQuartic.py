"""Audit scalar-quartic and gauge one-loop LLSS matching in all 16 baseline archives."""

from __future__ import annotations
import sys as _v59_sys


import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from validation.matching.NativeExpressionChecks import _direct_uv_integrals
from Numerical.matching.ScalarMatching import b0bar
from validation.rge.background.ScalarTensorReference import original_scalar_generators
from validation.rge.wilson.basis import spin_generators as su2_generators
from Numerical.running.Wilson import gauge_ward_residual
from Numerical.running.WilsonBeta import Couplings, six_term_beta_total
from validation.matching.fixed_order_references import ALL_MODELS
from validation.matching.fixed_order_references import COUPLING
from validation.matching.fixed_order_references import EPSILON
from validation.matching.fixed_order_references import HBAR
from validation.matching.fixed_order_references import INDEX
from validation.matching.fixed_order_references import MASSES
from validation.matching.fixed_order_references import MU_F
from validation.matching.fixed_order_references import MU_S
from validation.matching.fixed_order_references import REPRESENTATIONS
from validation.matching.fixed_order_references import SCALAR_SQUARES
from validation.matching.fixed_order_references import TOL
from validation.matching.fixed_order_references import archived_data_dir
from validation.matching.fixed_order_references import encode
from validation.matching.fixed_order_references import insist
from validation.matching.fixed_order_references import matrix
from validation.matching.fixed_order_references import original_basis
from validation.matching.fixed_order_references import portal_tensor
from validation.matching.fixed_order_references import quartic_tensor
from validation.matching.fixed_order_references import read_json
from validation.matching.fixed_order_references import relative
from validation.matching.fixed_order_references import sha
from validation.matching.fixed_order_references import tensor
from validation.matching.fermion.bc_majorana_llss import llss
from validation.matching.fermion.bc_majorana_llss import select_part
from validation.matching.fermion.bc_majorana_llss import stripped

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




# RunT3D2NativeLLSSAudit independent reference
runt3d2nativellssaudit__doc = 'Audit the archived D(-2) Matchete LLSS source at the fermion threshold.'



import argparse
import ast
from collections import Counter, defaultdict
from dataclasses import dataclass
import json
import math
from pathlib import Path
import re

import numpy as np

from validation.rge.background.contracts import decode_native
from validation.rge.background.contracts import encode_native
from validation.rge.background.contracts import generalbatch1api__read_json as runt3d2nativellssaudit__read_json
from validation.matching.NativeExpressionChecks import _direct_uv_integrals
from validation.matching.NativeExpressionChecks import split_matchete_sum
from validation.matching.NativeExpressionChecks import HBAR as runt3d2nativellssaudit__HBAR
from validation.matching.NativeExpressionChecks import COUPLING as runt3d2nativellssaudit__COUPLING
from validation.matching.NativeExpressionChecks import INDEX as runt3d2nativellssaudit__INDEX
from validation.matching.NativeExpressionChecks import native_lf111
from validation.matching.NativeExpressionChecks import arithmetic
from validation.matching.NativeExpressionChecks import relative as runt3d2nativellssaudit__relative
from validation.matching.scalar.joint_scalar_source import two_model_joint_scalar_batch9_B1_SUBDIR as B1_SUBDIR
from validation.matching.scalar.joint_scalar_source import two_model_joint_scalar_batch9_B2_SUBDIR as B2_SUBDIR
from validation.matching.scalar.joint_scalar_source import two_model_joint_scalar_batch9_insist as runt3d2nativellssaudit__insist
from validation.matching.scalar.joint_scalar_source import quartic_source_path
from validation.matching.scalar.joint_scalar_source import sha as runt3d2nativellssaudit__sha
from validation.matching.scalar.PhysicalClosureReference import (
    _baseline_reference_columns, numeric_quartic_source_channel,
)
from Numerical.matching.ScalarMatching import b0bar
from Numerical.matching.mass_basis.FermionMassBasis import _heavy_mass_basis_data
from validation.rge.wilson.RunT3GeneralWilsonBoundary import uv_from_json


MODEL = "D_-2"
YUKAWAS = ("y1", "y2", "y2Conj")
QUARTICS = ("lambda12Inv1", "lambdaT3ExtraQ001102I1")
SECTORS = ("Minus", "Plus")
runt3d2nativellssaudit__TOL = 1e-12
ROOT = Path(__file__).resolve().parents[3]

TRIPLET = "Index[d$$1, T3BSMd3]"
SCALAR = f"Field[NewScalar1, Scalar, {{{TRIPLET}}}, {{}}]"
WEAK = ("Index[d$$1, SU2L[fund]]", "Index[d$$2, SU2L[fund]]")
LEPTONS = tuple(
    f"Field[l, Fermion, {{{weak}, Index[d$${i}, Flavor]}}, {{}}]"
    for i, weak in enumerate(WEAK, start=1)
)
CG = {
    "PR": f"CG[Bar[T3MixCG], {{{WEAK[0]}, {WEAK[1]}, {TRIPLET}}}]",
    "PL": f"CG[T3MixCG, {{Bar[{WEAK[0]}], Bar[{WEAK[1]}], {TRIPLET}}}]",
}
SPINOR = {
    "PR": f"NCM[Bar[{LEPTONS[0]}], DiracProduct[GammaCC, Proj[1]], Transp[Bar[{LEPTONS[1]}]]]",
    "PL": f"NCM[Transp[{LEPTONS[1]}], DiracProduct[GammaCC, Proj[-1]], {LEPTONS[0]}]",
}


@dataclass(frozen=True)
class Term:
    sector: str
    chirality: str
    family: str
    component: str
    indices: tuple[tuple[int, str], ...]
    factors: tuple[tuple[str, bool, tuple[tuple[int, str], ...]], ...]
    expression: ast.expr






def parse_term(raw, *, tree):
    selected = [(sec, f"Field[T3Scalar2{sec}, Scalar, {{}}, {{}}]") for sec in SECTORS]
    sector, scalar2 = next((sec, name) for sec, name in selected if name in raw)
    chirality = "PL" if "Proj[-1]" in raw else "PR"
    scalar1 = f"Bar[{SCALAR}]" if chirality == "PL" else SCALAR
    expr = raw
    for tensor in (scalar1, scalar2, CG[chirality], SPINOR[chirality]):
        runt3d2nativellssaudit__insist(expr.count(tensor) == 1, f"Unexpected {chirality}/{sector} LLSS tensor")
        expr = expr.replace(tensor, "1")
    runt3d2nativellssaudit__insist(expr.count("hbar") == (0 if tree else 1), "LLSS loop-order mismatch")
    epsilon_count, log_count, lf_count = (expr.count(s) for s in ("ϵ", "Log[", "LF["))
    runt3d2nativellssaudit__insist(epsilon_count + log_count + lf_count <= 1, "Unexpected Laurent structure")
    if epsilon_count:
        runt3d2nativellssaudit__insist(re.search(r"/\((?:(?:\d+|Sqrt\[\d+\])\*)*ϵ\*", expr) is not None,
               "Unsupported dimensional-regulator denominator")
        expr = expr.replace("ϵ*", "")
    component = ("tree" if tree else "pole" if epsilon_count else "log" if log_count
                 else "two_mass" if lf_count else "constant")

    factors = []

    def factor(match):
        barred, name, labels = match.groups()
        indices = tuple((int(i), kind) for i, kind in runt3d2nativellssaudit__INDEX.findall(labels))
        signature = tuple(kind for _, kind in indices)
        if name in YUKAWAS:
            runt3d2nativellssaudit__insist(signature == ("Flavor", "NFlavor"), f"Bad Yukawa indices for {name}")
        elif name == "MF":
            runt3d2nativellssaudit__insist(signature == ("NFlavor",) and not barred, "Bad heavy mass index")
        else:
            runt3d2nativellssaudit__insist(name in QUARTICS and not indices, f"Unsupported native coupling {name}")
        token = f"c{len(factors)}"
        factors.append((name, bool(barred), indices))
        return token

    expr = runt3d2nativellssaudit__COUPLING.sub(factor, expr)
    names = Counter(name for name, _, _ in factors)
    quartics = [name for name in QUARTICS if name in names]
    counts = names["y1"], names["y2"] + names["y2Conj"]
    if tree:
        runt3d2nativellssaudit__insist(not quartics and counts == (1, 1), "Unrecognized tree LLSS family")
        family = "tree"
    elif quartics:
        runt3d2nativellssaudit__insist(len(quartics) == 1 and names[quartics[0]] == 1 and counts == (1, 1),
               "Unrecognized two-Yukawa quartic LLSS family")
        family = quartics[0]
    else:
        runt3d2nativellssaudit__insist(counts in {(3, 1), (1, 3)}, "Unrecognized four-Yukawa LLSS family")
        family = "y1_cubic" if counts == (3, 1) else "y2_sector_cubic"

    if lf_count:
        expr, count = re.subn(r"LF\[\{(c\d+), (c\d+)\}, \{1, 1, 1\}\]", r"lf(\1, \2)", expr)
        runt3d2nativellssaudit__insist(count == 1, "Unrecognized Matchete two-mass LF")
    indices = {(i, kind) for _, _, labels in factors for i, kind in labels}
    external = ((1, "Flavor"), (2, "Flavor"))
    runt3d2nativellssaudit__insist(set(external) <= indices, "Missing ordered external flavour")
    internal = tuple(sorted(indices - set(external)))
    runt3d2nativellssaudit__insist(set(internal) <= {(3, "Flavor"), (1, "NFlavor"), (2, "NFlavor")},
           "Unexpected internal flavour label")
    expr = expr.replace("μbar2", "mu2").replace("^", "**")
    expr = expr.replace("Sqrt[", "sqrt(").replace("Log[", "log(").replace("]", ")")
    # Every other Mathematica head must have been matched explicitly above.
    runt3d2nativellssaudit__insist("[" not in expr and "{" not in expr, "Unsupported native LLSS factor")
    return Term(sector, chirality, family, component, external + internal,
                tuple(factors), ast.parse(expr, mode="eval").body)


def project(terms, values, mu, *, log_slope=False):
    result = defaultdict(lambda: np.zeros((3, 3), dtype=complex))
    grids = {}
    functions = {"sqrt": math.sqrt, "lf": native_lf111,
                 "log": (lambda arg: np.ones_like(arg)) if log_slope else np.log}
    for term in terms:
        n = len(term.indices)
        if n not in grids:
            grids[n] = np.indices((3,) * n, sparse=True)
        labels = dict(zip(term.indices, grids[n]))
        scalars = {"I": 1j, "hbar": runt3d2nativellssaudit__HBAR, "mu2": mu**2}
        for pos, (name, barred, indices) in enumerate(term.factors):
            value = values[name]
            if indices:
                value = value[tuple(labels[index] for index in indices)]
            scalars[f"c{pos}"] = np.conjugate(value) if barred else value
        arr = np.broadcast_to(arithmetic(term.expression, scalars, functions), (3,) * n)
        result[term.sector, term.chirality, term.family, term.component] += arr.sum(
            axis=tuple(range(2, n))
        )
    runt3d2nativellssaudit__insist(all(np.isfinite(value).all() for value in result.values()),
           "Nonfinite projected native LLSS matrix")
    return dict(result)




def audit_projection(terms, values, mu):
    projected = project(terms, values, mu)
    logs = [term for term in terms if term.component == "log"]
    slopes = project(logs, values, mu, log_slope=True)
    delta = 0.41
    shifted = project(logs, values, mu * math.exp(delta / 2))
    y1, y2, extra = (values[name] for name in YUKAWAS)
    phases = np.exp(1j * np.array([0.18, -0.71, 0.35]))
    rephased = project(terms, {**values, "y1": y1 * phases.conj(),
                               "y2": y2 * phases, "y2Conj": extra * phases}, mu)
    basic = (y1 / values["MF"]) @ y2.T
    alternate = (y1 / values["MF"]) @ extra.T
    checks = {
        "tree_split_projection": max(
            runt3d2nativellssaudit__relative(projected[sector, "PR", "tree", "tree"], wanted)
            for sector, wanted in {
                "Minus": (basic + alternate) / math.sqrt(2),
                "Plus": -1j * (basic - alternate) / math.sqrt(2),
            }.items()
        ),
        "explicit_PL_PR_conjugacy": max(
            runt3d2nativellssaudit__relative(matrix, projected[key[0], "PL", key[2], key[3]].conj())
            for key, matrix in projected.items() if key[1] == "PR"
        ),
        "log_slope_vs_pole": max(
            runt3d2nativellssaudit__relative(slope, projected[key[0], key[1], key[2], "pole"])
            for key, slope in slopes.items()
        ),
        "scale_shift_vs_pole": max(
            runt3d2nativellssaudit__relative(shifted[key] - projected[key], delta * slope)
            for key, slope in slopes.items()
        ),
        "Dirac_mass_eigenstate_rephasing": max(
            runt3d2nativellssaudit__relative(matrix, rephased[key]) for key, matrix in projected.items()
        ),
    }
    runt3d2nativellssaudit__insist(max(checks.values()) < runt3d2nativellssaudit__TOL, f"Native LLSS projection mismatch: {checks}")
    return checks


def log_kernel_check(masses):
    # Feynman-parameter representation of LF111, with equal/near-equal masses.
    x, weights = np.polynomial.legendre.leggauss(24)
    x, weights = (1 + x) / 2, weights / 2
    m1 = np.append(masses, [masses[0], masses[0]])
    m2 = np.array([masses[1], masses[2], masses[0], masses[0], masses[0] * (1 + 1e-12)])
    wanted = -np.sum(weights / (x * m1[:, None] ** 2 + (1 - x) * m2[:, None] ** 2), axis=1)
    error = runt3d2nativellssaudit__relative(native_lf111(m1, m2), wanted)
    runt3d2nativellssaudit__insist(error < runt3d2nativellssaudit__TOL, f"Native LF111 kernel mismatch: {error:.3g}")
    return error


def portal_subset_audit(terms, values, mu, scalar_m2, families=QUARTICS):
    """Close the two isolated quartic insertions in the native split basis."""
    y1, y2, extra = (values[name] for name in YUKAWAS)
    masses = values["MF"]
    minus = np.einsum("pr,qr->rpq", y1, y2 + extra) / math.sqrt(2)
    plus = -1j * np.einsum("pr,qr->rpq", y1, y2 - extra) / math.sqrt(2)
    tree_numerator = np.stack((minus, plus))
    portal = values[QUARTICS[0]]
    e = values[QUARTICS[1]]
    # Derivatives of c12 |S2|^2 + e (S2*)^2 + e* S2^2 with respect
    # to the two real legs. The S1†S1 pair carries the identity.
    kernels = {QUARTICS[0]: portal * np.eye(2),
               QUARTICS[1]: 2 * np.array([[e.real, e.imag], [e.imag, -e.real]])}
    radial = np.array([[_direct_uv_integrals(scalar_m2[0], b, m)[1] for m in masses]
                       for b in scalar_m2[1:]])
    bubble = np.array([b0bar(scalar_m2[0], b, mu) for b in scalar_m2[1:]])
    projected = project([term for term in terms if term.family in families], values, mu)
    output = {}
    for family in families:
        kernel = kernels[family]
        contraction = runt3d2nativellssaudit__HBAR * np.einsum("ab,brpq->arpq", kernel, tree_numerator)
        pole = -contraction / masses[None, :, None, None]
        hard = pole * (1 + 2 * np.log(mu / masses))[None, :, None, None]
        soft = -pole * bubble[:, None, None, None]
        direct = contraction * radial[:, :, None, None]
        observed_pole = np.stack([projected[s, "PR", family, "pole"] for s in SECTORS])
        observed_hard = np.stack([sum(projected[s, "PR", family, k] for k in ("constant", "log"))
                                  for s in SECTORS])
        errors = {
            "native_pole_vs_quartic_pair": runt3d2nativellssaudit__relative(observed_pole, pole.sum(axis=1)),
            "native_regular_vs_quartic_pair": runt3d2nativellssaudit__relative(observed_hard, hard.sum(axis=1)),
            "hard_plus_soft_vs_direct_UV_leading_power": runt3d2nativellssaudit__relative(
                observed_hard + soft.sum(axis=1), direct.sum(axis=1)
            ),
        }
        runt3d2nativellssaudit__insist(max(errors.values()) < runt3d2nativellssaudit__TOL, f"D(-2) quartic closure failed for {family}: {errors}")
        output[family] = {**errors, "regular_PR_frobenius_GeVinv": float(np.linalg.norm(observed_hard))}
    return output


def archived_cross_portal(root, native, provenance):
    # Both flavour-independent scalar pairs carry the identity. A unitary
    # change of triplet basis leaves the norm polynomial invariant.
    path = quartic_source_path(root, MODEL)
    seed = runt3d2nativellssaudit__read_json(path)
    provenance["unsplit_scalar_quartic_seed"] = runt3d2nativellssaudit__sha(path)
    rows = [row for row in seed["ScalarQuarticTerms"]
            if "Coupling[lambda12Inv1," in row["TermInputForm"]]
    runt3d2nativellssaudit__insist(len(rows) == 1, "Expected a single D(-2) ordinary cross portal invariant")
    matchete = numeric_quartic_source_channel(seed, rows, MODEL, QUARTICS[0])
    rgbeta = _baseline_reference_columns(MODEL)["lambda12"]
    error = runt3d2nativellssaudit__relative(matchete, -rgbeta)
    runt3d2nativellssaudit__insist(error < runt3d2nativellssaudit__TOL, f"D(-2) ordinary portal normalization changed: {error:.3g}")
    coupling = decode_native(native["lambda12"]).item()
    runt3d2nativellssaudit__insist(math.isfinite(coupling.real) and abs(coupling.imag) < runt3d2nativellssaudit__TOL,
           "Expected a finite real RGBeta cross portal")
    return -coupling.real, error


def native_split_scalar_squared_masses(values):
    """Read the RGBeta potential in the fixed Matchete real/imaginary frame."""
    m1, m2, kappa = (complex(values[name]) for name in ("mS1Sq", "mS2Sq", "muT3GeneralS2Sq"))
    runt3d2nativellssaudit__insist(max(abs(x.imag) for x in (m1, m2, kappa)) < runt3d2nativellssaudit__TOL,
           "Saved benchmark requires a complex S2 mass rotation")
    # RGBeta V2=κ S2†²+h.c. and Matchete L2=+κ_mat S2†²+h.c.
    # In the unchanged S2 frame κ_mat=-κ; Minus denotes the real component.
    masses = (m1.real, m2.real + 2 * kappa.real, m2.real - 2 * kappa.real)
    runt3d2nativellssaudit__insist(np.isfinite(masses).all() and min(masses) > 0, "Nonpositive scalar mass")
    return masses


def read_terms(root):
    base = root / B2_SUBDIR / MODEL
    data = base / "native_matching" / "data"
    paths = {
        "native_tree": data / "eft1_after_F_tree_inputform.txt",
        "native_loop": data / "eft1_after_F_one_loop_inputform.txt",
        "native_ledger": base / "one_loop_operator_ledger.json",
        "native_seed": data / "eft1_after_F_wilson_seed.json",
    }
    provenance = {name: runt3d2nativellssaudit__sha(path) for name, path in paths.items()}
    ledger = runt3d2nativellssaudit__read_json(paths["native_ledger"])
    runt3d2nativellssaudit__insist(ledger["source_sha256"].lower() == provenance["native_loop"],
           "Current native loop text differs from its archived ledger")
    seed = runt3d2nativellssaudit__read_json(paths["native_seed"])
    runt3d2nativellssaudit__insist(seed["IntegratedFields"] == ["F"] and seed["ActiveHeavyFields"] == ["S1", "S2"],
           "Native threshold is not the all-fermion match with both scalars active")
    counts = {}
    terms = []
    for name, tree, expected in (("native_tree", True, 8), ("native_loop", False, 352)):
        raw = split_matchete_sum(paths[name].read_text(encoding="utf-8-sig"))
        lepton_terms = [row for row in raw if "GammaCC" in row]
        selected = [row for row in lepton_terms if SCALAR in row or "Field[T3Scalar2" in row]
        runt3d2nativellssaudit__insist(len(selected) == expected, f"Native {name} LLSS inventory changed")
        terms.extend(parse_term(row, tree=tree) for row in selected)
        counts[name] = {"all_terms": len(raw), "llss_terms": len(selected)}
    runt3d2nativellssaudit__insist(ledger["term_count"] == counts["native_loop"]["all_terms"] and
           ledger["sector_counts"]["CandidateLeptonNumberViolatingLLScalarScalar"] == 352,
           "Native LLSS ledger inventory differs from the source")
    inventory = Counter(item.component for item in terms)
    runt3d2nativellssaudit__insist(inventory == {"tree": 8, "pole": 112, "log": 112, "constant": 112, "two_mass": 16},
           f"Unexpected native LLSS Laurent inventory: {inventory}")
    counts["components"] = dict(inventory)
    counts["by_sector_chirality_family_component"] = dict(
        Counter("/".join((item.sector, item.chirality, item.family, item.component))
                for item in terms)
    )
    return terms, provenance, counts


def runt3d2nativellssaudit__audit(root):
    terms, provenance, counts = read_terms(root)
    path = root / B1_SUBDIR / MODEL / "fermion_matching_input.json"
    endpoint = runt3d2nativellssaudit__read_json(path)
    runt3d2nativellssaudit__insist(endpoint["model"] == MODEL and endpoint["all_heavy_fermions_to_integrate_out_together"]
           and endpoint["both_heavy_scalar_multiplets_remain_light"],
           "Saved endpoint does not specify the required fermion threshold")
    provenance["fermion_matching_input"] = runt3d2nativellssaudit__sha(path)
    native = endpoint["native_uv_rgbeta_couplings_at_muF"]
    mu = float(endpoint["scale_GeV"])
    runt3d2nativellssaudit__insist(math.isfinite(mu) and mu > 0, "Invalid fermion threshold scale")
    uv = uv_from_json(MODEL, native, mu_f=mu)
    mass, y1, y2, extra = uv.MF, uv.y1, uv.y2, uv.general_couplings["y2Conj"]
    runt3d2nativellssaudit__insist(all(matrix.shape == (3, 3) and np.isfinite(matrix).all()
               for matrix in (mass, y1, y2, extra)), "Expected four finite 3x3 matrices")
    basis = _heavy_mass_basis_data(uv, offdiagonal_atol=0., imaginary_atol=0.,
                                  takagi_residual_rtol=runt3d2nativellssaudit__TOL, takagi_residual_atol=runt3d2nativellssaudit__TOL)
    # y2 and y2Conj share Fc. Both rotate with V for MF = U D V†.
    extra_rot = extra @ basis.right_rotation if basis.right_rotation is not None else extra
    archived = {"MF": basis.masses_gev, "y1": basis.y1, "y2": basis.y2, "y2Conj": extra_rot,
                **dict.fromkeys(QUARTICS, 0j)}
    rng = np.random.default_rng(4192)
    probe = {name: 0.15 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
             for name in YUKAWAS}
    probe.update({"MF": basis.masses_gev, QUARTICS[0]: -0.19, QUARTICS[1]: 0.13 + 0.17j})
    checks = audit_projection(terms, probe, mu)
    kernel_error = log_kernel_check(basis.masses_gev)
    scalar_m2 = native_split_scalar_squared_masses({
        name: decode_native(native[name]).item()
        for name in ("mS1Sq", "mS2Sq", "muT3GeneralS2Sq")
    })
    portal_checks = portal_subset_audit(terms, probe, mu, scalar_m2)
    portal_coupling, portal_map_error = archived_cross_portal(root, native, provenance)
    benchmark_portal_checks = portal_subset_audit(
        terms, {**archived, QUARTICS[0]: portal_coupling}, mu, scalar_m2, families=QUARTICS[:1]
    )

    # Modular source response samples preserve phases without identifying
    # Matchete quartic coordinates with similar-looking RGBeta names.
    source_matrices = project(terms, archived, mu)
    response = {}
    for name, orientations in zip(QUARTICS, ((1,), (1, 1j))):
        rows = [term for term in terms if term.family == name]
        response[name] = {
            "real" if val == 1 else "imag": {
                "/".join(key): matrix for key, matrix in project(rows, {**archived, name: val}, mu).items()
            }
            for val in orientations
        }
    tree = [source_matrices[sector, "PR", "tree", "tree"] for sector in SECTORS]
    inverse_mass = np.linalg.inv(mass).T
    expected = tuple(y1 @ inverse_mass @ y.T for y in (y2, extra))
    basis_error = max(
        runt3d2nativellssaudit__relative(tree[0], (expected[0] + expected[1]) / math.sqrt(2)),
        runt3d2nativellssaudit__relative(tree[1], -1j * (expected[0] - expected[1]) / math.sqrt(2)),
    )
    runt3d2nativellssaudit__insist(basis_error < runt3d2nativellssaudit__TOL, f"UV flavour-basis tree comparison failed: {basis_error:.3g}")
    finite = np.stack([
        sum(matrix for key, matrix in source_matrices.items()
            if key[0] == sector and key[1] == "PR" and key[2].endswith("cubic") and key[3] != "pole")
        for sector in SECTORS
    ])
    ratio = float(np.linalg.norm(finite) / np.linalg.norm(tree))
    return {
        "model": MODEL, "status": "ArchivedNativeLLSSSourceAuditPassed",
        "muF_GeV": mu, "MF_singular_values_GeV": basis.masses_gev.tolist(),
        "source_sha256": provenance, "term_inventory": counts,
        "relative_residuals_complex_probe": checks,
        "isolated_quartic_closure_at_probe_native_couplings": portal_checks,
        "ordinary_cross_portal_at_archived_endpoint": {
            "convention": "lambda12Inv1 = -lambda12",
            "native_coupling": portal_coupling,
            "potential_tensor_map_relative_residual": portal_map_error,
            **benchmark_portal_checks[QUARTICS[0]],
        },
        "archived_scalar_squared_masses_GeV2": dict(zip(("S1", *SECTORS), scalar_m2)),
        "LF111_quadrature_relative_residual": kernel_error,
        "mass_basis_tree_relative_residual": basis_error,
        "archived_y2Conj_frobenius": float(np.linalg.norm(extra)),
        "raw_four_yukawa_regular_over_tree_frobenius": ratio,
        "raw_four_yukawa_regular_PR_GeVinv_by_real_scalar": encode_native(dict(zip(SECTORS, finite))),
        "source_matrices_GeVinv": encode_native({"/".join(key): val for key, val in source_matrices.items()
                                                 if key[2] not in QUARTICS}),
        "unit_native_quartic_source_response_GeVinv": encode_native(response),
        "matrix_convention": (
            "Ordered external d$$1,d$$2 flavour labels in the two explicit GammaCC "
            "orbits. Matchete source CG and spinor structures are kept factored out."
        ),
        "regular_part_definition": "Constant + explicit scale log + finite two-mass LF at muF.",
        "archived_source_contains_explicit_gauge_llss_monomials": False,
        "physical_msbar_LLSS_boundary_certified": False,
        "C5_transport_performed": False,
        "pending": [
            "Identify the extra scalar portal coordinate lambdaT3ExtraQ001102I1 between Matchete and RGBeta.",
            "Match the GammaCC operator to a common signed Weyl basis.",
            "Verify the EFT1 soft subtraction, local counterterms and field redefinitions.",
            "Check the renormalised boundary against an independent same-point UV calculation.",
        ],
    }


def runt3d2nativellssaudit__main():
    parser = argparse.ArgumentParser(description=runt3d2nativellssaudit__doc)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = runt3d2nativellssaudit__audit(ROOT)
    output = args.output
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    counts = report["term_inventory"]["components"]
    print(f"D(-2) archived native LLSS source audit: PASSED ({sum(counts.values())} terms)")
    print(f"Explicit log slope vs pole: {report['relative_residuals_complex_probe']['log_slope_vs_pole']:.3e}")
    print(f"Finite two-mass LF vs quadrature: {report['LF111_quadrature_relative_residual']:.3e}")
    portal = report["isolated_quartic_closure_at_probe_native_couplings"]
    for name, errors in portal.items():
        print(f"{name} hard + soft vs direct UV: {errors['hard_plus_soft_vs_direct_UV_leading_power']:.3e}")
    benchmark = report["ordinary_cross_portal_at_archived_endpoint"]
    print(f"Archived ordinary cross portal hard + soft vs direct UV: {benchmark['hard_plus_soft_vs_direct_UV_leading_power']:.3e}")
    print(f"Raw four-Yukawa regular/tree LLSS norm ratio: {report['raw_four_yukawa_regular_over_tree_frobenius']:.3e}")
    print("Renormalised LLSS boundary and induced C5: pending")
    print(f"Report: {output}")



def _v59_entry_RunT3D2NativeLLSSAudit():
    runt3d2nativellssaudit__main()


if __name__ == "__main__":
    main()

