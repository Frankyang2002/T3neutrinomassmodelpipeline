"""Audit the signed archived baseline Higgs-portal topology in all 16 models."""

from __future__ import annotations

import argparse
import json
from collections import Counter
from itertools import permutations
from pathlib import Path

import numpy as np
import sympy as sp

from Numerical.joint_scalar_matching.adapter import ALL_MODELS
from Numerical.parallel_t3.background.general_batch1_api import read_json
from Numerical.parallel_t3.complete.a4_direct_hard_soft import _direct_uv_integrals, split_matchete_sum
from Numerical.parallel_t3.threshold.matching import b0bar, project_master
from Numerical.parallel_t3.wilson.coordinates import symmetrize
from Numerical.running.GeneralT3OrderedTensor import REPRESENTATIONS, RealScalarBasis, project_ordered_term
from RGE.running.intermediate.GeneralEFT1SevenTermFlow import Couplings, master_beta
from RGE.running.intermediate.ScalarOnlyTensorAdapters import build_eft1_quartic_tensor
from scripts.CheckT3BCMajoranaIndexedLLSS import LEPTON
from scripts.RunT3BCMajoranaLLSSQuarticAudit import (
    COUPLING, EPSILON, HBAR, INDEX, ROOT, insist, relative, select_part, sha, stripped,
)

MASSES = np.array([101000.0, 112000.0, 130000.0])
SCALAR_SQUARES = np.array([930.0, 1250.0]) ** 2
MU_F, MU_S = 100000.0, 1400.0
PORTAL = 0.21 + 0.13j
TOL = 1e-10


def original_basis(model):
    d1, d2, _ = REPRESENTATIONS[model[0]]
    return RealScalarBasis(
        model, {"H": 2, "NewScalar1": d1, "NewScalar2": d2}, frozenset(),
        {"H": 1, "NewScalar1": 5, "NewScalar2": 5 + 2 * d1}, 4 + 2 * (d1 + d2),
    )


def select_rows(path, scalar_names):
    return [row for row in split_matchete_sum(path.read_text(encoding="utf-8-sig"))
            if "GammaCC" in row and row.count("Field[l, Fermion,") == 2
            and sum(row.count(f"Field[{s}, Scalar") for s in scalar_names) == 2]


def tensor(row, registry, basis, values, part, *, insertion_name="lambdaT3", insertion_value=PORTAL):
    """Project a tree or two-Yukawa one-loop monomial in the archive basis."""
    chirality = "PL" if "Proj[-1]" in row else "PR"
    insist(row.count("Proj[-1]") + row.count("Proj[1]") == 1, "Unexpected Lorentz operator")
    canonical = stripped(row)
    external = list(map(int, LEPTON.findall(canonical)))
    insist(set(external) == {1, 2}, "Missing distinct external flavours")
    seen = {}
    insertion = 1.0
    couplings = COUPLING.findall(canonical)
    names = Counter(name for _, name, _ in couplings)
    if part != "tree" and insertion_name == "lambdaT3":
        insist(names == {"y1": 1, "y2": 1, "MF": 1, "lambdaT3": 1},
               f"Unexpected hard LLHH couplings {names}")
    else:
        # Majorana exchange permits y1-y1 and y2-y2 as well as y1-y2.
        has_insertion = int(part != "tree")
        insist(names["MF"] == 1 and names["y1"] + names["y2"] == 2
               and names[insertion_name] == has_insertion and len(couplings) == 3 + has_insertion,
               f"Unexpected LLSS couplings {names}")
    for bar, name, labels in couplings:
        if name in values:
            inds = INDEX.findall(labels)
            insist(bool(bar) == (chirality == "PL") and len(inds) == 2 and
                   inds[0][1] == "Flavor" and inds[1] == ("1", "NFlavor"),
                   "Unexpected Yukawa conjugation or mass index")
            seen[int(inds[0][0])] = values[name].conj() if bar else values[name]
        elif name == insertion_name:
            insist(not labels, "Unexpected insertion flavour labels")
            insertion = insertion_value.conjugate() if bar else insertion_value
        else:
            insist(not labels and not bar, "Expected one symbolic archive mass")
    insist(set(seen) == {1, 2}, "Incomplete LLSS/LLHH flavour factor")
    insist(canonical.count("hbar") == int(part != "tree"), "Unexpected loop order")
    source = COUPLING.sub("1", canonical).replace("hbar*", "")
    operator = {
        "operator_template_unit_flavor_inputform": source,
        "source_index": 0,
        "ordered_flavour_matrix_gev_inv": {
            "real": np.ones((3, 3)).tolist(),
            "imag": np.zeros((3, 3)).tolist(),
        },
    }
    geom = project_ordered_term(operator, registry, basis.model, component_basis=basis)
    group = np.zeros((2, 2, basis.total_dimension, basis.total_dimension), complex)
    for item in geom["components"]:
        i, j = (k - 1 for k in item["lepton_su2"])
        a, b = (k - 1 for k in item["scalar_real"])
        val = item["ordered_flavour_coefficient_gev_inv"]
        group[i, j, a, b] += complex(val["real"][0][0], val["imag"][0][0])
    flavour = np.einsum("pr,qr->rpq", seen[external[0]], seen[external[1]])
    out = np.einsum("rpq,ijab->rpiqjab", flavour, group).reshape(
        len(MASSES), 6, 6, basis.total_dimension, basis.total_dimension
    )
    return chirality, insertion * np.stack([symmetrize(c) for c in out])


def portal_tensor(seed, d1, d2):
    rows = [row for row in seed["ScalarQuarticTerms"]
            if "Coupling[lambdaT3," in row["TermInputForm"]]
    insist(len(rows) == 2, "Expected native portal and its Hermitian conjugate")
    return quartic_tensor(seed, rows, d1, d2, "lambdaT3", PORTAL)


def quartic_tensor(seed, rows, d1, d2, name, coupling):
    """Convert one potential direction to the symmetric real quartic tensor."""
    sparse = build_eft1_quartic_tensor({**seed, "ScalarQuarticTerms": rows}, d_s1=d1, d_s2=d2)
    size = 4 + 2 * (d1 + d2)
    q = np.zeros((size,) * 4)
    for key, v in sparse.nonzero_items():
        value = complex(v.subs(sp.Symbol(name), coupling))
        insist(abs(value.imag) < TOL, "Potential is not real")
        for idx in set(permutations(i - 1 for i in key)):
            q[idx] = value.real
    return q


def matrix(a):
    master = a.reshape(3, 2, 3, 2, 4, 4).transpose(0, 2, 1, 3, 4, 5)
    return project_master(master, tolerance=TOL)[0]


def encode(a):
    return {"real": a.real.tolist(), "imag": a.imag.tolist()}


def archived_data_dir(model):
    family, alpha = model.split("_")
    alpha = int(alpha)
    signed_alpha = f"{'m' if alpha < 0 else 'p'}{abs(alpha)}"
    return ROOT / "output/full16_symbolic" / f"T3_{family}_alpha_{signed_alpha}" / "data"


def model_audit(model, values):
    path = archived_data_dir(model)
    tree_path = path / "eft1_after_F_tree_inputform.txt"
    loop_path = path / "eft1_after_F_one_loop_inputform.txt"
    wilson_seed = path / "eft1_after_F_wilson_seed.json"
    quartic_seed = path / "eft1_after_F_scalar_quartic_seed.json"
    wilson, quartic = read_json(wilson_seed), read_json(quartic_seed)
    for source in (wilson, quartic):
        insist(source["IntegratedFields"] == ["F"] and source["ActiveHeavyFields"] == ["S1", "S2"],
               "Unexpected EFT stage")
    registry = {record["Name"]: record for record in quartic["CGRegistry"]}
    registry.update({record["Name"]: record for record in wilson["CGRegistry"]})
    registry.setdefault(EPSILON["Name"], EPSILON)
    d1, d2, _ = REPRESENTATIONS[model[0]]
    basis = original_basis(model)
    q_full = portal_tensor(quartic, d1, d2)
    q = q_full[:4, :4, 4:, 4:]

    tree_terms = select_rows(tree_path, ("NewScalar1", "NewScalar2"))
    hard_terms = select_rows(loop_path, ("H",))
    parts = ("constant", "pole", "log")
    hard_inventory = Counter(("PL" if "Proj[-1]" in r else "PR", select_part(r)) for r in hard_terms)
    insist(hard_inventory == {(c, p): 1 for c in ("PL", "PR") for p in parts},
           "Unexpected LLHH one-loop source inventory")
    tree = {}
    hard = {}
    for row in tree_terms:
        chi, val = tensor(row, list(registry.values()), basis, values, "tree")
        tree[chi] = tree.get(chi, 0.0) + val
    for row in hard_terms:
        part = select_part(row)
        chi, val = tensor(row, list(registry.values()), basis, values, part)
        hard[chi, part] = val[:, :, :, :4, :4]
    checks = {
        "tree_PL_PR": relative(tree["PL"], tree["PR"].conj()),
        "hard_PL_PR": max(relative(hard["PL", part], hard["PR", part].conj()) for part in parts),
        "hard_finite_equals_pole_and_log": max(
            relative(hard["PL", "constant"], hard["PL", part]) for part in ("pole", "log")
        ),
    }
    tree_by_f = tree["PL"][:, :, :, 4:, 4:]
    per_f = 0.5 * np.einsum("rijab,ABab->rijAB", tree_by_f, q)
    hard_by_f = hard["PL", "constant"]
    checks["hard_archive_vs_half_portal_contraction"] = relative(per_f, hard_by_f)
    tree_wilson = np.einsum("rijab,r->ijab", tree["PL"], 1/MASSES)
    zero_y = np.zeros((6, 6, basis.total_dimension))
    beta_hh = master_beta(tree_wilson, Couplings(zero_y, q_full, ()))["scalar_pair"][:, :, :4, :4]
    checks["EFT1_log_vs_portal_contraction"] = relative(
        beta_hh, 2 * np.einsum("rijAB,r->ijAB", per_f, 1 / MASSES)
    )

    species = np.repeat(np.arange(2), (2 * d1, 2 * d2))
    radial = np.array([[[_direct_uv_integrals(a, b, m) for b in SCALAR_SQUARES]
                        for a in SCALAR_SQUARES] for m in MASSES])
    radial = radial[:, species[:, None], species[None, :], :]
    exact, direct = (
        -0.5 * HBAR * np.einsum("rijab,ABab,rab->ijAB", tree_by_f, q, radial[..., i], optimize=True)
        for i in (0, 1)
    )

    def assemble(mu_f, mu_s):
        hard_mass_weight = (1 + 2 * np.log(mu_f / MASSES)) / MASSES
        f = HBAR * np.einsum("rijAB,r->ijAB", hard_by_f, hard_mass_weight)
        mixing = HBAR * beta_hh * np.log(mu_s / mu_f)
        b = np.array([[b0bar(a, c, mu_s) for c in SCALAR_SQUARES] for a in SCALAR_SQUARES])
        soft = -0.5 * HBAR * np.einsum(
            "ijab,ABab,ab->ijAB", tree_wilson[:, :, 4:, 4:], q, b[species[:, None], species[None, :]]
        )
        return f, mixing, soft

    f, log, soft = assemble(MU_F, MU_S)
    sequential = f + log + soft
    checks["sequential_vs_UV_radial_leading_power"] = relative(sequential, direct)
    checks["fermion_matching_scale_variation"] = relative(sum(assemble(0.91 * MU_F, MU_S)), sequential)
    checks["scalar_matching_scale_variation"] = relative(sum(assemble(MU_F, 1.33 * MU_S)), sequential)
    c5 = {name: encode(matrix(x)) for name,x in (
        ("F_hard", f), ("EFT1_log", log), ("S_finite", soft), ("strict", sequential),
        ("UV_radial_leading_power", direct), ("UV_radial_exact", exact),
    )}
    insist(max(checks.values()) < TOL, f"{model}: signed portal checks failed {checks}")
    return {
        "checks": checks,
        "baseline_tree_terms": len(tree_terms),
        "hard_LLHH_Laurent_terms": len(hard_terms),
        "exact_vs_leading_power": relative(exact, direct),
        "C5_GeVinv": c5,
        "source_sha256": {p.name: sha(p) for p in (tree_path, loop_path, wilson_seed, quartic_seed)},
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
    results = {}
    for model in ALL_MODELS:
        row = model_audit(model, values)
        results[model] = row
        print(f"{model}: hard identity {row['checks']['hard_archive_vs_half_portal_contraction']:.3e}; "
              f"strict vs UV radial {row['checks']['sequential_vs_UV_radial_leading_power']:.3e}")
    report = {
        "status": "All16ArchivedSignedHiggsPortalPassed",
        "models": results,
        "scope": "Archived baseline Higgs-portal topology in original complex-scalar coordinates. "
                 "The split fermion masses are applied to the unique shared flavour label in the "
                 "two-Yukawa monomial. The direct radial integral uses the same source group tensor "
                 "as the matched tree exchange; the independent signed hard reference is the archived LLHH operator.",
        "probe": {
            "fermion_masses_GeV": MASSES.tolist(),
            "scalar_masses_GeV": np.sqrt(SCALAR_SQUARES).tolist(),
            "mu_F_GeV": MU_F,
            "mu_S_GeV": MU_S,
            "scalar_bilinears_GeV2": 0.0,
            "lambdaT3": {"real": PORTAL.real, "imag": PORTAL.imag},
            "yukawa_matrices": {name: encode(value) for name, value in values.items()},
        },
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Report: {args.output}")


if __name__ == "__main__":
    main()
