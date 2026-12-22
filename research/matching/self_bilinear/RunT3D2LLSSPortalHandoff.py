"""Match the isolated D(-2) LLSS scalar portals and project onto the scalar threshold."""

from __future__ import annotations


from RGE.general.GenerateGeneralT3RGBetaBasis import quartic_declaration_source

import argparse
import ast
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from research.parallel_t3.background.general_batch1_api import load_batch1
from research.parallel_t3.complete.two_model_native_laurent_batch11 import (
    ALL_SYMBOLS, SOFT_PATHS, parse_laurent,
)
from Numerical.matching.ScalarMatching import b0bar
from Numerical.matching.mass_basis.FermionMassBasis import _heavy_mass_basis_data
from research.running.GeneralT3DynamicFermionWilson import uv_from_json
from validation.rge.QuarticPrefactorAudit import compact, parse_permutations, scalar_component_prefactor
from validation.matching.RunT3D2NativeLLSSAudit import (
    B1_SUBDIR, B2_SUBDIR, HBAR, MODEL, QUARTICS, ROOT, SECTORS, TOL,
    archived_cross_portal, arithmetic, encode_native, insist, native_split_scalar_squared_masses,
    portal_subset_audit, project, read_json, read_terms, sha, split_matchete_sum,
)

MAT = QUARTICS[1]
RGB = "lambdaT3GeneralQ001102I1"
CG = "T3ExtraCGQ001102I1"
DECLARATIONS = Path("output/general_t3_stage22/rgbeta_native_declarations.json")
TENSORS = Path("output/parallel_t3/wilson/matchete_native_tensors.json")
MASS_SYMBOL = "muT3GeneralS2Sq"


def record(rows, symbol):
    selected = [row for row in rows if row["symbol"] == symbol]
    insist(len(selected) == 1, f"Expected a unique source record for {symbol}")
    return selected[0]


def split_lagrangian(path, minus, plus, mat_coupling):
    first = "Index[d$$1, T3BSMd3]"
    second = "Index[d$$2, T3BSMd3]"
    coupling = f"Coupling[{MAT}, {{}}, 0]"
    terms = [term for term in split_matchete_sum(path.read_text(encoding="utf-8-sig"))
             if coupling in term]
    insist(len(terms) == 6, "Expected six terms in the split extra-portal action")
    result = sp.S.Zero
    for term in terms:
        factors = (
            f"Bar[Field[NewScalar1, Scalar, {{{first}}}, {{}}]]",
            f"CG[{CG}, {{{first}, {second}}}]",
            f"Field[NewScalar1, Scalar, {{{second}}}, {{}}]",
        )
        for factor in factors:
            insist(term.count(factor) == 1, "Extra-portal triplet pair changed")
            term = term.replace(factor, "1")
        term = term.replace(f"Bar[{coupling}]", "cbar").replace(coupling, "c")
        term = term.replace("Field[T3Scalar2Minus, Scalar, {}, {}]", "u")
        term = term.replace("Field[T3Scalar2Plus, Scalar, {}, {}]", "v")
        expr = ast.parse(term.replace("^", "**"), mode="eval").body
        result += arithmetic(expr, {
            "u": minus, "v": plus, "c": mat_coupling,
            "cbar": sp.conjugate(mat_coupling), "I": sp.I,
        }, {})
    return sp.expand(result)


def quartic_conversion(root, provenance):
    paths = {
        "rgbeta_native_declarations": root / DECLARATIONS,
        "matchete_quartic_tensors": root / TENSORS,
        "rgbeta_extra_registration": quartic_declaration_source(root,"D_-2",allow_legacy_archive=True)[0],
        "rgbeta_representations": root / "RGE/running/rgbeta/T3RGBetaModel.wl",
        "rgbeta_quadratic_registration": root / "RGE/running/rgbeta/RunBetaFunctions.wl",
    }
    provenance.update({name: sha(path) for name, path in paths.items()})
    mat = record(read_json(paths["matchete_quartic_tensors"])["models"][MODEL]["tensors"], MAT)
    rgb = record(read_json(paths["rgbeta_native_declarations"])["models"][MODEL]["declarations"], RGB)
    insist(mat["species"] == ["S1", "S1dag", "S2dag", "S2dag"] and
           mat["dimensions"] == [3, 3, 1, 1] and
           mat["components"] == ["1", "0", "0", "0", "1", "0", "0", "0", "1"] and
           mat["potential_prefactor"] == "1", "Unexpected native Matchete portal tensor")
    fields = ("S1", "Bar[S1]", "Bar[S2]", "Bar[S2]")
    insist(compact(rgb["fields_inputform"]) == "{" + ",".join(fields) + "}" and
           compact(rgb["invariant_inputform"]) == "del[SU2L[S2],#1,#2]&" and
           compact(rgb["coupling_factor_inputform"]) == f"6*Matrix[{RGB}][##1]&" and
           rgb["self_conjugate"] is False, "RGBeta native portal declaration changed")
    arr = parse_permutations(rgb["unique_arrangements_inputform"])
    # Each saved permutation sends the field slots to argument positions.
    words = {tuple(fields[perm.index(i)] for i in range(1, 5)) for perm in arr}
    insist(len(arr) == len(words) == 12 and words == set(permutations(fields)),
           "RGBeta native portal permutation orbit changed")
    _, declaration, registration_hashes = quartic_declaration_source(root,"D_-2",allow_legacy_archive=True)
    registration = compact(declaration)
    provenance.update(registration_hashes)
    reps = compact(paths["rgbeta_representations"].read_text(encoding="utf-8-sig"))
    quadratic = compact(paths["rgbeta_quadratic_registration"].read_text(encoding="utf-8-sig"))
    insist(f"AddQuartic[{RGB},{{S1,Bar@S1,Bar@S2,Bar@S2}},"
           "GroupInvariant->(del[SU2L@S2,#1,#2]&),SelfConjugate->False]" in registration and
           "T3RGBetaRep[3]:=SU2L[S2]" in reps and
           "V2=mu2*(Bar[S])^2+h.c." in quadratic and
           f"AddScalarMass[{MASS_SYMBOL},{{Bar@S2,Bar@S2}}" in quadratic,
           "RGBeta source field conventions changed")

    u, v, c_re, c_im = sp.symbols("u v c_re c_im", real=True)
    c = c_re + sp.I * c_im
    path = root / B2_SUBDIR / MODEL / "native_matching/data/eft1_after_F_tree_inputform.txt"
    left = split_lagrangian(path, u, v, c)
    # S1†S1 factors out because both triplet tensors are the identity.
    # RGBeta's 6/24 includes the four canonical complex-field leg factors.
    # Factoring S1†S1 removes two of these legs, leaving 1/2.
    factor = scalar_component_prefactor(6, len(arr)) * 2
    potential = sp.expand(factor * (c * (u - sp.I * v)**2 + sp.conjugate(c) * (u + sp.I * v)**2))
    insist(left == potential and left != 0 and left != -potential,
           "Canonical real-field portal shapes or normalization differ")
    seed = read_json(path.with_name("eft1_after_F_wilson_seed.json"))["SelfBilinearMassBasis"]
    insist(seed["minus_field"] == "T3Scalar2Minus" and seed["plus_field"] == "T3Scalar2Plus" and
           seed["mass_relation"] == "Mminus^2=MS^2-2 Re(kappa); Mplus^2=MS^2+2 Re(kappa)",
           "Native self-bilinear mass convention changed")
    mass, kappa = sp.symbols("mass_squared kappa", real=True)
    rgbeta_v2 = mass * (u**2 + v**2) / 2 + kappa * potential.subs({c_re: 1, c_im: 0})
    insist(sp.hessian(rgbeta_v2, (u, v)) == sp.diag(mass + 2 * kappa, mass - 2 * kappa),
           "RGBeta potential failed the split-mass check")
    return {
        "operator": "(S1† S1) (S2†)^2 + h.c.",
        "matchete_coupling": MAT, "rgbeta_coupling": RGB, "matchete_from_rgbeta_factor": -1,
        "matchete_lagrangian_polynomial_per_S1_norm_sq": str(left),
        "rgbeta_potential_polynomial_per_S1_norm_sq": str(potential),
        "exact_signed_real_action_identity": True,
        "exact_RGBeta_split_mass_hessian": True,
        "field_convention": "Same complex S2 field in both actions, S2=(Minus+i Plus)/sqrt(2).",
        "triplet_intertwiner": "Any unitary basis change preserves S1† S1.",
    }


def snapshot(root, provenance):
    folder = root / B1_SUBDIR / MODEL
    trajectory = load_batch1(folder)
    provenance["batch1_manifest"] = sha(folder / "manifest.json")
    provenance["batch1_trajectory"] = sha(folder / "trajectories.npz")
    insist(trajectory.manifest["model"] == MODEL, "Saved trajectory model changed")
    endpoints = {}
    for threshold in ("fermion", "scalar"):
        path = folder / f"{threshold}_matching_input.json"
        raw = path.read_bytes()
        # Batch1 was archived on Windows. Accept the identical text in LF/CRLF.
        crlf = raw.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
        hashes = {sha256(x).hexdigest() for x in (raw, crlf)}
        insist(trajectory.manifest[f"{threshold}_matching_input_sha256"] in hashes,
               f"Saved {threshold} endpoint checksum mismatch")
        provenance[path.stem] = sha256(raw).hexdigest()
        endpoints[threshold] = read_json(path)
    f, s = endpoints["fermion"], endpoints["scalar"]
    insist(f["all_heavy_fermions_to_integrate_out_together"] is True and
           f["both_heavy_scalar_multiplets_remain_light"] is True and
           s["both_heavy_scalar_multiplets_to_integrate_out_together"] is True and
           0 < s["scale_GeV"] < f["scale_GeV"], "Saved threshold sequence changed")
    return f, s, trajectory.at_fermion_threshold(), trajectory.at_scalar_threshold()


def check_scalar_source(root, provenance):
    """Verify the normal and anomalous split-leg kernels symbolically."""
    path = root / SOFT_PATHS[MODEL]
    provenance["native_scalar_threshold"] = sha(path)
    regular, pole = parse_laurent(path.read_text(encoding="utf-8-sig"), MODEL)
    w, x, lam, extra, m1, minus, plus, scale, h = (
        ALL_SYMBOLS[n] for n in ("W12bar", "WExtrabar", "lam", "extrabar", "m1",
                                 "mminus", "mplus", "MUBAR2", "hbar")
    )

    def kernel(m):
        return 1 + (m1**2 * sp.log(scale / m1**2) - m**2 * sp.log(scale / m**2)) / (m1**2 - m**2)

    factor = -h / sp.sqrt(3)
    minus_vertex = (lam + extra) * (w + x)
    plus_vertex = (lam - extra) * (w - x)
    finite = factor * (minus_vertex * kernel(minus) + plus_vertex * kernel(plus))
    # Both expressions contain the same three native mass logarithms.
    identity = sp.cancel(regular - finite) == 0
    pole_identity = sp.cancel(pole - factor * (minus_vertex + plus_vertex)) == 0
    insist(identity and pole_identity, "Native split-scalar LLHH kernel changed")
    return {"exact_finite_identity": identity, "exact_pole_identity": pole_identity}


def source_scalar_projection(split_pr, scalar_m2, mu_s):
    """Finite ordered native LLHH response for each unit scalar Higgs portal."""
    w_minus, w_plus = split_pr
    w = (w_minus + 1j * w_plus).conj() / np.sqrt(2)
    x = (w_minus - 1j * w_plus).conj() / np.sqrt(2)
    b_minus, b_plus = (b0bar(scalar_m2[0], m, mu_s) for m in scalar_m2[1:])
    mean, diff = (b_minus + b_plus) / 2, (b_minus - b_plus) / 2
    coefficient = -2 * HBAR / np.sqrt(3)
    return {
        "per_unit_native_lambdaT3": coefficient * (w * mean + x * diff),
        "per_unit_conjugated_native_lambdaT3ExtraQ020101I1": coefficient * (w * diff + x * mean),
    }


def audit(root):
    terms, provenance, _ = read_terms(root)
    conversion = quartic_conversion(root, provenance)
    scalar_check = check_scalar_source(root, provenance)
    f, s, uv_values, eft_values = snapshot(root, provenance)
    mu_f, mu_s = float(f["scale_GeV"]), float(s["scale_GeV"])
    uv = uv_from_json(MODEL, f["native_uv_rgbeta_couplings_at_muF"], mu_f=mu_f)
    basis = _heavy_mass_basis_data(uv, offdiagonal_atol=0.0, imaginary_atol=0.0,
                                  takagi_residual_rtol=TOL, takagi_residual_atol=TOL)
    extra_y = uv.general_couplings["y2Conj"]
    if basis.right_rotation is not None:
        extra_y = extra_y @ basis.right_rotation
    ordinary, ordinary_map_error = archived_cross_portal(
        root, f["native_uv_rgbeta_couplings_at_muF"], provenance
    )
    extra = -complex(uv_values[RGB])
    values = {"MF": basis.masses_gev, "y1": basis.y1, "y2": basis.y2,
              "y2Conj": extra_y, QUARTICS[0]: ordinary, MAT: extra}
    f_m2 = native_split_scalar_squared_masses(uv_values)
    s_m2 = native_split_scalar_squared_masses(eft_values)
    checks = portal_subset_audit(terms, values, mu_f, f_m2)
    projected = project([term for term in terms if term.family in (*QUARTICS, "tree")], values, mu_f)
    tree = np.stack([projected[sec, "PR", "tree", "tree"] for sec in SECTORS])
    outputs = {}
    for family in QUARTICS:
        finite = np.stack([
            projected[sec, "PR", family, "constant"] + projected[sec, "PR", family, "log"]
            for sec in SECTORS
        ])
        outputs[family] = {
            "hard_plus_soft_checks": checks[family],
            "regular_PR_by_real_scalar_GeVinv": dict(zip(SECTORS, finite)),
            "finite_hard_over_tree_LLSS_frobenius": float(np.linalg.norm(finite) / np.linalg.norm(tree)),
            "ordered_native_LLHH_scalar_threshold_GeVinv": source_scalar_projection(finite, s_m2, mu_s),
        }
    return {
        "model": MODEL, "status": "D2IsolatedLLSSPortalBoundaryAndScalarThresholdChecked",
        "scale_GeV": {"fermion": mu_f, "scalar": mu_s},
        "extra_portal_conversion": conversion, "native_matchete_portals_muF": {QUARTICS[0]: ordinary, MAT: extra},
        "ordinary_portal_map_residual": ordinary_map_error,
        "mass_bilinear_conversion": "kappa_Matchete=-muT3GeneralS2Sq_RGBeta; no scalar rephasing",
        "scalar_masses_squared_GeV2": {k: dict(zip(("S1", *SECTORS), x))
                                       for k, x in (("at_F", f_m2), ("at_S", s_m2))},
        "scalar_source_kernel_checks": scalar_check,
        "isolated_portals": outputs, "source_sha256": provenance,
        "eft1_wilson_running_included": False,
        "full_renormalised_LLSS_boundary_computed": False,
        "physical_C5_SMEFT_computed": False,
        "order": "One-loop F hard LLSS times one-loop scalar bubble is a partial two-loop LLHH term.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = audit(ROOT)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, default=encode_native, indent=2, allow_nan=False) + "\n",
                           encoding="utf-8")
    print("D(-2) signed extra portal action and split-scalar projection: PASSED")
    for name, row in report["isolated_portals"].items():
        residual = row["hard_plus_soft_checks"]["hard_plus_soft_vs_direct_UV_leading_power"]
        ratio = row["finite_hard_over_tree_LLSS_frobenius"]
        print(f"{name}: hard + soft vs direct UV {residual:.3e}, finite LLSS/tree {ratio:.6%}")
    print("Finite scalar-threshold response computed per unit native Higgs portal.")
    print("Full LLSS boundary, EFT1 Wilson running and physical SMEFT C5: pending")
    print(f"Report: {args.output}")


if __name__ == "__main__":
    main()
