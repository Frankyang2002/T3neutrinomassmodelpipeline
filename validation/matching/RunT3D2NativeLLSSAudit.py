"""Audit the archived D(-2) Matchete LLSS source at the fermion threshold."""

from __future__ import annotations


import argparse
import ast
from collections import Counter, defaultdict
from dataclasses import dataclass
import json
import math
from pathlib import Path
import re

import numpy as np

from validation.matching.background.general_batch1_api import (
    decode_native, encode_native, read_json,
)
from validation.matching.NativeExpressionChecks import _direct_uv_integrals, split_matchete_sum
from validation.matching.conditional.joint_scalar_source import two_model_joint_scalar_batch9_B1_SUBDIR as B1_SUBDIR, two_model_joint_scalar_batch9_B2_SUBDIR as B2_SUBDIR, two_model_joint_scalar_batch9_insist as insist, quartic_source_path, sha
from validation.matching.conditional.two_model_physical_closure_batch14 import (
    _baseline_reference_columns, numeric_quartic_source_channel,
)
from Numerical.matching.ScalarMatching import b0bar
from Numerical.matching.mass_basis.FermionMassBasis import _heavy_mass_basis_data
from validation.rge.GeneralT3DynamicFermionWilson import uv_from_json


MODEL = "D_-2"
YUKAWAS = ("y1", "y2", "y2Conj")
QUARTICS = ("lambda12Inv1", "lambdaT3ExtraQ001102I1")
SECTORS = ("Minus", "Plus")
TOL = 1e-12
HBAR = 1 / (16 * math.pi**2)
ROOT = Path(__file__).resolve().parents[2]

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
INDEX = re.compile(r"Index\[d\$\$([123]), (NFlavor|Flavor)\]")
COUPLING = re.compile(
    r"(Bar\[)?Coupling\[([A-Za-z0-9]+), "
    r"\{((?:Index\[d\$\$[123], (?:NFlavor|Flavor)\](?:, )?){0,2})\}, 0\](?(1)\])"
)


@dataclass(frozen=True)
class Term:
    sector: str
    chirality: str
    family: str
    component: str
    indices: tuple[tuple[int, str], ...]
    factors: tuple[tuple[str, bool, tuple[tuple[int, str], ...]], ...]
    expression: ast.expr


def native_lf111(m1, m2):
    """Matchete LF[{m1,m2},{1,1,1}], with its coincident-mass limit."""
    a, b = np.broadcast_arrays(m1**2, m2**2)
    diff = a - b
    relative = diff / b
    log_ratio = np.empty_like(diff)
    nearby = abs(relative) < 0.5
    log_ratio[nearby] = -np.log1p(relative[nearby])
    log_ratio[~nearby] = np.log(b[~nearby] / a[~nearby])
    return np.divide(log_ratio, diff, out=-1 / b, where=diff != 0)


def arithmetic(node, values, functions):
    """Evaluate only the scalar arithmetic emitted by parse_term."""
    match node:
        case ast.Constant(value=int(value)):
            return value
        case ast.Name(id=name) if name in values:
            return values[name]
        case ast.UnaryOp(op=ast.USub(), operand=operand):
            return -arithmetic(operand, values, functions)
        case ast.UnaryOp(op=ast.UAdd(), operand=operand):
            return arithmetic(operand, values, functions)
        case ast.BinOp(left=left, op=operator, right=right):
            a = arithmetic(left, values, functions)
            b = arithmetic(right, values, functions)
            match operator:
                case ast.Mult():
                    return a * b
                case ast.Div():
                    return a / b
                case ast.Pow():
                    return a**b
        case ast.Call(func=ast.Name(id=name), args=args, keywords=[]) if name in functions:
            return functions[name](*(arithmetic(arg, values, functions) for arg in args))
    raise ValueError(f"Unsupported native LLSS arithmetic: {ast.dump(node)}")


def parse_term(raw, *, tree):
    selected = [(sec, f"Field[T3Scalar2{sec}, Scalar, {{}}, {{}}]") for sec in SECTORS]
    sector, scalar2 = next((sec, name) for sec, name in selected if name in raw)
    chirality = "PL" if "Proj[-1]" in raw else "PR"
    scalar1 = f"Bar[{SCALAR}]" if chirality == "PL" else SCALAR
    expr = raw
    for tensor in (scalar1, scalar2, CG[chirality], SPINOR[chirality]):
        insist(expr.count(tensor) == 1, f"Unexpected {chirality}/{sector} LLSS tensor")
        expr = expr.replace(tensor, "1")
    insist(expr.count("hbar") == (0 if tree else 1), "LLSS loop-order mismatch")
    epsilon_count, log_count, lf_count = (expr.count(s) for s in ("ϵ", "Log[", "LF["))
    insist(epsilon_count + log_count + lf_count <= 1, "Unexpected Laurent structure")
    if epsilon_count:
        insist(re.search(r"/\((?:(?:\d+|Sqrt\[\d+\])\*)*ϵ\*", expr) is not None,
               "Unsupported dimensional-regulator denominator")
        expr = expr.replace("ϵ*", "")
    component = ("tree" if tree else "pole" if epsilon_count else "log" if log_count
                 else "two_mass" if lf_count else "constant")

    factors = []

    def factor(match):
        barred, name, labels = match.groups()
        indices = tuple((int(i), kind) for i, kind in INDEX.findall(labels))
        signature = tuple(kind for _, kind in indices)
        if name in YUKAWAS:
            insist(signature == ("Flavor", "NFlavor"), f"Bad Yukawa indices for {name}")
        elif name == "MF":
            insist(signature == ("NFlavor",) and not barred, "Bad heavy mass index")
        else:
            insist(name in QUARTICS and not indices, f"Unsupported native coupling {name}")
        token = f"c{len(factors)}"
        factors.append((name, bool(barred), indices))
        return token

    expr = COUPLING.sub(factor, expr)
    names = Counter(name for name, _, _ in factors)
    quartics = [name for name in QUARTICS if name in names]
    counts = names["y1"], names["y2"] + names["y2Conj"]
    if tree:
        insist(not quartics and counts == (1, 1), "Unrecognized tree LLSS family")
        family = "tree"
    elif quartics:
        insist(len(quartics) == 1 and names[quartics[0]] == 1 and counts == (1, 1),
               "Unrecognized two-Yukawa quartic LLSS family")
        family = quartics[0]
    else:
        insist(counts in {(3, 1), (1, 3)}, "Unrecognized four-Yukawa LLSS family")
        family = "y1_cubic" if counts == (3, 1) else "y2_sector_cubic"

    if lf_count:
        expr, count = re.subn(r"LF\[\{(c\d+), (c\d+)\}, \{1, 1, 1\}\]", r"lf(\1, \2)", expr)
        insist(count == 1, "Unrecognized Matchete two-mass LF")
    indices = {(i, kind) for _, _, labels in factors for i, kind in labels}
    external = ((1, "Flavor"), (2, "Flavor"))
    insist(set(external) <= indices, "Missing ordered external flavour")
    internal = tuple(sorted(indices - set(external)))
    insist(set(internal) <= {(3, "Flavor"), (1, "NFlavor"), (2, "NFlavor")},
           "Unexpected internal flavour label")
    expr = expr.replace("μbar2", "mu2").replace("^", "**")
    expr = expr.replace("Sqrt[", "sqrt(").replace("Log[", "log(").replace("]", ")")
    # Every other Mathematica head must have been matched explicitly above.
    insist("[" not in expr and "{" not in expr, "Unsupported native LLSS factor")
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
        scalars = {"I": 1j, "hbar": HBAR, "mu2": mu**2}
        for pos, (name, barred, indices) in enumerate(term.factors):
            value = values[name]
            if indices:
                value = value[tuple(labels[index] for index in indices)]
            scalars[f"c{pos}"] = np.conjugate(value) if barred else value
        arr = np.broadcast_to(arithmetic(term.expression, scalars, functions), (3,) * n)
        result[term.sector, term.chirality, term.family, term.component] += arr.sum(
            axis=tuple(range(2, n))
        )
    insist(all(np.isfinite(value).all() for value in result.values()),
           "Nonfinite projected native LLSS matrix")
    return dict(result)


def relative(first, second):
    scale = max(np.linalg.norm(first), np.linalg.norm(second), 1e-300)
    return float(np.linalg.norm(first - second) / scale)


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
            relative(projected[sector, "PR", "tree", "tree"], wanted)
            for sector, wanted in {
                "Minus": (basic + alternate) / math.sqrt(2),
                "Plus": -1j * (basic - alternate) / math.sqrt(2),
            }.items()
        ),
        "explicit_PL_PR_conjugacy": max(
            relative(matrix, projected[key[0], "PL", key[2], key[3]].conj())
            for key, matrix in projected.items() if key[1] == "PR"
        ),
        "log_slope_vs_pole": max(
            relative(slope, projected[key[0], key[1], key[2], "pole"])
            for key, slope in slopes.items()
        ),
        "scale_shift_vs_pole": max(
            relative(shifted[key] - projected[key], delta * slope)
            for key, slope in slopes.items()
        ),
        "Dirac_mass_eigenstate_rephasing": max(
            relative(matrix, rephased[key]) for key, matrix in projected.items()
        ),
    }
    insist(max(checks.values()) < TOL, f"Native LLSS projection mismatch: {checks}")
    return checks


def log_kernel_check(masses):
    # Feynman-parameter representation of LF111, with equal/near-equal masses.
    x, weights = np.polynomial.legendre.leggauss(24)
    x, weights = (1 + x) / 2, weights / 2
    m1 = np.append(masses, [masses[0], masses[0]])
    m2 = np.array([masses[1], masses[2], masses[0], masses[0], masses[0] * (1 + 1e-12)])
    wanted = -np.sum(weights / (x * m1[:, None] ** 2 + (1 - x) * m2[:, None] ** 2), axis=1)
    error = relative(native_lf111(m1, m2), wanted)
    insist(error < TOL, f"Native LF111 kernel mismatch: {error:.3g}")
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
        contraction = HBAR * np.einsum("ab,brpq->arpq", kernel, tree_numerator)
        pole = -contraction / masses[None, :, None, None]
        hard = pole * (1 + 2 * np.log(mu / masses))[None, :, None, None]
        soft = -pole * bubble[:, None, None, None]
        direct = contraction * radial[:, :, None, None]
        observed_pole = np.stack([projected[s, "PR", family, "pole"] for s in SECTORS])
        observed_hard = np.stack([sum(projected[s, "PR", family, k] for k in ("constant", "log"))
                                  for s in SECTORS])
        errors = {
            "native_pole_vs_quartic_pair": relative(observed_pole, pole.sum(axis=1)),
            "native_regular_vs_quartic_pair": relative(observed_hard, hard.sum(axis=1)),
            "hard_plus_soft_vs_direct_UV_leading_power": relative(
                observed_hard + soft.sum(axis=1), direct.sum(axis=1)
            ),
        }
        insist(max(errors.values()) < TOL, f"D(-2) quartic closure failed for {family}: {errors}")
        output[family] = {**errors, "regular_PR_frobenius_GeVinv": float(np.linalg.norm(observed_hard))}
    return output


def archived_cross_portal(root, native, provenance):
    # Both flavour-independent scalar pairs carry the identity. A unitary
    # change of triplet basis leaves the norm polynomial invariant.
    path = quartic_source_path(root, MODEL)
    seed = read_json(path)
    provenance["unsplit_scalar_quartic_seed"] = sha(path)
    rows = [row for row in seed["ScalarQuarticTerms"]
            if "Coupling[lambda12Inv1," in row["TermInputForm"]]
    insist(len(rows) == 1, "Expected a single D(-2) ordinary cross portal invariant")
    matchete = numeric_quartic_source_channel(seed, rows, MODEL, QUARTICS[0])
    rgbeta = _baseline_reference_columns(MODEL)["lambda12"]
    error = relative(matchete, -rgbeta)
    insist(error < TOL, f"D(-2) ordinary portal normalization changed: {error:.3g}")
    coupling = decode_native(native["lambda12"]).item()
    insist(math.isfinite(coupling.real) and abs(coupling.imag) < TOL,
           "Expected a finite real RGBeta cross portal")
    return -coupling.real, error


def native_split_scalar_squared_masses(values):
    """Read the RGBeta potential in the fixed Matchete real/imaginary frame."""
    m1, m2, kappa = (complex(values[name]) for name in ("mS1Sq", "mS2Sq", "muT3GeneralS2Sq"))
    insist(max(abs(x.imag) for x in (m1, m2, kappa)) < TOL,
           "Saved benchmark requires a complex S2 mass rotation")
    # RGBeta V2=κ S2†²+h.c. and Matchete L2=+κ_mat S2†²+h.c.
    # In the unchanged S2 frame κ_mat=-κ; Minus denotes the real component.
    masses = (m1.real, m2.real + 2 * kappa.real, m2.real - 2 * kappa.real)
    insist(np.isfinite(masses).all() and min(masses) > 0, "Nonpositive scalar mass")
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
    provenance = {name: sha(path) for name, path in paths.items()}
    ledger = read_json(paths["native_ledger"])
    insist(ledger["source_sha256"].lower() == provenance["native_loop"],
           "Current native loop text differs from its archived ledger")
    seed = read_json(paths["native_seed"])
    insist(seed["IntegratedFields"] == ["F"] and seed["ActiveHeavyFields"] == ["S1", "S2"],
           "Native threshold is not the all-fermion match with both scalars active")
    counts = {}
    terms = []
    for name, tree, expected in (("native_tree", True, 8), ("native_loop", False, 352)):
        raw = split_matchete_sum(paths[name].read_text(encoding="utf-8-sig"))
        lepton_terms = [row for row in raw if "GammaCC" in row]
        selected = [row for row in lepton_terms if SCALAR in row or "Field[T3Scalar2" in row]
        insist(len(selected) == expected, f"Native {name} LLSS inventory changed")
        terms.extend(parse_term(row, tree=tree) for row in selected)
        counts[name] = {"all_terms": len(raw), "llss_terms": len(selected)}
    insist(ledger["term_count"] == counts["native_loop"]["all_terms"] and
           ledger["sector_counts"]["CandidateLeptonNumberViolatingLLScalarScalar"] == 352,
           "Native LLSS ledger inventory differs from the source")
    inventory = Counter(item.component for item in terms)
    insist(inventory == {"tree": 8, "pole": 112, "log": 112, "constant": 112, "two_mass": 16},
           f"Unexpected native LLSS Laurent inventory: {inventory}")
    counts["components"] = dict(inventory)
    counts["by_sector_chirality_family_component"] = dict(
        Counter("/".join((item.sector, item.chirality, item.family, item.component))
                for item in terms)
    )
    return terms, provenance, counts


def audit(root):
    terms, provenance, counts = read_terms(root)
    path = root / B1_SUBDIR / MODEL / "fermion_matching_input.json"
    endpoint = read_json(path)
    insist(endpoint["model"] == MODEL and endpoint["all_heavy_fermions_to_integrate_out_together"]
           and endpoint["both_heavy_scalar_multiplets_remain_light"],
           "Saved endpoint does not specify the required fermion threshold")
    provenance["fermion_matching_input"] = sha(path)
    native = endpoint["native_uv_rgbeta_couplings_at_muF"]
    mu = float(endpoint["scale_GeV"])
    insist(math.isfinite(mu) and mu > 0, "Invalid fermion threshold scale")
    uv = uv_from_json(MODEL, native, mu_f=mu)
    mass, y1, y2, extra = uv.MF, uv.y1, uv.y2, uv.general_couplings["y2Conj"]
    insist(all(matrix.shape == (3, 3) and np.isfinite(matrix).all()
               for matrix in (mass, y1, y2, extra)), "Expected four finite 3x3 matrices")
    basis = _heavy_mass_basis_data(uv, offdiagonal_atol=0., imaginary_atol=0.,
                                  takagi_residual_rtol=TOL, takagi_residual_atol=TOL)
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
        relative(tree[0], (expected[0] + expected[1]) / math.sqrt(2)),
        relative(tree[1], -1j * (expected[0] - expected[1]) / math.sqrt(2)),
    )
    insist(basis_error < TOL, f"UV flavour-basis tree comparison failed: {basis_error:.3g}")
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = audit(ROOT)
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


if __name__ == "__main__":
    main()
