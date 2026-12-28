"""Independent validation calculations: d2 llss vertices.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import numpy as np
from scipy.integrate import quad
from Numerical.running import evaluate_inputform_expression
from validation.matching.conditional.native_triplet_basis_batch15 import fundamental
from validation.matching.conditional.native_triplet_basis_batch15 import generators_from_cg
from validation.matching.conditional.native_triplet_basis_batch15 import heavy_source_from_reference
from validation.matching.conditional.native_triplet_basis_batch15 import relative_operator_ward
from validation.matching.conditional.native_triplet_basis_batch15 import triplet_cg_from_seed
from validation.matching.conditional.two_model_master_wilson_batch13 import gauge_sectors
from validation.matching.conditional.two_model_master_wilson_batch13 import source_to_master
from RGE.running.intermediate.Aminus4EFT1Couplings import F_LABELS
from Numerical.matching.mass_basis.FermionMassBasis import _heavy_mass_basis_data
from validation.rge.GeneralT3DynamicFermionWilson import nonmixed_boundary
from validation.rge.GeneralT3DynamicFermionWilson import uv_from_json
from Numerical.running.WilsonBeta import Couplings
from Numerical.running.WilsonBeta import six_term_beta_total
from validation.matching.self_bilinear.d2_corrected_running import snapshot
from validation.matching.self_bilinear.d2_corrected_running import source_scalar_projection
from validation.matching.RunT3D2NativeLLSSAudit import B1_SUBDIR
from validation.matching.RunT3D2NativeLLSSAudit import B2_SUBDIR
from validation.matching.RunT3D2NativeLLSSAudit import HBAR
from validation.matching.RunT3D2NativeLLSSAudit import MODEL
from validation.matching.RunT3D2NativeLLSSAudit import QUARTICS
from validation.matching.RunT3D2NativeLLSSAudit import ROOT
from validation.matching.RunT3D2NativeLLSSAudit import SECTORS
from validation.matching.RunT3D2NativeLLSSAudit import TOL
from validation.matching.RunT3D2NativeLLSSAudit import encode_native
from validation.matching.RunT3D2NativeLLSSAudit import insist
from validation.matching.RunT3D2NativeLLSSAudit import native_split_scalar_squared_masses
from validation.matching.RunT3D2NativeLLSSAudit import project
from validation.matching.RunT3D2NativeLLSSAudit import read_json
from validation.matching.RunT3D2NativeLLSSAudit import read_terms
from validation.matching.RunT3D2NativeLLSSAudit import relative
from validation.matching.RunT3D2NativeLLSSAudit import sha
from validation.matching.RunT3D2NativeLLSSAudit import split_matchete_sum
from validation.matching.conditional.hard_llhh_source import extract_inventory
from validation.matching.self_bilinear.d2_corrected_running import check_scalar_source
from validation.matching.self_bilinear.RunT3D2LLSSRunningBenchmark import EXTRA_HIGGS
from validation.matching.self_bilinear.RunT3D2LLSSRunningBenchmark import independent_uv

# RunT3D2LLSSGaugeKineticAudit reference
UV_SOURCE = Path("output/studies/general_scalar_extended/complete_scalar_symbolic/"
                 "thesis_full_general_sym_v1/D_m2/uv_rgbeta.json")
FAMILIES = ("y1_cubic", "y2_sector_cubic")
YUKAWA_NAMES = ("y1", "y2", "y2Conj")


def kinetic_check(terms, values, mu, norms_sq):
    """Compare each projected source channel with two-point field redefinitions."""
    y1, y2, extra = (values[name] for name in YUKAWA_NAMES)
    masses = values["MF"]
    y_split = np.stack((y2 + extra, -1j * (y2 - extra))) / np.sqrt(2)
    tree = np.einsum("pr,aqr,r->apq", y1, y_split, 1 / masses)
    logs = 2 * np.log(mu / masses)
    # Feynman x weights the massive propagator. Scalar derivative uses
    # B0(0) - M^2 B0'(0) and the real singlet has two fermion orientations.
    lepton_constant = quad(lambda x: -(1 - x) * np.log(x), 0, 1, epsabs=1e-12)[0]
    scalar_constant = quad(lambda x: -np.log(x) - (1 - x), 0, 1, epsabs=1e-12)[0]
    weights = {"pole": (0.5, 1.0), "constant": (lepton_constant, scalar_constant),
               "log": (0.5 * logs, logs)}
    source = project(terms, values, mu)
    report = {}
    for family, norm_sq in zip(FAMILIES, norms_sq):
        errors = {}
        finite, from_kinetic = np.zeros_like(tree), np.zeros_like(tree)
        for name, (lweight, sweight) in weights.items():
            if family == "y1_cubic":
                dz_l = norm_sq / 2 * (y1 * lweight) @ y1.conj().T
                dz_s = norm_sq / 3 * np.sum(abs(y1)**2 * sweight) * np.eye(2)
            else:
                dz_l = norm_sq / 2 * np.einsum("apr,aqr->pq", y_split * lweight, y_split.conj())
                dz_s = 2 * norm_sq * np.einsum("apr,bpr->ab", y_split * sweight, y_split.conj()).real
            kinetic = (-HBAR / 2) * (
                dz_l @ tree + tree @ dz_l.T + np.einsum("ab,bpq->apq", dz_s, tree)
            )
            for ch, wanted in (("PR", kinetic), ("PL", kinetic.conj())):
                actual = np.stack([source[s, ch, family, name] for s in SECTORS])
                errors[f"{ch}_{name}"] = relative(actual, wanted)
                if ch == "PR" and name != "pole":
                    finite += actual
            if name != "pole":
                from_kinetic += kinetic
        two_mass = np.stack([source.get((s, "PR", family, "two_mass"), np.zeros_like(tree[0]))
                             for s in SECTORS])
        finite += two_mass
        report[family] = {
            "relative_residuals": errors,
            "finite_source_PR": finite,
            "finite_kinetic_PR": from_kinetic,
            "finite_source_vs_kinetic_residual": relative(finite, from_kinetic),
            "two_mass_source_norm_GeVinv": float(np.linalg.norm(two_mass)),
        }
    return tree, report


def transverse_gauge_check(seed, metadata):
    """Contract the four open-line Landau-gauge diagrams in explicit weak components."""
    insist((metadata["dF"], metadata["dS1"], metadata["dS2"]) == (2, 3, 1) and
           metadata["YS2"] == "0" and metadata["YF"] == "-1/2" and metadata["YS1"] == "-1",
           "Unexpected D(-2) electroweak representations")
    q_l, q_f, q_s1, q_s2 = -0.5, -0.5, -1.0, 0.0
    insist(q_l + q_s2 == q_f and -q_l + q_s1 == q_f,
           "Hypercharge fails the Yukawa-vertex orientation check")
    epsilon = np.array([[0, 1], [-1, 0]], dtype=complex)
    # The charged triplet vertex after orienting the open line using epsilon.
    # The neutral singlet vertex has the identity between the heavy-fermion
    # and the left lepton representations. It intertwines the generators.
    triplet = triplet_cg_from_seed(seed)
    right_vertex = epsilon @ np.moveaxis(triplet, -1, 0)
    identity = np.eye(2)
    group_generators = {
        "gY": ((q_l * identity, q_f * identity, -q_l * identity, q_s1 * np.eye(3)),),
        # The SU(2) conjugate doublet is mapped back by epsilon.
        "g2": tuple((t, t, t, scalar) for t, scalar in zip(fundamental(), generators_from_cg(triplet))),
    }
    out = {}
    for group, sectors in group_generators.items():
        diagrams, longitudinal, ward_residuals = [], [], []
        for t_l, t_f, t_r, t_s1 in sectors:
            diagrams.append((
                -t_f @ t_f @ right_vertex, t_l @ t_f @ right_vertex,
                t_f @ right_vertex @ t_r, -t_l @ right_vertex @ t_r,
            ))
            right_endpoint = right_vertex @ t_r + np.einsum("kij,ka->aij", right_vertex, t_s1)
            left_endpoint = t_l  # S2 is a gauge singlet.
            ward_residuals.append(relative(right_endpoint, t_f @ right_vertex))
            longitudinal.append(-t_f @ t_f @ right_vertex + left_endpoint @ t_f @ right_vertex
                                + t_f @ right_endpoint - left_endpoint @ right_endpoint)
        operators = np.asarray(diagrams).sum(axis=0)
        normalisation = max(np.linalg.norm(row) for row in operators)
        insist(normalisation > 0, f"Trivial {group} gauge control")
        residual = float(np.linalg.norm(operators.sum(axis=0)) / normalisation)
        longitudinal_residual = float(np.linalg.norm(sum(longitudinal)) / normalisation)
        ward = max(ward_residuals)
        insist(max(residual, longitudinal_residual, ward) < TOL,
               f"{group} hard diagrams or vertex Ward identity failed")
        out[group] = {
            "transverse_diagram_norms": dict(zip(
                ("heavy_self_energy", "singlet_end_vertex", "triplet_end_vertex", "lepton_box"),
                (float(np.linalg.norm(row)) for row in operators))),
            "transverse_relative_residual": residual,
            "longitudinal_relative_residual": longitudinal_residual,
            "triplet_vertex_Ward_relative_residual": ward,
        }
    return out


def gauge_beta_check(root, uv, values, uv_betas, seed):
    """Compare the source UV derivative of y1 MF^{-T} y2^T with EFT1 gauge running."""
    source, _ = nonmixed_boundary(MODEL, uv, repo_root=root, mu_f=uv.mu_gev)
    rotation, _ = heavy_source_from_reference(MODEL, seed)
    tree = source_to_master(source.raw, tuple(F_LABELS), rotation, MODEL)
    inv_t = np.linalg.inv(uv.MF).T
    w12 = uv.y1 @ inv_t @ uv.y2.T
    yuk = np.zeros(tree.shape[:3], complex)
    quartic = np.zeros(tree.shape[-1:] * 4)
    names = ("y1", "y2", "MF")
    zero_gauge = {**values, "g2": 0., "gY": 0., "g3": 0.}
    baseline = {n: evaluate_inputform_expression(uv_betas[n], zero_gauge) for n in names}
    out = {}
    for gname, sector in zip(("g2", "gY"), gauge_sectors(values, MODEL, np.eye(8))):
        coupling, generators = sector
        ward = max(relative_operator_ward(tree, *g) for g in generators)
        eft = six_term_beta_total(tree, Couplings(yuk, quartic, (sector,)))
        eft_factor = float((np.vdot(tree, eft) / np.vdot(tree, tree)).real)
        uv_env = {**zero_gauge, gname: coupling}
        d1, d2, dm = (evaluate_inputform_expression(uv_betas[n], uv_env) - baseline[n]
                       for n in names)
        uv_slope = d1 @ inv_t @ uv.y2.T + uv.y1 @ inv_t @ d2.T - uv.y1 @ inv_t @ dm.T @ inv_t @ uv.y2.T
        residuals = {
            "ward_relative_residual": ward,
            "eft_proportionality_relative_residual": relative(eft, eft_factor * tree),
            "uv_vs_eft_relative_residual": relative(uv_slope, eft_factor * w12),
        }
        insist(max(residuals.values()) < TOL, f"{gname} gauge running fails UV/EFT1 equality")
        out[gname] = {**residuals, "common_beta_coefficient_per_g_squared": eft_factor / coupling**2}
    return out


def runt3d2llss_gauge_kinetic_audit_audit(root):
    terms, provenance, _ = read_terms(root)
    f, s, raw, eft_values = snapshot(root, provenance)
    mu_f, mu_s = float(f["scale_GeV"]), float(s["scale_GeV"])
    uv = uv_from_json(MODEL, f["native_uv_rgbeta_couplings_at_muF"], mu_f=mu_f)
    basis = _heavy_mass_basis_data(uv, offdiagonal_atol=0., imaginary_atol=0.,
                                  takagi_residual_rtol=TOL, takagi_residual_atol=TOL)
    extra = uv.general_couplings["y2Conj"]
    insist(np.count_nonzero(extra) == 0, "Archived four-Yukawa check requires y2Conj=0")
    values = {"MF": basis.masses_gev, "y1": basis.y1, "y2": basis.y2, "y2Conj": extra,
              **dict.fromkeys(QUARTICS, 0j)}
    b2 = root / B2_SUBDIR / MODEL / "native_matching"
    seed = read_json(b2 / "data/eft1_after_F_wilson_seed.json")
    source_log = root / B2_SUBDIR / MODEL / "native_matching.log"
    provenance["native_F_matching_log"] = sha(source_log)
    text = source_log.read_text(encoding="utf-8-sig")
    dims = ((2, 2, 3), (2, 2, 1))
    for name, size in zip(("T3Y1CG", "T3Y2CG", "T3Y2ConjCG"), (*dims, dims[-1])):
        insist(re.search(rf"CG {name}: dims=\{{{', '.join(map(str, size))}\}}", text)
               and f"DefineCG result: InputForm[{name}]" in text, f"Native {name} inventory changed")
    # Matchete InvariantTensors, default normalization: squared norm is
    # sqrt(product of dimensions), including a discarded singlet of dim 1.
    norms_sq = tuple(float(np.sqrt(np.prod(size))) for size in dims)

    cubic_terms = [term for term in terms if term.family in FAMILIES]
    tree, kinetic = kinetic_check(cubic_terms, values, mu_f, norms_sq)
    for row in kinetic.values():
        insist(max(row["relative_residuals"].values()) < TOL and
               row["finite_source_vs_kinetic_residual"] < TOL and row["two_mass_source_norm_GeVinv"] == 0,
               "Archived four-Yukawa source fails independent kinetic matching")
    rng = np.random.default_rng(8722)
    probe = dict(values)
    for name in YUKAWA_NAMES:
        probe[name] = 0.17 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    _, mixed = kinetic_check(cubic_terms, probe, mu_f, norms_sq)
    _, conjugate_only = kinetic_check(cubic_terms, {**probe, "y2": np.zeros_like(extra)}, mu_f, norms_sq)
    for row in conjugate_only.values():
        insist(max(row["relative_residuals"].values()) < TOL and
               row["finite_source_vs_kinetic_residual"] < TOL and row["two_mass_source_norm_GeVinv"] == 0,
               "Pure y2Conj source fails independent kinetic matching")
    insist(max(mixed["y1_cubic"]["relative_residuals"].values()) < TOL and
           mixed["y2_sector_cubic"]["two_mass_source_norm_GeVinv"] > 0,
           "Unexpected structure in the mixed y2/y2Conj probe")

    # Validate the archived beta input using either its original Windows
    # bytes or the same unchanged text committed with LF endings.
    path = root / UV_SOURCE
    data = path.read_bytes()
    crlf = data.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
    manifest = read_json(root / B1_SUBDIR / MODEL / "manifest.json")
    insist(manifest["source_sha256"]["uv_rgbeta"] in {sha256(b).hexdigest() for b in (data, crlf)},
           "Archived UV beta source differs from the trajectory manifest")
    provenance["uv_rgbeta_betas"] = sha(path)
    beta_source = read_json(path)
    gauge = transverse_gauge_check(seed, beta_source["metadata"])
    gauge_run = gauge_beta_check(root, uv, raw, beta_source["report_betas"], seed)
    text = (b2 / "data/eft1_after_F_one_loop_inputform.txt").read_text(encoding="utf-8-sig")
    gauge_monomials = [term for term in split_matchete_sum(text)
                      if re.search(r"Coupling\[(?:gY|g2|g3|gL|gS),", term) and "GammaCC" in term]
    insist(not gauge_monomials, "Archived LNV gauge inventory changed")

    finite = sum(row["finite_source_PR"] for row in kinetic.values())
    return {
        "model": MODEL, "status": "D2GaugeCancellationAndBenchmarkKineticMatchingPassed",
        "scales_GeV": {"fermion": mu_f, "scalar": mu_s},
        "native_CG_norm_squared": dict(zip(("y1", "y2"), norms_sq)),
        "archived_GammaCC_gauge_monomials": len(gauge_monomials),
        "one_loop_electroweak_hard_LLSS_cancellation": gauge,
        "independent_UV_EFT1_gauge_log_equality": gauge_run,
        "four_yukawa_archived_y2Conj_zero": kinetic,
        "benchmark_four_yukawa_LLSS_over_tree_frobenius": float(np.linalg.norm(finite) / np.linalg.norm(tree)),
        "benchmark_four_yukawa_LLHH_scalar_threshold_per_unit_portal_GeVinv": source_scalar_projection(
            finite, native_split_scalar_squared_masses(eft_values), mu_s
        ),
        "four_yukawa_complex_probe_pure_y2Conj_max_residual": max(
            max(row["relative_residuals"].values()) for row in conjugate_only.values()
        ),
        "complex_probe_both_yukawas_active": {
            "y1_cubic_max_kinetic_residual": max(mixed["y1_cubic"]["relative_residuals"].values()),
            "y2_family_finite_source_vs_kinetic_residual": mixed["y2_sector_cubic"]["finite_source_vs_kinetic_residual"],
            "y2_family_two_mass_source_norm_GeVinv": mixed["y2_sector_cubic"]["two_mass_source_norm_GeVinv"],
            "independent_mixed_vertex_check_complete": False,
        },
        "source_sha256": provenance,
        "numeric_yukawa_convention": "Archived numerical Yukawa values used as native Matchete coordinates.",
        "eft1_wilson_running_included": False,
        "absolute_physical_C5_computed": False,
    }


def runt3d2llss_gauge_kinetic_audit_main():
    parser = argparse.ArgumentParser(description='Check D(-2) gauge cancellation and four-Yukawa LLSS field matching.')
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = runt3d2llss_gauge_kinetic_audit_audit(ROOT)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, default=encode_native, indent=2, allow_nan=False) + "\n",
                           encoding="utf-8")
    print("D(-2) gauge cancellation and benchmark four-Yukawa kinetic matching: PASSED")
    for name, entry in result["independent_UV_EFT1_gauge_log_equality"].items():
        print(f"{name}: UV/EFT1 gauge slope residual {entry['uv_vs_eft_relative_residual']:.3e}")
    error = max(max(row["relative_residuals"].values())
                for row in result["four_yukawa_archived_y2Conj_zero"].values())
    print(f"Archived four-Yukawa kinetic residual: {error:.3e}")
    print(f"Archived four-Yukawa finite/tree LLSS norm: {result['benchmark_four_yukawa_LLSS_over_tree_frobenius']:.3e}")
    print("Mixed y2/y2Conj vertex, EFT1 Wilson running and physical SMEFT C5: pending")
    print(f"Report: {args.output}")

# RunT3D2LLSSMixedVertexAudit reference
FAMILY = "y2_sector_cubic"
PARTS = ("pole", "constant", "log", "two_mass")
TOLERANCE = 1e-10


def sym(matrices):
    return (matrices + matrices.swapaxes(-1, -2)) / 2


def two_mass_radial(masses):
    """Minus the Euclidean radial integral after the massless numerator cancels.

    The change of variable k_E² = M_r² * t/(1-t) makes both the equal-
    and unequal-mass limits regular. Keep both independent heavy indices.
    """
    matrix = np.empty((len(masses), len(masses)))
    for r, m_r in enumerate(masses):
        for s, m_s in enumerate(masses):
            ratio = (m_s / m_r)**2
            integral = quad(lambda t: 1. / (t + ratio * (1. - t)), 0., 1., epsabs=1e-13)[0]
            matrix[r, s] = -integral / m_r**2
    return matrix


def amplitudes(values, mu, radial, *, symmetric_kinetic=False):
    """Independent leading-power external-leg, vertex and box contractions.

    With a,b real singlet indices, use Y_-=(y2+y2Conj)/sqrt(2) and
    Y_+=-i(y2-y2Conj)/sqrt(2) in the PR orientation. The weak contraction
    transports the two normalized singlet Yukawa tensors along the open
    line, leaving the tree triplet CG. The one-mass triangle is weighted by
    the inner propagator mass M_s and the exchange denominator 1/M_r.
    The two-mass box uses the chirality-flipping M_r numerator.
    """
    y1, y2, extra, mass = (values[name] for name in ("y1", "y2", "y2Conj", "MF"))
    y = np.stack((y2 + extra, -1j * (y2 - extra))) / np.sqrt(2)
    yc = y.conj()
    # A pair of unbarred internal-scalar vertices gives sum_b Y_b Y_b.
    # Expanding +/- gives this neutral mixed spurion directly.
    pair = np.einsum("pr,qs->pqrs", y2, extra) + np.einsum("pr,qs->pqrs", extra, y2)
    tree = np.einsum("pr,aqr,r->apq", y1, y, 1 / mass)
    logs = 2 * np.log(mu / mass)
    triangle_constant = quad(lambda x: -np.log(x), 0., 1., epsabs=1e-13)[0]
    lepton_constant = quad(lambda x: -(1-x)*np.log(x), 0., 1., epsabs=1e-13)[0]
    scalar_constant = quad(lambda x: -np.log(x)-(1-x), 0., 1., epsabs=1e-13)[0]
    ones = np.ones_like(mass)
    weights = {
        "pole": (0.5 * ones, ones, ones),
        "constant": (lepton_constant * ones, scalar_constant * ones, triangle_constant * ones),
        "log": (0.5 * logs, logs, logs),
    }
    result = {}
    for part, (lweight, sweight, vweight) in weights.items():
        lepton_z = np.einsum("apr,aqr,r->pq", y, yc, lweight)
        scalar_z = 4 * np.einsum("apr,bpr,r->ab", y, yc, sweight).real
        if symmetric_kinetic:
            eom_z = scalar_z
        else:
            # The archived scalar EOM assigns the mixed term to one field.
            # Its symmetric part is the two-point kinetic matrix. The
            # antisymmetric difference from the symmetric square root is
            # an infinitesimal rotation of the two real scalar fields.
            eom_z = np.diag(np.diag(scalar_z)) + 2 * np.triu(scalar_z, 1)
        insist(relative((eom_z + eom_z.T) / 2, scalar_z) < TOL,
               "Scalar field redefinition failed the kinetic cancellation")
        external = -0.5 * (
            lepton_z @ tree + tree @ lepton_z.T + np.einsum("ab,bpq->apq", eom_z, tree)
        )
        vertex = -np.einsum("pr,qksr,aks,s->apq", y1 / mass, pair, yc, vweight, optimize=True)
        result[part] = {"kinetic": HBAR * sym(external), "vertex": HBAR * sym(vertex)}
    box = np.einsum("pqrs,aks,kr,rs->apq", pair, yc, y1, mass[:, None] * radial, optimize=True)
    result["two_mass"] = {"box": HBAR * sym(box)}
    return tree, result


def compare(terms, values, mu):
    radial = two_mass_radial(values["MF"])
    tree, derived = amplitudes(values, mu, radial)
    source = project(terms, values, mu)
    norm = np.linalg.norm(tree)
    insist(norm > 0, "Nonzero probe tree required")
    pure = not (np.any(values["y2"]) and np.any(values["y2Conj"]))
    pure_box_scale = HBAR * norm * (np.linalg.norm(values["y2"])**2 + np.linalg.norm(values["y2Conj"])**2)
    errors = {}
    for part, contributions in derived.items():
        expected = sum(contributions.values())
        for chirality, target in (("PR", expected), ("PL", expected.conj())):
            native = np.stack([source[s, chirality, FAMILY, part] for s in SECTORS])
            # A pure Yukawa makes the box identically zero. Use its tree
            # times Yukawa-square scale to check roundoff in that limit.
            scale = pure_box_scale if part == "two_mass" and pure else max(
                np.linalg.norm(native), np.linalg.norm(target), 1e-100
            )
            errors[f"{part}_{chirality}"] = float(np.linalg.norm(sym(native) - target) / scale)
    insist(max(errors.values()) < TOLERANCE, f"D(-2) mixed Yukawa source mismatch: {errors}")

    # Distinguish the archived scalar field convention from a symmetric
    # kinetic square root, independently of both vertex integrals.
    _, alt = amplitudes(values, mu, radial, symmetric_kinetic=True)
    finite = sum(sum(derived[p].values()) for p in PARTS if p != "pole")
    asm_shift = sum(derived[p]["kinetic"] - alt[p]["kinetic"] for p in ("constant", "log"))
    box = derived["two_mass"]["box"]
    one_mass_vertex = derived["constant"]["vertex"] + derived["log"]["vertex"]
    full_vertex = one_mass_vertex + box
    return {
        "relative_residuals": errors,
        "maximum_relative_residual": max(errors.values()),
        "finite_full_over_tree": float(np.linalg.norm(finite) / norm),
        "finite_vertex_box_over_tree": float(np.linalg.norm(full_vertex) / norm),
        "finite_box_over_native_vertex_box": float(
            np.linalg.norm(box) / max(np.linalg.norm(full_vertex), 1e-100)
        ),
        "symmetric_kinetic_only_change_over_tree": float(np.linalg.norm(asm_shift) / norm),
        "finite_vertex_box_matrices_GeVinv": full_vertex,
    }


def check_mixed_handoff(root, values, uv_values, scalar_values, mu_f, mu_s, vertex, provenance):
    """Nonzero-spurion fixed-order scalar handoff at a common declared point."""
    check_scalar_source(root, provenance)
    path = root / B2_SUBDIR / MODEL / "one_loop_operator_ledger.json"
    ledger = read_json(path)
    extract_inventory(MODEL, ledger)
    extra_terms = [row["raw_inputform"] for row in ledger["terms"]
                   if row["sector"] == "CandidateLeptonNumberViolatingLLHH"
                   and "Proj[-1]" in row["raw_inputform"] and "y2Conj," in row["raw_inputform"]]
    insist(len(extra_terms) == 3 and all("Bar[Coupling[lambdaT3ExtraQ020101I1," in text for text in extra_terms),
           "Native LLHH mixed Higgs coupling conjugation changed")
    provenance["hard_LLHH_ledger"] = sha(path)
    y1, y2, x, mass = (values[k] for k in ("y1", "y2", "y2Conj", "MF"))
    lam, extra = (complex(uv_values[k]) for k in ("lambdaT3", EXTRA_HIGGS))
    square = native_split_scalar_squared_masses(scalar_values)
    numerator = np.einsum("pr,qr->rpq", y1, y2)
    numerator_x = np.einsum("pr,qr->rpq", y1, x)
    tree = np.stack(((y1/mass) @ (y2+x).T, -1j*(y1/mass) @ (y2-x).T)) / np.sqrt(2)

    def soft(pr, scale):
        parts = source_scalar_projection(pr, square, scale)
        return 2 * sym(lam * parts["per_unit_native_lambdaT3"] + extra.conjugate() * parts[
            "per_unit_conjugated_native_lambdaT3ExtraQ020101I1"
        ])

    source = 4 * HBAR / np.sqrt(3) * (lam*numerator.conj() + extra.conjugate()*numerator_x.conj())
    hard_flow = sym(np.einsum("rpq,r->pq", source, 1/mass))
    hard = sym(np.einsum("rpq,r->pq", source, (1+2*np.log(mu_f/mass))/mass))
    strict = hard + 2*hard_flow*np.log(mu_s/mu_f) + soft(tree, mu_s)
    direct = independent_uv(numerator, mass, square, lam, extra)["leading_power"]
    direct += independent_uv(numerator_x, mass, square, extra.conjugate(), lam.conjugate())["leading_power"]
    residual = relative(strict, direct)
    insist(residual < TOLERANCE, "Both-spurion fixed-order LLHH does not close against direct UV")
    shift = soft(vertex, mu_s)
    return {
        "fixed_order_vs_direct_leading_power_relative_residual": residual,
        "strict_one_loop_C5_GeVinv": strict,
        "isolated_vertex_and_box_insertion_at_scalar_threshold_GeVinv": shift,
        "isolated_insertion_over_strict_C5_norm": float(np.linalg.norm(shift) / np.linalg.norm(strict)),
        "scalar_threshold_GeV": mu_s,
        "convention": "Declared native Yukawa and Higgs portal values; frozen strict one loop. "
                      "The finite insertion is one contribution at two-loop order.",
    }


def runt3d2llss_mixed_vertex_audit_audit(root):
    terms, provenance, _ = read_terms(root)
    neutral = [term for term in terms if term.family == FAMILY]
    f, s, uv_values, scalar_values = snapshot(root, provenance)
    mu = float(f["scale_GeV"])
    uv = uv_from_json(MODEL, f["native_uv_rgbeta_couplings_at_muF"], mu_f=mu)
    insist(np.count_nonzero(uv.general_couplings["y2Conj"]) == 0,
           "Archived reference benchmark must have y2Conj=0")
    basis = _heavy_mass_basis_data(
        uv, offdiagonal_atol=0., imaginary_atol=0., takagi_residual_rtol=TOL, takagi_residual_atol=TOL
    )
    rng = np.random.default_rng(33901)
    probe = {
        name: 0.16 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        for name in ("y1", "y2", "y2Conj")
    }
    mass = basis.masses_gev
    base = {"MF": mass, **probe, **dict.fromkeys(QUARTICS, 0j)}
    zeros = np.zeros((3, 3), complex)
    probes = {
        "complex_both_archived_mass_spectrum": base,
        "complex_both_shifted_matching_scale": base,
        "complex_both_exactly_degenerate": {**base, "MF": np.full(3, mass[0])},
        "complex_both_nearly_degenerate": {**base, "MF": mass[0] * np.array([1., 1+1e-12, 1-1e-12])},
        "only_y2": {**base, "y2Conj": zeros},
        "only_y2Conj": {**base, "y2": zeros},
    }
    results = {}
    for name, values in probes.items():
        scale = 1.37 * mu if name == "complex_both_shifted_matching_scale" else mu
        results[name] = compare(neutral, values, scale)

    primary = results["complex_both_archived_mass_spectrum"]
    for name in ("only_y2", "only_y2Conj"):
        insist(results[name]["finite_vertex_box_over_tree"] < TOL,
               "Mixed vertex and box must vanish when either Yukawa is zero")
    insist(primary["finite_vertex_box_over_tree"] > 1e-7 and
           primary["symmetric_kinetic_only_change_over_tree"] > 1e-7,
           "Mixed-loop or scalar EOM control is numerically trivial")
    diagonal = two_mass_radial(np.full(3, mass[0]))
    insist(relative(diagonal, np.full((3, 3), -1 / mass[0]**2)) < TOL,
           "Equal-mass Euclidean radial integral has the wrong limit")
    phases = np.exp(1j*np.array([0.21, -0.44, 0.86]))
    rephased = {**base, "y1": base["y1"] * phases.conj(),
                "y2": base["y2"] * phases, "y2Conj": base["y2Conj"] * phases}
    rotated = compare(neutral, rephased, mu)
    covariance = relative(primary["finite_vertex_box_matrices_GeVinv"],
                          rotated["finite_vertex_box_matrices_GeVinv"])
    insist(covariance < TOL, "Mixed vertex or two-mass box fails Dirac rephasing")
    handoff = check_mixed_handoff(root, base, uv_values, scalar_values, mu, float(s["scale_GeV"]),
                                  primary["finite_vertex_box_matrices_GeVinv"], provenance)
    return {
        "status": "D2MixedYukawaVertexAndBoxClosedInArchivedScalarEOMScheme",
        "model": MODEL, "muF_GeV": mu, "source_sha256": provenance,
        "source_monomials_neutral_four_yukawa": len(neutral),
        "max_relative_residual": max(row["maximum_relative_residual"] for row in results.values()),
        "heavy_Dirac_rephasing_relative_residual": covariance,
        "probes": results,
        "complex_probe_fixed_order_handoff": handoff,
        "inputs": "Deterministic complex native-coordinate probes and archived heavy masses.",
        "projection": "Lepton-exchange-symmetrized ordered native LLSS coefficients.",
        "scalar_scheme": (
            "Archived off-diagonal kinetic term removed by one triangular scalar field redefinition. "
            "A symmetric canonical transformation requires rotating the mass and portal terms as well."
        ),
        "physical_nonzero_y2Conj_benchmark_run": False,
    }


def runt3d2llss_mixed_vertex_audit_main():
    parser = argparse.ArgumentParser(description='Audit D(-2) neutral-scalar mixed Yukawa matching in the archived native basis.')
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = runt3d2llss_mixed_vertex_audit_audit(ROOT)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, default=encode_native, allow_nan=False, indent=2) + "\n",
                           encoding="utf-8")
    probe = result["probes"]["complex_both_archived_mass_spectrum"]
    print("D(-2) mixed y2/y2Conj vertex and two-mass box in native EOM convention: PASSED")
    print(f"Maximum Laurent-component residual: {result['max_relative_residual']:.3e}")
    print(f"Dirac rephasing residual: {result['heavy_Dirac_rephasing_relative_residual']:.3e}")
    print(f"Finite vertex + box / tree norm, complex probe: {probe['finite_vertex_box_over_tree']:.6%}")
    handoff = result["complex_probe_fixed_order_handoff"]
    print(f"Mixed-probe fixed-order C5 vs direct UV: {handoff['fixed_order_vs_direct_leading_power_relative_residual']:.3e}")
    print("Pure-y2, pure-y2Conj and equal-mass controls: PASSED")
    print(f"Report: {args.output}")


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('RunT3D2LLSSGaugeKineticAudit', 'RunT3D2LLSSMixedVertexAudit')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.matching.d2_llss_vertices <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'RunT3D2LLSSGaugeKineticAudit':
        runt3d2llss_gauge_kinetic_audit_main()
    elif check == 'RunT3D2LLSSMixedVertexAudit':
        runt3d2llss_mixed_vertex_audit_main()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
