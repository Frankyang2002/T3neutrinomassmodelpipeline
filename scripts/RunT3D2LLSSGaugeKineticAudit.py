"""Check D(-2) gauge cancellation and four-Yukawa LLSS field matching."""

from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re

import numpy as np
from scipy.integrate import quad

from Numerical.core.RGBetaEvaluator import evaluate_inputform_expression
from Numerical.parallel_t3.complete.native_triplet_basis_batch15 import (
    fundamental, generators_from_cg, heavy_source_from_reference, relative_operator_ward,
    triplet_cg_from_seed,
)
from Numerical.parallel_t3.complete.two_model_master_wilson_batch13 import (
    gauge_sectors, source_to_master,
)
from Numerical.running.Aminus4EFT1Couplings import F_LABELS
from Numerical.running.FinalC5TrajectoryAdapter import _heavy_mass_basis_data
from Numerical.running.GeneralT3DynamicFermionWilson import nonmixed_boundary, uv_from_json
from RGE.running.intermediate.GeneralEFT1SevenTermFlow import Couplings
from RGE.running.intermediate.GeneralEFT1SixTermReferenceCandidate import six_term_beta_total
from scripts.RunT3D2LLSSPortalHandoff import snapshot, source_scalar_projection
from scripts.RunT3D2NativeLLSSAudit import (
    B1_SUBDIR, B2_SUBDIR, HBAR, MODEL, QUARTICS, ROOT, SECTORS, TOL,
    encode_native, insist, native_split_scalar_squared_masses, project, read_json,
    read_terms, relative, sha, split_matchete_sum,
)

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


def audit(root):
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = audit(ROOT)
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


if __name__ == "__main__":
    main()
