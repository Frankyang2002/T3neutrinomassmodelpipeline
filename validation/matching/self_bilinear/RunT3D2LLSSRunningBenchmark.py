"""Run the D(-2) LLSS/LLHH topology in a declared native benchmark convention."""

from __future__ import annotations


from RGE.general.GenerateGeneralT3RGBetaBasis import quartic_declaration_source

import argparse
from itertools import permutations
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from sympy.parsing.mathematica import parse_mathematica

from validation.matching.background.general_batch1_api import decode_native, load_batch1
from validation.matching.conditional.a4_direct_hard_soft import _direct_uv_integrals
from validation.matching.conditional.hard_llhh_source import extract_inventory
from validation.matching.conditional.native_triplet_basis_batch15 import (
    complex_to_interleaved_real, heavy_source_from_reference, relative_operator_ward, triplet_cg_from_seed,
)
from validation.matching.conditional.two_model_joint_scalar_batch9 import quartic_source_path
from validation.matching.conditional.two_model_master_wilson_batch13 import (
    add_d2_extra_hhss, add_d2_extra_scalar_only, gauge_sectors, scalar_quartic_from_matchete,
    sm_yukawa_tensor, source_to_master,
)
from validation.matching.conditional.two_model_physical_closure_batch14 import (
    _baseline_reference_columns,
)
from Numerical.matching.ScalarMatching import match_scalar_threshold
from validation.rge.wilson.coordinates import embed_c5
from validation.rge.Aminus4EFT1Couplings import F_LABELS
from Numerical.matching.mass_basis.FermionMassBasis import _heavy_mass_basis_data
from validation.rge.GeneralT3DynamicFermionWilson import nonmixed_boundary, uv_from_json
from validation.rge.T3A4NativeWilsonBridge import spherical_cg, verify_su2_singlet_cg
from Numerical.running.WilsonBeta import Couplings, collinear
from Numerical.running.Wilson import TensorBasis, c5_projection, interpolate
from Numerical.running.WilsonBeta import six_term_beta_total
from validation.matching.aminus4.RunT3A4DirectHardSoft import _run_smeft
from validation.matching.self_bilinear.RunT3D2LLSSPortalHandoff import (
    TENSORS, check_scalar_source, quartic_conversion, record, snapshot, source_scalar_projection,
)
from validation.matching.RunT3D2NativeLLSSAudit import (
    B1_SUBDIR, B2_SUBDIR, HBAR, MODEL, QUARTICS, ROOT, SECTORS, TOL, archived_cross_portal,
    encode_native, insist, native_split_scalar_squared_masses, project, read_json, read_terms,
    relative, sha,
)

HIGGS = tuple(range(4))
HEAVY = np.arange(4, 12)
EXTRA_HIGGS = "lambdaT3GeneralQ020101I1"
NATIVE_EXTRA_HIGGS = "lambdaT3ExtraQ020101I1"
SINGLET_HIGGS = "lambdaT3GeneralQ110002I1"
SCALAR_EXTRAS = tuple("lambdaT3GeneralQ" + suffix for suffix in ("000004I1", "000013I1", "001102I1"))
LEP_LABELS = tuple(name for name in F_LABELS if name.startswith(("L[", "ec[")))
LEP_BLOCK = np.array([F_LABELS.index(label) for label in LEP_LABELS])
LEPTONS = tuple(tuple(LEP_LABELS.index(f"L[{i},{j}]") for j in (1, 2)) for i in (1, 2, 3))
BASIS = TensorBasis(len(LEP_LABELS), 12, LEPTONS, HIGGS)


def sym(x):
    return (x + x.T) / 2


def rgbeta_triplet_frame(seed, b):
    """Fix the triplet phase by the ordinary Higgs portal coefficient tensor."""
    native = triplet_cg_from_seed(seed)
    reference = spherical_cg()
    verify_su2_singlet_cg(reference)
    adapted, *_ = np.linalg.lstsq(native.reshape(4, 3), b * reference.reshape(4, 3), rcond=None)
    insist(max(relative(adapted.conj().T @ adapted, np.eye(3)),
               relative(native @ adapted, b * reference)) < TOL,
           "D(-2) Higgs portal has no expected unitary reference map")
    rotation = np.eye(8)
    rotation[:6, :6] = complex_to_interleaved_real(adapted)
    return rotation


def convert_higgs_portal_columns(root, seed, columns, b, provenance):
    """Compare two entire real-field actions to the RGBeta S2 reference."""
    path = root / TENSORS
    provenance["archived_Matchete_extra_Higgs_portal_tensor"] = sha(path)
    extra = record(read_json(path)["models"][MODEL]["tensors"], NATIVE_EXTRA_HIGGS)
    insist(extra["species"] == ["Hdag", "Hdag", "S1dag", "S2dag"] and
           extra["dimensions"] == [2, 2, 3, 1] and extra["potential_prefactor"] == "1",
           "D(-2) extra Higgs portal declaration changed")
    components = np.array([complex(parse_mathematica(x)) for x in extra["components"]]).reshape(2, 2, 3)
    insist(relative(components, triplet_cg_from_seed(seed).conj()) < TOL,
           "D(-2) native extra Higgs portal is not the reflected ordinary tensor")
    rgbpath = root / "RGE/running/rgbeta/T3RGBetaModel.wl"
    extpath, declaration, registration_hashes = quartic_declaration_source(root,"D_-2",allow_legacy_archive=True)
    provenance["RGBeta_baseline_model"] = sha(rgbpath)
    provenance["RGBeta_extra_quartic_model"] = sha(extpath)
    provenance.update(registration_hashes)
    ordinary = "".join(rgbpath.read_text(encoding="utf-8-sig").split())
    extension = "".join(declaration.split())
    primitive = "delS2[SU2L,#3,#1,#2]"
    insist(f"T3RGBetaMixInvariant[3,1]:=({primitive}&);" in ordinary and
           "AddQuartic[lambdaT3,{H,H,S1,Bar@S2},GroupInvariant->T3RGBetaMixInvariant[dS1,dS2]," in ordinary and
           f"AddQuartic[{EXTRA_HIGGS},{{Bar@H,Bar@H,Bar@S1,Bar@S2}},GroupInvariant->({primitive}&)," in extension,
           "D(-2) RGBeta Higgs portal invariants changed")
    insist("T3RGBetaYukawaInvariant[3,2]:=(delS2[SU2L,#1,#2,#3]&);" in ordinary and
           "T3RGBetaYukawaInvariant[1,2]:=(eps[SU2L@fund,#2,#3]&);" in ordinary,
           "D(-2) RGBeta Yukawa invariant normalization source changed")
    log_path = root / B2_SUBDIR / MODEL / "native_matching.log"
    provenance["native_F_matching_log"] = sha(log_path)
    log = log_path.read_text(encoding="utf-8-sig")
    for symbol, dims in (("T3Y1CG", "2, 2, 3"), ("T3Y2CG", "2, 2, 1")):
        insist(f"CG {symbol}: dims={{{dims}}}" in log and f"DefineCG result: InputForm[{symbol}]" in log,
               f"D(-2) archived {symbol} representation changed")

    # Independent fourth derivative of P + h.c. using H,S1,S2 complex fields.
    legs = np.zeros((6, 12), complex)
    for row in range(6):
        legs[row, 2*row:2*row+2] = [1, 1j]
    h, s1, s2 = legs[:2] / np.sqrt(2), legs[2:5] / np.sqrt(2), legs[-1] / np.sqrt(2)
    invariants = {
        "lambdaT3": (h, s1, s2.conj()),
        EXTRA_HIGGS: (h.conj(), s1.conj(), s2.conj()),
    }
    errors = {}
    for name, (hh, triplet, singlet) in invariants.items():
        base = np.einsum("ijk,ia,jb,kc,d->abcd", spherical_cg(), hh, hh, triplet, singlet)
        derivative = sum(base.transpose(order) for order in permutations(range(4)))
        expected = tuple(2 * np.real(z * derivative) for z in (1, 1j))
        errors[name] = [relative(q, -b * target) for q, target in zip(columns[name], expected)]
        columns[name] = tuple(-q / b for q in columns[name])
    insist(max(max(row) for row in errors.values()) < TOL, "D(-2) Higgs portal action conversion failed")
    return errors


def lift_pr(split, seed, rotation, labels):
    """Lift the two ordered PR matrices using the archived native PL CG orbit."""
    conjugate_triplet = np.zeros((3, 8), complex)
    for i in range(3):
        conjugate_triplet[i, 2*i:2*i+2] = [1, -1j]
    cg = triplet_cg_from_seed(seed)
    raw = np.zeros((3, 3, 2, 2, 8, 8), complex)
    raw[..., 6:] = np.einsum("apq,ijk,kA->pqijAa", split.conj(), cg, conjugate_triplet) / np.sqrt(2)
    raw = (raw + raw.transpose(1, 0, 3, 2, 4, 5) + raw.swapaxes(4, 5)
           + raw.transpose(1, 0, 3, 2, 5, 4)) / 4
    return source_to_master(raw, labels, rotation, MODEL)


def quartic_columns(root, seed, rotation, endpoint):
    """Linearly prepare the D(-2) quartic tensor for the saved trajectory."""
    columns = {key: (tensor, None) for key, tensor in _baseline_reference_columns(MODEL).items()}
    native = []
    zero = dict.fromkeys(endpoint, 0.)
    for value in (1, 1j):
        q, _ = scalar_quartic_from_matchete(
            seed, {**zero, "lambdaT3": np.asarray(value)}, MODEL, np.eye(8), native_source_from_reference=rotation
        )
        native.append(q)
    columns["lambdaT3"] = tuple(native)
    # S2 -> S2† in the portal only. The saved extra Higgs symbol multiplies
    # the conjugate orientation, so the imaginary coefficient changes sign.
    sign = np.ones(12)
    sign[-1] = -1
    reflect = np.einsum("a,b,c,d->abcd", sign, sign, sign, sign)
    columns[EXTRA_HIGGS] = (native[0] * reflect, -native[1] * reflect)
    # These existing builders use V=-c P+h.c. RGBeta's potential has +c P.
    for name in SCALAR_EXTRAS:
        tensors = []
        for value in (1, 1j):
            q = np.zeros((12,)*4)
            add_d2_extra_scalar_only(q, {**zero, name: np.asarray(-value)})
            tensors.append(q)
        columns[name] = tuple(tensors)
    tensors = []
    for value in (1, 1j):
        q = np.zeros((12,)*4)
        add_d2_extra_hhss(q, root, {**zero, SINGLET_HIGGS: np.asarray(-value)}, np.eye(8))
        tensors.append(q)
    columns[SINGLET_HIGGS] = tuple(tensors)
    insist(all(key in endpoint for key in columns), "Missing running quartic coordinate")
    return columns


def quartic(columns, values):
    result = np.zeros((12,)*4)
    for name, (real, imag) in columns.items():
        z = complex(values[name])
        result += z.real * real
        if imag is not None:
            result += z.imag * imag
        else:
            insist(abs(z.imag) < TOL, f"Expected real {name}")
    return result


def inputs(values, columns):
    # Archive SM Yukawas are Dirac matrices. In the native PL frame the
    # entries of the tensors multiplying Weyl bilinears are conjugated.
    y = sm_yukawa_tensor({k: values[k].conj() for k in ("yu", "yd", "ye")}, tuple(F_LABELS))
    full = Couplings(y, quartic(columns, values), gauge_sectors(values, MODEL, np.eye(8)))
    small = Couplings(y[LEP_BLOCK[:, None], LEP_BLOCK], full.quartic, tuple(
        (g, tuple((t[np.ix_(LEP_BLOCK, LEP_BLOCK)], ts) for t, ts in gens))
        for g, gens in full.gauge
    ))
    # The quark contribution enters the LNV block through the Higgs collinear
    # term. Compute the omitted scalar matrix from the complete SM tensor.
    return full, small, collinear(full)[0] - collinear(small)[0]


def beta_small(c, point):
    small, correction = point
    scalar = np.einsum("bd,ijad->ijab", correction, c, optimize=True)
    return six_term_beta_total(c, small) + scalar + scalar.swapaxes(2, 3)


def check_reduction(c, full, small_point):
    indices = np.ix_(LEP_BLOCK, LEP_BLOCK, np.arange(12), np.arange(12))
    full_c = np.zeros((len(F_LABELS), len(F_LABELS), 12, 12), complex)
    full_c[indices] = c
    derivative = six_term_beta_total(full_c, full)
    small_result = beta_small(c, small_point)
    closure = np.zeros_like(derivative)
    closure[indices] = small_result
    err = relative(closure, derivative)
    insist(err < 1e-10, f"Reduced lepton block disagrees with full beta: {err:.3e}")
    return err


def scalar_match(c, q, squares, mu_s, strict_tree=None):
    args = {}
    if strict_tree is not None:
        args.update(full_wilson_tree_mf=strict_tree, full_wilson_strict_ms=c)
    return match_scalar_threshold(
        full_wilson_ms=c, full_quartic_ms=q, scalar_mass2_background=np.diag(np.repeat(squares, (6, 1, 1))),
        lepton_indices=np.asarray(LEPTONS), higgs_indices=np.asarray(HIGGS),
        heavy_indices=HEAVY, R_wilson_from_background=np.eye(8), mu_s=mu_s,
        mode="strict_one_loop" if strict_tree is not None else "rge_improved", **args,
    )


def independent_uv(numerator, masses, squares, lam, extra):
    """Evaluate the direct leading-power and exact radial loop, by split scalar."""
    radial = np.array([[_direct_uv_integrals(squares[0], other, m) for m in masses]
                       for other in squares[1:]])
    result = {}
    for name, kernels in zip(("exact", "leading_power"), radial.transpose(2, 0, 1)):
        normal = (kernels[0] + kernels[1]) / 2
        anomalous = (kernels[0] - kernels[1]) / 2
        result[name] = -4 * HBAR / np.sqrt(3) * sym(
            np.einsum("rpq,r->pq", numerator.conj(), lam * normal + extra.conjugate() * anomalous)
        )
    return result


def run_flow(trajectory, columns, scales, initial, rtol):
    """Use the hashed scalar-EFT samples with linear interpolation in log scale."""
    points = [inputs(trajectory.at("eft1", float(mu)), columns)[1:] for mu in scales]
    logs = np.log(scales)
    dims = initial.shape

    def rhs(t, flat):
        k = int(np.clip(np.searchsorted(logs, t) - 1, 0, len(logs) - 2))
        w = (t - logs[k]) / (logs[k + 1] - logs[k])
        cb = interpolate([points[k][0], points[k+1][0]], logs[k:k+2], t)
        trace = (1 - w) * points[k][1] + w * points[k+1][1]
        return (HBAR * np.stack([beta_small(c, (cb, trace)) for c in flat.reshape(dims)])).ravel()

    # Pack the two independent solutions together for a common adaptive step.
    # Rescale the small LLSS contribution so its error is controlled equally.
    scale = np.linalg.norm(initial.reshape((2, -1)), axis=1)
    insist(min(scale) > 0, "Both running seeds must have a nonzero norm")
    scales_on_state = scale.reshape((2, 1, 1, 1, 1))
    running = solve_ivp(rhs, (logs[-1], logs[0]), (initial / scales_on_state).ravel(),
                        rtol=rtol, atol=rtol * 1e-4, method="DOP853", max_step=np.max(np.diff(logs)))
    insist(running.success and np.isfinite(running.y).all(), "D(-2) EFT1 Wilson integration failed")
    return running.y[:, -1].reshape(dims) * scales_on_state, running.nfev


def audit(root, low_scale, *, rgbeta_units=False):
    terms, provenance, _ = read_terms(root)
    quartic_conversion(root, provenance)
    check_scalar_source(root, provenance)
    f, s, uv_values, scalar_values = snapshot(root, provenance)
    mu_f, mu_s = float(f["scale_GeV"]), float(s["scale_GeV"])
    insist(0 < low_scale <= mu_s, "Require SMEFT scale below the scalar threshold")
    path = root / B2_SUBDIR / MODEL / "one_loop_operator_ledger.json"
    extract_inventory(MODEL, read_json(path))
    provenance["hard_LLHH_ledger"] = sha(path)
    f_native = f["native_uv_rgbeta_couplings_at_muF"]
    uv = uv_from_json(MODEL, f_native, mu_f=mu_f)
    b = math.sqrt(2) / 3**0.25
    if rgbeta_units:
        # The archived Matchete interaction uses default CG norm squared
        # sqrt(2*2*3). RGBeta delS2 has norm squared 3. The singlet norms
        # both equal 2. Choose the real-positive Yukawa magnitude convention.
        # For y2Conj=0 the unfixed Yukawa phase is common to the entire C5.
        uv = uv_from_json(MODEL, {**f_native, "y1": uv.y1 / b}, mu_f=mu_f)
    extra_y = uv.general_couplings["y2Conj"]
    insist(np.count_nonzero(extra_y) == 0, "The running benchmark requires y2Conj=0 at muF")
    masses = _heavy_mass_basis_data(uv, offdiagonal_atol=0., imaginary_atol=0.,
                                   takagi_residual_rtol=TOL, takagi_residual_atol=TOL)
    source, _ = nonmixed_boundary(MODEL, uv, repo_root=root, mu_f=mu_f)
    provenance["F_tree_seed_used_for_comparison"] = sha(source.path)
    seed = read_json(source.path)
    rotation = rgbeta_triplet_frame(seed, b) if rgbeta_units else heavy_source_from_reference(MODEL, seed)[0]
    vpath = quartic_source_path(root, MODEL)
    provenance["potential_seed"] = sha(vpath)
    qseed = read_json(vpath)
    insist(relative(triplet_cg_from_seed(seed), triplet_cg_from_seed(qseed)) < TOL,
           "D(-2) quartic and Wilson CG conventions differ")
    columns = quartic_columns(root, qseed, rotation, uv_values)
    portal_factor = -1 / b if rgbeta_units else 1.
    portal_action_errors = convert_higgs_portal_columns(root, seed, columns, b, provenance) if rgbeta_units else None
    ordinary, _ = archived_cross_portal(root, f["native_uv_rgbeta_couplings_at_muF"], provenance)
    values = {
        "MF": masses.masses_gev, "y1": masses.y1, "y2": masses.y2, "y2Conj": extra_y,
        QUARTICS[0]: ordinary, QUARTICS[1]: -complex(uv_values[SCALAR_EXTRAS[-1]]),
    }
    matrices = project(terms, values, mu_f)
    tree_pr = np.stack([matrices[a, "PR", "tree", "tree"] for a in SECTORS])
    finite_pr = np.stack([
        sum(matrix for (a, ch, _, order), matrix in matrices.items()
            if a == name and ch == "PR" and order in ("constant", "log", "two_mass"))
        for name in SECTORS
    ])
    tree = lift_pr(tree_pr, seed, rotation, LEP_LABELS)
    tree_error = relative(tree, source_to_master(source.raw, LEP_LABELS, rotation, MODEL))
    insist(tree_error < TOL, "Native projected tree and full polynomial tree disagree")
    finite = lift_pr(finite_pr, seed, rotation, LEP_LABELS)

    trajectory = load_batch1(root / B1_SUBDIR / MODEL)
    f_values = trajectory.at("eft1", mu_f)
    insist(all(relative(f_values[k], uv_values[k]) < TOL for k in f_values),
           "EFT1 running requires continuous renormalisable coefficients in this benchmark")
    full_f, at_f, trace_f = inputs(f_values, columns)
    full_s, at_s, trace_s = inputs(scalar_values, columns)
    lam, extra = (portal_factor * complex(f_values[key]) for key in ("lambdaT3", EXTRA_HIGGS))
    squares = native_split_scalar_squared_masses(scalar_values)
    projection = source_scalar_projection(tree_pr, squares, mu_s)
    response = lam * projection["per_unit_native_lambdaT3"] + extra.conjugate() * projection[
        "per_unit_conjugated_native_lambdaT3ExtraQ020101I1"
    ]
    # Native coefficients are ordered matrices. The canonical SMEFT
    # Lagrangian uses (1/2) C5 (LH)(LH), hence 2 sym(native).
    known_soft = 2 * sym(response)
    numerator = np.einsum("pr,qr->rpq", masses.y1, masses.y2)
    mass = masses.masses_gev
    hard_factor = 4 * HBAR / np.sqrt(3)
    hard = hard_factor * lam * sym(np.einsum("rpq,r->pq", numerator.conj(), (1 + 2*np.log(mu_f/mass))/mass))
    known_log = hard_factor * lam * sym(np.einsum("rpq,r->pq", numerator.conj(), 1/mass)) * (2*np.log(mu_s/mu_f))
    hard_tensor = embed_c5(hard, BASIS)
    log = HBAR * math.log(mu_s/mu_f) * beta_small(tree, (at_f, trace_f))
    fixed = scalar_match(tree + hard_tensor + log, at_f.quartic, squares, mu_s, strict_tree=tree)
    direct = independent_uv(numerator, mass, squares, lam, extra)
    # Exercise both portal phases independently, including the conjugation
    # that the essentially real archived Higgs couplings cannot test.
    probe = 0.9 + 0.31j
    phase_checks = {}
    for name, expected in (
        ("lambdaT3", probe * projection["per_unit_native_lambdaT3"]),
        (EXTRA_HIGGS, probe.conjugate() * projection["per_unit_conjugated_native_lambdaT3ExtraQ020101I1"]),
    ):
        q_probe = quartic(columns, {**dict.fromkeys(columns, 0j), name: probe})
        actual = scalar_match(tree, q_probe, squares, mu_s)["c5_scalar_bubble"]
        phase_checks[f"native_scalar_bubble_complex_probe_{name}"] = relative(actual, 2 * portal_factor * sym(expected))
    checks = {
        **phase_checks,
        "tree_projection": tree_error,
        "frozen_log_vs_native_factor": relative(c5_projection(log, BASIS), known_log),
        "frozen_scalar_bubble_vs_native_factor": relative(fixed["c5_scalar_bubble"], known_soft),
        "fixed_order_vs_direct_UV_leading_power": relative(fixed["c5_smeft_at_ms"], direct["leading_power"]),
        "reduced_vs_full_beta_at_F": check_reduction(tree + hard_tensor + finite, full_f, (at_f, trace_f)),
    }
    insist(max(checks.values()) < 1e-9, f"D(-2) fixed-order or beta validation failed: {checks}")
    initial = np.stack((tree + hard_tensor, finite))
    coarse, n1 = run_flow(trajectory, columns, np.geomspace(mu_s, mu_f, 25), initial, 1e-8)
    evolved, n2 = run_flow(trajectory, columns, np.geomspace(mu_s, mu_f, 49), initial, 1e-9)
    checks["running_grid_convergence"] = max(relative(lhs, rhs) for lhs, rhs in zip(coarse, evolved))
    checks["reduced_vs_full_beta_at_S"] = check_reduction(evolved.sum(axis=0), full_s, (at_s, trace_s))
    checks["running_endpoint_Ward"] = max(
        relative_operator_ward(evolved.sum(axis=0), tf, ts)
        for _, gs in at_s.gauge for tf, ts in gs
    )
    insist(checks["running_grid_convergence"] < 2e-4 and checks["running_endpoint_Ward"] < 1e-9,
           f"D(-2) running convergence or Ward check failed: {checks}")
    base, delta = (scalar_match(c, at_s.quartic, squares, mu_s)["c5_smeft_at_ms"] for c in evolved)
    coarse_delta = scalar_match(coarse[1], at_s.quartic, squares, mu_s)["c5_smeft_at_ms"]
    checks["finite_LLSS_C5_grid_convergence"] = relative(coarse_delta, delta)
    insist(checks["finite_LLSS_C5_grid_convergence"] < 2e-5,
           f"Finite LLSS C5 projection is sensitive to interpolation: {checks['finite_LLSS_C5_grid_convergence']:.3e}")
    total = base + delta
    low = {
        name: _run_smeft(matrix, s, low_scale, boundary="Declared D(-2) native topology convention",
                         status="ConditionalD2TopologySMEFTEvolution")
        for name, matrix in (("fixed_order", fixed["c5_smeft_at_ms"]), ("running_tree_LLSS", base),
                             ("running_with_finite_LLSS", total))
    }
    low_base = decode_native(low["running_tree_LLSS"]["C5_low_GeVinv"])
    low_total = decode_native(low["running_with_finite_LLSS"]["C5_low_GeVinv"])
    return {
        "status": "D2TopologyRunningBenchmarkChecked_ConditionalConvention",
        "model": MODEL, "scales_GeV": {"F": mu_f, "S": mu_s, "low": low_scale},
        "source_sha256": provenance, "relative_residuals": checks,
        "C5_at_S_GeVinv": {"fixed_order": fixed["c5_smeft_at_ms"], "direct_UV": direct,
                           "running_tree_LLSS": base, "running_finite_LLSS_shift": delta,
                           "running_with_finite_LLSS": total},
        "relative_finite_LLSS_shift_at_S": float(np.linalg.norm(delta) / np.linalg.norm(base)),
        "relative_finite_LLSS_shift_at_low_scale": float(np.linalg.norm(low_total - low_base) / np.linalg.norm(low_base)),
        "relative_running_vs_fixed_order_at_S": relative(base, fixed["c5_smeft_at_ms"]),
        "SMEFT": low, "wilson_rhs_evaluations": [n1, n2],
        "counting": "Fixed order is strict one loop. Evolved finite LLSS shifts C5 starting at two loops.",
        "input_convention": "RGBeta reference action" if rgbeta_units else "Archived values treated as native inputs",
        "convention": (
            ("The two Higgs-mixing quartics use the shared RGBeta reference action. "
             "The Yukawa conversion uses the CG magnitudes and a common phase choice. "
             if rgbeta_units else
             "Archived y1,y2 and the two Higgs-mixing quartic coordinates are used as native inputs. ")
            + "The canonical C5 projection is compared to twice the symmetrized ordered native amplitude. "
            "The full physical RGBeta/Matchete coordinate dictionary remains unverified."
        ),
        "normalization": {
            "native_over_RGBeta_y1_magnitude": 1/b if rgbeta_units else 1.,
            "native_over_RGBeta_y2_magnitude": 1.,
            "native_over_RGBeta_Higgs_portal_coefficients": portal_factor,
            "Higgs_portal_real_imaginary_action_residuals": portal_action_errors,
            "yukawa_common_phase_choice": "positive conversion magnitude for y2Conj=0",
            "ordered_native_amplitude_to_symmetric_C5_factor": 2.,
        },
        "signed_cross_package_yukawa_action_measured_live": False,
        "absolute_physical_prediction_certified": False,
        "mixed_y2_y2Conj_vertex_checked": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--low-scale", type=float, default=91.1876)
    parser.add_argument("--rgbeta-units", action="store_true",
                        help="Apply the reference CG and Higgs-portal action normalization")
    args = parser.parse_args()
    report = audit(ROOT, args.low_scale, rgbeta_units=args.rgbeta_units)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, default=encode_native, indent=2, allow_nan=False) + "\n",
                           encoding="utf-8")
    print("D(-2) conditional EFT1 running and SMEFT handoff: PASSED")
    print(f"Inputs: {report['input_convention']}")
    print(f"Fixed-order vs direct UV residual: {report['relative_residuals']['fixed_order_vs_direct_UV_leading_power']:.3e}")
    print(f"Running vs fixed-order C5: {report['relative_running_vs_fixed_order_at_S']:.6%}")
    print(f"Finite LLSS impact on running C5: {report['relative_finite_LLSS_shift_at_S']:.6%}")
    low = report["SMEFT"]["running_with_finite_LLSS"]
    print("Conditional low-scale masses [eV]: " + ", ".join(f"{m:.8g}" for m in low["masses_eV"]))
    print(f"Report: {args.output}")


if __name__ == "__main__":
    main()
