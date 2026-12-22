"""Finite renormalisable B/C fermion-threshold benchmark in the symmetric scalar basis."""

from __future__ import annotations


import argparse
import json
from pathlib import Path

import mpmath as mp
import numpy as np

from research.parallel_t3.background.general_batch1_api import encode_native
from research.parallel_t3.complete.a4_direct_hard_soft import split_matchete_sum
from Numerical.matching.ScalarMatching import b0bar, scalar_gauge_ward_residuals
from research.running.All16ConditionalFullWilsonTrial import hhss_full_quartic
from research.running.BCScalarEFTBackground import Q_IDX, gauge_tensors, three_pairings
from validation.matching.CheckT3BCMajoranaIndexedLLSS import load_archive
from validation.matching.CheckT3BCMajoranaScalarKineticBasis import pl_yukawa_block, scalar_pair_action, trace_gram
from validation.matching.RunT3BCMajoranaLLSSGaugeYukawaAudit import HBAR, M_COMMON, M_SPLIT, MU
from validation.rge.RunT3BCMajoranaLLSSQuarticAudit import MODEL_COUNTS, insist, relative, sha
from research.matching.mixed.RunT3BCMajoranaPortalRunning import benchmark_inputs


def quartic_leg_shift(q, generator):
    one = np.einsum("ae,ebcd->abcd", generator, q, optimize=True)
    return sum(one.swapaxes(0, axis) for axis in range(4))


def potential_shift(block, masses, mu):
    """Heavy-light Majorana determinant through fourth order in real fields.

    With linear light-heavy mass B(phi), let P=B^dagger B. The quartic
    potential is hbar sum_rs [|P_rs|^2 Bbar0(Mr^2,Ms^2)
    - Mr Ms Re(P_rs^2) J(Mr^2,Ms^2)]. J is the convergent integral
    with one massless and two massive propagators at zero momentum.
    """
    heavy = np.repeat(masses, block.shape[1] // len(masses))
    squares = masses**2
    mass = 2 * HBAR * trace_gram(block, squares*(1 + 2*np.log(mu/masses)))
    b0 = np.array([[b0bar(a,b,mu) for b in squares] for a in squares])
    # Stable at or near degeneracy. J(a,b) = log(a/b)/(a-b).
    a, b = squares[:, None], squares[None, :]
    x = (a-b)/(a+b)
    divided = np.divide(np.arctanh(x), x, out=np.ones_like(x), where=x!=0) / ((a+b)/2)
    reps = np.repeat(np.arange(len(masses)), block.shape[1]//len(masses))
    b0 = b0[np.ix_(reps, reps)]
    j = divided[np.ix_(reps, reps)] * heavy[:, None] * heavy[None, :]
    p = np.einsum("ira,isb->abrs", block.conj(), block, optimize=True)
    p = (p + p.swapaxes(0, 1))/2
    chiral_even = np.einsum("abrs,cdrs,rs->abcd", p.conj(), p, b0, optimize=True)
    chiral_flip = np.einsum("abrs,cdrs,rs->abcd", p, p, j, optimize=True)
    return mass, 8 * HBAR * three_pairings((chiral_even-chiral_flip).real)


def lepton_kinetic(block, masses, mu):
    weights = np.repeat(.75+np.log(mu/masses), block.shape[1]//len(masses))
    result = HBAR * np.einsum("ira,jra,r->ij", block, block.conj(), weights, optimize=True)
    return np.trace(result.reshape(3, 2, 3, 2), axis1=1, axis2=3)/2


def charged_lepton_vertex(ye):
    """Light doublet, charged singlet and real Higgs axes in the PL convention."""
    real_h_conjugate = np.kron(np.eye(2), np.array([1, -1j])/np.sqrt(2))
    return np.einsum("pq,wA->pwqA", ye.conj(), real_h_conjugate).reshape(6, 3, 4)


def higgs_portal_shift(block, ye, masses, mu):
    """The hard two-Higgs two-heavy-scalar box, including both scalar species."""
    a = charged_lepton_vertex(ye)
    mixed = np.einsum("ieA,ira->erAa", a.conj(), block, optimize=True)
    weights = np.repeat(1+2*np.log(mu/masses), block.shape[1]//len(masses))
    q = 8 * HBAR * np.einsum("erAa,erBb,r->ABab", mixed.conj(), mixed, weights, optimize=True).real
    return (q+q.swapaxes(0,1)+q.swapaxes(2,3)+q.transpose(1,0,3,2))/4


def weak_shift(model, g2, masses, mu):
    # The Majorana adjoint has Dynkin index 2 and beta weight 2/3.
    return HBAR * g2**3 * (4/3) * np.log(masses/mu).sum() if model == "C_-1" else 0.


def determinant_probe(block, masses, mu, direction, light_vertex=None):
    """Finite differences of the actual heavy eigenvalue potential."""
    with mp.workdps(65):
        B = np.einsum("ira,a->ir", block, direction)
        nl, nh = B.shape
        light_dimension = nl if light_vertex is None else nl + light_vertex.shape[1]
        mass = mp.matrix(light_dimension+nh)
        for i in range(nl):
            for j in range(nh):
                mass[i, light_dimension+j] = mass[light_dimension+j, i] = mp.mpc(complex(B[i, j]))
        if light_vertex is not None:
            for i in range(nl):
                for j in range(light_vertex.shape[1]):
                    mass[i, nl+j] = mass[nl+j, i] = mp.mpc(complex(light_vertex[i, j]))
        probe_mass = np.repeat(masses, nh//len(masses))
        mu_sq = mp.mpf(mu)**2

        def potential(x):
            matrix = mp.sqrt(x)*mass
            for j, value in enumerate(probe_mass):
                matrix[light_dimension+j, light_dimension+j] = float(value)
            eigen = mp.eighe(matrix.H*matrix, eigvals_only=True)
            return -sum(z*z*(mp.log(z/mu_sq)-mp.mpf("1.5"))
                        for z in list(eigen)[-nh:]) / (32*mp.pi**2)

        # Interpolate in x=h^2. The heavy eigenvalues define the hard
        # threshold. The light eigenvalues account for the light EFT.
        step = mp.mpf(300)
        xs = [step*j for j in range(6)]
        zero = potential(mp.mpf(0))
        values = [potential(x)-zero for x in xs]
        coeff = mp.lu_solve(mp.matrix([[mp.mpf(j)**k for k in range(6)] for j in range(6)]), mp.matrix(values))
        return float(2*coeff[1]/step), float(24*coeff[2]/step**2)


def archive_controls(model, source, block, values, g2):
    """Check two Green-basis channels against the saved equal-mass source."""
    rows = split_matchete_sum(source.read_text(encoding="utf-8-sig"))
    weak = [row for row in rows if "FieldStrength[W," in row and "hbar" in row]
    gamma = [row for row in rows if "Coupling[Ye," in row and "Proj[-1]" in row and "hbar" in row]
    common = np.full(3, M_COMMON)
    scale = 1.17*M_COMMON
    weak_relative = 0.
    if model == "C_-1":
        logs = [row for row in weak if "Log[μbar2/Coupling[MF, {}, 0]^2]" in row]
        insist(len(weak) == 2 and len(logs) == 1 and logs[0].startswith("- hbar*FieldStrength[W,"),
               "Unexpected archived triplet gauge source")
        # L = -W^2/(4g2^2). The source's log coefficient is -hbar.
        from_source = -2 * HBAR*g2**3 * 2*np.log(scale/M_COMMON)
        weak_relative = relative(weak_shift(model, g2, common, scale), from_source)
    else:
        insist(not weak, "Unexpected archived singlet gauge source")

    native_norm = 1. if model == "B_-1" else np.sqrt(3)
    for name in ("y1", "y2"):
        legs = [row for row in gamma if f"Coupling[{name}," in row]
        log = [row for row in legs if "Log[" in row]
        finite = [row for row in legs if "ϵ" not in row and "Log[" not in row]
        form = "Sqrt[3]*" if model == "C_-1" else ""
        insist(len(legs) == 3 and len(log) == len(finite) == 1 and
               finite[0].startswith(f"+ (3*{form}hbar*") and finite[0].endswith("/8") and
               log[0].startswith(f"+ ({form}hbar*") and log[0].endswith("/4"),
               f"Unexpected archived {name} charged-lepton source")
    y_ref = sum(y @ y.conj().T for y in values.values())
    # Native coefficient relative to the tree Lagrangian is negative.
    delta_from_source = -HBAR*native_norm*(3/8 + np.log(scale/M_COMMON)/2) * y_ref
    delta_lepton = -.5 * lepton_kinetic(block, common, scale).conj()
    return {
        "archived_Matchete_SU2_kinetic": weak_relative,
        "archived_Matchete_charged_lepton_wavefunction": relative(delta_lepton, delta_from_source),
    }


def audit(model):
    data = benchmark_inputs(model, None)
    source, _, _, _ = load_archive(model)
    rng = np.random.default_rng(42)
    values = {key:.15*(rng.normal(size=(3,3)) + 1j*rng.normal(size=(3,3))) for key in ("y1", "y2")}
    block = pl_yukawa_block(model, values)
    raw_mass, raw_quartic = potential_shift(block, M_SPLIT, MU)
    raw_hhss = higgs_portal_shift(block, data.sm["ye"], M_SPLIT, MU)
    z_scalar = HBAR * trace_gram(block, .5 + 2*np.log(MU/M_SPLIT))
    z_lepton = lepton_kinetic(block, M_SPLIT, MU)
    finite_g2 = weak_shift(model, data.sm["g2"], M_SPLIT, MU)
    delta_ye = -.5 * z_lepton.conj() @ data.sm["ye"]

    scalar_generator = np.zeros((12,12))
    scalar_generator[4:,4:] = -.5*z_scalar
    delta_mass = raw_mass + scalar_pair_action(data.mass2, -.5*z_scalar)
    delta_quartic = quartic_leg_shift(data.quartic, scalar_generator)
    delta_quartic[4:,4:,4:,4:] += raw_quartic
    delta_quartic += hhss_full_quartic(raw_hhss)
    mass_below = data.mass2 + delta_mass
    q_below = data.quartic + delta_quartic
    sm_below = {**data.sm, "g2": data.sm["g2"]+finite_g2, "ye": data.sm["ye"]+delta_ye}

    checks = archive_controls(model, source["loop"], block, values, data.sm["g2"])
    for i in range(3):
        direction = rng.normal(size=8)
        direction /= np.linalg.norm(direction)
        expect_m, expect_q = determinant_probe(block, M_SPLIT, MU, direction)
        here_m = direction @ raw_mass @ direction
        here_q = np.einsum("abcd,a,b,c,d", raw_quartic, *([direction]*4))
        checks[f"heavy_determinant_mass_projection_{i+1}"] = relative(here_m, expect_m)
        checks[f"heavy_determinant_quartic_projection_{i+1}"] = relative(here_q, expect_q)

    # Amplify and complexify the small SM probe Yukawa to test the mixed
    # portal independently of the much larger four-BSM-Yukawa coefficient.
    h = rng.normal(size=4)
    h /= np.linalg.norm(h)
    ye_probe = .25*(rng.normal(size=(3,3)) + 1j*rng.normal(size=(3,3)))
    vertex = np.einsum("ieA,A->ie", charged_lepton_vertex(ye_probe), h)
    _, expect_mixed = determinant_probe(block, M_SPLIT, MU, direction, vertex)
    mixed_q = higgs_portal_shift(block, ye_probe, M_SPLIT, MU)
    projected_mixed = 6*np.einsum("ABab,A,B,a,b", mixed_q, h, h, direction, direction)
    checks["heavy_determinant_mixed_Higgs_portal"] = relative(projected_mixed, expect_mixed-expect_q)

    p = [2,0,1]
    rotated = {key:y[:,p] * [-1.,1.,-1.] for key,y in values.items()}
    p_block = pl_yukawa_block(model, rotated)
    mp_sq, qp = potential_shift(p_block, M_SPLIT[p], MU)
    checks["Majorana_sign_and_permutation_invariance"] = max(relative(raw_mass, mp_sq), relative(raw_quartic, qp))
    ward = scalar_gauge_ward_residuals(q_below, mass_below, gauge_tensors(model)[0])
    insist(ward["passed"], "Matched potential fails scalar gauge Ward identities")
    insist(max(checks.values()) < 1e-9, f"{model} fermion-threshold checks failed: {checks}")
    return {
        "checks": checks,
        "scalar_Ward": ward,
        "delta_g2": finite_g2,
        "relative_delta_Ye": float(np.linalg.norm(delta_ye)/np.linalg.norm(data.sm["ye"])),
        "raw_mixed_Higgs_portal_tensor_norm": float(np.linalg.norm(raw_hhss)),
        "relative_scalar_mass_squared_shift": float(np.linalg.norm(delta_mass)/np.linalg.norm(data.mass2)),
        "scalar_masses_above_GeV": np.sqrt(np.linalg.eigvalsh(data.mass2)).tolist(),
        "scalar_masses_below_GeV": np.sqrt(np.linalg.eigvalsh(mass_below)).tolist(),
        "scalar_mass_squared_above_GeV2": data.mass2.tolist(),
        "scalar_mass_squared_delta_GeV2": delta_mass.tolist(),
        "scalar_mass_squared_below_GeV2": mass_below.tolist(),
        "quartic_tensor_below_independent_components": q_below[tuple(Q_IDX)].tolist(),
        "scalar_wave_function_delta": z_scalar.tolist(),
        "lepton_wave_function_delta": encode_native(z_lepton),
        "SM_below": encode_native(sm_below),
        "archive_LLSS_loop_sha256": sha(source["loop"]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    models = {model: audit(model) for model in MODEL_COUNTS}
    report = {
        "status": "MajoranaFiniteRenormalisableFermionThresholdBenchmarkPassed",
        "models": models,
        "mu_F_GeV": MU,
        "Majorana_masses_GeV": M_SPLIT.tolist(),
        "quartic_component_order": "Lexicographic (a,b,c,d) with 0 <= a <= b <= c <= d < 12",
        "scalar_convention": "H real 0:4, S1 real 4:8, S2 real 8:12. Symmetric canonical field normalisation.",
        "scope": "Unbroken-theory leading-power one-loop MSbar threshold from the declared UV-side "
                 "benchmark. Includes the heavy-light potential, field normalisation, charged-lepton Yukawa "
                 "and weak gauge threshold. The older scalar-EFT benchmark remains a separate EFT-side input.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for model, row in models.items():
        masses = row["scalar_masses_below_GeV"][::4]
        print(f"{model}: max threshold checks {max(row['checks'].values()):.3e}; "
              f"delta g2 {row['delta_g2']:+.8g}")
        print(f"  Relative scalar mass-squared shift {100*row['relative_scalar_mass_squared_shift']:.4f}%")
        print(f"  Scalar masses just below muF [GeV]: {masses[0]:.6f}, {masses[1]:.6f}")
    print(f"Report: {args.output}")


if __name__ == "__main__":
    main()
