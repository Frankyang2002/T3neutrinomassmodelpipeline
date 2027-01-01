"""Finite fermion-induced scalar matching for the T3 baseline interactions."""
from __future__ import annotations

import sys as _v59_sys
majoranarenormalisablematching__doc = 'Independent validation calculations: majorana renormalisable matching.\n\nOriginal source-specific checks and their acceptance gates remain distinct.\n'

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import json
from pathlib import Path
import mpmath as mp
import numpy as np
from validation.rge.background.contracts import encode_native
from validation.matching.NativeExpressionChecks import split_matchete_sum
from Numerical.matching.ScalarMatching import b0bar
from Numerical.matching.ScalarMatching import scalar_gauge_ward_residuals
from validation.rge.background.ScalarTensorReference import hhss_full_quartic
from validation.rge.background.ContinuousScalarReference import Q_IDX
from validation.rge.background.ContinuousScalarReference import gauge_tensors
from validation.rge.background.ContinuousScalarReference import three_pairings
from validation.matching.fermion.bc_majorana_llss import load_archive
from validation.matching.scalar.bc_majorana_scalar import checkt3bc_majorana_scalar_kinetic_basis_pl_yukawa_block as pl_yukawa_block
from validation.matching.scalar.bc_majorana_scalar import checkt3bc_majorana_scalar_kinetic_basis_scalar_pair_action as scalar_pair_action
from validation.matching.scalar.bc_majorana_scalar import checkt3bc_majorana_scalar_kinetic_basis_trace_gram as trace_gram
from validation.matching.fermion.bc_majorana_llss import HBAR as runt3bc_majorana_renormalisable_fermion_match_HBAR
from validation.matching.fermion.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_M_COMMON as M_COMMON
from validation.matching.fermion.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_M_SPLIT as M_SPLIT
from validation.matching.fermion.bc_majorana_llss import runt3bc_majoranallss_gauge_yukawa_audit_MU as MU
from validation.matching.fermion.bc_majorana_llss import MODEL_COUNTS
from validation.matching.fermion.bc_majorana_llss import insist as majoranarenormalisablematching__insist
from validation.matching.fermion.bc_majorana_llss import relative as majoranarenormalisablematching__relative
from validation.matching.fermion.bc_majorana_llss import sha as majoranarenormalisablematching__sha
from validation.matching.fermion.majorana_eft1 import runt3bc_majorana_portal_running_benchmark_inputs as benchmark_inputs
from validation.rge.background.contracts import decode_native
from validation.rge.background.contracts import generalbatch1api__read_json as majoranarenormalisablematching__read_json
from Numerical.matching.ScalarMatching import mass_eigenbasis
from validation.rge.background.ScalarTensorReference import higgs_quartic
from validation.rge.background.ContinuousScalarReference import HBAR as runt3bc_majorana_renormalisable_scalar_match_HBAR
from validation.rge.background.ContinuousScalarReference import Q_SLOT
from validation.rge.background.ContinuousScalarReference import beta
from validation.rge.background.ContinuousScalarReference import higgs_lambda
from validation.rge.wilson.RunT3GeneralWilsonBoundary import decode_ordered_matrix as decode
from RGE.running.weinberg.WeinbergRGE import sm_weinberg_beta
from validation.matching.scalar.bc_majorana_scalar import MU_S
from validation.matching.fermion.majorana_eft1 import runt3bc_majorana_portal_running_electroweak as electroweak

# RunT3BCMajoranaRenormalisableFermionMatch reference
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
    mass = 2 * runt3bc_majorana_renormalisable_fermion_match_HBAR * trace_gram(block, squares*(1 + 2*np.log(mu/masses)))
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
    return mass, 8 * runt3bc_majorana_renormalisable_fermion_match_HBAR * three_pairings((chiral_even-chiral_flip).real)


def lepton_kinetic(block, masses, mu):
    weights = np.repeat(.75+np.log(mu/masses), block.shape[1]//len(masses))
    result = runt3bc_majorana_renormalisable_fermion_match_HBAR * np.einsum("ira,jra,r->ij", block, block.conj(), weights, optimize=True)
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
    q = 8 * runt3bc_majorana_renormalisable_fermion_match_HBAR * np.einsum("erAa,erBb,r->ABab", mixed.conj(), mixed, weights, optimize=True).real
    return (q+q.swapaxes(0,1)+q.swapaxes(2,3)+q.transpose(1,0,3,2))/4


def weak_shift(model, g2, masses, mu):
    # The Majorana adjoint has Dynkin index 2 and beta weight 2/3.
    return runt3bc_majorana_renormalisable_fermion_match_HBAR * g2**3 * (4/3) * np.log(masses/mu).sum() if model == "C_-1" else 0.


def majoranarenormalisablematching__determinant_probe(block, masses, mu, direction, light_vertex=None):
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
        majoranarenormalisablematching__insist(len(weak) == 2 and len(logs) == 1 and logs[0].startswith("- hbar*FieldStrength[W,"),
               "Unexpected archived triplet gauge source")
        # L = -W^2/(4g2^2). The source's log coefficient is -hbar.
        from_source = -2 * runt3bc_majorana_renormalisable_fermion_match_HBAR*g2**3 * 2*np.log(scale/M_COMMON)
        weak_relative = majoranarenormalisablematching__relative(weak_shift(model, g2, common, scale), from_source)
    else:
        majoranarenormalisablematching__insist(not weak, "Unexpected archived singlet gauge source")

    native_norm = 1. if model == "B_-1" else np.sqrt(3)
    for name in ("y1", "y2"):
        legs = [row for row in gamma if f"Coupling[{name}," in row]
        log = [row for row in legs if "Log[" in row]
        finite = [row for row in legs if "ϵ" not in row and "Log[" not in row]
        form = "Sqrt[3]*" if model == "C_-1" else ""
        majoranarenormalisablematching__insist(len(legs) == 3 and len(log) == len(finite) == 1 and
               finite[0].startswith(f"+ (3*{form}hbar*") and finite[0].endswith("/8") and
               log[0].startswith(f"+ ({form}hbar*") and log[0].endswith("/4"),
               f"Unexpected archived {name} charged-lepton source")
    y_ref = sum(y @ y.conj().T for y in values.values())
    # Native coefficient relative to the tree Lagrangian is negative.
    delta_from_source = -runt3bc_majorana_renormalisable_fermion_match_HBAR*native_norm*(3/8 + np.log(scale/M_COMMON)/2) * y_ref
    delta_lepton = -.5 * lepton_kinetic(block, common, scale).conj()
    return {
        "archived_Matchete_SU2_kinetic": weak_relative,
        "archived_Matchete_charged_lepton_wavefunction": majoranarenormalisablematching__relative(delta_lepton, delta_from_source),
    }


def audit(model):
    data = benchmark_inputs(model, None)
    source, _, _, _ = load_archive(model)
    rng = np.random.default_rng(42)
    values = {key:.15*(rng.normal(size=(3,3)) + 1j*rng.normal(size=(3,3))) for key in ("y1", "y2")}
    block = pl_yukawa_block(model, values)
    raw_mass, raw_quartic = potential_shift(block, M_SPLIT, MU)
    raw_hhss = higgs_portal_shift(block, data.sm["ye"], M_SPLIT, MU)
    z_scalar = runt3bc_majorana_renormalisable_fermion_match_HBAR * trace_gram(block, .5 + 2*np.log(MU/M_SPLIT))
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
        expect_m, expect_q = majoranarenormalisablematching__determinant_probe(block, M_SPLIT, MU, direction)
        here_m = direction @ raw_mass @ direction
        here_q = np.einsum("abcd,a,b,c,d", raw_quartic, *([direction]*4))
        checks[f"heavy_determinant_mass_projection_{i+1}"] = majoranarenormalisablematching__relative(here_m, expect_m)
        checks[f"heavy_determinant_quartic_projection_{i+1}"] = majoranarenormalisablematching__relative(here_q, expect_q)

    # Amplify and complexify the small SM probe Yukawa to test the mixed
    # portal independently of the much larger four-BSM-Yukawa coefficient.
    h = rng.normal(size=4)
    h /= np.linalg.norm(h)
    ye_probe = .25*(rng.normal(size=(3,3)) + 1j*rng.normal(size=(3,3)))
    vertex = np.einsum("ieA,A->ie", charged_lepton_vertex(ye_probe), h)
    _, expect_mixed = majoranarenormalisablematching__determinant_probe(block, M_SPLIT, MU, direction, vertex)
    mixed_q = higgs_portal_shift(block, ye_probe, M_SPLIT, MU)
    projected_mixed = 6*np.einsum("ABab,A,B,a,b", mixed_q, h, h, direction, direction)
    checks["heavy_determinant_mixed_Higgs_portal"] = majoranarenormalisablematching__relative(projected_mixed, expect_mixed-expect_q)

    p = [2,0,1]
    rotated = {key:y[:,p] * [-1.,1.,-1.] for key,y in values.items()}
    p_block = pl_yukawa_block(model, rotated)
    mp_sq, qp = potential_shift(p_block, M_SPLIT[p], MU)
    checks["Majorana_sign_and_permutation_invariance"] = max(majoranarenormalisablematching__relative(raw_mass, mp_sq), majoranarenormalisablematching__relative(raw_quartic, qp))
    ward = scalar_gauge_ward_residuals(q_below, mass_below, gauge_tensors(model)[0])
    majoranarenormalisablematching__insist(ward["passed"], "Matched potential fails scalar gauge Ward identities")
    majoranarenormalisablematching__insist(max(checks.values()) < 1e-9, f"{model} fermion-threshold checks failed: {checks}")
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
        "archive_LLSS_loop_sha256": majoranarenormalisablematching__sha(source["loop"]),
    }


def runt3bc_majorana_renormalisable_fermion_match_main():
    parser = argparse.ArgumentParser(description='Finite renormalisable B/C fermion-threshold benchmark in the symmetric scalar basis.')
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

# RunT3BCMajoranaRenormalisableScalarMatch reference
HIGGS = slice(0, 4)
HEAVY = slice(4, 12)
HIGGS_UNIT = higgs_quartic(12)[HIGGS, HIGGS, HIGGS, HIGGS]
SM_NAMES = ("gY", "g2", "g3", "lambdaH", "ye", "yu", "yd")


def scalar_matching(mass2, q, sm, scale):
    """Return the real Higgs quadratic and quartic shifts and g2/gY shifts.

    V = m2_AB h_A h_B / 2 + q_ABCD h_A h_B h_C h_D / 4!.
    On the Z2-even Higgs background the scalar Hessian is block diagonal.
    Its heavy block gives the entire one-loop hard potential contribution.
    """
    squares, rotation = mass_eigenbasis(mass2[HEAVY, HEAVY])
    portal = rotation.T @ q[HIGGS, HIGGS, HEAVY, HEAVY] @ rotation
    log_m = np.log(squares / scale**2)

    # f(x)=x^2(log(x/mu^2)-3/2). The divided difference of f'/2
    # is -B0bar at zero momentum, including when the masses coincide.
    divided = np.array([[-b0bar(a, b, scale) for b in squares] for a in squares])
    dm = .5 * runt3bc_majorana_renormalisable_scalar_match_HBAR * np.einsum("ABaa,a->AB", portal, squares * (log_m - 1))
    one_pairing = np.einsum("ABab,CDab,ab->ABCD", portal, portal, divided, optimize=True)
    dq = .5 * runt3bc_majorana_renormalisable_scalar_match_HBAR * three_pairings(one_pairing)

    # Each real direction has T_3^2=Y^2=1/4 and scalar beta weight 1/6.
    # Convert ln(m^2/mu^2) to ln(m/mu) before matching g below the threshold.
    gauge = {name: runt3bc_majorana_renormalisable_scalar_match_HBAR * sm[name]**3 * log_m.sum() / 48 for name in ("gY", "g2")}
    gauge["g3"] = 0.
    return dm, dq, gauge


def determinant_derivatives(mass2, q, scale):
    """Independent high-precision derivatives of the heavy determinant.

    The coordinate is x=h_0^2. Negative x evaluates the analytic continuation
    of the heavy mass perturbation around the symmetric point.
    """
    with mp.workdps(55):
        matrix = mp.matrix(mass2[HEAVY, HEAVY].tolist())
        insertion = mp.matrix(q[0, 0, HEAVY, HEAVY].tolist()) / 2
        mu2 = mp.mpf(scale)**2

        def potential(x):
            eigenvalues = mp.eigsy(matrix + x * insertion, eigvals_only=True)
            return sum(z*z * (mp.log(z/mu2) - mp.mpf("1.5")) for z in eigenvalues) / (64 * mp.pi**2)

        step = mp.mpf("0.03")
        f = [potential(i * step) for i in (-2, -1, 0, 1, 2)]
        first = (f[0]-8*f[1]+8*f[3]-f[4])/(12*step)
        second = (-f[0]+16*f[1]-30*f[2]+16*f[3]-f[4])/(12*step**2)
        return float(2*first), float(4*second)


def scale_checks(model, sm, mass, q, mu):
    """At fixed couplings, d(delta X)/dln(mu)=beta_low-beta_high to one loop."""
    step = .23
    plus = scalar_matching(mass, q, sm, mu*np.exp(step))
    minus = scalar_matching(mass, q, sm, mu*np.exp(-step))
    dm_dt = (plus[0]-minus[0]) / (2*step)
    dq_dt = (plus[1]-minus[1]) / (2*step)
    dg_dt = (np.array([plus[2][name] for name in ("gY", "g2", "g3")])
             - np.array([minus[2][name] for name in ("gY", "g2", "g3")])) / (2*step)

    high_sm, high_m, high_q = beta(sm, mass, q, gauge_tensors(model))
    low_beta = sm_weinberg_beta(
        gY=sm["gY"], g2_value=sm["g2"], g3=sm["g3"], lambdaH_value=sm["lambdaH"],
        ye=sm["ye"], yu=sm["yu"], yd=sm["yd"], K=np.zeros((3, 3)),
    )
    t = sum(w * np.vdot(sm[k], sm[k]).real for k,w in (("ye", 1), ("yu", 3), ("yd", 3)))
    sm_mass_beta = mass[HIGGS, HIGGS] * (6*sm["lambdaH"] + 2*t - 4.5*sm["g2"]**2 - 1.5*sm["gY"]**2)
    return {
        "mH_squared_scale_derivative": majoranarenormalisablematching__relative(dm_dt, runt3bc_majorana_renormalisable_scalar_match_HBAR * (sm_mass_beta - high_m[HIGGS, HIGGS])),
        "lambdaH_scale_derivative": majoranarenormalisablematching__relative(dq_dt, runt3bc_majorana_renormalisable_scalar_match_HBAR * (
            low_beta[3]*HIGGS_UNIT - high_q[HIGGS, HIGGS, HIGGS, HIGGS]
        )),
        "gauge_scale_derivative": majoranarenormalisablematching__relative(dg_dt, runt3bc_majorana_renormalisable_scalar_match_HBAR * (
            np.asarray(low_beta[:3]) - [high_sm[name] for name in ("gY", "g2", "g3")]
        )),
        "zero_Yukawa_jump_vs_beta_difference": max(
            majoranarenormalisablematching__relative(low, high_sm[name]) for name, low in zip(("ye", "yu", "yd"), low_beta[4:7])
        ),
    }


def controls(mass, q, sm, mu, shifts):
    dm, dq, dg = shifts
    reference_mass, reference_quartic = determinant_derivatives(mass, q, mu)
    rng = np.random.default_rng(291)
    r = np.eye(12)
    r[HEAVY, HEAVY] = np.linalg.qr(rng.normal(size=(8, 8)))[0]
    rotated = scalar_matching(r @ mass @ r.T,
                              np.einsum("ai,bj,ck,dl,ijkl->abcd", r, r, r, r, q, optimize=True), sm, mu)
    equal_mass = mass.copy()
    equal_mass[HEAVY, HEAVY] = mu**2 * np.eye(8)
    equal_dm, equal_dq, equal_dg = scalar_matching(equal_mass, q, sm, mu)
    expected_dm = -.5 * runt3bc_majorana_renormalisable_scalar_match_HBAR * mu**2 * np.trace(q[HIGGS, HIGGS, HEAVY, HEAVY], axis1=-2, axis2=-1)
    return {
        "determinant_quadratic": majoranarenormalisablematching__relative(dm[0, 0], reference_mass),
        "determinant_quartic": majoranarenormalisablematching__relative(higgs_lambda(dq), reference_quartic),
        "quadratic_is_isotropic": majoranarenormalisablematching__relative(dm, np.trace(dm)/4*np.eye(4)),
        "quartic_is_SM_invariant": majoranarenormalisablematching__relative(dq, higgs_lambda(dq)*HIGGS_UNIT),
        "quadratic_heavy_rotation": majoranarenormalisablematching__relative(dm, rotated[0]),
        "quartic_heavy_rotation": majoranarenormalisablematching__relative(dq, rotated[1]),
        # The gauge jump vanishes at the geometric mean of the scalar
        # masses. Use the natural one-loop size even when that jump is zero.
        "gauge_heavy_rotation": max(
            abs(dg[k]-rotated[2][k]) / max(runt3bc_majorana_renormalisable_scalar_match_HBAR*abs(sm[k])**3, 1e-300) for k in dg
        ),
        "equal_mass_quadratic_constant": majoranarenormalisablematching__relative(equal_dm, expected_dm),
        "equal_mass_quartic_at_matching_scale": float(np.linalg.norm(equal_dq)),
        "equal_mass_gauge_at_matching_scale": max(abs(value) for value in equal_dg.values()),
    }


def match(model, row, mu_s, low_scale):
    endpoint = row["scalar_EFT_endpoint"]
    mass = np.asarray(endpoint["mass_squared_GeV2"], dtype=float)
    components = np.asarray(endpoint["quartic_tensor_independent_components"], dtype=float)
    majoranarenormalisablematching__insist(mass.shape == (12, 12) and np.isfinite(mass).all() and majoranarenormalisablematching__relative(mass, mass.T) < 1e-12
           and np.linalg.norm(mass[HIGGS, HEAVY]) < 1e-11, "Invalid scalar-EFT mass matrix")
    majoranarenormalisablematching__insist(components.shape == (Q_IDX.shape[1],) and np.isfinite(components).all(),
           "Invalid scalar-EFT quartic layout")
    q = components[Q_SLOT]
    sm = {name: decode_native(endpoint["SM"][name]) for name in SM_NAMES}
    for name in ("gY", "g2", "g3", "lambdaH"):
        value = complex(sm[name])
        majoranarenormalisablematching__insist(value.imag == 0. and np.isfinite(value.real), f"Invalid {name} in the scalar-EFT endpoint")
        sm[name] = value.real
    majoranarenormalisablematching__insist(majoranarenormalisablematching__relative(sm["lambdaH"], higgs_lambda(q)) < 1e-12, "Higgs quartic and scalar tensor disagree")

    shifts = scalar_matching(mass, q, sm, mu_s)
    checks = {**controls(mass, q, sm, mu_s, shifts), **scale_checks(model, sm, mass, q, mu_s)}
    majoranarenormalisablematching__insist(max(checks.values()) < 1e-9, f"{model}: finite scalar renormalisable matching failed {checks}")
    dm, dq, dg = shifts
    dm_h = float(np.trace(dm)/4)
    dl = higgs_lambda(dq)
    sm_below = {**sm, **{name: sm[name]+value for name,value in dg.items()}}
    sm_below["lambdaH"] += dl
    c5 = decode(row["C5_at_scalar_threshold_GeVinv"]["coupled_total"])
    low_matched = electroweak(c5, sm_below, low_scale, mu_s=mu_s)
    low_matched["renormalisable_boundary"] = "Finite one-loop heavy-scalar matching in MSbar"
    tree_reference = electroweak(c5, sm, low_scale, mu_s=mu_s)
    tree_reference["renormalisable_boundary"] = "Tree continuity from the evolved scalar-EFT SM couplings"
    old_k = decode_native(tree_reference["C5_low_GeVinv"])
    new_k = decode_native(low_matched["C5_low_GeVinv"])
    return {
        "relative_checks": checks,
        "finite_shifts_below_minus_above": {"mH_squared_GeV2": dm_h, "lambdaH": dl, **dg,
                                            "ye": 0., "yu": 0., "yd": 0.},
        "mH_squared_above_GeV2": float(np.trace(mass[HIGGS, HIGGS])/4),
        "mH_squared_below_GeV2": float(np.trace(mass[HIGGS, HIGGS])/4 + dm_h),
        "SM_below": encode_native(sm_below),
        "C5_low_relative_shift_vs_tree_continuity": float(np.linalg.norm(new_k-old_k)/np.linalg.norm(old_k)),
        "SMEFT_finite_boundary": low_matched,
    }


def runt3bc_majorana_renormalisable_scalar_match_main():
    parser = argparse.ArgumentParser(description='Match the B(-1)/C(-1) heavy scalar doublets onto renormalisable SMEFT.')
    parser.add_argument("coupled_report", type=Path, help="Existing coupled_background.json")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = majoranarenormalisablematching__read_json(args.coupled_report)
    majoranarenormalisablematching__insist(report["status"] == "MajoranaPortalCoupledScalarBackgroundBenchmarkPassed" and
           set(report["models"]) == set(MODEL_COUNTS), "Expected a complete coupled B/C report")
    mu_s, low_scale = (float(report["scales_GeV"][key]) for key in ("scalar", "electroweak"))
    majoranarenormalisablematching__insist(mu_s == MU_S and 0 < low_scale <= mu_s, "Unexpected scalar or low matching scale")
    models = {model: match(model, report["models"][model], mu_s, low_scale) for model in MODEL_COUNTS}
    result = {
        "status": "MajoranaFiniteScalarRenormalisableThresholdPassed",
        "input_sha256": majoranarenormalisablematching__sha(args.coupled_report),
        "scales_GeV": report["scales_GeV"],
        "models": models,
        "scope": "One-loop MSbar potential and electroweak gauge matching for the two heavy scalar doublets. "
                 "The BSM scalar doublets have no fermion Yukawa interaction. The same matched C5 is used "
                 "above and below this renormalisable comparison. Low-scale neutrino observables "
                 "use the existing fixed electroweak VEV. The matched Higgs quadratic is reported separately.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for model, row in models.items():
        delta = row["finite_shifts_below_minus_above"]
        print(f"{model}: max threshold checks {max(row['relative_checks'].values()):.3e}; "
              f"delta mH^2 {delta['mH_squared_GeV2']:+.8g} GeV^2; delta lambdaH {delta['lambdaH']:+.8g}")
        print(f"  Low-scale C5 shift vs tree continuity {100*row['C5_low_relative_shift_vs_tree_continuity']:.6f}%")
    print(f"Report: {args.output}")


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('RunT3BCMajoranaRenormalisableFermionMatch', 'RunT3BCMajoranaRenormalisableScalarMatch')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.matching.fermion.FiniteCorrections <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'RunT3BCMajoranaRenormalisableFermionMatch':
        runt3bc_majorana_renormalisable_fermion_match_main()
    elif check == 'RunT3BCMajoranaRenormalisableScalarMatch':
        runt3bc_majorana_renormalisable_scalar_match_main()
    return 0




# FiniteCorrections original reference


import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

from Numerical.matching.ScalarMatching import scalar_gauge_ward_residuals
from validation.rge.wilson.basis import symmetrize
from validation.rge.background.ScalarTensorReference import hhss_full_quartic
from RGE.running.intermediate.tensors.WilsonTensorAdapter import load_wilson_cg_registry
from validation.matching.fixed_order_references import HBAR
from validation.matching.fixed_order_references import REPRESENTATIONS
from validation.matching.fixed_order_references import read_json
from validation.matching.fixed_order_references import relative
from validation.matching.fixed_order_references import sha
from validation.matching.scalar.bc_majorana_scalar import checkt3bc_majorana_scalar_kinetic_basis_mixed_kinetic_bases as mixed_kinetic_bases, checkt3bc_majorana_scalar_kinetic_basis_scalar_pair_action as scalar_pair_action, checkt3bc_majorana_scalar_kinetic_basis_trace_gram as trace_gram


MAJORANA = {"B_-1", "C_-1"}
NATIVE_A4 = "output/parallel_t3/a4_live_native/uv_cg_registry.json"
NATIVE_BC = "output/general_observable/physical_normalisation/parallel_C_BC_20261103_132200/native"


def cubic_blocks(root, model, values):
    """Signed PL L–heavy-fermion vertices in the native real scalar coordinates."""
    family = model[0]
    d1, d2, df = REPRESENTATIONS[family]
    names = ("T3Y1CG", "T3Y2CG")
    if family in ("B", "C"):
        source = root / NATIVE_BC / f"{family}_-3_native_action.json"
        tensors = read_json(source)["native_tensors"]
        groups = [
            np.asarray(tensors[name]["real_flat"]) - 1j * np.asarray(tensors[name]["imag_flat"])
            for name in names
        ]
    else:
        source = root / NATIVE_A4
        registry = load_wilson_cg_registry(read_json(source))
        singlet, triplet = (np.asarray(registry[name].matrix.tolist(), complex).conj() for name in names)
        # For the conjugate heavy doublet, epsilon intertwines the two weak
        # orientations. A/D/E use the same Matchete spin-one representation.
        first_triplet = np.einsum("ifa,fg->iga", triplet, singlet.T)
        groups = {"A": (singlet, triplet), "D": (first_triplet, np.eye(2)), "E": (first_triplet, triplet)}[family]
    blocks = []
    for index, (name, cg, dim) in enumerate(zip(("y1", "y2"), groups, (d1, d2))):
        scalar_map = np.kron(np.eye(dim), np.array([1., (2*index - 1)*1j]) / np.sqrt(2))
        block = np.einsum("pr,ifa,ab->pirfb", values[name].conj(), cg.reshape(2, df, dim), scalar_map)
        extra = values.get(name + "Conj")
        if extra is not None:
            alpha = int(model[2:])
            if (index, alpha) not in ((0, 0), (1, -2)) or family not in "ADE" or dim % 2 != 1:
                raise ValueError(f"{model}: unsupported {name}Conj vertex")
            # Flipping the neutral integer-isospin scalar does not change
            # Matchete's CG labels. Only its real-component map is conjugated.
            block += np.einsum("pr,ifa,ab->pirfb", extra.conj(), cg.reshape(2, df, dim), scalar_map.conj())
        block = block.reshape(6, values[name].shape[1], df, 2*dim)
        layout = (0, 2*d2) if index == 0 else (2*d1, 0)
        blocks.append(np.pad(block, ((0, 0), (0, 0), (0, 0), layout)))
    return blocks, {source.relative_to(root).as_posix(): sha(source)}


def mass_basis(model, blocks, masses):
    """Takagi transform each Dirac pair to two positive equal-mass modes."""
    left, right = blocks
    df = left.shape[2]
    if model in MAJORANA:
        positive = left + right
        original = positive
        original_mass = np.diag(np.repeat(masses, df))
    else:
        positive = np.concatenate(((left + right) / np.sqrt(2), 1j*(left - right) / np.sqrt(2)), axis=2)
        original = np.concatenate((left, right), axis=2)
        swap = np.kron([[0, 1], [1, 0]], np.eye(df))
        original_mass = np.kron(np.diag(masses), swap)
    return positive.reshape(6, -1, positive.shape[-1]), original.reshape(6, -1, original.shape[-1]), original_mass


def determinant_probe(heavy_mass, block, direction, scale, light_vertex=None, *, high_precision=False):
    """Independently diagonalise the original Weyl mass matrix along real scalar rays."""
    normalization = np.linalg.norm(heavy_mass, ord=2)
    nl, nh = block.shape[:2]
    charged = 0 if light_vertex is None else light_vertex.shape[1]
    total_light = nl + charged
    bare = np.zeros((total_light + nh,) * 2, complex)
    bare[total_light:, total_light:] = heavy_mass / normalization
    spurion = np.zeros_like(bare)
    spurion[:nl, total_light:] = np.einsum("ira,a->ir", block, direction)
    if charged:
        spurion[:nl, nl:total_light] = light_vertex
    spurion += spurion.T.copy()
    log_scale = 2 * np.log(normalization / scale)
    if high_precision:
        with mp.workdps(54):
            bare_mp, spurion_mp = mp.matrix(bare.tolist()), mp.matrix(spurion.tolist())
            log_scale_mp = 2*mp.log(mp.mpf(float(normalization))/float(scale))

            def precise_potential(x):
                m = bare_mp + mp.sqrt(x)*spurion_mp
                eigen = list(mp.eighe(m.H*m, eigvals_only=True))[-nh:]
                return -sum(z*z*(mp.log(z)+log_scale_mp-mp.mpf("1.5")) for z in eigen)/(32*mp.pi**2)

            step_mp = mp.mpf("0.0003")
            origin = precise_potential(0)
            values = mp.matrix([precise_potential(step_mp*j)-origin for j in range(1, 6)])
            coefficients = mp.lu_solve(mp.matrix([[j**k for k in range(1, 6)] for j in range(1, 6)]), values)
            return float(2*coefficients[0]*normalization**2/step_mp), float(24*coefficients[1]/step_mp**2)

    def potential(x):
        m = bare + np.sqrt(x) * spurion
        eigen = np.linalg.eigvalsh(m.conj().T @ m)[-nh:]
        return -0.5 * HBAR * np.sum(eigen**2 * (np.log(eigen) + log_scale - 1.5))

    step = .02
    f0 = potential(0.)
    v = np.array([potential(step * j) - f0 for j in range(1, 6)])
    grid = np.arange(1., 6.)
    coeff = np.linalg.solve(grid[:, None] ** np.arange(1, 6), v)
    return 2 * coeff[0] * normalization**2 / step, 24 * coeff[1] / step**2


def match_fermion_scalar(root, model, values, ye, masses, scale, m2, q, tree, delta_ye, generators):
    """Check the signed threshold and return the canonically normalised scalar boundary."""
    cubics, hashes = cubic_blocks(root, model, values)
    positive, original, original_mass = mass_basis(model, cubics, masses)
    weights = np.repeat(1 / masses, positive.shape[1] // len(masses))
    direct_tree = 0.5 * symmetrize(np.einsum("ira,jrb,r->ijab", positive, positive, weights, optimize=True))
    raw_mass, raw_quartic = potential_shift(positive, masses, scale)
    mixed = higgs_portal_shift(positive, ye, masses, scale)
    wave_constant = quad(lambda x: -np.log(x) - (1 - x), 0., 1., epsabs=1e-13)[0]
    weights_z = .5 + 2*np.log(scale/masses)
    z_scalar = HBAR * trace_gram(positive, weights_z)
    expected_z = HBAR * trace_gram(positive, weights_z + wave_constant - .5)
    checks = {
        "fermion_scalar_cubic_tree_LLSS": relative(direct_tree, tree),
        "fermion_scalar_cubic_Ye_wave_function": relative(-.5 * lepton_kinetic(positive, masses, scale).conj() @ ye,
                                                        delta_ye),
        "fermion_scalar_kinetic_integral": relative(z_scalar, expected_z),
    }
    rng = np.random.default_rng(48)
    direction = rng.normal(size=positive.shape[-1])
    direction /= np.linalg.norm(direction)
    projected_m = direction @ raw_mass @ direction
    projected_q = np.einsum("abcd,a,b,c,d", raw_quartic, direction, direction, direction, direction)
    reference_m, reference_q = determinant_probe(original_mass, original, direction, scale)

    # Amplify a separate complex Ye probe to isolate the mixed fourth
    # derivative from the larger four-BSM-Yukawa determinant term.
    h = rng.normal(size=4)
    h /= np.linalg.norm(h)
    ye_test = .25 * (rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3)))
    v = np.einsum("ieA,A->ie", charged_lepton_vertex(ye_test), h)
    _, with_higgs = determinant_probe(original_mass, original, direction, scale, v)
    mixed_probe = higgs_portal_shift(positive, ye_test, masses, scale)
    projected_mixed = 6 * np.einsum("ABab,A,B,a,b", mixed_probe, h, h, direction, direction)
    def determinant_checks(m, q, mixed_q):
        return {
            "fermion_scalar_mass_original_determinant": relative(projected_m, m),
            "fermion_scalar_quartic_original_determinant": relative(projected_q, q),
            "fermion_scalar_mixed_Higgs_original_determinant": relative(projected_mixed, mixed_q-q),
        }

    determinant = determinant_checks(reference_m, reference_q, with_higgs)
    check_limit = 2e-6
    if max(determinant.values()) >= check_limit:
        # The mixed derivative subtracts two much larger fourth derivatives.
        # Repeat the independent eigenvalue test at higher precision when
        # the double-precision finite difference is inconclusive.
        reference_m, reference_q = determinant_probe(original_mass, original, direction, scale, high_precision=True)
        _, with_higgs = determinant_probe(original_mass, original, direction, scale, v, high_precision=True)
        determinant = determinant_checks(reference_m, reference_q, with_higgs)
    checks.update(determinant)

    transformation = np.zeros(m2.shape)
    transformation[4:, 4:] = -.5 * z_scalar
    mass_below = m2 + scalar_pair_action(m2, transformation)
    mass_below[4:, 4:] += raw_mass
    quartic_below = q + quartic_leg_shift(q, transformation) + hhss_full_quartic(mixed)
    quartic_below[4:, 4:, 4:, 4:] += raw_quartic

    rotation = np.eye(len(m2))
    if model in MAJORANA:
        symmetric, eom = mixed_kinetic_bases(z_scalar)
        rotation[4:, 4:] = expm(.5 * (eom - symmetric))
    checks["fermion_scalar_matching_rotation_orthogonal"] = relative(rotation @ rotation.T, np.eye(len(m2)))
    ward = scalar_gauge_ward_residuals(quartic_below, mass_below[4:, 4:], generators)
    checks["fermion_scalar_mass_Ward"] = ward["mass_commutator_relative"]
    checks["fermion_scalar_quartic_Ward"] = ward["quartic_invariance_relative"]
    if max(checks.values()) >= check_limit:
        raise ValueError(f"{model}: independent finite fermion–scalar threshold checks failed {checks}")
    # The determinant finite differences have a separate precision target.
    # All algebraic identities and Ward checks must still close tightly.
    if max(v for name, v in checks.items() if not name.endswith("_determinant")) >= 2e-10:
        raise ValueError(f"{model}: algebraic fermion–scalar threshold checks failed {checks}")
    return mass_below, quartic_below, rotation, checks, hashes

# Finite scalar-sector and gauge LLSS fermion threshold corrections
import numpy as np

from validation.rge.background.ScalarTensorReference import original_scalar_generators
from validation.rge.wilson.basis import spin_generators as su2_generators
from Numerical.running.Wilson import gauge_ward_residual
from Numerical.running.WilsonBeta import Couplings, six_term_beta_total
from validation.matching.fermion.CheckT3All16LLSSQuartic import native_two_yukawa, sum_heavy
from validation.matching.fixed_order_references import HBAR
from validation.matching.fixed_order_references import MASSES
from validation.matching.fixed_order_references import MU_F
from validation.matching.fixed_order_references import REPRESENTATIONS
from validation.matching.fixed_order_references import TOL
from validation.matching.fixed_order_references import insist
from validation.matching.fixed_order_references import original_basis
from validation.matching.fixed_order_references import relative
from validation.matching.fixed_order_references import numerator


def neutral_reflection(model, name, size):
    """Conjugate the neutral complex scalar, keeping its native CG indices."""
    alpha = int(model.split("_")[1])
    d1, d2, _ = REPRESENTATIONS[model[0]]
    start, stop = (0, 2*d1) if name == "y1Conj" else (2*d1, 2*(d1+d2))
    insist((name, alpha) in {("y1Conj", 0), ("y2Conj", -2)} and stop <= size,
           f"{model}: invalid conjugate scalar channel {name}")
    signs = np.ones(size)
    signs[start+1:stop:2] = -1
    return np.diag(signs)


def finite_gauge_boundary(model, grouped, cgs, y, values, base_tree, tree, sm, *, masses=MASSES, mu_f=MU_F):
    """Compare the archived hard gauge terms with the UV–EFT1 beta difference.

    The gauge loops have exactly two UV Yukawa insertions. At leading power
    the hard loop is independent of the light scalar masses. Conjugating a
    neutral scalar is a symmetry of the gauge kinetic sector and transports
    the full Laurent coefficient, including the scale-independent part.
    """
    extra_name, = set(values) - set(y) or (None,)
    size = tree.shape[-1]
    pure = reflected = None
    if extra_name:
        pure = {**y, extra_name.removesuffix("Conj"): values[extra_name]}
        reflected = neutral_reflection(model, extra_name, size)
        pure_tree, _ = numerator(model, pure, masses=masses)
        tree_check = relative(tree, base_tree + reflected @ pure_tree @ reflected)

    scalar_generators = original_scalar_generators(model)
    fermion_generators = {
        "SU2": tuple(np.kron(np.eye(3), t) for t in su2_generators(2)),
        "U1": (-0.5*np.eye(6),),
    }
    zero_y = np.zeros((6, 6, size))
    zero_q = np.zeros((size,)*4)
    reports = {}
    total = np.zeros_like(tree[0])
    inverse = 1/masses
    log_weights = 2*np.log(mu_f/masses)
    tree_norm = max(np.linalg.norm(sum_heavy(inverse, tree)), 1e-120)
    for symbol, native_symbol, group, casimir in (
        ("g2", "gL", "SU2", 3/4),
        ("gY", "gY", "U1", 1/4),
    ):
        pairs = tuple((t, theta[4:, 4:]) for t, theta in zip(
            fermion_generators[group], scalar_generators[group], strict=True))
        inp = Couplings(zero_y, zero_q, ((1., pairs),))

        def pole_from_betas(tree_component):
            # -3(C_L+C_F) from each Yukawa and -6 C_F from M_F.
            return np.stack([
                (six_term_beta_total(c, inp) + 6*casimir*c)/2 for c in tree_component
            ])

        rows = grouped.get(native_symbol, ())
        basis = original_basis(model)
        native = native_two_yukawa(rows, native_symbol, cgs, basis, y, tree.shape)
        expected = pole_from_betas(tree)
        source = {part: native["PL", part] for part in ("constant", "pole", "log")}
        checks = {
            "baseline_native_pole_vs_beta": float(
                np.linalg.norm(source["pole"] - pole_from_betas(base_tree)) / max(np.linalg.norm(base_tree), 1e-120)),
            "tree_Ward_identity": max(gauge_ward_residual(c, *pair) for c in tree for pair in pairs),
        }
        if reflected is not None:
            checks["pure_conjugate_tree_reflection"] = tree_check
            checks["reflection_commutes_with_gauge_generators"] = max(
                relative(reflected @ theta, theta @ reflected) for _, theta in pairs)
            extra_native = native_two_yukawa(rows, native_symbol, cgs, basis, pure, tree.shape)
            for part in source:
                source[part] = source[part] + reflected @ extra_native["PL", part] @ reflected

        basis_norm = max(np.linalg.norm(tree), 1e-120)
        for part, factor in (("constant", 1/3), ("pole", 1.), ("log", 1.)):
            checks[f"transported_native_{part}_vs_beta"] = float(
                np.linalg.norm(source[part] - factor*expected) / basis_norm
            )
        coefficient = HBAR*(sum_heavy(inverse, source["constant"])
                            + sum_heavy(inverse*log_weights, source["log"]))
        shift = 0.37
        shifted = HBAR*(sum_heavy(inverse, source["constant"])
                        + sum_heavy(inverse*(log_weights+shift), source["log"]))
        expected_shift = shift*HBAR*sum_heavy(inverse, expected)
        checks["finite_scale_variation_vs_gauge_beta"] = float(
            np.linalg.norm(shifted - coefficient - expected_shift) / (HBAR*tree_norm))
        insist(max(checks.values()) < TOL, f"{model}/{symbol}: gauge matching failed {checks}")
        total += sm[symbol]**2 * coefficient
        reports[symbol] = {
            "checks": checks,
            "baseline_native_terms": len(rows),
            "hard_LLSS_over_tree_per_unit_gauge_squared": float(np.linalg.norm(coefficient)/tree_norm),
        }
    return total, reports


def _v59_entry_majorana_renormalisable_matching():
    raise SystemExit(main())

