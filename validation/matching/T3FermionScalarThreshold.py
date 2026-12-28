"""Finite fermion-induced scalar matching for the T3 baseline interactions."""

from __future__ import annotations

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

from Numerical.matching.ScalarMatching import scalar_gauge_ward_residuals
from validation.rge.wilson.coordinates import symmetrize
from validation.rge.All16ConditionalFullWilsonTrial import hhss_full_quartic
from RGE.running.intermediate.tensors.WilsonTensorAdapter import load_wilson_cg_registry
from validation.matching.CheckT3All16SignedBaselinePortal import HBAR, REPRESENTATIONS, read_json, relative, sha
from validation.matching.bc_majorana_scalar import checkt3bc_majorana_scalar_kinetic_basis_mixed_kinetic_bases as mixed_kinetic_bases, checkt3bc_majorana_scalar_kinetic_basis_scalar_pair_action as scalar_pair_action, checkt3bc_majorana_scalar_kinetic_basis_trace_gram as trace_gram
from validation.matching.mixed.majorana_renormalisable_matching import charged_lepton_vertex, higgs_portal_shift, lepton_kinetic, potential_shift, quartic_leg_shift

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
