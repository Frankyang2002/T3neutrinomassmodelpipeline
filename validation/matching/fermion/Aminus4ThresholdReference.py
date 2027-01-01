"""Audit the A(-4) three-F/joint-two-S direct hard/soft channel.

Uses saved Matchete outputs and the existing running boundary. The optional
UV registry enables a signed fixed-order topology comparison in a declared
Weyl convention. The same signed boundary can be evolved with the existing
SMEFT solver to obtain benchmark masses and PMNS magnitudes. The optional
scalar-EFT running uses the archived renormalisable trajectory.
"""
from __future__ import annotations

import sys as _v59_sys
t3a4nativewilsonbridge__doc = 'A(-4) fresh Matchete LLSS source -> RGBeta *coordinate* bridge.\n\nReconstructs the source T3MixCG Cartesian/spherical SU(2) triplet map from\nits exact saved 2x2x3 SparseArray, then embeds the three-flavour tree LLSS\npolynomial in the 45-Weyl / 12-real-scalar master-tensor coordinate basis.\n\nThe *coordinate map* is algebraic. The four-component GammaCC -> Weyl\nsigned normalisation, renormalisable Matchete/RGBeta quartic dictionary,\nother dimension-five operators and finite MSbar matching are NOT certified.\nThe output is NOT a physical Wilson coefficient or C5.\n'

from dataclasses import dataclass
import math
from typing import Any, Mapping

import numpy as np

from validation.rge.background.contracts import decode_native
from Numerical.matching.mass_basis.FermionMassBasis import HeavyMassBasisData, vectorlike_svd_mass_basis


class NativeWilsonBridgeError(ValueError):
    """The saved source or its algebraic representation changed."""


# Exact InputForm as published in the F-only A(-4) fresh Wilson seed.
# Deliberately fail on a different source CG rather than guessing its basis.
_SOURCE_CG = ("SparseArray[Automatic, {2, 2, 3}, 0, {1, {{0, 3, 6}, "
              "{{1, 1}, {1, 3}, {2, 2}, {1, 2}, {2, 1}, {2, 3}}}, "
              "{3^(-1/4), I/3^(1/4), -3^(-1/4), -3^(-1/4), "
              "-3^(-1/4), I/3^(1/4)}}]")


def t3a4nativewilsonbridge___require(value: bool, message: str) -> None:
    if not value:
        raise NativeWilsonBridgeError(message)


def source_cg_from_seed(seed: Mapping[str, Any]) -> np.ndarray:
    """Read exactly the published Matchete T3MixCG CSR tensor, in its ordering.

    The first dimension is i=1,2; CSR row offsets are 0,3,6; each stored
    coordinate is (j,k). The three tensor columns are a Cartesian triplet.
    """
    t3a4nativewilsonbridge___require(seed.get('IntegratedFields') == ['F'] and
             seed.get('ActiveHeavyFields') == ['S1', 'S2'] and
             seed.get('TreeWilsonTermCount') == 2,
             'Not a three-flavour F-only LLSS source with both scalars')
    terms = seed.get('TreeWilsonTerms')
    t3a4nativewilsonbridge___require(isinstance(terms, list) and len(terms) == 2 and
             {t.get('Chirality') for t in terms} == {'PR', 'PL'},
             'Missing complete tree-level Matchete chiral Wilson pair')
    for t in terms:
        op = t.get('TermInputForm', '')
        t3a4nativewilsonbridge___require('GammaCC' in op and 'T3MixCG' in op and
                 op.count('Coupling[y1,') == 1 and
                 op.count('Coupling[y2,') == 1 and
                 op.count('Coupling[MF,') == 1 and
                 op.count('Field[NewScalar1,') == 1 and
                 op.count('Field[NewScalar2,') == 1,
                 'Tree LLSS source operator inventory changed')
    reg = seed.get('CGRegistry')
    t3a4nativewilsonbridge___require(isinstance(reg, list) and len(reg) == 1 and
             reg[0].get('Name') == 'T3MixCG' and
             reg[0].get('RepsInputForm') ==
             '{Bar[SU2L[fund]], Bar[SU2L[fund]], T3BSMd3}',
             'The Matchete CG representation/orientation is not the saved one')
    normalized = ''.join(str(reg[0].get('TensorInputForm', '')).split())
    expected = ''.join(_SOURCE_CG.split())
    t3a4nativewilsonbridge___require(normalized == expected,
             'T3MixCG SparseArray changed; no unsafe source-basis inference')
    a = 3.0 ** (-0.25)
    cg = np.zeros((2, 2, 3), dtype=np.complex128)
    cg[0, 0, 0] = a
    cg[0, 0, 2] = 1j*a
    cg[0, 1, 1] = -a
    cg[1, 0, 1] = -a
    cg[1, 1, 0] = -a
    cg[1, 1, 2] = 1j*a
    t3a4nativewilsonbridge___require(np.count_nonzero(cg) == 6 and
             np.max(np.abs(cg - cg.swapaxes(0, 1))) < 1e-14,
             'Source triplet tensor is no longer symmetric in doublet legs')
    return cg


def spherical_cg() -> np.ndarray:
    """Invariant LL S2 CG in the RGBeta highest-weight SU(2) basis.

    Aminus4EFT1Couplings._mix_tensor has the EQUIVARIANT HH->3 CG with
    entries (11,1), (12,2), (22,3), used with the conjugate S2 field.
    The PL Wilson source instead has L L S2 (unconjugated S2); it requires
    the SU(2)-invariant triplet metric J_(m,-m)=(-1)^(1-m), so the correct
    singlet CG is C_invariant[i,j,k] = C_HH[i,j,m] J[m,k].
    This choice is fixed by SU(2) Ward identities, not a free phase guess.
    """
    hh = np.zeros((2, 2, 3), complex)
    hh[0, 0, 0] = hh[1, 1, 2] = 1.
    hh[0, 1, 1] = hh[1, 0, 1] = 1/math.sqrt(2)
    metric = np.array([[0,0,1],[0,-1,0],[1,0,0]],complex)
    return np.einsum('ijm,mk->ijk', hh, metric)


def verify_su2_singlet_cg(cg: np.ndarray) -> float:
    """Check three infinitesimal SU(2) Ward identities for L L S2.

    The lepton SU(2) fundamental and RGBeta highest-weight triplet must
    transform together; this distinguishes LL*S2 from HH*S2dag.
    """
    from validation.rge.wilson.basis import spin_generators as su2_generators
    sigma = su2_generators(2)
    tau = su2_generators(3)
    errors=[]
    for d,t in zip(sigma,tau):
        ward = (np.einsum('pi,pjk->ijk',d,cg) +
                np.einsum('pj,ipk->ijk',d,cg) +
                np.einsum('pk,ijp->ijk',t,cg))
        errors.append(float(np.max(np.abs(ward))))
    error=max(errors)
    t3a4nativewilsonbridge___require(error < 1e-13,
             'LLSS spherical CG fails fundamental/triplet SU2 Ward identities')
    return error


@dataclass(frozen=True)
class CGMap:
    cartesian_from_spherical: np.ndarray
    spherical_cg_scale: float
    real_s2_cartesian_from_spherical: np.ndarray
    max_reconstruction_residual: float
    max_unitarity_residual: float
    max_real_orthogonality_residual: float


def derive_triplet_map(seed: Mapping[str, Any]) -> CGMap:
    """Solve C_mat[ij,k] = b U[k,s] C_invariant[ij,s] from SOURCE components.

    Because the operator is C_mat[ij,k] * S2_mat[k] (not conjugate S2),
    choose S2_mat = conjugate(U) * S2_sph. This gives exactly
    C_mat * S2_mat = b C_invariant * S2_sph, with no CG projection.
    The SU(2) singlet condition removes the equivariant/conjugate ambiguity.
    """
    mat, sph = source_cg_from_seed(seed), spherical_cg()
    verify_su2_singlet_cg(sph)
    gram = np.einsum('ijs,ijt->st', sph.conj(), sph)
    t3a4nativewilsonbridge___require(np.allclose(gram, np.eye(3), atol=2e-15),
             'Spherical triplet CG basis not orthonormal')
    b = math.sqrt(2) * 3**(-0.25)
    U = np.einsum('ijk,ijs->ks', mat, sph.conj()) / b
    unitary_res = float(np.max(np.abs(U.conj().T @ U - np.eye(3))))
    rebuilt = b*np.einsum('ks,ijs->ijk', U, sph)
    cg_res = float(np.max(np.abs(mat-rebuilt)))
    t3a4nativewilsonbridge___require(unitary_res < 1e-13 and cg_res < 1e-13,
             'No unitary CG intertwiner in the saved source')
    Z = U.conj()
    R = np.zeros((6, 6))
    for i in range(3):
        for j in range(3):
            R[2*i, 2*j] = Z[i, j].real
            R[2*i, 2*j+1] = -Z[i, j].imag
            R[2*i+1, 2*j] = Z[i, j].imag
            R[2*i+1, 2*j+1] = Z[i, j].real
    ortho_res = float(np.max(np.abs(R @ R.T - np.eye(6))))
    t3a4nativewilsonbridge___require(ortho_res < 1e-13, 'Complex-to-real triplet map not orthogonal')
    # Test the actual PL operator contraction under the S2 field map.
    contracted = np.einsum('ijk,ks->ijs', mat, Z)
    t3a4nativewilsonbridge___require(np.allclose(contracted, b*sph, atol=1e-13),
             'PL CG * S2 field rotation failed')
    return CGMap(U, b, R, cg_res, unitary_res, ortho_res)


def native_fermion_mass_basis(values: Mapping[str, Any]) -> tuple[HeavyMassBasisData, float]:
    """Use the full native MF in the A(-4) mass basis throughout matching."""
    matrix, y1, y2 = (np.asarray(decode_native(values[k]), complex) for k in ('MF', 'y1', 'y2'))
    t3a4nativewilsonbridge___require(all(x.shape == (3, 3) and np.isfinite(x).all() for x in (matrix, y1, y2)),
             'Expected finite 3x3 heavy MF, y1 and y2')
    basis = vectorlike_svd_mass_basis(matrix, y1, y2)
    offdiag = float(np.linalg.norm(matrix-np.diag(np.diag(matrix))) / np.linalg.norm(matrix))
    return basis, offdiag


def three_flavour_wbar(f_endpoint: Mapping[str, Any]) -> tuple[np.ndarray, dict]:
    """Compute the ordered (y1 MF^{-T} y2^T)* in the full Dirac mass basis."""
    t3a4nativewilsonbridge___require(f_endpoint.get('model') == 'A_-4' and
             f_endpoint.get('all_heavy_fermions_to_integrate_out_together') is True and
             float(f_endpoint.get('scale_GeV', 0)) == 1e5,
             'Wrong F endpoint or integration order')
    basis, offdiag = native_fermion_mass_basis(f_endpoint['native_uv_rgbeta_couplings_at_muF'])
    wbar = (basis.y1.conj()/basis.masses_gev[None, :]) @ basis.y2.conj().T
    return wbar, {'heavy_fermions':3,'MF_offdiagonal_relative':offdiag,
                  'MF_diagonal_GeV':basis.masses_gev.tolist(),
                  'Wbar_ordered_frobenius_GeVinv':float(np.linalg.norm(wbar)),
                  'MF_diagonal_approximation':False}


def formal_tree_master(wbar: np.ndarray, cgmap: CGMap, *,
                       signed_spinor_factor: float = 1.) -> np.ndarray:
    """Embed the exact polynomial orbit, no inferred physical spinor factor.

    Source monomial: Wbar[p,q] C_mat[i,j,k] (L[p,i] L[q,j]) S1bar S2_mat[k]
    = Wbar[p,q] b C_invariant[i,j,k] (L[p,i] L[q,j]) S1bar S2_sph[k].
    
    Each complex scalar uses (R+iI)/sqrt(2). The generic master polynomial
    C[ijab] psi_i psi_j phi_a phi_b is symmetric under i<->j, a<->b:
    divide an ordered monomial by four when distributing its two orbits.
    No extra 2, 1/2 or sign is attributed to GammaCC here.
    """
    wbar = np.asarray(wbar, complex)
    t3a4nativewilsonbridge___require(wbar.shape == (3,3) and np.isfinite(wbar).all(),
             'W12 must be finite, complex 3x3 ordered flavour matrix')
    t3a4nativewilsonbridge___require(np.isfinite(signed_spinor_factor) and signed_spinor_factor != 0,
             'Invalid FORMAL signed spinor factor')
    from validation.rge.wilson.Aminus4EFT1Couplings import FI, S_LABELS, F_LABELS
    t3a4nativewilsonbridge___require(len(F_LABELS) == 45 and len(S_LABELS) == 12 and
             S_LABELS[4:6] == ('S1[1,R]','S1[1,I]') and
             S_LABELS[6:] == tuple(f'S2[{m},{ri}]'
                 for m in (1,2,3) for ri in ('R','I')),
             'EFT1 real-scalar ordering changed')
    c = np.zeros((45,45,12,12),complex)
    sph = spherical_cg()
    # Expansion of S1bar * S2, including both 1/sqrt(2) factors.
    pair = ((4,0, .5), (4,1, .5j), (5,0, -.5j), (5,1, .5))
    for p in range(3):
        for q in range(3):
            for i in range(2):
                for j in range(2):
                    i0 = FI[f'L[{p+1},{i+1}]']
                    j0 = FI[f'L[{q+1},{j+1}]']
                    for m in range(3):
                        amp = (signed_spinor_factor * wbar[p,q] *
                               cgmap.spherical_cg_scale * sph[i,j,m])
                        if amp == 0:
                            continue
                        for a, bpar, phase in pair:
                            b = 6+2*m+bpar
                            val = amp*phase/4
                            c[i0,j0,a,b] += val
                            c[j0,i0,a,b] += val
                            c[i0,j0,b,a] += val
                            c[j0,i0,b,a] += val
    t3a4nativewilsonbridge___require(np.all(np.isfinite(c)) and
             np.max(np.abs(c-c.swapaxes(0,1))) < 1e-22 and
             np.max(np.abs(c-c.swapaxes(2,3))) < 1e-22,
             'Symmetric real-scalar master orbit construction failed')
    return c


def source_validation(seed: Mapping[str, Any], tree_text: str,
                      status: Mapping[str, Any],
                      lag: Mapping[str, Any]) -> None:
    """Reject exploratory matching and an unverified complete F tree source."""
    source_cg_from_seed(seed)
    t3a4nativewilsonbridge___require(status.get('model') == 'A_-4' and
             status.get('first_threshold_reused') is False and
             status.get('A_joint_scalar_match_performed') is True and
             status.get('A_physical_scalar_soft_Weinberg_terms') == 10 and
             status.get('exploratory_source_theory_used') is False,
             'Require successful fresh three-F, joint-two-S physical soft run')
    t3a4nativewilsonbridge___require(lag.get('CheckLagrangian_original') == 'True' and
             lag.get('accepted_canonicalisation') == 'ExactSavedTree',
             'Exact saved EFT1 source failed native CheckLagrangian')
    t3a4nativewilsonbridge___require(tree_text.count('GammaCC') == 2 and
             tree_text.count('Coupling[T3EFT1W12,') == 2 and
             'NewFermion' not in tree_text,
             'F tree must contain precisely the two LLSS chiral tree operators')


# Aminus4ThresholdReference original reference
#!/usr/bin/env python3

import argparse
from dataclasses import asdict
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from validation.matching.NativeExpressionChecks import DirectBridgeError, digest_file
from validation.rge.background.contracts import decode_native
from validation.rge.background.contracts import encode_native
from validation.matching.ReferenceContracts import run_reference_smeft



A4 = ROOT/'output/parallel_t3/full_general_final_one_batch/thesis_a4_fresh_f_v3/A_-4'
B1 = ROOT/'output/parallel_t3/full_general_batch1/thesis_full_general_batch1_v1/A_-4'
DEFAULT_OUT = ROOT/'output/parallel_t3/a4_direct_hard_soft_bridge_v1/A_-4'
CLASS_A_UV = (ROOT/'output/general_observable/physical_normalisation/'
              'a0_native_quadratic_20261103_113349/A_+0_native_action.json')
SPINOR_ACTION = ROOT/'output/general_observable/a_minus4_boundary_batch1/native_spinor_action.json'
UV_RGBETA = (ROOT/'output/studies/general_scalar_extended/complete_scalar_symbolic'
             /'thesis_full_general_sym_v1/A_m4/uv_rgbeta.json')


def _json(path: Path) -> dict:
    data = json.loads(path.read_text(encoding='utf-8-sig'))
    if not isinstance(data, dict):
        raise DirectBridgeError('Not a JSON object: '+str(path))
    return data


def _require(ok: bool, message: str) -> None:
    if not ok:
        raise DirectBridgeError(message)


def _matches_text_digest(path: Path, expected_sha: str) -> bool:
    lf = path.read_bytes().replace(b'\r\n', b'\n')
    return expected_sha in (sha256(lf).hexdigest(), sha256(lf.replace(b'\n', b'\r\n')).hexdigest())




def run(a4: Path, batch1: Path, uv_cg_path: Path | None = None,
        *, mu_low_gev: float | None = None, eft1_running: bool = False,
        llss_rg_check: bool = False, scalar_threshold_check: bool = False,
        llss_finite_impact: bool = False) -> dict:
    from validation.matching.fermion.a4_direct_hard_soft import audit_direct_sources, audit_llss_first_threshold, evolve_topology, fixed_order_same_point, formal_numeric_direct_remainder, llss_cross_portal_matching, llss_matching_log_check, portal_coordinate_map, scalar_potential_dictionary, strict_scalar_threshold_check
    if llss_finite_impact:
        llss_rg_check = eft1_running = True
        if mu_low_gev is None:
            mu_low_gev = 91.1876
    need_uv_rge = llss_rg_check or scalar_threshold_check
    _require((mu_low_gev is None and not eft1_running and not need_uv_rge) or uv_cg_path is not None,
             'RG checks and evolution require the signed UV CG comparison')
    status_path = a4/'native_two_threshold_status.json'
    audit_path = a4/'A_joint_scalar_lagrangian_audit.json'
    match_path = a4/'A_joint_scalar_match_diagnostics.json'
    hard_path = a4/'data/eft1_after_F_one_loop_inputform.txt'
    soft_path = a4/'A_scalar_soft_only_unrenormalized.txt'
    w_path = a4/'A_EFT1_Wilson_definitions.json'
    f_path = batch1/'fermion_matching_input.json'
    s_path = batch1/'scalar_matching_input.json'
    all_paths = {
        'fresh_native_status': status_path,
        'fresh_lagrangian_audit': audit_path,
        'fresh_joint_match_audit': match_path,
        'fresh_full_F_one_loop_source': hard_path,
        'fresh_scalar_soft_Weinberg_source': soft_path,
        'fresh_three_flavour_W_definition': w_path,
        'batch1_fermion_endpoint': f_path,
        'batch1_scalar_endpoint': s_path,
    }
    if uv_cg_path is not None:
        all_paths.update(uv_cg_registry=uv_cg_path, a4_uv_spinor_action=SPINOR_ACTION,
                         tree_seed=a4/'data/eft1_after_F_wilson_seed.json',
                         quartic_seed=a4/'data/eft1_after_F_scalar_quartic_seed.json')
    if eft1_running or need_uv_rge:
        all_paths['batch1_manifest'] = batch1/'manifest.json'
    if eft1_running:
        all_paths['batch1_trajectory'] = batch1/'trajectories.npz'
    if need_uv_rge:
        all_paths['batch1_uv_rgbeta'] = UV_RGBETA
    if scalar_threshold_check:
        all_paths['fresh_contracted_scalar_EFT_tree'] = a4/'A_EFT1_tree_contracted.txt'
    for p in all_paths.values():
        _require(p.is_file(), 'Required source missing: '+str(p))
    if eft1_running or need_uv_rge:
        manifest = _json(all_paths['batch1_manifest'])
        for stage, path in (('fermion', f_path), ('scalar', s_path)):
            _require(_matches_text_digest(path, manifest[f'{stage}_matching_input_sha256']),
                     f'The {stage} endpoint does not match the Batch 1 manifest')
    if need_uv_rge:
        _require(_matches_text_digest(UV_RGBETA, manifest['symbolic_provenance']['uv_sha256']),
                 'The UV RGBeta source does not match the Batch 1 manifest')
        uv_rge = _json(UV_RGBETA)
    status = _json(status_path)
    lag = _json(audit_path)
    match = _json(match_path)
    w = _json(w_path)
    _require(status.get('status') ==
             'A_PhysicalScalarSoftOnly_HardInheritanceAndWilsonRGPending',
             'Fresh A4 joint scalar-soft run did not succeed')
    _require(status.get('model') == 'A_-4' and
             status.get('heavy_fermion_flavours') == 3 and
             status.get('fermion_groups') == [['F']] and
             status.get('scalar_groups') == [['S1','S2']] and
             status.get('first_threshold_reused') is False and
             status.get('A_joint_scalar_match_performed') is True and
             status.get('A_physical_scalar_soft_Weinberg_terms') == 10 and
             status.get('exploratory_source_theory_used') is False,
             'Full three-F/fresh-F/joint-two-S source conditions changed')
    _require(lag.get('CheckLagrangian_original') == 'True' and
             lag.get('accepted_canonicalisation') == 'ExactSavedTree' and
             lag.get('projection_used_for_physical_match') is False,
             'A4 saved native EFT1 did not validate exactly')
    _require(match.get('matching_at_one_loop_succeeded') is True and
             match.get('source_theory') == 'ExactSavedTree' and
             match.get('exploratory_non_equivalent_source') is False,
             'Native scalar matching was not source-exact')
    _require(w.get('all_three_fermions_integrated_together') is True and
             w.get('W12[p,q]') == 'Sum[y1[p,r]*y2[q,r]/MF[r],{r,1,3}]',
             'F boundary three-flavour Wilson definition changed')
    hard_source = hard_path.read_text(encoding='utf-8-sig')
    symbolic = audit_direct_sources(hard_source, soft_path.read_text(encoding='utf-8-sig'))
    f_matching, s_matching = _json(f_path), _json(s_path)
    numeric = formal_numeric_direct_remainder(f_matching, s_matching)
    report = {
        'format':'t3-a4-direct-hard-soft-source-bridge-v1',
        'status':'SourceVerifiedFormalDirectChannel_PolePairedNotFullC5',
        'model':'A_-4',
        'fresh_first_threshold_recomputed':False,
        'matching_engine':'Matchete; existing exact saved outputs only; no re-execution',
        'source_files':{key:{'project_path':str(path.relative_to(ROOT))
                             if path.is_relative_to(ROOT) else str(path),
                             'sha256':digest_file(path)}
                        for key, path in all_paths.items()},
        'source_audit':asdict(symbolic),
        'fermion_llss_source_audit':audit_llss_first_threshold(hard_source),
        'numerical_formal_channel':numeric,
        'full_F_finite_MSbar_Wilson_boundary_computed':False,
        'all_F_one_loop_operator_mixing_inherited':False,
        'one_loop_EFT1_Wilson_RG_performed':False,
        'full_joint_scalar_hard_plus_soft_matching_performed':False,
        'physical_C5_computed':False,
        'next_physics_blocker':(
            'Resolve the finite hypercharge and four-Yukawa LLSS terms with '
            'renormalised matching, and certify operator and field normalisation '
            'for any scalar-threshold contributions outside the LLSS bubble.'),
    }
    if uv_cg_path is not None:
        uv_cg = _json(uv_cg_path)
        if uv_cg.get('model') == 'A_+0':
            for relative in ('Lagrangian/model/T3Fields.wl', 'Lagrangian/model/T3ModelCatalog.wl',
                             'Lagrangian/model/SU2Invariants.wl', 'Lagrangian/interactions/T3Topology.wl'):
                _require(_matches_text_digest(ROOT/relative, uv_cg['source_sha256'].get(relative)),
                         'Class-A CG construction source changed: '+relative)
        tree_seed, quartic_seed = (_json(all_paths[key]) for key in ('tree_seed', 'quartic_seed'))
        same_point = fixed_order_same_point(f_matching, s_matching, tree_seed, quartic_seed,
                                            uv_cg, _json(SPINOR_ACTION), rgbeta_inputs=True)
        dictionary = same_point['rgbeta_topology_dictionary']
        yukawa_scales = dictionary['abs_yukawa_reference_over_native']
        report['fixed_order_same_point'] = same_point
        report['fermion_llss_cross_portal'] = llss_cross_portal_matching(
            hard_source, tree_seed, quartic_seed, f_matching, yukawa_scales=yukawa_scales)
        if llss_rg_check:
            from validation.matching.fermion.Aminus4ThresholdReference import three_flavour_wbar

            checks = llss_matching_log_check(
                hard_source, tree_seed, f_matching, uv_rge,
                same_point['native_yukawa_CG_frobenius_norms'])
            _require(np.allclose(checks['abs_yukawa_reference_over_native'], yukawa_scales, rtol=1e-12, atol=0),
                     'RGBeta Yukawa conversion differs between C5 and LLSS')
            tree, _ = three_flavour_wbar(f_matching)
            tree = tree/np.prod(yukawa_scales)
            cross = decode_native(report['fermion_llss_cross_portal']['finite_hard_Wbar_muF_GeVinv'])
            gauge = decode_native(checks['hypercharge_matching']['finite_Wbar_muF_GeVinv'])
            four_yukawa = decode_native(checks['four_yukawa_field_matching']['finite_Wbar_muF_GeVinv'])
            correction = cross+gauge+four_yukawa
            checks['renormalised_LLSS_boundary'] = {
                'status': 'AllArchivedLLSSChannelsMatchedInDeclaredBasis',
                'cross_portal_finite_Wbar_GeVinv': encode_native(cross),
                'tree_Wbar_GeVinv': encode_native(tree),
                'one_loop_Wbar_GeVinv': encode_native(correction),
                'tree_plus_one_loop_Wbar_GeVinv': encode_native(tree+correction),
                'one_loop_Wbar_frobenius_GeVinv': float(np.linalg.norm(correction)),
                'included_in_one_loop_C5': False,
            }
            report['fermion_llss_rg_check'] = checks
            report['next_physics_blocker'] = (
                'Certify the scalar threshold beyond the tested LLSS bubble and '
                'extend the operator and matching checks to the other models.')
        if scalar_threshold_check:
            tree_source = all_paths['fresh_contracted_scalar_EFT_tree'].read_text(encoding='utf-8-sig')
            report['strict_scalar_threshold_check'] = strict_scalar_threshold_check(
                same_point, tree_source, tree_seed, quartic_seed, f_matching, s_matching, uv_rge['metadata'])
            report['scalar_potential_dictionary'] = scalar_potential_dictionary(tree_source, quartic_seed)
            report['next_physics_blocker'] = (
                'Verify native RGBeta action components against the reference tensors and '
                'establish same-point physical checks for the other models.')
        if eft1_running:

            cg, portal_map = portal_coordinate_map(tree_seed, quartic_seed)
            trajectory = build_running_context(batch1, same_point['muF_GeV'], same_point['muS_GeV'])
            delta_wbar = (decode_native(report['fermion_llss_rg_check']
                                       ['renormalised_LLSS_boundary']['one_loop_Wbar_GeVinv'])
                          if llss_finite_impact else None)
            report['eft1_running_topology'] = {
                **evolve_topology(same_point, cg, trajectory, f_matching, s_matching,
                                  finite_llss_wbar=delta_wbar),
                'portal_coordinate_map': portal_map,
                'lambdaT3_reference_at_muF': dictionary['lambdaT3_reference_at_muF'],
            }
            report['one_loop_EFT1_Wilson_RG_performed'] = True
        if mu_low_gev is not None:
            if eft1_running:
                c5 = decode_native(report['eft1_running_topology']['C5_muS_GeVinv'])
                report['running_topology_smeft'] = run_reference_smeft(
                    c5, s_matching, mu_low_gev, boundary='eft1_running_topology.C5_muS_GeVinv',
                    status='RunningAminus4TopologyEvolvedInSMEFT')
                if llss_finite_impact:
                    impact = report['eft1_running_topology']['finite_llss_impact']
                    corrected = run_reference_smeft(
                        decode_native(impact['C5_with_finite_LLSS_muS_GeVinv']),
                        s_matching, mu_low_gev,
                        boundary='eft1_running_topology.finite_llss_impact.C5_with_finite_LLSS_muS_GeVinv',
                        status='Aminus4SMEFTWithIsolatedFiniteLLSSBoundaryCorrection')
                    base = report['running_topology_smeft']
                    low = decode_native(base['C5_low_GeVinv'])
                    shift = decode_native(corrected['C5_low_GeVinv']) - low
                    impact['SMEFT_with_finite_LLSS'] = corrected
                    impact['delta_C5_low_GeVinv'] = encode_native(shift)
                    impact['fractional_C5_shift_low'] = float(np.linalg.norm(shift)/np.linalg.norm(low))
                    impact['mass_shifts_eV'] = (np.asarray(corrected['masses_eV'])
                                                - np.asarray(base['masses_eV'])).tolist()
            else:
                if scalar_threshold_check:
                    boundary = 'strict_scalar_threshold_check.strict_C5_SMEFT_muS_GeVinv'
                    c5 = decode_native(report['strict_scalar_threshold_check']['strict_C5_SMEFT_muS_GeVinv'])
                else:
                    boundary = 'fixed_order_same_point.signed_symmetric_coefficients_GeVinv.sequential_total'
                    c5 = decode_native(same_point['signed_symmetric_coefficients_GeVinv']['sequential_total'])
                report['fixed_order_smeft'] = run_reference_smeft(
                    c5, s_matching, mu_low_gev, boundary=boundary,
                    status='SignedFixedOrderTopologyEvolvedInSMEFT')
    return report


def main(argv: list[str] | None=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--a4-dir', type=Path, default=A4)
    p.add_argument('--batch1-a4-dir', type=Path, default=B1)
    p.add_argument('--output-dir', type=Path, default=DEFAULT_OUT)
    p.add_argument('--uv-cg-registry', type=Path, nargs='?', const=CLASS_A_UV,
                   help='Run the signed fixed-order comparison using an A(-4) registry or the archived class-A CGs')
    p.add_argument('--smeft-low-scale', type=float, metavar='GEV',
                   help='Evolve the selected signed topology boundary in SMEFT (requires --uv-cg-registry)')
    p.add_argument('--eft1-running', action='store_true',
                   help='Run the signed topology with scalar-EFT Wilson evolution and a joint scalar bubble')
    p.add_argument('--llss-rg-check', action='store_true',
                   help='Check LLSS matching logs and all finite terms in the archived LLSS inventory')
    p.add_argument('--llss-finite-impact', action='store_true',
                   help='Propagate the finite LLSS correction through EFT1 and SMEFT using the same inputs')
    p.add_argument('--scalar-threshold-check', action='store_true',
                   help='Audit the A(-4) scalar operator inventory and strict one-loop scalar matching')
    args = p.parse_args(argv)
    if args.smeft_low_scale is not None and args.uv_cg_registry is None:
        p.error('--smeft-low-scale requires --uv-cg-registry')
    if args.eft1_running and args.uv_cg_registry is None:
        p.error('--eft1-running requires --uv-cg-registry')
    if args.llss_rg_check and args.uv_cg_registry is None:
        p.error('--llss-rg-check requires --uv-cg-registry')
    if args.llss_finite_impact and args.uv_cg_registry is None:
        p.error('--llss-finite-impact requires --uv-cg-registry')
    if args.scalar_threshold_check and args.uv_cg_registry is None:
        p.error('--scalar-threshold-check requires --uv-cg-registry')
    dest = args.output_dir/'A4_direct_hard_soft_formal_audit.json'
    if dest.exists():
        p.error('Refusing to overwrite existing result: '+str(dest))
    try:
        report = run(args.a4_dir.resolve(), args.batch1_a4_dir.resolve(), args.uv_cg_registry,
                     mu_low_gev=args.smeft_low_scale, eft1_running=args.eft1_running,
                     llss_rg_check=args.llss_rg_check, scalar_threshold_check=args.scalar_threshold_check,
                     llss_finite_impact=args.llss_finite_impact)
    except (OSError, ValueError, KeyError, TypeError, RuntimeError) as exc:
        p.exit(2, 'BLOCKED: '+str(exc)+'\n')
    dest.parent.mkdir(parents=True, exist_ok=True)
    temporary = dest.with_suffix('.json.partial')
    temporary.write_text(json.dumps(report, indent=2, sort_keys=True,
                                    allow_nan=False)+'\n', encoding='utf-8')
    temporary.replace(dest)
    norm = report['numerical_formal_channel']['ordered_formal_finite_frobenius_GeVinv']
    print('A(-4) direct hard/soft Laurent source audit: PASSED')
    print('A(-4) heavy-flavour mass basis:', report['numerical_formal_channel']['MF_mass_basis'])
    print('A(-4) native LLSS Laurent terms audited:', report['fermion_llss_source_audit']['LLSS_source_terms'])
    print('A(-4) ordered formal finite remainder norm [GeV^-1]:',f'{norm:.9e}')
    if 'fixed_order_same_point' in report:
        residual = report['fixed_order_same_point']['hierarchy_sweep'][0]['leading_power_relative_residual']
        print('A(-4) signed leading-power UV/EFT matrix residual:', f'{residual:.3e}')
        llss = report['fermion_llss_cross_portal']
        print('A(-4) finite cross-portal LLSS norm [GeV^-1]:', f'{llss["finite_hard_Wbar_muF_frobenius_GeVinv"]:.9e}')
        print('A(-4) cross-portal LLSS hard/soft vs UV:',
              f'{llss["UV_leading_power_minus_hard_and_soft_relative_residual"]:.3e}')
    if 'fermion_llss_rg_check' in report:
        checks = report['fermion_llss_rg_check']
        maximum = max(c['scale_consistency_relative_residual'] for c in checks['channels'].values())
        print('A(-4) LLSS matching-log scale consistency residual:', f'{maximum:.3e}')
        print('A(-4) four-Yukawa error from conflating heavy mass labels:',
              f'{checks["four_yukawa_log_aliasing_relative_error_at_muF"]:.3%}')
        fields = checks['four_yukawa_field_matching']
        maximum = max(r for ch in fields['channels'].values() for r in ch['relative_residuals'].values())
        print('A(-4) four-Yukawa LLSS kinetic matching residual:', f'{maximum:.3e}')
        print('A(-4) finite four-Yukawa LLSS norm [GeV^-1]:', f'{fields["finite_Wbar_muF_frobenius_GeVinv"]:.9e}')
        gauge = checks['hypercharge_matching']
        print('A(-4) hypercharge LLSS hard-loop matching residual:', f'{max(gauge["relative_residuals"].values()):.3e}')
        print('A(-4) finite hypercharge LLSS norm [GeV^-1]:', f'{gauge["finite_Wbar_muF_frobenius_GeVinv"]:.9e}')
        total = checks['renormalised_LLSS_boundary']['one_loop_Wbar_frobenius_GeVinv']
        print('A(-4) total archived finite LLSS correction norm [GeV^-1]:', f'{total:.9e}')
    if 'eft1_running_topology' in report:
        running = report['eft1_running_topology']
        print('A(-4) frozen EFT1 ADM + scalar bubble vs UV:',
              f'{running["frozen_total_vs_direct_UV_relative_residual"]:.3e}')
        print('A(-4) scalar-EFT running vs fixed-order C5 shift:',
              f'{running["running_vs_fixed_order_relative_difference"]:.3%}')
        if impact := running.get('finite_llss_impact'):
            print('A(-4) finite LLSS contribution to C5 at muS:',
                  f'{impact["fractional_C5_shift_muS"]:.6%}')
            print('A(-4) finite LLSS contribution to C5 at the low scale:',
                  f'{impact["fractional_C5_shift_low"]:.6%}')
    if 'strict_scalar_threshold_check' in report:
        threshold = report['strict_scalar_threshold_check']
        maximum = max(row['total_vs_direct_UV_leading_power_relative_residual']
                      for row in threshold['matching_scale_scan'])
        print('A(-4) strict dimension-five scalar-threshold topology: one LLSS portal bubble')
        print('A(-4) scalar-scale scan vs direct UV maximum matrix residual:', f'{maximum:.3e}')
        counts = report['scalar_potential_dictionary']
        print('A(-4) mapped scalar potential real directions:',
              counts['real_quartic_rank']+counts['complex_topology_portal_rank'])
    if low := report.get('running_topology_smeft', report.get('fixed_order_smeft')):
        masses = ', '.join(f'{mass:.9e}' for mass in low['masses_eV'])
        print(f'A(-4) signed topology masses at {low["mu_low_GeV"]:g} GeV [eV]: {masses}')
    print('Full EFT matching/renormalised physical C5: NOT COMPUTED')
    print('Output:',dest)
    return 0



# Formal Wilson mixing reference; no absolute normalization certification.
OUT = ROOT/'output/parallel_t3/a4_native_wilson_rg_v1/A_-4'
LOOP = 1./(16*math.pi**2)


def read_json(p: Path) -> dict:
    ans = json.loads(p.read_text(encoding='utf-8-sig'))
    if not isinstance(ans, dict):
        raise NativeWilsonBridgeError('Expected JSON object: '+str(p))
    return ans


def _source_file(path: Path, records: dict, label: str) -> Path:
    if not path.is_file():
        raise NativeWilsonBridgeError('Missing verified source: '+str(path))
    try:
        source_label = str(path.resolve().relative_to(ROOT))
    except ValueError:
        source_label = str(path.resolve())
    records[label] = {'project_path':source_label,
                      'sha256':sha256(path.read_bytes()).hexdigest()}
    return path


def build_running_context(batch1: Path, mu_f: float, mu_s: float):
    """Reuse Batch 1 solved EFT1 RG trajectory, never rerun RGBeta.

    Produces full Yukawa, scalar-quartic and gauge-generator tensors in the
    existing Aminus4EFT1Couplings *reference RGBeta* coordinate basis.
    Matchete-to-RGBeta scalar quartic coupling factors are not certified.
    """
    from validation.rge.background.contracts import NativeBatch1Trajectory
    from validation.rge.wilson.Aminus4EFT1Couplings import (
        BETA_NAMES, F_LABELS, S_LABELS, gauge_generators, tensor_point,
    )
    from validation.rge.wilson.TransportReference import Aminus4Trajectory
    native = NativeBatch1Trajectory.load(batch1)
    if native.manifest.get('model') != 'A_-4':
        raise NativeWilsonBridgeError('Wrong native Batch 1 model')
    names = tuple(native.manifest['coupling_order']['eft1'])
    if set(names) != BETA_NAMES:
        raise NativeWilsonBridgeError('Expected all 17 A(-4) running EFT1 couplings')
    with np.load(batch1/'trajectories.npz',allow_pickle=False) as data:
        mu = np.asarray(data['eft1__mu_gev'],float)
        archived = {key: data['eft1__'+key] for key in names}
    # The A(-4) LLSS boundary uses the barred UV spurions. Map the SM
    # Yukawas into that same left-Weyl frame before embedding the tensors.
    for key in ('ye', 'yu', 'yd'):
        archived[key] = archived[key].conj()
    points = [tensor_point(float(t), {key: array[i] for key, array in archived.items()})
              for i, t in enumerate(mu)]
    if len(mu)<3 or not np.isfinite(mu).all():
        raise NativeWilsonBridgeError('Missing full RG trajectory')
    if not np.isclose(mu[0],mu_f,rtol=1e-9) or not np.isclose(mu[-1],mu_s,rtol=1e-9):
        raise NativeWilsonBridgeError('Batch 1 F/S scale endpoints inconsistent')
    order = np.argsort(mu)
    gens = gauge_generators()
    gauge = {kind: tuple(zip(gens[kind]['fermion'],gens[kind]['scalar']))
             for kind in ('SU2','U1','SU3')}
    trajectory = Aminus4Trajectory(
        np.log(mu[order]), mu[order],
        np.stack([points[i].Y for i in order]),
        np.stack([points[i].lambda4 for i in order]),
        F_LABELS, S_LABELS,
        tuple({k:float(points[i].couplings[k]) for k in ('g2','gY','g3')}
              for i in order), gauge)
    return trajectory


def _c5_json(c: np.ndarray) -> dict:
    return {'real':np.asarray(c).real.tolist(),
            'imag':np.asarray(c).imag.tolist()}


def _norm(c: np.ndarray) -> float:
    return float(np.linalg.norm(np.asarray(c)))


def run_wilson_mixing(a4: Path, b1: Path, *, mode: str = 'fixed-order',
        rtol: float = 3e-6, max_step_log: float = 1.0
        ) -> tuple[dict, np.ndarray]:
    if mode not in ('fixed-order','full-ode'):
        raise NativeWilsonBridgeError('Unknown Wilson transport mode')
    inputs = {}
    seed = read_json(_source_file(a4/'data/eft1_after_F_wilson_seed.json',
                                  inputs, 'native_CG_and_tree_Wilson_seed'))
    text = _source_file(a4/'A_EFT1_tree_contracted.txt',
                        inputs, 'fresh_EFT1_tree').read_text(encoding='utf-8-sig')
    status = read_json(_source_file(a4/'native_two_threshold_status.json',
                                    inputs,'fresh_native_status'))
    lag = read_json(_source_file(a4/'A_joint_scalar_lagrangian_audit.json',
                                 inputs,'native_hermiticity'))
    first = read_json(_source_file(b1/'fermion_matching_input.json',
                                   inputs,'batch1_fermion_endpoint'))
    _source_file(b1/'manifest.json',inputs,'batch1_rg_manifest')
    _source_file(b1/'trajectories.npz',inputs,'batch1_existing_rg_trajectory')
    source_validation(seed,text,status,lag)
    U = derive_triplet_map(seed)
    Wbar, mass = three_flavour_wbar(first)
    # Unit FORMAL GammaCC factor, explicitly NOT a certified convention.
    tree = formal_tree_master(Wbar,U)
    mf = float(first['scale_GeV'])
    ms = 1e3
    tr = build_running_context(b1,mf,ms)
    from validation.rge.wilson.FixedOrderWilsonReference import calculate_master_beta, project_c5, TERMS
    at_f = tr.context(mf,mf,ms)
    rg_terms = calculate_master_beta(at_f,tree)
    if set(rg_terms) != set(TERMS) or any(not np.isfinite(x).all()
                                          for x in rg_terms.values()):
        raise NativeWilsonBridgeError('Incomplete/nonfinite seven-term master beta')
    projected = {}
    for name in TERMS:
        mat, _, _ = project_c5(rg_terms[name],at_f)
        projected[name] = mat
    total_beta = sum(rg_terms.values())
    beta_c5, beta_ward, beta_flavour = project_c5(total_beta,at_f)
    if not np.allclose(beta_c5,sum(projected.values()),rtol=1e-12,atol=1e-26):
        raise NativeWilsonBridgeError('Seven-term beta projection does not add up')
    if mode == 'fixed-order':
        log_interval = math.log(ms/mf)
        final = tree + LOOP*log_interval*total_beta
        ode = {'method':'fixed-order-one-loop-leading-log',
               'running_renormalizable_couplings_inside_beta':False,
               'fixed_order_higher_order_terms_omitted':True,
               'ln_muS_over_muF':log_interval}
    else:
        from validation.rge.wilson.TransportReference import integrate_master_tensor
        final, ode = integrate_master_tensor(
            tree,lambda mu:tr.context(mu,mf,ms),mf,ms,
            rtol=rtol,atol=1e-20,max_step_log=max_step_log)
        ode['method']='full-master-numerical-ODE'
        ode['running_renormalizable_couplings_inside_beta']=True
        ode['resums_higher_order_Wilson_leading_logs']=True
    ctx = tr.context(ms,mf,ms)
    c5, ward, sym = project_c5(final,ctx)
    zero_tree_c5, _, _ = project_c5(tree,at_f)
    if np.max(np.abs(zero_tree_c5)) > 1e-27:
        raise NativeWilsonBridgeError('Tree LLSS unexpectedly contains LLHH')
    report = {
        'format':'t3-a4-source-checked-tree-master-Wilson-rg-v1',
        'status':'FormalTreeMasterRGComputed_NotPhysicalC5',
        'model':'A_-4',
        'integrated_heavy_fields_in_order':[['F'],['S1','S2']],
        'renormalizable_eft1_rg_reused':True,
        'fermion_flavour_count':3,
        'master_tensor_dimensions':list(tree.shape),
        'source_files':inputs,
        'cg_conversion':{
            'source_CG_shape':[2,2,3],
            'spherical_normalization_factor':U.spherical_cg_scale,
            'cartesian_from_spherical_real':U.cartesian_from_spherical.real.tolist(),
            'cartesian_from_spherical_imag':U.cartesian_from_spherical.imag.tolist(),
            'real_triplet_map':U.real_s2_cartesian_from_spherical.tolist(),
            'CG_reconstruction_residual':U.max_reconstruction_residual,
            'triplet_unitarity_residual':U.max_unitarity_residual,
            'real_scalar_orthogonality_residual':U.max_real_orthogonality_residual,
            'exact_source_CG_to_reference_spherical_coordinate_map':True,
            'native_Matchete_to_RGBeta_full_quartic_dictionary_certified':False,
        },
        'heavy_mass_and_F_tree_flavour_audit':mass,
        'wilson_solver':ode,
        'master_tree_Wilson_frobenius_GeVinv':_norm(tree),
        'master_at_muS_frobenius_GeVinv':_norm(final),
        'per_seven_master_beta_channel_C5_Frobenius':{
            k:_norm(v) for k,v in projected.items()},
        'beta_C5_muF_16pi2_formal_GeVinv':_c5_json(beta_c5),
        'beta_C5_muF_ward_absolute_residual':float(beta_ward),
        'beta_C5_muF_flavour_symmetry_residual':float(beta_flavour),
        'C5_LLHH_muS_formal_GeVinv':_c5_json(c5),
        'C5_LLHH_muS_formal_frobenius_GeVinv':_norm(c5),
        'C5_LLHH_muS_formal_ward_absolute_residual':float(ward),
        'C5_LLHH_muS_formal_flavour_symmetry_residual':float(sym),
        'gamma_cc_to_weyl_factor_and_sign_certified':False,
        'Matchete_to_RGBeta_coupling_dictionary_certified':False,
        'all_F_1loop_counterterm_operator_sources_integrated':False,
        'full_eft1_dimension_five_basis_closure_certified':False,
        'finite_MSbar_matching_verified':False,
        'joint_scalar_matching_inherited':False,
        'physical_C5_computed':False,
        'physical_neutrino_masses_computed':False,
        'warning':('The CG component transformation is algebraic, but this is '
                   'only a formal master-tensor RG source. The unknown signed '
                   'GammaCC/Weyl factor and independent scalar-coupling basis '
                   'map forbid physical Wilson/C5 interpretation.'),
    }
    return report, final


def wilson_mixing_main(argv=None) -> int:
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--a4-dir',type=Path,default=A4)
    p.add_argument('--batch1-dir',type=Path,default=B1)
    p.add_argument('--out',type=Path,default=OUT)
    p.add_argument('--mode',choices=('fixed-order','full-ode'),default='fixed-order')
    p.add_argument('--rtol',type=float,default=3e-6)
    p.add_argument('--max-step-log',type=float,default=1.)
    args=p.parse_args(argv)
    try:
        if args.out.exists():
            raise NativeWilsonBridgeError('Refusing overwrite: '+str(args.out))
        report, final=run_wilson_mixing(args.a4_dir,args.batch1_dir,mode=args.mode,
                          rtol=args.rtol,max_step_log=args.max_step_log)
        args.out.mkdir(parents=True,exist_ok=False)
        path=args.out/'A4_formal_tree_master_RG.json'
        path.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',
                        encoding='utf-8')
        np.savez_compressed(args.out/'A4_formal_master_tensor_muS.npz',
                            C_LLphiPhi_muS=final)
        print('A(-4) exact native CG -> RGBeta triplet coordinates: VERIFIED')
        print('A(-4) one-loop master tensor transport:',args.mode,'COMPUTED')
        print('Formal LLHH Frobenius [GeV^-1]:',
              f"{report['C5_LLHH_muS_formal_frobenius_GeVinv']:.9e}")
        print('Physical C5 / full MSbar matching: NOT COMPUTED')
        print('Output:',path)
        return 0
    except (NativeWilsonBridgeError, ValueError, KeyError, FileNotFoundError,
            OSError, RuntimeError) as e:
        print('BLOCKED:',e,file=sys.stderr)
        return 2




if __name__ == "__main__":
    if len(sys.argv)>1 and sys.argv[1]=="--wilson-mixing":
        raise SystemExit(wilson_mixing_main(sys.argv[2:]))
    raise SystemExit(main())

