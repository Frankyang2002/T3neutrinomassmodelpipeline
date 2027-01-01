"""Weinberg regression checks."""
from __future__ import annotations

import pytest
from tests.fixtures.artifacts import require_saved_artifacts

# Full flavor weinberg

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.integrate import quad_vec, solve_ivp
import sympy as sp

from Numerical.running.SMEFT import (
    LOOP,
    SMWeinbergInitialConditions,
    _beta,
    _pack,
    _unpack,
)
from Numerical.Pipeline import (
    FinalSMBoundaryState,
    build_sm_weinberg_initial_conditions,
)
from Numerical.State import SMNumericalState
from RGE.running.weinberg.WeinbergRGE import beta_weinberg_matrix
from Numerical.observables.Neutrinos import numerical_neutrino_mass_matrix
from Numerical.observables.Neutrinos import charged_lepton_mass_basis_matrix


class FullFlavorWeinbergTests(unittest.TestCase):
    def _initial(self) -> SMWeinbergInitialConditions:
        ye = np.array(
            [
                [3.0e-6, 1.0e-5, 0.0],
                [2.0e-5, 6.0e-4, 3.0e-5],
                [0.0, 4.0e-5, 1.0e-2],
            ],
            dtype=complex,
        )
        yu = np.diag([1.0e-5, 7.0e-3, 0.75]).astype(complex)
        yd = np.diag([2.0e-5, 4.0e-4, 1.8e-2]).astype(complex)
        K = np.array(
            [
                [1.0, 0.2 + 0.1j, 0.1],
                [0.2 + 0.1j, 1.5, -0.3j],
                [0.1, -0.3j, 2.0],
            ],
            dtype=complex,
        ) * 1.0e-14
        return SMWeinbergInitialConditions(
            gY=0.36,
            g2=0.64,
            g3=0.60,
            lambdaH=0.20,
            ye=ye,
            yu=yu,
            yd=yd,
            K=K,
        ).validated()

    def test_pack_round_trip_preserves_full_complex_yukawas(self) -> None:
        initial = self._initial()
        packed = _pack(initial)
        self.assertEqual(packed.shape, (76,))
        values = _unpack(packed)
        np.testing.assert_allclose(values[4], initial.ye)
        np.testing.assert_allclose(values[5], initial.yu)
        np.testing.assert_allclose(values[6], initial.yd)
        np.testing.assert_allclose(values[7], initial.K)

    def test_diagonal_limit_matches_previous_component_formula(self) -> None:
        ye = np.diag([3.0e-6, 6.0e-4, 1.0e-2]).astype(complex)
        yu = np.diag([1.0e-5, 7.0e-3, 0.75]).astype(complex)
        yd = np.diag([2.0e-5, 4.0e-4, 1.8e-2]).astype(complex)
        K = np.eye(3, dtype=complex) * 1.0e-14
        initial = SMWeinbergInitialConditions(
            0.36, 0.64, 0.60, 0.20, ye, yu, yd, K
        ).validated()
        derivative = _beta(0.0, _pack(initial))
        _, _, _, _, beta_ye, beta_yu, beta_yd, _ = _unpack(
            derivative * LOOP
        )

        ye_diag = np.diag(ye).real
        yu_diag = np.diag(yu).real
        yd_diag = np.diag(yd).real
        T = np.sum(ye_diag**2) + 3*np.sum(yu_diag**2) + 3*np.sum(yd_diag**2)

        expected_yu = yu_diag * (
            1.5*(yu_diag**2 - yd_diag**2)
            + T
            - (17.0/12.0)*0.36**2
            - (9.0/4.0)*0.64**2
            - 8.0*0.60**2
        )
        expected_yd = yd_diag * (
            1.5*(yd_diag**2 - yu_diag**2)
            + T
            - (5.0/12.0)*0.36**2
            - (9.0/4.0)*0.64**2
            - 8.0*0.60**2
        )
        expected_ye = ye_diag * (
            1.5*ye_diag**2
            + T
            - (15.0/4.0)*0.36**2
            - (9.0/4.0)*0.64**2
        )

        np.testing.assert_allclose(np.diag(beta_yu).real, expected_yu)
        np.testing.assert_allclose(np.diag(beta_yd).real, expected_yd)
        np.testing.assert_allclose(np.diag(beta_ye).real, expected_ye)
        np.testing.assert_allclose(beta_yu - np.diag(np.diag(beta_yu)), 0.0)
        np.testing.assert_allclose(beta_yd - np.diag(np.diag(beta_yd)), 0.0)
        np.testing.assert_allclose(beta_ye - np.diag(np.diag(beta_ye)), 0.0)

    def test_final_boundary_accepts_full_yukawa_matrices(self) -> None:
        initial = self._initial()
        sm = SMNumericalState(
            gY=initial.gY,
            g2=initial.g2,
            g3=initial.g3,
            lambdaH=initial.lambdaH,
            ye=initial.ye,
            yu=initial.yu,
            yd=initial.yd,
        ).validated()
        boundary = FinalSMBoundaryState(
            mu_gev=1.0e9,
            sm=sm,
        ).validated()
        built = build_sm_weinberg_initial_conditions(
            boundary,
            initial.K,
        )
        np.testing.assert_allclose(built.ye, initial.ye)
        np.testing.assert_allclose(built.yu, initial.yu)
        np.testing.assert_allclose(built.yd, initial.yd)

    def test_weinberg_beta_is_covariant_under_complex_lepton_rotation(self) -> None:
        initial = self._initial()
        rng = np.random.default_rng(623)
        V, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3)))
        K_rotated = V.T @ initial.K @ V
        ye_rotated = V.conj().T @ initial.ye
        # Isolate the charged-lepton flavour term so the universal beta cannot
        # hide a transpose error. Compare both implementations to the same law.
        beta = []
        for K, ye in ((initial.K, initial.ye), (K_rotated, ye_rotated)):
            state = SMWeinbergInitialConditions(
                initial.gY, initial.g2, initial.g3, initial.lambdaH,
                ye, initial.yu, initial.yd, K,
            )
            numerical = _unpack(_beta(0.0, _pack(state)) * LOOP)[-1]
            symbolic = np.array(beta_weinberg_matrix(
                sp.Matrix(K), sp.Matrix(ye), sp.Matrix(initial.yu), sp.Matrix(initial.yd),
                higgs_quartic=initial.lambdaH, weak_coupling=initial.g2,
            ), dtype=complex)
            trace = sum(weight * np.linalg.norm(y)**2 for weight, y in (
                (1, ye), (3, initial.yu), (3, initial.yd),
            ))
            universal = (2*initial.lambdaH - 3*initial.g2**2 + 2*trace) * K
            np.testing.assert_allclose(numerical, symbolic, rtol=1e-12, atol=0)
            beta.append(numerical - universal)
        np.testing.assert_allclose(beta[1], V.T @ beta[0] @ V, rtol=1e-9, atol=0)

    def test_charged_lepton_basis_rotation_diagonalizes_left_hermitian(self) -> None:
        rng = np.random.default_rng(10)
        z = rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3))
        u, _ = np.linalg.qr(z)
        singular = np.array([3.0e-6, 6.0e-4, 1.0e-2])
        ye = u @ np.diag(singular)

        mass = np.array(
            [
                [1.0, 0.2, 0.1j],
                [0.2, 1.5, 0.3],
                [0.1j, 0.3, 2.0],
            ],
            dtype=complex,
        ) * 1.0e-11

        rotated = charged_lepton_mass_basis_matrix(mass, ye)
        self.assertTrue(
            np.allclose(
                rotated,
                rotated.T,
                rtol=1e-12,
                atol=1e-20,
            )
        )

        left, singular_values, _ = np.linalg.svd(ye)
        order = np.argsort(singular_values)
        left = left[:, order]
        hermitian = left.conj().T @ (ye @ ye.conj().T) @ left
        np.testing.assert_allclose(
            hermitian,
            np.diag(np.diag(hermitian)),
            rtol=1e-10,
            atol=1e-18,
        )

    def test_project_neutrino_mass_normalisation(self) -> None:
        K = np.eye(3, dtype=complex) * 1.0e-14
        m = numerical_neutrino_mass_matrix(K, vev_gev=246.22)
        np.testing.assert_allclose(
            m,
            -(246.22**2 / 2.0) * K,
        )

    @pytest.mark.artifact
    def test_signed_a4_handoff_matches_diagonal_smeft_solution(self) -> None:
        from validation.rge.background.contracts import decode_native
        from validation.matching.fermion.Aminus4ThresholdReference import A4, B1, CLASS_A_UV, SPINOR_ACTION, UV_RGBETA, _json, main

        require_saved_artifacts(A4/'native_two_threshold_status.json', A4/'A_joint_scalar_lagrangian_audit.json', A4/'A_joint_scalar_match_diagnostics.json', A4/'data/eft1_after_F_one_loop_inputform.txt', A4/'A_scalar_soft_only_unrenormalized.txt', A4/'A_EFT1_Wilson_definitions.json', B1/'fermion_matching_input.json', B1/'scalar_matching_input.json', CLASS_A_UV, SPINOR_ACTION, A4/'data/eft1_after_F_wilson_seed.json', A4/'data/eft1_after_F_scalar_quartic_seed.json', B1/'manifest.json', UV_RGBETA, A4/'A_EFT1_tree_contracted.txt')
        with TemporaryDirectory() as output:
            self.assertEqual(main(['--uv-cg-registry', '--llss-rg-check', '--scalar-threshold-check',
                                   '--smeft-low-scale', '100',
                                   '--output-dir', output]), 0)
            report = _json(Path(output)/'A4_direct_hard_soft_formal_audit.json')
        self.assertIs(report['physical_C5_computed'], False)
        threshold = report['strict_scalar_threshold_check']
        self.assertEqual(report['scalar_potential_dictionary']['real_quartic_rank'], 8)
        self.assertEqual(report['scalar_potential_dictionary']['complex_topology_portal_rank'], 2)
        for sector in report['scalar_potential_dictionary']['real_sector_maps'].values():
            self.assertTrue(sector['unique_bijective_coordinate_map'])
        dictionary = report['fixed_order_same_point']['rgbeta_topology_dictionary']
        b = np.sqrt(2)*3**(-0.25)
        np.testing.assert_allclose(dictionary['abs_yukawa_reference_over_native'], [1, b], atol=1e-13)
        self.assertAlmostEqual(dictionary['lambda_reference_over_lambda_native'], b)
        self.assertLess(dictionary['yukawa_component_tensor_max_frobenius_residual'], 1e-12)
        self.assertEqual(threshold['real_scalar_components_integrated_together'], 8)
        operators = threshold['operator_audit']
        self.assertEqual(operators['tree_LLHH_operator_count'], 0)
        self.assertEqual(operators['connected_one_loop_threshold_topologies'], ['LLSS_with_HHSS_quartic_bubble'])
        self.assertEqual(operators['allowed_heavy_heavy_Higgs_cubic_count'], 0)
        self.assertEqual(len(threshold['matching_scale_scan']), 3)
        for row in threshold['matching_scale_scan']:
            self.assertLess(row['bubble_vs_Feynman_parameter_integral_relative_residual'], 1e-10)
            self.assertLess(row['total_vs_direct_UV_leading_power_relative_residual'], 1e-10)
        self.assertLess(threshold['nonportal_bubble_norm_relative_to_total_C5'], 1e-10)
        self.assertLess(threshold['degenerate_bubble_relative_residual_vs_quadrature'], 1e-10)
        log_check = report['fermion_llss_rg_check']
        for channel, result in log_check['channels'].items():
            self.assertLess(result['scale_consistency_relative_residual'], 1e-10, channel)
        self.assertEqual(len(log_check['channels']), 6)
        self.assertGreater(log_check['four_yukawa_log_aliasing_relative_error_at_muF'], 0.1)
        self.assertGreater(log_check['unconjugated_eft_lepton_spurion_relative_error'], 1e-3)
        four_yukawa = log_check['four_yukawa_field_matching']
        self.assertIs(four_yukawa['included_in_one_loop_C5'], False)
        for result in four_yukawa['channels'].values():
            self.assertEqual(len(result['relative_residuals']), 6)
            self.assertLess(max(result['relative_residuals'].values()), 1e-10)
        np.testing.assert_allclose(
            decode_native(four_yukawa['finite_Wbar_muF_GeVinv']),
            sum(decode_native(row['finite_Wbar_muF_GeVinv']) for row in four_yukawa['channels'].values()),
            atol=0, rtol=1e-13)
        hypercharge = log_check['hypercharge_matching']
        self.assertLess(max(hypercharge['relative_residuals'].values()), 1e-10)
        self.assertEqual(hypercharge['longitudinal_charge_sum'], 0)
        self.assertEqual(hypercharge['hard_pole_weight_per_gY_squared'], -6)
        self.assertAlmostEqual(hypercharge['hard_constant_weight_per_gY_squared'], -2)
        self.assertEqual(hypercharge['evanescent_constant_weight_per_gY_squared'], 4)
        assembled = log_check['renormalised_LLSS_boundary']
        correction = decode_native(assembled['one_loop_Wbar_GeVinv'])
        np.testing.assert_allclose(correction, decode_native(assembled['cross_portal_finite_Wbar_GeVinv']) +
                                   decode_native(hypercharge['finite_Wbar_muF_GeVinv']) +
                                   decode_native(four_yukawa['finite_Wbar_muF_GeVinv']), atol=0, rtol=1e-13)
        self.assertIs(assembled['included_in_one_loop_C5'], False)
        llss = report['fermion_llss_source_audit']
        self.assertEqual(llss['LLSS_source_terms'], 48)
        self.assertEqual(len(llss['LLSS_log_mass_differs_from_inverse_mass_source_indices']), 12)
        self.assertEqual(llss['first_possible_C5_loop_order_from_one_loop_LLSS'], 2)
        portal = report['fermion_llss_cross_portal']
        self.assertLess(portal['UV_leading_power_minus_hard_and_soft_relative_residual'], 1e-10)
        self.assertLess(portal['matching_scale_variation_relative_residual'], 1e-10)
        self.assertIs(portal['included_in_one_loop_C5'], False)
        finite = decode_native(portal['finite_hard_Wbar_muF_by_fermion_GeVinv'])
        counterterm = decode_native(portal['msbar_EFT1_counterterm_pole_residue_by_fermion_GeVinv'])
        mf = report['fixed_order_same_point']['heavy_masses_GeV']
        weights = 1+2*np.log(portal['muF_GeV']/np.asarray(mf))
        np.testing.assert_allclose(finite, weights[:, None, None]*counterterm, atol=0, rtol=1e-13)
        boundary = report['fixed_order_same_point']['signed_symmetric_coefficients_GeVinv']
        np.testing.assert_allclose(decode_native(threshold['strict_C5_SMEFT_muS_GeVinv']),
                                   decode_native(boundary['direct_UV_leading_power']), rtol=1e-10, atol=1e-26)
        values = _json(B1/'scalar_matching_input.json')['native_eft1_rgbeta_couplings_at_muS']
        ye, yu, yd = (decode_native(values[name]) for name in ('ye', 'yu', 'yd'))
        V, _, _ = np.linalg.svd(ye)
        V = V[:, ::-1]  # e, mu, tau
        initial = SMWeinbergInitialConditions(
            *(values[name] for name in ('gY', 'g2', 'g3', 'lambdaH')),
            ye, yu, yd, np.zeros((3, 3), dtype=complex),
        )
        t_span = np.log([1000.0, 100.0])
        background = solve_ivp(_beta, t_span, _pack(initial), dense_output=True,
                               rtol=1e-12, atol=1e-15)
        self.assertTrue(background.success)

        def diagonal_exponents(t: float) -> np.ndarray:
            _, g2, _, lam, ye_t, yu_t, yd_t, _ = _unpack(background.sol(t))
            trace = np.linalg.norm(ye_t)**2 + 3*(np.linalg.norm(yu_t)**2 + np.linalg.norm(yd_t)**2)
            eigenvalues = np.sum(np.abs(V.conj().T @ ye_t)**2, axis=1)
            return (2*lam - 3*g2**2 + 2*trace - 1.5*(eigenvalues[:, None] + eigenvalues)) / LOOP

        # Eq. (3.19) of arXiv:2512.17235 in the fixed charged-lepton basis.
        # Evolve C5 elementwise from the independent UV leading-power result.
        exponents, _ = quad_vec(diagonal_exponents, *t_span)
        expected = (V.T @ decode_native(boundary['direct_UV_leading_power']) @ V)*np.exp(exponents)
        result = report['fixed_order_smeft']
        self.assertEqual(result['boundary'], 'strict_scalar_threshold_check.strict_C5_SMEFT_muS_GeVinv')
        low = decode_native(result['C5_low_GeVinv'])
        np.testing.assert_allclose(V.T @ low @ V, expected, rtol=1e-9, atol=1e-26)
        mass_ev = -(result['vev_GeV']**2/2)*expected*1e9
        squares, mixing = np.linalg.eigh(mass_ev.conj().T @ mass_ev)
        self.assertEqual(result['ordering'], 'NO')
        np.testing.assert_allclose(result['masses_eV'], np.sqrt(squares), rtol=1e-9, atol=0)
        np.testing.assert_allclose(result['PMNS_abs'], np.abs(mixing), rtol=1e-9, atol=0)
        self.assertLess(result['takagi_relative_residual'], 1e-10)

    @pytest.mark.artifact
    def test_scalar_threshold_rejects_an_unaccounted_cubic(self) -> None:
        from validation.matching.NativeExpressionChecks import DirectBridgeError
        from validation.matching.fermion.a4_direct_hard_soft import scalar_threshold_operator_audit
        from validation.matching.fermion.Aminus4ThresholdReference import A4, B1, UV_RGBETA, _json

        require_saved_artifacts(A4/'A_EFT1_tree_contracted.txt', B1/'scalar_matching_input.json', UV_RGBETA)
        tree = (A4/'A_EFT1_tree_contracted.txt').read_text(encoding='utf-8-sig')
        cubic = (' + Field[H, Scalar, {}, {}]*Field[NewScalar2, Scalar, {}, {}]'
                 '*Bar[Field[NewScalar1, Scalar, {}, {}]]')
        with self.assertRaisesRegex(DirectBridgeError, 'Unexpected renormalisable interaction'):
            scalar_threshold_operator_audit(tree+cubic, _json(B1/'scalar_matching_input.json'),
                                            _json(UV_RGBETA)['metadata'])

    @pytest.mark.artifact
    def test_llss_audit_detects_changed_log_prefactor(self) -> None:
        from validation.matching.NativeExpressionChecks import DirectBridgeError, split_matchete_sum
        from validation.matching.fermion.a4_direct_hard_soft import audit_llss_first_threshold
        from validation.matching.fermion.Aminus4ThresholdReference import A4

        require_saved_artifacts(A4/'data/eft1_after_F_one_loop_inputform.txt')
        source = (A4/'data/eft1_after_F_one_loop_inputform.txt').read_text(encoding='utf-8-sig')
        term = next(t for t in split_matchete_sum(source)
                    if 'GammaCC' in t and 'Coupling[lambda12Inv1,' in t and 'Log[' in t)
        altered = source.replace(term, term.replace('hbar*', '2*hbar*', 1), 1)
        with self.assertRaisesRegex(DirectBridgeError, 'pole and log tensor prefactors disagree'):
            audit_llss_first_threshold(altered)

    @pytest.mark.artifact
    def test_llss_log_check_with_complex_non_degenerate_flavour(self) -> None:
        from validation.conventions.spinor.complex_three_models import native_tensor
        from validation.rge.background.contracts import encode_native
        from validation.matching.NativeExpressionChecks import DirectBridgeError, split_matchete_sum
        from validation.matching.fermion.a4_direct_hard_soft import llss_matching_log_check
        from validation.matching.fermion.Aminus4ThresholdReference import A4, B1, CLASS_A_UV, UV_RGBETA, _json

        require_saved_artifacts(A4/'data/eft1_after_F_one_loop_inputform.txt', A4/'data/eft1_after_F_wilson_seed.json', B1/'fermion_matching_input.json', UV_RGBETA, CLASS_A_UV)
        source = (A4/'data/eft1_after_F_one_loop_inputform.txt').read_text(encoding='utf-8-sig')
        tree = _json(A4/'data/eft1_after_F_wilson_seed.json')
        point = _json(B1/'fermion_matching_input.json')
        values = point['native_uv_rgbeta_couplings_at_muF']
        rng = np.random.default_rng(1642)
        for name in ('y1', 'y2', 'ye'):
            values[name] = encode_native(0.05*(rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3))))
        values['MF'] = encode_native(np.diag([7e4, 1.2e5, 1.9e5]))
        rge = _json(UV_RGBETA)
        registry = _json(CLASS_A_UV)
        norms = [np.linalg.norm(native_tensor(registry, name, shape))
                 for name, shape in (('T3Y1CG', (2, 2)), ('T3Y2CG', (2, 2, 3)))]
        report = llss_matching_log_check(source, tree, point, rge, norms)
        self.assertGreater(report['unconjugated_eft_lepton_spurion_relative_error'], 0.1)
        with self.assertRaisesRegex(DirectBridgeError, 'y2_cubic LLSS log fails'):
            llss_matching_log_check(source, tree, point, rge, [np.sqrt(2), np.sqrt(3)])
        finite_term = next(term for term in split_matchete_sum(source)
                           if 'Proj[-1]' in term and 'GammaCC' in term and term.count('Coupling[y1,') == 3
                           and not any(token in term for token in ('Log[', 'ϵ', 'ε')))
        altered = source.replace(finite_term, finite_term.replace('hbar*', '2*hbar*', 1), 1)
        with self.assertRaisesRegex(DirectBridgeError, 'y1 PL constant does not match'):
            llss_matching_log_check(altered, tree, point, rge, norms)

        # Expanding the Dirac numerator at d=4 before minimal subtraction
        # would replace the hypercharge constant -2 by -6, with the same log.
        gauge_term = next(term for term in split_matchete_sum(source)
                          if 'Proj[-1]' in term and 'Coupling[gY, {}, 0]^2' in term
                          and 'GammaCC' in term and not any(t in term for t in ('Log[', 'ϵ', 'ε')))
        self.assertTrue(gauge_term.startswith('- (2*hbar*'))
        altered = source.replace(gauge_term, gauge_term.replace('2*hbar*', '6*hbar*', 1), 1)
        with self.assertRaisesRegex(DirectBridgeError, 'Hypercharge PL constant fails'):
            llss_matching_log_check(altered, tree, point, rge, norms)

    def test_master_beta_reduces_to_smeft_for_complex_dirac_yukawas(self) -> None:
        from validation.rge.wilson.MasterBoundary import sm_yukawa_tensor
        from validation.rge.wilson.basis import embed_c5, project_c5
        from validation.rge.wilson.Aminus4EFT1Couplings import FI, F_LABELS, gauge_generators, quartic_columns
        from Numerical.running.WilsonBeta import Couplings
        from Numerical.running.Wilson import TensorBasis
        from Numerical.running.WilsonBeta import six_term_beta_total

        rng = np.random.default_rng(84)
        dirac_yukawas = [0.2*(rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3))) for _ in range(3)]
        state = SMWeinbergInitialConditions(0.36, 0.64, 1.1, 0.25, *dirac_yukawas, self._initial().K)
        leptons = tuple((FI[f'L[{i},1]'], FI[f'L[{i},2]']) for i in (1, 2, 3))
        basis = TensorBasis(45, 12, leptons, (0, 1, 2, 3))
        sectors = gauge_generators()
        gauge = tuple((g, tuple(zip(sectors[k]['fermion'], sectors[k]['scalar'])))
                      for k, g in (('U1', state.gY), ('SU2', state.g2), ('SU3', state.g3)))
        weyl = {k: y.conj() for k, y in zip(('ye', 'yu', 'yd'), dirac_yukawas)}
        quartic = state.lambdaH*quartic_columns()['lambdaH']
        tensor_beta = six_term_beta_total(embed_c5(state.K, basis),
                                         Couplings(sm_yukawa_tensor(weyl, F_LABELS), quartic, gauge))
        projected, ward = project_c5(tensor_beta, basis)
        expected = _unpack(_beta(0, _pack(state))*LOOP)[-1]
        self.assertLess(ward, 1e-24)
        np.testing.assert_allclose(projected, expected, rtol=1e-12, atol=1e-25)

# Weinberg trajectory

import unittest

import numpy as np

from Numerical.running.SMEFT import SMWeinbergInitialConditions
from Numerical.running.SMEFT import run_weinberg_trajectory
from Numerical.observables.Neutrinos import (
    neutrino_mass_from_c5,
    scale_dependent_neutrino_observables,
)


def _initial() -> SMWeinbergInitialConditions:
    c5 = np.array(
        [
            [1.0e-15, 2.0e-16, 0.0],
            [2.0e-16, 3.0e-15, 1.0e-16],
            [0.0, 1.0e-16, 5.0e-15],
        ],
        dtype=complex,
    )

    return SMWeinbergInitialConditions(
        gY=0.36,
        g2=0.63,
        g3=0.90,
        lambdaH=0.24,
        ye=np.diag([3.0e-6, 6.0e-4, 1.0e-2]).astype(complex),
        yu=np.diag([1.0e-5, 7.0e-3, 0.75]).astype(complex),
        yd=np.diag([2.0e-5, 4.0e-4, 1.8e-2]).astype(complex),
        K=c5,
    ).validated()


class WeinbergTrajectoryTests(unittest.TestCase):
    def test_requested_scales_are_retained(self) -> None:
        initial = _initial()

        result = run_weinberg_trajectory(
            initial,
            1.0e5,
            1.0e3,
            save_scales_gev=[1.0e5, 1.0e4, 1.0e3],
        )

        np.testing.assert_allclose(
            result.mu_gev,
            np.array([1.0e5, 1.0e4, 1.0e3]),
            rtol=0.0,
            atol=0.0,
        )
        self.assertEqual(result.n_points, 3)

    def test_c5_stays_symmetric_at_saved_points(self) -> None:
        result = run_weinberg_trajectory(
            _initial(),
            1.0e5,
            1.0e3,
            save_scales_gev=[1.0e5, 1.0e4, 1.0e3],
        )

        for index in range(result.n_points):
            c5 = result.point_at_index(index).c5
            np.testing.assert_allclose(c5, c5.T)

    def test_neutrino_mass_normalisation(self) -> None:
        c5 = _initial().K
        vev = 246.22

        mass = neutrino_mass_from_c5(
            c5,
            vev_gev=vev,
        )

        np.testing.assert_allclose(
            mass,
            -(vev**2 / 2.0) * c5,
        )

    def test_observables_are_available_at_every_scale(self) -> None:
        result = run_weinberg_trajectory(
            _initial(),
            1.0e5,
            1.0e3,
            save_scales_gev=[1.0e5, 1.0e4, 1.0e3],
        )

        points = scale_dependent_neutrino_observables(
            result,
            ordering="NO",
        )

        self.assertEqual(len(points), 3)

        for point in points:
            self.assertEqual(point.observables.masses_ev.shape, (3,))
            self.assertEqual(point.observables.pmns_abs.shape, (3, 3))
            self.assertLess(point.observables.takagi_residual, 1.0e-7)
            self.assertTrue(
                np.all(point.observables.masses_ev >= 0.0)
            )

    def test_running_changes_c5(self) -> None:
        result = run_weinberg_trajectory(
            _initial(),
            1.0e5,
            1.0e3,
            save_scales_gev=[1.0e5, 1.0e3],
        )

        self.assertFalse(
            np.allclose(
                result.initial_point.c5,
                result.final_point.c5,
                rtol=1.0e-12,
                atol=0.0,
            )
        )

# Sm weinberg numerical naming

"""Architecture contracts for final SM+Weinberg numerical naming."""


from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
RUNNING = PROJECT_ROOT / "Numerical" / "running"
EVOLUTION = PROJECT_ROOT / "Numerical" / "running" / "SMEFT.py"
STAGE = PROJECT_ROOT / "Numerical" / "interfaces" / "CoefficientEvaluation.py"
TRAJECTORY = EVOLUTION
LOW_ENERGY = PROJECT_ROOT / "Numerical" / "observables" / "LowEnergyNeutrino.py"


def _source(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def test_canonical_evolution_names_describe_final_sm_weinberg_eft() -> None:
    source = _source(EVOLUTION)

    assert "class SMWeinbergInitialConditions:" in source
    assert "class SMWeinbergEvolutionResult:" in source
    assert "def evolve_sm_weinberg(" in source
    assert "solve_ivp" in source


def test_historical_numerical_weinberg_modules_are_removed() -> None:
    assert not (PROJECT_ROOT / "Numerical" / "WeinbergRunning.py").exists()
    assert not (PROJECT_ROOT / "Numerical" / "WeinbergStage.py").exists()


def test_canonical_stage_uses_canonical_evolution_names() -> None:
    source = _source(STAGE)

    assert "from Numerical.running.SMEFT import" in source
    assert "def run_sm_weinberg_numerical_stage(" in source
    assert "SMWeinbergInitialConditions(" in source
    assert "evolve_sm_weinberg(" in source
    assert "Numerical.WeinbergRunning" not in source


def test_trajectory_and_low_energy_facade_use_canonical_modules() -> None:
    trajectory = _source(TRAJECTORY)
    low_energy = _source(LOW_ENERGY)

    assert "def run_weinberg_trajectory(" in trajectory
    assert "Numerical.WeinbergRunning" not in trajectory

    assert "from Numerical.interfaces.CoefficientEvaluation import" in low_energy
    assert "_run_sm_weinberg_numerical_stage(" in low_energy
    assert "Numerical.WeinbergStage" not in low_energy
