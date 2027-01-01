"""Source bridge regression checks."""
from __future__ import annotations

import pytest
from tests.fixtures.artifacts import require_saved_artifacts

# T3 a4 native wilson bridge

"""Offline CG/basis tests (no Matchete/Mathematica and no fake physical C5)."""

import copy
import math
import sys
import types
import unittest
from unittest.mock import patch
from tempfile import TemporaryDirectory
from pathlib import Path

import numpy as np

# Real project imports its authoritative Aminus4EFT1Couplings. This minimal
# fallback exists only for running these tests in a source-file-only environment.
try:
    from validation.rge.wilson.Aminus4EFT1Couplings import su2_generators
except ModuleNotFoundError:
    fake_su2=types.ModuleType('validation.rge.wilson.Aminus4EFT1Couplings')
    def su2_generators(dim):
        spin=(dim-1)/2; ms=[spin-i for i in range(dim)]
        plus=np.zeros((dim,dim),complex)
        for col,m in enumerate(ms):
            if m+1 in ms:
                plus[ms.index(m+1),col]=math.sqrt((spin-m)*(spin+m+1))
        minus=plus.conj().T
        return ((plus+minus)/2,(plus-minus)/(2j),np.diag(ms).astype(complex))
    fake_su2.su2_generators=su2_generators
    sys.modules['validation.rge.wilson.Aminus4EFT1Couplings']=fake_su2

from validation.matching.fermion.Aminus4ThresholdReference import NativeWilsonBridgeError
from validation.matching.fermion.Aminus4ThresholdReference import _SOURCE_CG
from validation.matching.fermion.Aminus4ThresholdReference import derive_triplet_map
from validation.matching.fermion.Aminus4ThresholdReference import formal_tree_master
from validation.matching.fermion.Aminus4ThresholdReference import source_cg_from_seed
from validation.matching.fermion.Aminus4ThresholdReference import source_validation
from validation.matching.fermion.Aminus4ThresholdReference import spherical_cg
from validation.matching.fermion.Aminus4ThresholdReference import verify_su2_singlet_cg
from validation.matching.fermion.Aminus4ThresholdReference import three_flavour_wbar
from validation.rge.background.contracts import decode_native
from validation.rge.background.contracts import encode_native


def seed() -> dict:
    terms = [
        {'Chirality':'PR','TermInputForm':
         'Field[NewScalar1, Scalar, {}, {}]*Bar[Field[NewScalar2, Scalar, {}, {}]]*'
         'CG[Bar[T3MixCG],{}]*Coupling[y1,{},0]*Coupling[y2,{},0]*'
         'Coupling[MF,{},0]*GammaCC'},
        {'Chirality':'PL','TermInputForm':
         'Bar[Field[NewScalar1, Scalar, {}, {}]]*Field[NewScalar2, Scalar, {}, {}]*'
         'CG[T3MixCG,{}]*Coupling[y1,{},0]*Coupling[y2,{},0]*'
         'Coupling[MF,{},0]*GammaCC'}
    ]
    return {'IntegratedFields':['F'],'ActiveHeavyFields':['S1','S2'],
            'TreeWilsonTermCount':2,'TreeWilsonTerms':terms,
            'CGRegistry':[{'Name':'T3MixCG',
              'RepsInputForm':'{Bar[SU2L[fund]], Bar[SU2L[fund]], T3BSMd3}',
              'TensorInputForm':_SOURCE_CG}]}


def first_boundary(M=None) -> dict:
    if M is None:
        M = np.diag([100000.,110000.,120000.]).astype(complex)
    y1 = np.array([[1+1j,2,3],[0.2,-0.3j,0.4],[1,1j,2]],complex)*1e-4
    y2 = np.array([[2j,-1,3],[0.5,2,1j],[1,-0.3,4]],complex)*1e-4
    return {'model':'A_-4','all_heavy_fermions_to_integrate_out_together':True,
            'scale_GeV':1e5,
            'native_uv_rgbeta_couplings_at_muF':{
                'MF':encode_native(M),'y1':encode_native(y1),
                'y2':encode_native(y2)}}


class NativeCGBridgeTests(unittest.TestCase):
    def test_exact_saved_cartesian_tensor(self):
        c=source_cg_from_seed(seed())
        self.assertEqual(c.shape,(2,2,3))
        self.assertEqual(np.count_nonzero(c),6)
        self.assertAlmostEqual(c[0,0,0].real,3**(-.25),14)
        self.assertAlmostEqual(c[1,1,2].imag,3**(-.25),14)
        self.assertTrue(np.allclose(c,c.swapaxes(0,1)))

    def test_triplet_intertwiner_derived_unitary(self):
        a=derive_triplet_map(seed())
        U=a.cartesian_from_spherical
        target=np.array([[-1/math.sqrt(2),0,1/math.sqrt(2)],
                         [0,1,0],
                         [1j/math.sqrt(2),0,1j/math.sqrt(2)]],complex)
        np.testing.assert_allclose(U,target,atol=5e-15)
        np.testing.assert_allclose(U.conj().T@U,np.eye(3),atol=5e-15)
        self.assertAlmostEqual(a.spherical_cg_scale,math.sqrt(2)/3**.25,14)
        self.assertLess(a.max_reconstruction_residual,1e-14)

    def test_exact_source_s2_contraction_in_spherical_coordinates(self):
        c=source_cg_from_seed(seed())
        m=derive_triplet_map(seed())
        z=np.array([2+3j, -1+4j, 0.4-0.2j])
        # C_mat[ij,k]*S2_mat[k] = scale*C_sph[ij,s]*S2_sph[s].
        lhs=np.einsum('ijk,k->ij',c,m.cartesian_from_spherical.conj()@z)
        rhs=m.spherical_cg_scale*np.einsum('ijs,s->ij',spherical_cg(),z)
        np.testing.assert_allclose(lhs,rhs,atol=1e-14)

    def test_spherical_Wilson_cg_is_su2_invariant(self):
        self.assertLess(verify_su2_singlet_cg(spherical_cg()),1e-14)

    def test_real_scalar_map_orthogonal(self):
        m=derive_triplet_map(seed())
        R=m.real_s2_cartesian_from_spherical
        np.testing.assert_allclose(R@R.T,np.eye(6),atol=5e-15)
        z=np.array([0.5+2j,-3+0.1j,1-4j]); x=np.array([u for v in z for u in (v.real,v.imag)])
        actual=R@x
        expected=m.cartesian_from_spherical.conj()@z
        np.testing.assert_allclose(actual,np.array([u for v in expected for u in (v.real,v.imag)]))

    def test_reject_changed_source_sparse_tensor(self):
        bad=seed()
        bad['CGRegistry'][0]['TensorInputForm']=_SOURCE_CG.replace('I/3^(1/4)', '-I/3^(1/4)',1)
        with self.assertRaises(NativeWilsonBridgeError):
            derive_triplet_map(bad)

    def test_reject_wrong_CG_representation(self):
        bad=seed()
        bad['CGRegistry'][0]['RepsInputForm']='{SU2L[fund],SU2L[fund],T3BSMd3}'
        with self.assertRaises(NativeWilsonBridgeError):
            derive_triplet_map(bad)

    def test_reject_missing_conjugate_Wilson(self):
        bad=seed();bad['TreeWilsonTerms'][1]['Chirality']='PR'
        with self.assertRaises(NativeWilsonBridgeError):
            derive_triplet_map(bad)

    def test_real_mass_three_flavour_Wbar(self):
        f=first_boundary()
        W,report=three_flavour_wbar(f)
        d=f['native_uv_rgbeta_couplings_at_muF']
        y1=np.asarray(decode_native(d['y1']),complex)
        y2=np.asarray(decode_native(d['y2']),complex)
        expected=(y1.conj()/np.array([1e5,1.1e5,1.2e5]))@y2.conj().T
        np.testing.assert_allclose(W,expected,atol=1e-28)
        self.assertEqual(report['heavy_fermions'],3)

    def test_reject_zero_heavy_singular_mass(self):
        with self.assertRaisesRegex(ValueError, 'strictly positive'):
            three_flavour_wbar(first_boundary(np.diag([1e5, 1.1e5, 0.])))

    @pytest.mark.artifact
    def test_a4_matching_is_covariant_under_two_complex_heavy_rotations(self):
        from validation.matching.fermion.a4_direct_hard_soft import (
            fixed_order_same_point, formal_numeric_direct_remainder, llss_cross_portal_matching,
            llss_matching_log_check, strict_scalar_threshold_check,
        )
        from validation.matching.fermion.Aminus4ThresholdReference import A4, B1, CLASS_A_UV, SPINOR_ACTION, UV_RGBETA, _json

        require_saved_artifacts(B1/'fermion_matching_input.json', B1/'scalar_matching_input.json', A4/'data/eft1_after_F_wilson_seed.json', A4/'data/eft1_after_F_scalar_quartic_seed.json', CLASS_A_UV, SPINOR_ACTION, UV_RGBETA, A4/'data/eft1_after_F_one_loop_inputform.txt', A4/'A_EFT1_tree_contracted.txt')
        fermion = _json(B1/'fermion_matching_input.json')
        scalar = _json(B1/'scalar_matching_input.json')
        tree = _json(A4/'data/eft1_after_F_wilson_seed.json')
        quartic = _json(A4/'data/eft1_after_F_scalar_quartic_seed.json')
        uv, spinor, rge = map(_json, (CLASS_A_UV, SPINOR_ACTION, UV_RGBETA))
        source = (A4/'data/eft1_after_F_one_loop_inputform.txt').read_text(encoding='utf-8-sig')
        scalar_source = (A4/'A_EFT1_tree_contracted.txt').read_text(encoding='utf-8-sig')

        rng = np.random.default_rng(184)

        def complex_matrix():
            return rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3))

        mass = np.diag([7e4, 1.2e5, 1.9e5])
        y1, y2 = (0.05*complex_matrix() for _ in range(2))

        def point(mf, left_yukawa, right_yukawa):
            values = {**fermion['native_uv_rgbeta_couplings_at_muF'],
                      'MF': encode_native(mf), 'y1': encode_native(left_yukawa),
                      'y2': encode_native(right_yukawa)}
            return {**fermion, 'native_uv_rgbeta_couplings_at_muF': values}

        def matching_matrices(boundary):
            fixed = fixed_order_same_point(boundary, scalar, tree, quartic, uv, spinor, rgbeta_inputs=True)
            formal = formal_numeric_direct_remainder(boundary, scalar)
            cross = llss_cross_portal_matching(
                source, tree, quartic, boundary,
                yukawa_scales=fixed['rgbeta_topology_dictionary']['abs_yukawa_reference_over_native'])
            llss = llss_matching_log_check(source, tree, boundary, rge, fixed['native_yukawa_CG_frobenius_norms'])
            threshold = strict_scalar_threshold_check(
                fixed, scalar_source, tree, quartic, boundary, scalar, rge['metadata'])
            self.assertLess(fixed['hierarchy_sweep'][0]['leading_power_relative_residual'], 1e-12)
            return {
                **fixed['signed_symmetric_coefficients_GeVinv'],
                **{f'{name}_LLSS_log': llss['channels'][name]['log_slope_times_16pi2_GeVinv']
                   for name in ('hypercharge', 'lambda12', 'y1_cubic', 'y2_cubic')},
                'formal': formal['ordered_formal_finite_remainder_GeVinv'],
                'cross_portal_LLSS': cross['finite_hard_Wbar_muF_GeVinv'],
                'four_Yukawa_LLSS': llss['four_yukawa_field_matching']['finite_Wbar_muF_GeVinv'],
                'hypercharge_LLSS': llss['hypercharge_matching']['finite_Wbar_muF_GeVinv'],
                'scalar_finite': threshold['finite_scalar_bubble_C5_GeVinv'],
                'scalar_total': threshold['strict_C5_SMEFT_muS_GeVinv'],
            }

        def assert_relative(actual, expected, label):
            residual = np.linalg.norm(actual-expected)/np.linalg.norm(expected)
            self.assertLess(residual, 1e-12, f'{label}: {residual:.3e}')

        reference = matching_matrices(point(mass, y1, y2))
        wbar = (y1 @ np.linalg.solve(mass.T, y2.T)).conj()
        for frame in range(2):
            with self.subTest(frame=frame):
                left, right = (np.linalg.qr(complex_matrix())[0] for _ in range(2))
                mf = left.T @ mass @ right
                weak_y1, weak_y2 = y1 @ left, y2 @ right
                boundary = point(mf, weak_y1, weak_y2)
                actual_tree, mass_report = three_flavour_wbar(boundary)
                self.assertFalse(mass_report['MF_diagonal_approximation'])
                self.assertGreater(mass_report['MF_offdiagonal_relative'], 0.3)
                assert_relative(actual_tree, wbar, 'tree mass-basis covariance')
                assert_relative(actual_tree, (weak_y1 @ np.linalg.solve(mf.T, weak_y2.T)).conj(),
                                'tree weak-basis solve')
                wrong = (weak_y1 @ np.linalg.solve(mf, weak_y2.T)).conj()
                self.assertGreater(np.linalg.norm(actual_tree-wrong)/np.linalg.norm(wbar), 0.1)
                for label, value in matching_matrices(boundary).items():
                    assert_relative(decode_native(value), decode_native(reference[label]), label)

    def test_reject_old_or_exploratory_first_threshold(self):
        tree='GammaCC GammaCC Coupling[T3EFT1W12, Coupling[T3EFT1W12,'
        status={'model':'A_-4','first_threshold_reused':False,
                'A_joint_scalar_match_performed':True,
                'A_physical_scalar_soft_Weinberg_terms':10,
                'exploratory_source_theory_used':False}
        lag={'CheckLagrangian_original':'True','accepted_canonicalisation':'ExactSavedTree'}
        source_validation(seed(),tree,status,lag)
        status['exploratory_source_theory_used']=True
        with self.assertRaises(NativeWilsonBridgeError):
            source_validation(seed(),tree,status,lag)

    def test_existing_B1_RG_adapter_without_reintegration(self):
        # Interface-level test: use solved, labelled Batch1 arrays instead of
        # starting a new renormalizable RGBeta calculation.
        from validation.matching.fermion.Aminus4ThresholdReference import build_running_context
        from validation.rge.wilson.Aminus4EFT1Couplings import su2_generators as su2
        from types import SimpleNamespace
        names=('g2','g3','gY','lambda12','lambdaH','lambdaH1','lambdaH2',
               'lambdaH2Adj','lambdaS1','lambdaS2','lambdaS2Adj','lambdaT3',
               'mS1Sq','mS2Sq','yd','ye','yu')
        manifest={'model':'A_-4','coupling_order':{'eft1':list(names)}}
        fake_native=types.ModuleType('validation.rge.background.contracts')
        fake_native.NativeBatch1Trajectory=SimpleNamespace(load=lambda _:SimpleNamespace(manifest=manifest))
        basis=types.ModuleType('validation.rge.wilson.Aminus4EFT1Couplings')
        basis.BETA_NAMES=frozenset(names)
        basis.F_LABELS=tuple('f'+str(i) for i in range(45))
        basis.S_LABELS=tuple('s'+str(i) for i in range(12))
        basis.su2_generators=su2
        def point(mu,values):
            return SimpleNamespace(Y=np.zeros((45,45,12)),
              lambda4=np.zeros((12,12,12,12)),
              couplings={k:float(values[k].real) for k in ('g2','gY','g3')})
        basis.tensor_point=point
        def generators():
            return {k:{'fermion':(np.zeros((45,45)),),
                       'scalar':(np.zeros((12,12)),)} for k in ('SU2','U1','SU3')}
        basis.gauge_generators=generators
        parent=types.ModuleType('validation.rge.wilson.TransportReference')
        parent.Aminus4Trajectory=lambda *args:SimpleNamespace(mu=args[1],
              t=args[0],y=args[2],quartic=args[3],
              fermion_labels=args[4],scalar_labels=args[5],
              couplings=args[6],gauge=args[7])
        with TemporaryDirectory() as d:
            folder=Path(d)
            mu=np.array([1e5,1e4,1e3]);arrays={'eft1__mu_gev':mu}
            for key in names:
                if key in ('yu','ye','yd'):
                    arrays['eft1__'+key]=np.zeros((3,3,3),complex)
                else:
                    arrays['eft1__'+key]=np.array([.5,.6,.7],complex)
            np.savez(folder/'trajectories.npz',**arrays)
            with patch.dict(sys.modules,{
                'validation.rge.background.contracts':fake_native,
                'validation.rge.wilson.Aminus4EFT1Couplings':basis,
                'validation.rge.wilson.TransportReference':parent}):
                tr=build_running_context(folder,1e5,1e3)
            np.testing.assert_array_equal(tr.mu,mu[::-1])
            self.assertEqual(tr.y.shape,(3,45,45,12))
            self.assertEqual(tr.quartic.shape,(3,12,12,12,12))
            self.assertEqual(len(tr.couplings),3)

    def test_full_tree_master_orbits_and_polynomial(self):
        names=tuple(f'L[{p},{i}]' for p in (1,2,3) for i in (1,2))
        fake=types.ModuleType('validation.rge.wilson.Aminus4EFT1Couplings')
        fake.F_LABELS = names + tuple(f'x{k}' for k in range(39))
        fake.FI = {x:i for i,x in enumerate(fake.F_LABELS)}
        fake.su2_generators = su2_generators
        fake.S_LABELS=tuple(f'H[{n},{ri}]' for n in (1,2) for ri in ('R','I')) + (
            'S1[1,R]','S1[1,I]') + tuple(f'S2[{m},{ri}]'
                for m in (1,2,3) for ri in ('R','I'))
        w,_=three_flavour_wbar(first_boundary())
        with patch.dict(sys.modules,{'validation.rge.wilson.Aminus4EFT1Couplings':fake}):
            C=formal_tree_master(w,derive_triplet_map(seed()))
        self.assertEqual(C.shape,(45,45,12,12))
        self.assertTrue(np.allclose(C,C.swapaxes(0,1),atol=1e-26))
        self.assertTrue(np.allclose(C,C.swapaxes(2,3),atol=1e-26))
        self.assertTrue(np.allclose(C[:6,:6,:4,:4],0))
        # The two symmetrizations reproduce the original source polynomial.
        psi=np.array([1+.2j,-2+.4j,.5+2j,3-1j,.4j,2-.7j] + [0]*39)
        phi=np.array([0,0,0,0, 0.5,-0.2, 0.4,0.6, -0.3,0.7, 0.9,-0.8])
        pol=np.einsum('ijab,i,j,a,b->',C,psi,psi,phi,phi,optimize=True)
        zS1=(phi[4]-1j*phi[5])/math.sqrt(2)
        zs2=(phi[np.array([6,8,10])]+1j*phi[np.array([7,9,11])])/math.sqrt(2)
        cg=spherical_cg()
        expected=0j
        for p in range(3):
            for q in range(3):
                for i in range(2):
                    for j in range(2):
                        for k in range(3):
                            expected+=(w[p,q]*derive_triplet_map(seed()).spherical_cg_scale *
                                cg[i,j,k]*psi[2*p+i]*psi[2*q+j]*zS1*zs2[k])
        self.assertAlmostEqual(abs(pol-expected),0,places=23)

# T3 a4 fourdoublet invariance

"""Offline SU(2) invariance contract tests for the traced bad Matchete CG."""
from pathlib import Path
import sys
import tempfile
import unittest
from fractions import Fraction

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from validation.lagrangian.cg_diagnostics import parse_four_bar_tensor, audit_tensor, audit_trace_file, run

SPARSE=(
  'HoldCompleteForm[DefineCG[cg1, '
  '{Bar[SU2L[fund]], Bar[SU2L[fund]], Bar[SU2L[fund]], '
  'Bar[SU2L[fund]]}, SparseArray[Automatic, {2, 2, 2, 2}, 0, '
  '{1, {{0, 3, 6}, {{1, 1, 1}, {2, 1, 2}, {2, 2, 1}, '
  '{1, 1, 2}, {1, 2, 1}, {2, 2, 2}}}, '
  '{2/Sqrt[3], 1/Sqrt[3], 1/Sqrt[3], 1/Sqrt[3], '
  '1/Sqrt[3], 2/Sqrt[3]}}]]]'
)

class TestFourBarInvariance(unittest.TestCase):
    def test_trace_compressed_matchete_format(self):
        a=parse_four_bar_tensor(SPARSE)
        self.assertEqual(a['name'],'cg1')
        self.assertEqual(len(a['components']),6)
        self.assertEqual(a['components'][(1,1,1,1)],Fraction(2))
        self.assertEqual(a['components'][(2,2,2,2)],Fraction(2))

    def test_maximal_torus_is_not_invariant(self):
        a=audit_tensor(parse_four_bar_tensor(SPARSE))
        self.assertFalse(a['maximal_torus_invariant'])
        self.assertEqual(a['maximal_torus_weight_violations'],['1111','2222'])

    def test_exact_singlet_projection(self):
        a=audit_tensor(parse_four_bar_tensor(SPARSE))
        self.assertEqual(a['singlet_projection_norm_fraction_exact'],'1/9')
        self.assertEqual(a['squared_tensor_norm_exact'],'4')
        self.assertEqual(a['squared_singlet_projection_norm_exact'],'4/9')
        self.assertEqual(a['squared_non_singlet_norm_exact'],'32/9')

    def test_reject_unknown_coefficient(self):
        with self.assertRaisesRegex(ValueError,'Unsupported coefficient'):
            parse_four_bar_tensor(SPARSE.replace('2/Sqrt[3]','Sqrt[2]'))

    def test_reject_changed_representation(self):
        with self.assertRaisesRegex(ValueError,'Four Bar'):
            parse_four_bar_tensor(SPARSE.replace('Bar[SU2L[fund]]','SU2L[fund]',1))

    def test_two_independent_trace_files(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)
            for name in ('A_one_loop_DefineCG_calls_DIAGNOSTIC.txt',
                         'A_two_heavy_DefineCG_calls_DIAGNOSTIC.txt'):
                (p/name).write_text('# Matchete traced\n1\t'+SPARSE+'\n',encoding='utf-8')
            dst=p/'audit.json'
            result=run(p,dst)
            self.assertTrue(dst.is_file())
            self.assertEqual(result['trace_tensor_count_checked'],2)
            self.assertTrue(result['non_invariant_composite_cg_confirmed'])
            self.assertEqual(result['unparsed_calls'],0)
            self.assertFalse(result['physical_C5_certified'])

    def test_probe_source_does_not_override_matchete(self):
        src=(ROOT/'validation/lagrangian/RunT3A4FourDoubletCGIsolatedProbe.wl').read_text(encoding='utf-8')
        self.assertIn('InvariantTensors[SU[2],t3AlgebraReps]',src)
        self.assertIn('DefineCG[T3A4BadFourBarProbeCG',src)
        self.assertIn('DefineCG[T3A4GoodFourBarProbeCG',src)
        self.assertNotIn('Unprotect[',src)
        self.assertNotIn('UpValues[DefineCG]',src)
        self.assertNotIn('Match[',src)

# T3 scalar running source bridge

import unittest
from types import SimpleNamespace
import numpy as np
from validation.rge.background.ScalarTensorReference import source_quadratic_tensor, mass_affine, build_from_cached_context, compare_masses

class WorkerBSourceTests(unittest.TestCase):
    def test_a4_mass_blocks(self):
        m=source_quadratic_tensor('A_-4',{'mS1Sq':4.,'mS2Sq':9.})
        self.assertTrue(np.allclose(np.diag(m)[4:],[4.,4.]+[9.]*6))
    def test_d2_complex_bilinear(self):
        st={'mS1Sq':25.,'mS2Sq':16.,'muT3GeneralS2Sq':{'real':3.,'imag':4.}}
        m=source_quadratic_tensor('D_-2',st)
        np.testing.assert_allclose(m[10:,10:],[[10.,-8.],[-8.,22.]])
        np.testing.assert_allclose(np.linalg.eigvalsh(m[10:,10:]),[6.,26.])
    def test_d2_missing_mu_fails(self):
        with self.assertRaises(ValueError):source_quadratic_tensor('D_-2',{'mS1Sq':1,'mS2Sq':2})
    def test_affine_mass_at_changed_scale(self):
        ref={'mS1Sq':25.,'mS2Sq':16.,'muT3GeneralS2Sq':{'real':3.,'imag':4.}}
        nxt={'mS1Sq':17.,'mS2Sq':12.,'muT3GeneralS2Sq':{'real':-2.,'imag':1.}}
        np.testing.assert_allclose(mass_affine('D_-2',ref).evaluate(nxt),source_quadratic_tensor('D_-2',nxt))
    def test_context_bridge_requires_hhss(self):
        ref={'mS1Sq':25.,'mS2Sq':16.,'q':0.2}
        ctx=SimpleNamespace(model='A_-4',reference=ref,reference_tensor=np.zeros((12,)*4),
                            columns=np.zeros((1,)+(12,)*4),directions=(('q','real'),))
        with self.assertRaises(ValueError): build_from_cached_context('A_-4',1e3,ref,ctx,hhss_source=None)
        bg=build_from_cached_context('A_-4',1e3,ref,ctx,hhss_source=np.zeros((4,4,8,8)))
        np.testing.assert_allclose(bg.eigenvalues_gev2,[16.]*6+[25.]*2)
    def test_comparison(self):
        m=np.diag([0]*4+[4]*2+[9]*6)
        self.assertEqual(compare_masses(m,[9]*6+[4]*2)['maximum_absolute_difference_gev2'],0.)
