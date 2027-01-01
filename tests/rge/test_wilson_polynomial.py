"""Wilson polynomial regression checks."""
from __future__ import annotations

# T3 general wilson polynomial batch

"""All-family polynomial bridge regressions; no live Wolfram needed."""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from Numerical.interfaces.OperatorBasis import scalar_basis
from Numerical.running.Wilson import MODELS, tag, digest
from validation.rge.mixed_wilson_tensors import canonical_key
from validation.rge.mixed_wilson_tensors import distinct_orbit
from validation.rge.mixed_wilson_tensors import canonical_polynomial
from validation.rge.mixed_wilson_tensors import polynomial_identity
from validation.rge.mixed_wilson_tensors import source_term_alignment
from validation.rge.mixed_wilson_tensors import ordered_aligned_components
from validation.rge.mixed_wilson_tensors import build_polynomial_bridge
from validation.rge.mixed_wilson_tensors import master_weinberg_polynomial_check
from validation.rge.wilson.TransportReference import runt3_general_wilson_polynomial_batch_main as main


def mat(where: dict[tuple[int,int], complex]):
    z = np.zeros((3,3),complex)
    for (p,q), val in where.items():
        z[p-1,q-1] = val
    return {'real':z.real.tolist(), 'imag':z.imag.tolist()}


def fixture(model: str, *, reversed_flavour: bool=True,
            source_indices: tuple[int,...]=(2,), values: tuple[complex,...]=(1+2j,)):
    b = scalar_basis(model)
    names = [n for n in b.dimensions if n != 'H']
    assert len(names)>=2
    a, s = b.offsets[names[0]], b.offsets[names[1]]
    ops, terms = [], []
    for idx, val in zip(source_indices, values):
        field_order=(('d$$2','d$$2'),('d$$1','d$$1')) if reversed_flavour else (
            ('d$$1','d$$1'),('d$$2','d$$2'))
        tpl='NCM['+' , '.join(
            f'Field[l, Fermion, {{Index[{u}, SU2L[fund]], Index[{f}, Flavor]}}, {{}}]'
            for u,f in field_order)+',GammaCC]'
        terms.append({'source_index':idx,
                      'chirality':'PL',
                      'flavour_matrix_axes_external_indices':['d$$1','d$$2'],
                      'factors':[{'external_index':'d$$1'},{'external_index':'d$$2'}],
                      'operator_template_unit_flavor_inputform':tpl})
        ops.append({'source_index':idx,
                    'basis_scalar_fields':dict(b.dimensions),
                    'real_scalar_dimension_including_higgs':b.total_dimension,
                    'flavour_matrix_axes_external_indices':['d$$1','d$$2'],
                    'ordered_not_canonical_symmetrized':True,
                    'component_count':1,
                    'components':[{'lepton_su2':[1,2], 'scalar_real':[a,s],
                                   'ordered_flavour_coefficient_gev_inv':mat({(1,2):val})}]})
    payload={
        'format':'t3-mixed-native-matchete-ordered-tensor-v1' if model in ('B_-1','C_-1')
                   else 't3-ordered-source-flavour-and-real-scalar-tensor-v1',
        'status':'OrderedNumericalRealComponentTensorFromMatchete',
        'model':model,'scalar_basis_explicit':True,
        'matchete_cg_contractions_retained':True,
        'external_three_family_flavour_order_not_symmetrized':True,
        'canonical_C_ijab_normalization_certified':False,
        'mu_F_gev':1e5,'tree_operator_count_PL':len(ops),
        'total_ordered_real_component_count':len(ops),
        'operators':ops,
    }
    if model in ('B_-1','C_-1'):
        source={'format':'t3-mixed-factorised-LLSS-source-v1',
                'mu_F_gev':1e5,
                'source_status_sha256':'a'*64,
                'source_mass_basis_sha256':'b'*64,
                'llss_sha256':'c'*64,
                'status':'NumericalOrderedSourceFlavourCGExported',
                'model':model,'operator_terms':terms+[
                    {**t, 'source_index':t['source_index']+100, 'chirality':'PR'}
                    for t in terms]}
        payload.update({'source_status_sha256':'a'*64,
                        'source_mass_basis_sha256':'b'*64,
                        'source_native_fresh_llss_sha256':'c'*64})
    else:
        source={'format':'t3-source-exact-F-tree-flavour-operator-handoff-v1',
                'mu_F_gev':1e5,
                'status':'SourceFactoredOrderedFlavourMatricesAtF_NotCanonicalWilsonTensor',
                'model':model,'operator_terms':terms}
    return payload, source


class PolynomialTests(unittest.TestCase):
    def test_fully_general_complex_monomials(self):
        source={(1,1,2,2,5,7):1+2j, (2,2,1,1,7,5):3-4j,
                (1,3,1,3,6,6):2j, (2,1,2,1,8,9):-5}
        independent, _=canonical_polynomial(source)
        report=polynomial_identity(source,independent)
        self.assertTrue(report['preserved_to_numerical_precision'])
        self.assertEqual(len(distinct_orbit((1,3,1,3,6,6))),1)
        self.assertEqual(len(distinct_orbit((1,1,2,2,5,7))),4)
        self.assertEqual(independent[(1,1,2,2,5,7)], (4-2j)/4)

    def test_all_16_scalar_bases(self):
        for model in MODELS:
            with self.subTest(model=model):
                payload, source=fixture(model)
                result=build_polynomial_bridge(model,payload,source)
                self.assertEqual(result['status'],'PolynomialRepresentativeVerified_NotSpinorNormalisation')
                self.assertTrue(result['polynomial_identity']['preserved_to_numerical_precision'])
                self.assertEqual(result['flavour_permutation_histogram']['[1,0]'],1)
                self.assertFalse(result['overall_matchete_spinor_normalization_certified'])

    def test_mixed_field_order_and_flavour_no_swap(self):
        for model in ('B_-1','C_-1'):
            payload,source=fixture(model,reversed_flavour=False)
            result=build_polynomial_bridge(model,payload,source)
            self.assertEqual(result['flavour_permutation_histogram']['[0,1]'],1)
            row=result['independent_symmetric_coordinates'][0]
            self.assertEqual(row['coordinate'][1],1)
            self.assertEqual(row['coordinate'][3],2)

    def test_flavour_swap_offdiagonal(self):
        payload,source=fixture('A_-4')
        aligned, perms,_=ordered_aligned_components('A_-4',payload,source)
        a,b=[scalar_basis('A_-4').offsets[n] for n in ('NewScalar1','NewScalar2')]
        self.assertEqual(aligned[(1,2,2,1,a,b)],1+2j)
        self.assertNotIn((1,1,2,2,a,b),aligned)
        self.assertEqual(perms[0]['flavour_axis_permutation_for_lepton_order'],[1,0])

    def test_different_source_terms_permuted_before_sum(self):
        payload,source=fixture('A_-4',source_indices=(2,3),values=(1+0j,2+0j))
        # For term 3, first lepton field follows axis 0 rather than axis 1.
        source['operator_terms'][1]['operator_template_unit_flavor_inputform'] = (
            'NCM[Field[l, Fermion, {Index[d$$1, SU2L[fund]], Index[d$$1, Flavor]}, {}],'
            'Field[l, Fermion, {Index[d$$2, SU2L[fund]], Index[d$$2, Flavor]}, {}],GammaCC]'
        )
        aligned,perms,_=ordered_aligned_components('A_-4',payload,source)
        a,b=[scalar_basis('A_-4').offsets[n] for n in ('NewScalar1','NewScalar2')]
        self.assertEqual(aligned[(1,2,2,1,a,b)],1)
        self.assertEqual(aligned[(1,1,2,2,a,b)],2)
        self.assertEqual([x['flavour_axis_permutation_for_lepton_order'] for x in perms],
                         [[1,0],[0,1]])

    def test_wrong_flavour_axis_fail_closed(self):
        payload,source=fixture('A_-4')
        source['operator_terms'][0]['factors'][0]['external_index']='wrong'
        with self.assertRaisesRegex(ValueError,'Yukawa'):
            build_polynomial_bridge('A_-4',payload,source)

    def test_undistinguished_field_fail_closed(self):
        payload,source=fixture('A_-4')
        source['operator_terms'][0]['operator_template_unit_flavor_inputform'] = (
            'Field[l, Fermion, {Index[d$$1, SU2L[fund]], Index[d$$1, Flavor]}, {}]*GammaCC'
        )
        with self.assertRaisesRegex(ValueError,'exactly two'):
            build_polynomial_bridge('A_-4',payload,source)

    def test_mixed_stale_matchete_provenance_rejected(self):
        payload, source = fixture('B_-1', reversed_flavour=False)
        source['llss_sha256'] = '0' * 64
        with self.assertRaisesRegex(ValueError,'provenance'):
            build_polynomial_bridge('B_-1',payload,source)

    def test_original_scale_mismatch_rejected(self):
        payload, source = fixture('D_+0')
        source['mu_F_gev'] = 1e4
        with self.assertRaisesRegex(ValueError,'threshold scales'):
            build_polynomial_bridge('D_+0',payload,source)

    def test_mixed_missing_pr_fails_closed(self):
        payload,source=fixture('C_-1',reversed_flavour=False)
        source['operator_terms']=source['operator_terms'][:1]
        with self.assertRaisesRegex(ValueError,'PL/PR'):
            build_polynomial_bridge('C_-1',payload,source)

    def test_repeated_index_same_scalar_orbit_size(self):
        self.assertEqual(len(distinct_orbit((1,1,1,1,5,5))),1)
        self.assertEqual(len(distinct_orbit((1,1,1,1,5,6))),2)
        self.assertEqual(len(distinct_orbit((1,1,1,2,5,5))),2)

    def test_master_reconstruction_if_available(self):
        try:
            result=master_weinberg_polynomial_check()
        except ImportError:
            self.skipTest('Full RGE master package not mounted in isolated test environment')
        self.assertEqual(result['master_weinberg_polynomial_residual'],'0')


class RunnerTests(unittest.TestCase):
    def test_full_16_model_fixture_batch(self):
        with tempfile.TemporaryDirectory() as t:
            base=Path(t)
            root=base/'v3'; out=base/'batch'; root.mkdir()
            rows=[]
            for model in MODELS:
                payload, source=fixture(model, reversed_flavour=(model not in ('B_-1','C_-1')))
                folder=root/tag(model); folder.mkdir()
                sfile=folder/('source_flavour.json' if model in ('B_-1','C_-1') else 'original.json')
                sfile.write_text(json.dumps(source),encoding='utf-8')
                if model not in ('B_-1','C_-1'):
                    payload['source_boundary']=str(sfile)
                    payload['source_boundary_sha256']=digest(sfile)
                pfile=folder/'ordered_tensor.json'
                pfile.write_text(json.dumps(payload),encoding='utf-8')
                rows.append({'model':model,'status':payload['status'],
                             'tree_operator_count_PL':1,'real_component_count':1,
                             'tensor_sha256':digest(pfile)})
            (root/'summary.json').write_text(json.dumps({
                'format':'t3-ordered-source-flavour-and-real-scalar-tensor-v1',
                'ordered_real_tensor_count':16,'blocked_count':0,'results':rows}),encoding='utf-8')
            self.assertEqual(main(['--all','--skip-master-check',
                                   '--boundary-root',str(root),'--output-root',str(out)]),0)
            report=json.loads((out/'summary.json').read_text())
            self.assertEqual(report['models_verified'],16)
            self.assertEqual(report['models_blocked'],0)
            self.assertFalse(report['matchete_to_master_spinor_normalization_certified'])
            self.assertFalse(report['physical_eft1_wilson_rge_computed'])
            a=json.loads((out/'A_m4'/'polynomial_bridge.json').read_text())
            self.assertEqual(a['lepton_flavour_alignments'][0]
                             ['flavour_axis_permutation_for_lepton_order'],[1,0])
            b=json.loads((out/'B_m1'/'polynomial_bridge.json').read_text())
            self.assertEqual(b['lepton_flavour_alignments'][0]
                             ['flavour_axis_permutation_for_lepton_order'],[0,1])

# Full su2 source response

"""Formal SU(2) tensor and diagnostic-only quartic bridge regression tests."""

from copy import deepcopy
from itertools import permutations
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from validation.rge.wilson.SourceResponse import QUARTIC_FORMAT, SourceKernelError, _pair_blocks, _contract_pair, project_weinberg, read_diagnostic_quartic, read_source_blocks, fullsu2_source_response_run_diagnostic as run_diagnostic, weinberg_template
from validation.rge.wilson.SourceResponse import SOURCE_FORMAT, _orbit, _parse_coordinates
from validation.rge.wilson.MasterBoundary import Context
from validation.rge.wilson.FixedOrderWilsonReference import calculate_master_beta
from validation.rge.wilson import SourceResponse as RunFullSU2SourceResponse


def row(i,p,j,q,a,b,z):
    k=(i,p,j,q,a,b)
    assert k==min(_orbit(k))
    return {'coordinate':list(k),'orbit_size':len(_orbit(k)),
            'coefficient_real':z.real,'coefficient_imag':z.imag}


def boundary():
    r=row(1,1,2,2,5,6,3e-11+2e-11j)
    return {'format':SOURCE_FORMAT, 'model':'A_-4',
            'status':'NumericalLLSSBySourceVerified_SpinorNormalizationOpen',
            'mu_F_gev':100000.0,'units':'GeV^-1',
            'index_base':1,
            'index_order':['lepton_su2_i','lepton_flavour_p','lepton_su2_j',
                           'lepton_flavour_q','real_scalar_a','real_scalar_b'],
            'real_scalar_dimension':6,
            'scalar_field_offsets_one_based':{'X':5},
            'scalar_field_complex_dimensions':{'X':1},
            'spinor_normalization':{'certified':False,
                'gamma_cc_to_master_weyl_factor':None,
                'gamma_cc_to_master_weyl_sign':None,
                'do_not_use_as_physical_master_wilson_boundary':True},
            'completeness':{'F_tree_LLSS_included':True,
                'distinct_PL_sources_retained':True,
                'PR_Hermitian_conjugate_not_double_counted':True,
                'complete_physical_leading_one_loop_neutrino_mass_certified':False},
            'sources':[{'matchete_source_index':37,'native_chirality':'PL',
                        'zero_at_this_benchmark':False,
                        'independent_symmetric_coordinates':[r]}],
            'summed_independent_symmetric_coordinates':[deepcopy(r)]}


def quartic():
    return {'format':QUARTIC_FORMAT,'model':'A_-4','authority':'diagnostic_only',
            'mu_F_gev':100000.0,'source_boundary_sha256':'fixture-sha',
            'coverage':'partial_diagnostic',
            'quartic_components':[{'indices':[3,3,5,6],'value':0.375}]}


def decode(raw):
    return np.asarray(raw['real'])+1j*np.asarray(raw['imag'])


class SU2TemplateTests(unittest.TestCase):
    def test_normalization_with_half_c5_and_complex_higgs(self):
        t=weinberg_template()
        self.assertEqual(t.shape,(2,2,4,4))
        self.assertAlmostEqual(t[0,0,2,2].real, .25)
        self.assertAlmostEqual(t[0,0,2,3].imag, .25)
        self.assertAlmostEqual(t[0,0,3,3].real,-.25)
        self.assertAlmostEqual(t[1,1,0,0].real,.25)
        self.assertAlmostEqual(t[0,1,2,0].real,-.125)
        self.assertAlmostEqual(t[0,1,0,2].real,-.125)
        self.assertTrue(np.allclose(t,t.transpose(1,0,2,3)))
        self.assertTrue(np.allclose(t,t.transpose(0,1,3,2)))

    def test_full_weinberg_projection_and_pivot_agree_for_exact_tensor(self):
        m=np.array([[2+1j,0.1+2j,-1+0.2j],
                    [0.1+2j,3-2j,2.5+2j],
                    [-1+0.2j,2.5+2j,4-4j]])*1e-12
        beta=np.einsum('pq,ijAB->pqijAB',m,weinberg_template())
        d=project_weinberg(beta)
        self.assertTrue(d['SU2_Ward_tensor_algebra_pass'])
        self.assertTrue(d['C5_flavour_symmetric'])
        np.testing.assert_allclose(decode(d['projected_C5_beta_16pi2_per_NGamma']),m,rtol=1e-12,atol=1e-28)
        np.testing.assert_allclose(decode(d['neutrino_H0R_pivot_beta_16pi2_per_NGamma']),m,rtol=1e-12,atol=1e-28)

    def test_only_neutrino_pivot_can_miss_su2_noninvariance(self):
        m=np.zeros((3,3,2,2,4,4),complex)
        m[0,0,0,0,2,2]=1e-11
        d=project_weinberg(m)
        self.assertFalse(d['SU2_Ward_tensor_algebra_pass'])
        self.assertGreater(d['pivot_vs_projection_abs'],0)
        self.assertGreater(d['weinberg_residual_relative'],.1)


class FullSourceTests(unittest.TestCase):
    def test_complex_full_lepton_Su2_blocks_and_scalar_pair_symmetry(self):
        blocks,ns=read_source_blocks(boundary())
        self.assertEqual(ns,6)
        self.assertEqual(len(blocks),1)
        z=blocks[0][1][(5,6)]
        self.assertEqual(z.shape,(3,3,2,2))
        self.assertAlmostEqual(z[0,1,0,1].real,3e-11)
        self.assertAlmostEqual(z[1,0,1,0].imag,2e-11)
        self.assertEqual(z[0,1,1,0],0)

    def test_diagnostic_wo_quartic_is_factorised_not_beta(self):
        out=run_diagnostic(boundary(),source_sha256='fixture-sha')
        self.assertEqual(out['status'],'SourceFactorisedFullSU2_NoQuartic')
        self.assertNotIn('total',out)
        self.assertIsNone(out['N_GammaCC_to_Weyl'])
        self.assertFalse(out['physical_C5_computed'])
        raw=out['source_resolved_blocks'][0]['scalar_pairs'][0]
        self.assertEqual(raw['heavy_pair_one_based'],[5,6])
        self.assertEqual(raw['ordered_pair_multiplicity'],2)
        self.assertEqual(decode(raw['LLSS_C_pqij_per_NGamma_GeV_inv'])[0,1,0,1],3e-11+2e-11j)

    def test_quartic_matches_exact_master_RGE_component(self):
        b=boundary()
        src=_parse_coordinates(b['sources'][0]['independent_symmetric_coordinates'],6,'fixture')
        c=np.zeros((6,6,6,6),complex)
        for (i,p,j,q,a,s),z in src.items():
            c[2*(p-1)+(i-1),2*(q-1)+(j-1),a-1,s-1]=z
        lam=np.zeros((6,6,6,6),float)
        for k in set(permutations((2,2,4,5))):
            lam[k]=0.375
        ctx=Context('A_-4',6,6,((0,1),(2,3),(4,5)),(0,1,2,3),
                    100000.,25000.,np.zeros((6,6,6),complex),lam,(),
                    (('tree',c),),'synthetic',{})
        expected=calculate_master_beta(ctx,c)['scalar_pair']
        out=run_diagnostic(b,source_sha256='fixture-sha',quartic=quartic(),mu_s_gev=25000)
        self.assertFalse(out['physical_C5_computed'])
        self.assertAlmostEqual(out['log_muS_over_muF'],np.log(.25))
        # The new contraction is unprojected, full SU2, and must match beta master.
        blocks,_=read_source_blocks(b)
        lam_hh,_=read_diagnostic_quartic(quartic(),b,'fixture-sha')
        got=_contract_pair(blocks[0][1][(5,6)],lam_hh,5,6)
        for p in range(3):
            for q in range(3):
                for i in range(2):
                    for j in range(2):
                        for A in range(4):
                            for B in range(4):
                                self.assertAlmostEqual(
                                    abs(got[p,q,i,j,A,B]-
                                    expected[2*p+i,2*q+j,A,B]),0,delta=1e-25)
        self.assertFalse(out['total']['SU2_Ward_tensor_algebra_pass'])
        summed=decode(out['per_source'][0]['conditional_full_SU2_Weinberg']['projected_C5_beta_16pi2_per_NGamma'])
        np.testing.assert_allclose(summed,decode(out['total']['projected_C5_beta_16pi2_per_NGamma']),atol=1e-26)
        self.assertEqual(len(out['per_source'][0]['quartic_contributions'][0]['pair_contributions']),1)

    def test_independent_quartic_sources_same_component_add_without_overwrite(self):
        q=quartic()
        q.pop('quartic_components')
        q['quartic_terms']=[
            {'label':'operator_one', 'components':[{'indices':[3,3,5,6],'value':.125}]},
            {'label':'operator_two', 'components':[{'indices':[6,3,5,3],'value':.25}]},
        ]
        out=run_diagnostic(boundary(),source_sha256='fixture-sha',quartic=q)
        self.assertEqual(out['quartic_input']['quartic_channel_count'],2)
        self.assertEqual([x['quartic_label'] for x in out['per_quartic']],
                         ['operator_one','operator_two'])
        sums=[decode(z['conditional_full_SU2_Weinberg']['projected_C5_beta_16pi2_per_NGamma'])
              for z in out['per_quartic']]
        np.testing.assert_allclose(sum(sums),
                                  decode(out['total']['projected_C5_beta_16pi2_per_NGamma']),
                                  rtol=1e-13,atol=1e-27)
        self.assertEqual(len(out['per_source'][0]['quartic_contributions']),2)

    def test_missing_conflicting_wrong_origin_quartic_fail_closed(self):
        b=boundary()
        for action in ('sha','authority','complex','duplicate','wrong_fields'):
            q=quartic()
            if action=='sha':q['source_boundary_sha256']='wrong'
            elif action=='authority':q['authority']='certified'
            elif action=='complex':q['quartic_components'][0]['value']=1j
            elif action=='duplicate':q['quartic_components'].append({'indices':[6,5,3,3],'value':.5})
            elif action=='wrong_fields':q['quartic_components'][0]['indices']=[3,3,4,5]
            with self.subTest(action=action):
                with self.assertRaises(SourceKernelError):
                    run_diagnostic(b,source_sha256='fixture-sha',quartic=q)

    def test_changed_spinor_certification_rejected(self):
        b=boundary()
        b['spinor_normalization']['certified']=True
        with self.assertRaisesRegex(SourceKernelError,'normalization'):
            run_diagnostic(b,source_sha256='fixture-sha')

    def test_source_sum_rechecked_not_just_pivot(self):
        b=boundary()
        b['summed_independent_symmetric_coordinates'][0]['coefficient_real']+=.1
        with self.assertRaisesRegex(SourceKernelError,'sum mismatch'):
            run_diagnostic(b,source_sha256='fixture-sha')

    def test_cli_check_only_and_never_overwrite(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            release=root/'rel'; (release/'A_m4').mkdir(parents=True)
            (release/'A_m4/boundary.json').write_text(json.dumps(boundary()))
            summary={'absolute_spinor_normalization_certified':False,
                     'physical_eft1_workers_must_reject_this_as_certified_input':True,
                     'models':[{'model':'A_-4','status':'NumericalLLSSBySourceVerified_SpinorNormalizationOpen',
                                'PL_sources':1,'path':'A_m4/boundary.json'}]}
            (release/'summary.json').write_text(json.dumps(summary))
            output=root/'output/general_observable/lo_eft1_mixing/test_case'
            old=RunFullSU2SourceResponse.PROJECT
            try:
                RunFullSU2SourceResponse.PROJECT=root
                args=['--release-root',str(release),'--output-root',str(output),'--model','A_-4']
                self.assertEqual(RunFullSU2SourceResponse.run_fullsu2_source_response_main(args+['--check-only']),0)
                self.assertFalse(output.exists())
                self.assertEqual(RunFullSU2SourceResponse.run_fullsu2_source_response_main(args),0)
                self.assertTrue((output/'A_m4/full_su2_response.json').is_file())
                with self.assertRaises(FileExistsError):
                    RunFullSU2SourceResponse.run_fullsu2_source_response_main(args)
            finally:
                RunFullSU2SourceResponse.PROJECT=old
