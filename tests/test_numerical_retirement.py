"""Tests of consolidated matching interfaces and retired source ownership.

All fixtures here are synthetic algebra checks, not physical matching evidence.
"""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np

from Numerical.matching.FermionMatching import (
    assemble_fermion_boundary, UncertifiedMatchingError,
    embed_formal_source, SourceBridgeError,
)
from common.T3Model import ALL_MODELS
from examples.NumericalDemo import make_fixture
from Numerical.Pipeline import run_case
from Numerical.sources.OperatorBasis import scalar_basis


class NumericalRetirementTests(unittest.TestCase):
    def test_f_boundary_requires_finite_source(self):
        tree = np.ones((3,3,2,2,8,8), complex)*1e-14
        finite = .03j*tree
        incomplete = assemble_fermion_boundary('B_-1', tree)
        self.assertFalse(incomplete.complete_one_loop)
        with self.assertRaises(UncertifiedMatchingError):
            _ = incomplete.total
        with self.assertRaises(UncertifiedMatchingError):
            assemble_fermion_boundary('B_-1', tree, finite_one_loop=finite)
        provenance = dict(
            status='FiniteRenormalisedUVMinusEFT1',
            all_heavy_fermions_integrated_together=True,
            both_scalar_multiplets_retained=True,
            eft1_soft_subtraction_complete=True,
            counterterms_included=True,
            operator_normalization_verified=True,
            restricted_y1_y2_only=True,
            conjugate_scalar_yukawas_absent=True,
            source_sha256='a'*64,
        )
        with self.assertRaises(UncertifiedMatchingError):
            assemble_fermion_boundary('B_-1', tree, finite_one_loop=finite,
                provenance={**provenance,'source_type':'raw_matchete_laurent'})
        result=assemble_fermion_boundary('B_-1',tree,finite_one_loop=finite,
                                          provenance=provenance)
        np.testing.assert_array_equal(result.total, tree+finite)
        self.assertFalse(result.tree.flags.writeable)

    def test_formal_embedding_all16_is_not_a_certificate(self):
        fermions=[f'L[{g},{i}]' for g in (1,2,3) for i in (1,2)]
        for model in ALL_MODELS:
            n=scalar_basis(model).total_dimension-4
            scalar=['H[1,R]','H[1,I]','H[2,R]','H[2,I]']+[f'heavy[{i}]' for i in range(n)]
            raw=np.ones((3,3,2,2,n,n),complex)*(2e-14+1e-14j)
            embedded,meta=embed_formal_source(raw,model=model,fermion_labels=fermions,
                scalar_labels=scalar,heavy_source_from_target=np.eye(n),spinor_signed_factor=-2.)
            np.testing.assert_array_equal(embedded[:,:,4:,4:],-2*raw.transpose(0,2,1,3,4,5).reshape(6,6,n,n))
            self.assertFalse(meta['claimed_physical_master_boundary'])
            with self.assertRaises(SourceBridgeError):
                embed_formal_source(raw,model=model,fermion_labels=fermions,
                    scalar_labels=scalar,heavy_source_from_target=2*np.eye(n),spinor_signed_factor=-2.)

    def test_two_threshold_endpoint_contract(self):
        # Both scalar multiplets removed in one scalar-threshold call,
        # and the inherited EFT1 coefficient added only once.
        with TemporaryDirectory() as d:
            root=Path(d)
            for model in ALL_MODELS:
                w,b=make_fixture(model,root/model)
                for mode in ('strict_one_loop','rge_improved'):
                    out=root/model/mode
                    rep=run_case(wilson_manifest=w,background_manifest=b,output_dir=out,
                                 mode=mode,match_only=True)
                    self.assertTrue(rep['single_scalar_threshold'])
                    self.assertEqual(rep['scalar_eigenstates_integrated_out'],
                                     scalar_basis(model).total_dimension-4)
                    self.assertFalse(rep['rge_bookkeeping']['old_LLSS_to_C5_direct_leading_log_added_again'])
                    with np.load(out/'C5_smeft_at_MS.npz') as z:
                        np.testing.assert_allclose(z['C5_SMEFT_MS'],
                            z['C5_EFT1_MS']+z['C5_scalar_bubble_MS']+z['C5_independent_finite_MS'],
                            rtol=1e-13,atol=1e-28)

    def test_retirement_ledger(self):
        root=Path(__file__).resolve().parents[1]
        data=json.loads((root/'docs/NUMERICAL_RETIREMENTS.json').read_text())
        final=json.loads((root/'docs/NUMERICAL_FINAL_MOVES.json').read_text())
        for old,record in data.items():
            self.assertFalse((root/old).exists(),old)
            if record['replacement']:
                replacement=final.get(record['replacement'],record)['replacement']
                if replacement:
                    from tests.test_workflow_layout import assert_current_destination
                    assert_current_destination(replacement)
        from tests.test_workflow_layout import assert_current_destination
        self.assertIsNone(assert_current_destination('studies/analysis/benchmarks/RunT3FullStackOvernight.py'))


if __name__=='__main__':
    unittest.main()
