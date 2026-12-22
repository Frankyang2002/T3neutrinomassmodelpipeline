"""Portable regression checks for the compact RGE source ownership."""
from pathlib import Path
import json
import hashlib
import unittest
import tempfile

import sympy as sp
from RGE.general.FieldBasis import ScalarBasis, FermionBasis, WeylFermion
from RGE.general.GaugeGenerators import build_gauge_sectors
from RGE.running import IntermediateEFTRunning
from RGE.running.intermediate.tensors import WilsonTensorAdapter, QuarticTensorAdapter
from Numerical.sources.MasterBoundary import Context, load_boundary
from validation.rge import FixedOrderWilsonReference, OneGenerationWeinbergBenchmark
from RGE.general.GenerateGeneralT3RGBetaBasis import (
    quartic_declaration_source, audit_candidate_gauge_structures, REGISTRY_RELATIVE,
    REGISTRATION_RELATIVE,
)
from tests.test_rge_final_layout import wolfram_delimiters

ROOT = Path(__file__).resolve().parents[1]

from tests.test_workflow_layout import assert_current_destination



class CompactRGETests(unittest.TestCase):
    def test_move_ledger_and_no_generated_native_extensions(self):
        moves=json.loads((ROOT/'docs/RGE_COMPACT_MOVES.json').read_text())
        for old, news in moves.items():
            self.assertFalse((ROOT/old).exists(), old)
            for new in news if isinstance(news,list) else [news]:
                assert_current_destination(new)
        self.assertFalse(list((ROOT/'RGE/general/generated').glob('*.wl')))
        self.assertFalse((ROOT/'RGE/running/backends').exists())

    def test_registry_declaration_fingerprints_and_hash_provenance(self):
        parity=json.loads((ROOT/'docs/RGE_QUARTIC_DECLARATION_PARITY.json').read_text())
        registry=json.loads((ROOT/REGISTRY_RELATIVE).read_text())
        self.assertEqual(set(registry['models']),set(parity))
        for model in parity:
            path, text, hashes = quartic_declaration_source(ROOT,model)
            self.assertEqual(path,ROOT/REGISTRY_RELATIVE)
            self.assertEqual(hashlib.sha256(text.encode()).hexdigest(),parity[model])
            self.assertEqual(set(hashes),{REGISTRY_RELATIVE.as_posix(),REGISTRATION_RELATIVE.as_posix()})
        self.assertEqual(audit_candidate_gauge_structures(registry)['candidate_quartics_checked'],38)
        with tempfile.TemporaryDirectory() as tmp:
            temp=Path(tmp)
            old=temp/'RGE/general/generated/A_-4_extra_quartics.wl'
            old.parent.mkdir(parents=True)
            old.write_text('historical fixture')
            with self.assertRaises(FileNotFoundError):
                quartic_declaration_source(temp,'A_-4')
            self.assertEqual(quartic_declaration_source(temp,'A_-4',allow_legacy_archive=True)[1],
                             'historical fixture')

    def test_basis_and_tensor_ownership(self):
        scalar = ScalarBasis.t3(1,0,3,1)
        fermion = FermionBasis((WeylFermion('L',2,sp.Rational(-1,2),3),))
        self.assertEqual(scalar.total_real_scalar_dimension,12)
        self.assertEqual(fermion.dimension,6)
        sectors=build_gauge_sectors(scalar,fermion)
        self.assertEqual(len(sectors),2)
        self.assertEqual(sectors[0].scalar_generators[0].shape,(12,12))
        self.assertEqual(sectors[0].fermion_generators[0].shape,(6,6))
        self.assertEqual(WilsonTensorAdapter.SparseWilsonTensor.__module__,
                         'RGE.running.intermediate.tensors.WilsonTensorAdapter')
        self.assertEqual(QuarticTensorAdapter.SparseQuarticTensor.__module__,
                         'RGE.running.intermediate.tensors.QuarticTensorAdapter')
        self.assertIs(WilsonTensorAdapter.build_scalar_only_wilson_tensor,WilsonTensorAdapter.build_eft1_wilson_tensor)
        self.assertIs(QuarticTensorAdapter.build_scalar_only_quartic_tensor,QuarticTensorAdapter.build_eft1_quartic_tensor)

    def test_reference_and_production_input_ownership(self):
        self.assertIs(FixedOrderWilsonReference.Context,Context)
        self.assertIs(FixedOrderWilsonReference.load_boundary,load_boundary)
        self.assertEqual(OneGenerationWeinbergBenchmark.run_one_generation_weinberg_benchmark.__module__,
                         'validation.rge.OneGenerationWeinbergBenchmark')
        self.assertEqual(IntermediateEFTRunning.run.__module__,'RGE.running.IntermediateEFTRunning')
        self.assertEqual(IntermediateEFTRunning.run_intermediate_eft_interval.__module__,
                         'RGE.running.IntermediateEFTRunning')

    def test_wolfram_registration_calls_and_export_delimiters(self):
        for p in (ROOT/'RGE').rglob('*.wl'):
            wolfram_delimiters(p.read_text(encoding='utf-8'))
        for folder in ('scripts','validation/rge'):
            for p in (ROOT/folder).rglob('*.wl'):
                txt=p.read_text(encoding='utf-8-sig')
                if 'T3RGBetaRegisterGeneralQuartics[' in txt:
                    self.assertIn('GeneralQuartics.wl',txt)
                    self.assertNotIn('_extra_quartics.wl',txt)
                    wolfram_delimiters(txt)


if __name__=='__main__':
    unittest.main()
