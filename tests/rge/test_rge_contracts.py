"""Rge contracts regression checks."""
from __future__ import annotations

# Rge final layout

"""Portable regression checks for the final RGE organisation."""
from pathlib import Path
from types import SimpleNamespace
import json
import tempfile
import unittest
from unittest.mock import patch

import sympy as sp

from RGE.running.rgbeta.RGBetaT3Running import run_rgbeta_t3, run_rgbeta_t3_scalar_only
from validation.conventions.group_theory.quartic_basis_algebra import basis_tensor
from validation.conventions.group_theory.quartic_basis_algebra import ordered_weight
from validation.conventions.group_theory.quartic_basis_algebra import tensor_inner
from validation.conventions.group_theory.quartic_basis_algebra import tensor_inner_product
from validation.conventions.group_theory.quartic_basis_algebra import build_cross_tensor
from validation.conventions.group_theory.quartic_basis_algebra import project_onto_direction
from RGE.running.intermediate.tensors.QuarticTensorAdapter import SparseQuarticTensor
from validation.rge.background.GeneralT3ScalarRGState import general_rgbeta_command
from validation.rge.background.RunGeneralT3QuadraticEFT1 import command as quadratic_command
from RGE.running.rgbeta.GenerateQuarticRegistry import generate, MANIFEST, wl_model, quartic_declaration_source
import hashlib
from validation.matching.scalar.VerifySixT3SelfBilinearBatch import validate_source_conventions
from validation.matching.scalar.VerifySixT3SelfBilinearBatch import verify_convention_sources

ROOT = Path(__file__).resolve().parents[2]


RUNNER = ROOT / 'RGE/running/rgbeta/RunBetaFunctions.wl'
GENERATED = ROOT / 'RGE/running/rgbeta'


def wolfram_delimiters(text):
    """Lexical delimiter check only; not a claim of Wolfram evaluation."""
    stack = []
    quote = False
    comments = 0
    i = 0
    while i < len(text):
        pair, c = text[i:i+2], text[i]
        if quote:
            if c == '\\':
                i += 2
                continue
            if c == '"':
                quote = False
        elif pair == '(*':
            comments += 1
            i += 2
            continue
        elif comments:
            if pair == '*)':
                comments -= 1
                i += 2
                continue
        elif c == '"':
            quote = True
        elif pair == '<|':
            stack.append('|>')
            i += 2
            continue
        elif pair == '|>':
            assert stack and stack.pop() == pair, i
            i += 2
            continue
        elif c in '([{':
            stack.append({'(': ')', '[': ']', '{': '}'}[c])
        elif c in ')]}':
            assert stack and stack.pop() == c, i
        i += 1
    assert not stack and not quote and not comments


class FinalRGELayoutTests(unittest.TestCase):

    def test_consolidated_tensor_and_native_evidence_ownership(self):
        from RGE.running.intermediate.tensors import WilsonTensorRGE, SMTensorBasis
        from RGE.running.rgbeta.GenerateQuarticRegistry import REP
        from common.T3Model import T3_CLASSES
        from Lagrangian.matching import Runner
        self.assertFalse((ROOT / "RGE/general").exists())
        self.assertIs(REP, T3_CLASSES)
        self.assertEqual(WilsonTensorRGE.with_collinear_anomalous_dimensions.__module__,
                         WilsonTensorRGE.__name__)
        self.assertEqual(SMTensorBasis.build_sm_yukawa.__module__, SMTensorBasis.__name__)
        evidence = ROOT / "validation/native/rgbeta/ExportRGBetaQuarticEvidence.wl"
        text = evidence.read_text()
        wolfram_delimiters(text)
        self.assertIn("stage22-native-rgbeta-declarations-v1", text)
        self.assertIn("stage22-native-rgbeta-invariants-v1", text)
        self.assertEqual(text.count("Apply[T3RGBetaBuild,meta]"), 1)
        command = Runner._wolfram_command(Path("output"), ["DIMS", "1", "3", "2", "m4"],
            threshold_plan=(("F",), ("S1", "S2")), shared_scalar=False, debug_reports=False)
        self.assertEqual(command[-1], "THRESHOLDS=F;S1,S2")
        self.assertNotIn("RGETENSORS", command)
        self.assertNotIn("ExportRGETensors", Runner.RUN_MODEL_SCRIPT.read_text())

    def test_native_profile_commands(self):
        entries = json.loads((GENERATED/'QuarticRegistry.json').read_text())['models']
        for name, entry in entries.items():
            d1,d2,df = entry['dimensions']
            alpha = entry['alpha']
            token = f'm{-alpha}' if alpha < 0 else str(alpha)
            rep = SimpleNamespace(d_s1=d1,d_s2=d2,d_f=df,alpha=alpha)
            for stage in ('UV', 'EFT1'):
                with self.subTest(model=name, stage=stage):
                    args = [stage, str(d1), str(d2), str(df), token, name, 'out.json']
                    g=general_rgbeta_command('wolframscript', RUNNER, stage,d1,d2,df,alpha,name,Path('out.json'))
                    q=quadratic_command(name,rep,Path('out.json'),stage=stage)
                    self.assertEqual(g, ['wolframscript','-file',str(RUNNER),'GENERAL',*args])
                    self.assertEqual(q, ['wolframscript','-file',str(RUNNER),'QUADRATIC',*args])

    def test_base_dispatch_preserves_shared_and_ordinary_abi(self):
        calls = []
        def mock_run(command, **kwargs):
            calls.append(command)
            Path(command[-1]).write_text(json.dumps({'status':'Success','betas':{'gY':'gY'},'report_betas':{'gY':'gY'}}))
            return SimpleNamespace(returncode=0,stdout='',stderr='')
        with patch('RGE.running.rgbeta.RGBetaT3Running.subprocess.run',side_effect=mock_run):
            for runner,stage in ((run_rgbeta_t3,'UV'),(run_rgbeta_t3_scalar_only,'EFT1')):
                for dims,kw,tail in [((1,3,2,-4),{},['1','3','2','m4']),
                                     ((2,2,1,-1),{'shared_scalar':True},['SHARED','2','1'])]:
                    r=runner(*dims,**kw)
                    self.assertEqual(r.report_betas,{'gY':'gY'})
                    self.assertEqual(calls[-1][1:-1],['-file',str(RUNNER),'BASE',stage,*tail])
                with tempfile.TemporaryDirectory() as tmp:
                    custom = Path(tmp)/'custom.wl'
                    custom.touch()
                    runner(1,3,2,-4,runner_path=custom)
                    self.assertEqual(calls[-1][1:-1],['-file',str(custom),'1','3','2','m4'])

    def test_generated_registry_is_reproducible(self):
        with tempfile.TemporaryDirectory() as tmp:
            target=Path(tmp)
            report=generate(json.loads(MANIFEST.read_text()),target)
            self.assertEqual(len(report['models']),16)
            self.assertEqual(report['totals'],{'matchete_extra_quartics':50,
                'rgbeta_preexisting_structural':12,'rgbeta_new_vertices':38,
                'quadratic_couplings_blocked':8})
            self.assertEqual({p.name for p in target.iterdir()},{'QuarticRegistry.json'})
            self.assertEqual((GENERATED/'QuarticRegistry.json').read_bytes(),(target/'QuarticRegistry.json').read_bytes())
            parity=json.loads((ROOT/'docs/RGE_QUARTIC_DECLARATION_PARITY.json').read_text())
            for model,entry in report['models'].items():
                _,source,hashes=quartic_declaration_source(ROOT,model)
                self.assertEqual(hashlib.sha256(source.encode()).hexdigest(),parity[model])
                self.assertEqual(source,wl_model(entry))
                self.assertEqual(len(hashes),2)

    def test_wolfram_contracts_and_lexical_structure(self):
        for path in (RUNNER, RUNNER.with_name('T3RGBetaRunnerCommon.wl'),
                     ROOT/'validation/rge/RunT3BCFullScalarMassRGBeta.wl',
                     RUNNER.with_name('GeneralQuartics.wl'), ROOT/'validation/native/rgbeta/T3RGETensorExport.wl'):
            wolfram_delimiters(path.read_text())
        text = RUNNER.read_text()
        self.assertIn('BetaTerm[Quartic,1]',text)
        self.assertIn('"SuccessCandidateMassBeta"',text)
        self.assertIn('"physical_mapping_certified"->False',text)
        self.assertIn('T3RGBetaSharedEFT1OneLoopBetas[]',text)
        self.assertTrue(validate_source_conventions()['rgbeta_bilinear_is_plus_in_potential'])
        for model in ('A_+0','A_-2','D_+0','D_-2','E_+0','E_-2'):
            self.assertFalse(verify_convention_sources(model)['triplet_component_basis_mapping_certified'])

    def test_group_factors_have_reference_ownership_and_report_parity(self):
        from dataclasses import asdict
        from common.T3Model import ALL_MODELS, T3_CLASSES, su2_quadratic_casimir_from_dimension
        from validation.conventions.group_theory import PortalQuarticFactors as portal
        from validation.conventions.group_theory import PortalQuarticFactors as audit
        from validation.conventions.group_theory import quartic_basis_algebra as basis
        from Reports import GroupFactorReports
        from Reports.latex import GroupFactorTables
        import contextlib
        import io

        self.assertFalse((ROOT/'RGE/group_factors').exists())
        self.assertIs(GroupFactorReports.portal_quartic_beta_group_factors,
                      portal.portal_quartic_beta_group_factors)
        self.assertIs(GroupFactorTables.portal_quartic_beta_group_factors,
                      portal.portal_quartic_beta_group_factors)
        self.assertIs(audit.MODELS, T3_CLASSES)
        for model in ALL_MODELS:
            d1,d2,dF = T3_CLASSES[model[0]]
            factors = portal.portal_quartic_beta_group_factors(d1,d2,dF,int(model[2:]))
            self.assertEqual(sp.Rational(factors.C2S1), su2_quadratic_casimir_from_dimension(d1))
            self.assertEqual(sp.Rational(factors.C2S2), su2_quadratic_casimir_from_dimension(d2))
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertTrue(audit.check_representation_identities()[1])
            self.assertTrue(audit.check_gauge_scan()[1])

        # Exact B(-1) reference columns and nontrivial synthetic basis change.
        columns = basis.numerical_cross_quartic_tensors()
        keys = set(columns[0]) | set(columns[1])
        mapping = sp.Matrix([[2,3],[-1,4]])
        transformed = [{k: sum(mapping[i,j]*a.get(k,0) for i,a in enumerate(columns))
                        for k in keys} for j in range(2)]
        actual, checked = basis.solve_b_cross_quartic_map(columns, transformed)
        self.assertEqual(actual, mapping)
        self.assertEqual(checked, 24)

    def test_rgbeta_active_content_source_contract(self):
        # The native Wolfram runtime is optional here; this is a source-level
        # regression for the unchanged public dispatch and beta inventory.
        import re
        source = RUNNER.with_name('T3RGBetaModel.wl').read_text()
        wolfram_delimiters(source)
        self.assertEqual(source.count('ResetModel[]'), 1)
        self.assertEqual(source.count('T3RGBetaAddSM[];'), 1)
        for name, flag in [('T3RGBetaBuild', 'True'), ('T3RGBetaBuildEFT1', 'False')]:
            self.assertRegex(source, rf'{name}\[dS1_Integer, dS2_Integer, dF_Integer, alpha_Integer\] :=\s*T3RGBetaBuildOrdinaryActive\[dS1, dS2, dF, alpha, {flag}\];')
        for name, flag in [('T3RGBetaBuildShared', 'True'), ('T3RGBetaBuildSharedEFT1', 'False')]:
            self.assertRegex(source, rf'{name}\[dS_Integer, dF_Integer\] :=\s*T3RGBetaBuildSharedActive\[dS, dF, {flag}\];')
        sm = source.split('T3RGBetaSMOneLoopBetas[] :=',1)[1].split('T3RGBetaOrdinaryActiveBetas[',1)[0]
        ordinary = source.split('T3RGBetaOrdinaryActiveBetas[meta_Association',1)[1].split('T3RGBetaEFT1OneLoopBetas[] :=',1)[0]
        shared = source.split('T3RGBetaSharedActiveBetas[fermionActive_] :=',1)[1]
        def entries(text):
            pairs = re.findall(r'"(\w+)"\s*->\s*Quiet\[BetaTerm\[(\w+), 1\]\]', text)
            self.assertTrue(all(a==b for a,b in pairs))
            return [a for a,b in pairs]
        self.assertEqual(entries(sm), ['gY','g2','g3','yu','yd','ye'])
        self.assertEqual(entries(ordinary), ['y1','y2','MF','mS1Sq','mS2Sq',
            'lambdaH','lambdaS1','lambdaS2','lambdaH1','lambdaH2','lambda12','lambdaT3',
            'lambdaH1Adj','lambdaH2Adj','lambdaS1Adj','lambdaS2Adj','lambda12Adj','lambda12Cross',
            'lambdaHHdagS2S2','lambdaHHdagS1barS1bar','lambdaS1bar2S2bar2','lambdaS1barS2S2bar2',
            'lambdaS1S1bar2S2bar','lambdaHHdagS1barS2barCross','y1Conj','y2Conj'])
        self.assertEqual(entries(shared), ['h','MF','mSSq','lambdaH','lambdaS','lambda3','lambda4','lambda5'])
        self.assertIn('T3RGBetaOrdinaryActiveBetas[T3RGBetaLastEFT1Build, False]', source)
        self.assertIn('T3RGBetaOrdinaryActiveBetas[T3RGBetaLastBuild, True]', source)
        self.assertIn('T3RGBetaSharedActiveBetas[False]', source)
        self.assertIn('T3RGBetaSharedActiveBetas[True]', source)
        for condition in ('dS1 > 1','dS2 > 1','dS1 == 3','dS2 == 3',
                          'dS1 > 1 && dS2 > 1','dS1 == 3 && dS2 == 3',
                          'dS1 == 2 && dS2 == 2 && alpha == -1'):
            self.assertIn('If['+condition+',',ordinary)

    def test_quartic_index_conventions_keep_exact_inner_products(self):
        x = sp.Symbol('x')
        full = SparseQuarticTensor({(1,1,1,2):2*x,(1,1,2,2):3*x})
        t = basis_tensor(full,'x',identify_conjugate=False)
        self.assertEqual(tensor_inner_product(t,t), 4*4+6*9)
        self.assertEqual(tensor_inner(t.entries,t.entries),tensor_inner_product(t,t))
        self.assertEqual(ordered_weight((1,1,2,2)),6)
        tt=SparseQuarticTensor({(1,1,1,1):2})
        result=build_cross_tensor(tt,tt,1)
        self.assertEqual(result[(1,1,1,1)],24)
        coefficient,residual,norm=project_onto_direction(result,tt)
        self.assertEqual((coefficient,norm),(12,4))
        self.assertEqual(residual.entries,{})
