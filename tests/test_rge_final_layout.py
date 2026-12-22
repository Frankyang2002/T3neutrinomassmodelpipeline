"""Portable regression checks for the final RGE organisation."""
from pathlib import Path
from types import SimpleNamespace
import json
import tempfile
import unittest
from unittest.mock import patch

import sympy as sp

from RGE.running.rgbeta.RGBetaT3Running import run_rgbeta_t3, run_rgbeta_t3_scalar_only
from RGE.group_factors.core.QuarticTensorAlgebra import (
    basis_tensor, ordered_weight, tensor_inner, tensor_inner_product,
    build_cross_tensor, project_onto_direction,
)
from RGE.running.intermediate.tensors.QuarticTensorAdapter import SparseQuarticTensor
from research.orchestration.benchmarks.RunGeneralT3GeneralQuarticRGBeta import general_rgbeta_command
from research.running.workflows.RunGeneralT3QuadraticEFT1 import command as quadratic_command
from RGE.general.GenerateGeneralT3RGBetaBasis import generate, MANIFEST, wl_model, quartic_declaration_source
import hashlib
from validation.matching.VerifyA2BilinearNormalization import validate_source_conventions
from validation.matching.VerifySixT3SelfBilinearBatch import verify_convention_sources

ROOT = Path(__file__).resolve().parents[1]

from tests.test_workflow_layout import assert_current_destination

RUNNER = ROOT / 'RGE/running/rgbeta/RunBetaFunctions.wl'
GENERATED = ROOT / 'RGE/general/generated'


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
    def test_move_ledger(self):
        moves = json.loads((ROOT/'docs/RGE_FINAL_MOVES.json').read_text())['moves']
        for old, new in moves.items():
            with self.subTest(old=old):
                self.assertFalse((ROOT/old).exists())
                assert_current_destination(new)

    def test_native_profile_commands(self):
        entries = json.loads((GENERATED/'general_rgbeta_quartic_registry.json').read_text())['models']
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
            self.assertEqual(set(p.name for p in GENERATED.iterdir()),set(p.name for p in target.iterdir()))
            for p in GENERATED.iterdir():
                self.assertEqual(p.read_bytes(),(target/p.name).read_bytes())
            parity=json.loads((ROOT/'docs/RGE_QUARTIC_DECLARATION_PARITY.json').read_text())
            for model,entry in report['models'].items():
                _,source,hashes=quartic_declaration_source(ROOT,model)
                self.assertEqual(hashlib.sha256(source.encode()).hexdigest(),parity[model])
                self.assertEqual(source,wl_model(entry))
                self.assertEqual(len(hashes),2)

    def test_wolfram_contracts_and_lexical_structure(self):
        for path in (RUNNER, RUNNER.with_name('T3RGBetaRunnerCommon.wl'),
                     ROOT/'validation/rge/RunT3BCFullScalarMassRGBeta.wl',
                     RUNNER.with_name('GeneralQuartics.wl'), ROOT/'RGE/general/wolfram/T3RGETensorExport.wl'):
            wolfram_delimiters(path.read_text())
        text = RUNNER.read_text()
        self.assertIn('BetaTerm[Quartic,1]',text)
        self.assertIn('"SuccessCandidateMassBeta"',text)
        self.assertIn('"physical_mapping_certified"->False',text)
        self.assertIn('T3RGBetaSharedEFT1OneLoopBetas[]',text)
        self.assertTrue(validate_source_conventions()['rgbeta_bilinear_is_plus_in_potential'])
        for model in ('A_+0','A_-2','D_+0','D_-2','E_+0','E_-2'):
            self.assertFalse(verify_convention_sources(model)['triplet_component_basis_mapping_certified'])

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


if __name__ == '__main__':
    unittest.main()
