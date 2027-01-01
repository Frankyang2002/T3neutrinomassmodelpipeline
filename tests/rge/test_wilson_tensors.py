"""Wilson tensors regression checks."""
from __future__ import annotations

# T3 general ordered wilson tensor

"""Pure Python/fixture tests; live Matchete integration is a separate check."""

import json
import math
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from types import ModuleType

import numpy as np

# Works in both the normal repository and the standalone ZIP test tree.
ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from Numerical.interfaces.OperatorBasis import scalar_basis, ScalarLeg, scalar_legs, REPRESENTATIONS, project_ordered_term
from Numerical.running.Wilson import (
    validate_gamma, evolve_explicit_gamma, LOOP,
)
from validation.rge.wilson import RunT3GeneralWilsonBoundary as run


def example_gamma(coords, value=2.0):
    g = np.eye(len(coords)) * value
    return {
        "format": "t3-explicit-ordered-wilson-gamma-v1",
        "equation": "16pi2*dC/dlnmu=Gamma(mu)@C",
        "basis": "ordered_Matchete_real_components_with_flavour",
        "coordinates": coords,
        "samples": [
            {"mu_gev": scale, "gamma": {"real": g.tolist(), "imag": (g * 0).tolist()}}
            for scale in (1e3, 1e5)
        ],
    }


class BasisTests(unittest.TestCase):
    def test_all_16_catalogue(self):
        self.assertEqual(len(run.runt3generalorderedwilsontensor__MODELS), 16)
        for model in run.runt3generalorderedwilsontensor__MODELS:
            b = scalar_basis(model)
            d1, d2, _ = REPRESENTATIONS[model[0]]
            self.assertEqual(b.total_dimension, 4 + 2 * (d1 + d2))

    def test_six_real_split_models(self):
        for model in ("A_-2", "A_+0", "D_-2", "D_+0", "E_-2", "E_+0"):
            b = scalar_basis(model)
            self.assertEqual(len(b.dimensions), 3)
            self.assertEqual(len(b.real_fields), 2)

    def test_mixed_both_complex_doublets(self):
        for model in ("B_-1", "C_-1"):
            b = scalar_basis(model)
            self.assertEqual(b.dimensions, {"NewScalarX": 2, "NewScalarY": 2})
            self.assertEqual(b.total_dimension, 12)
            self.assertFalse(b.real_fields)

    def test_complex_field_normalization_and_bar(self):
        b = scalar_basis("A_-4")
        x = b.expansion(ScalarLeg("NewScalar1", None, None, False), 1)
        y = b.expansion(ScalarLeg("NewScalar1", None, None, True), 1)
        self.assertEqual([k for k, _ in x], [5, 6])
        self.assertAlmostEqual(x[0][1].real, 2**(-0.5))
        self.assertAlmostEqual(x[1][1].imag, 2**(-0.5))
        self.assertAlmostEqual(y[1][1].imag, -2**(-0.5))

    def test_real_split_not_sqrt_two_twice(self):
        b = scalar_basis("D_-2")
        leg = ScalarLeg("T3Scalar2Minus", None, None, True)
        self.assertEqual(b.expansion(leg, 1), ((b.offsets[leg.name], 1 + 0j),))

    def test_explicit_leg_parsing(self):
        b = scalar_basis("D_-2")
        raw = ("Bar[Field[T3Scalar2Minus, Scalar, {}, {}]] * "
               "Field[NewScalar1, Scalar, {Index[d$$1, T3BSMd3]}, {}]")
        legs = scalar_legs(raw, b)
        self.assertEqual(legs[0].name, "T3Scalar2Minus")
        self.assertTrue(legs[0].barred)
        self.assertEqual(legs[1].rep, "T3BSMd3")

    def test_unsupported_field_fails_closed(self):
        with self.assertRaises(ValueError):
            scalar_legs("Field[InventedScalar, Scalar, {}, {}]", scalar_basis("A_-4"))

    def test_bad_component_raises(self):
        b = scalar_basis("C_-3")
        with self.assertRaises(ValueError):
            b.expansion(ScalarLeg("NewScalar1", None, None, False), 99)


    def test_full_ordered_component_projection_with_stubbed_cg_adapter(self):
        """Numerical scalar + SU2 + flavour multiplication, with empty CG product."""
        import sys
        fake = ModuleType("RGE.running.intermediate.tensors.WilsonTensorAdapter")
        fake.load_wilson_cg_registry = lambda seed: {}
        fake._find_wilson_cg_calls = lambda term: []
        fake._find_lepton_dummies = lambda term: ("li", "lj")
        fake._wilson_cg_value = lambda *a: 1
        fake._term_scalar_expression = lambda term: "1"
        fakeparse = ModuleType("RGE.running.intermediate.MatcheteParsing")
        fakeparse.parse_mathematica_scalar = lambda term: 1
        term = {
            "source_index": 7,
            "operator_template_unit_flavor_inputform":
                "Field[NewScalar1, Scalar, {}, {}]*"
                "Field[NewScalar2, Scalar, {Index[s, T3BSMd3]}, {}]*GammaCC",
            "ordered_flavour_matrix_gev_inv": {
                "real": np.eye(3).tolist(), "imag": np.zeros((3,3)).tolist()},
        }
        fakepkg = ModuleType("RGE")
        fakepkg.__path__ = []
        fakesub = ModuleType("RGE.running")
        fakesub.__path__ = []
        fakesub2 = ModuleType("RGE.running.intermediate")
        fakesub2.__path__ = []
        with patch.dict(sys.modules, {"RGE": fakepkg, "RGE.running": fakesub,
                                      "RGE.running.intermediate": fakesub2,
                                      "RGE.running.intermediate.tensors.WilsonTensorAdapter": fake,
                                      "RGE.running.intermediate.MatcheteParsing": fakeparse}):
            data = project_ordered_term(term, [], "A_-4")
        self.assertEqual(data["component_count"], 48)
        first = data["components"][0]
        self.assertAlmostEqual(first["ordered_flavour_coefficient_gev_inv"]["real"][0][0], .5)
        self.assertTrue(data["ordered_not_canonical_symmetrized"])


class RepeatedDummyTests(unittest.TestCase):
    """Einstein contraction: repeated scalar/lepton indices are one sum."""

    @staticmethod
    def _project(model, scalar_fields):
        fake = ModuleType("RGE.running.intermediate.tensors.WilsonTensorAdapter")
        fake.load_wilson_cg_registry = lambda seed: {}
        fake._find_wilson_cg_calls = lambda source: []
        fake._find_lepton_dummies = lambda source: ("li", "lj")
        fake._wilson_cg_value = lambda *args: 1
        fake._term_scalar_expression = lambda term: "1"
        fakeparse = ModuleType("RGE.running.intermediate.MatcheteParsing")
        fakeparse.parse_mathematica_scalar = lambda raw: 1
        fakepkg = ModuleType("RGE")
        fakepkg.__path__ = []
        fakesub = ModuleType("RGE.running")
        fakesub.__path__ = []
        fakesub2 = ModuleType("RGE.running.intermediate")
        fakesub2.__path__ = []
        term = {
            "source_index": 9,
            "operator_template_unit_flavor_inputform": "*".join(scalar_fields) + "*GammaCC",
            "ordered_flavour_matrix_gev_inv": {
                "real": np.eye(3).tolist(),
                "imag": np.zeros((3, 3)).tolist(),
            },
        }
        with patch.dict(sys.modules, {
            "RGE": fakepkg,
            "RGE.running": fakesub,
            "RGE.running.intermediate": fakesub2,
            "RGE.running.intermediate.tensors.WilsonTensorAdapter": fake,
            "RGE.running.intermediate.MatcheteParsing": fakeparse,
        }):
            return project_ordered_term(term, [], model)

    def test_repeated_scalar_scalar_dummy_contracts_once(self):
        for model, rep, dimension in (
            ("C_-3", "SU2L[fund]", 2),
            ("E_-4", "T3BSMd3", 3),
        ):
            with self.subTest(model=model):
                same_index = (
                    f"Field[NewScalar1, Scalar, {{Index[s, {rep}]}}, {{}}]",
                    f"Field[NewScalar2, Scalar, {{Index[s, {rep}]}}, {{}}]",
                )
                result = self._project(model, same_index)
                # 2*2 external SU(2) labels, one scalar sum, 2*2 real parts.
                self.assertEqual(result["component_count"], 4 * dimension * 4)
                first_offset = scalar_basis(model).offsets["NewScalar1"]
                second_offset = scalar_basis(model).offsets["NewScalar2"]
                for entry in result["components"]:
                    aa = (entry["scalar_real"][0] - first_offset) // 2
                    bb = (entry["scalar_real"][1] - second_offset) // 2
                    self.assertEqual(aa, bb)

    def test_repeated_dummy_with_self_bilinear_real_fields(self):
        cases = (
            ("E_-2", (
                "Field[NewScalar1, Scalar, {Index[s, T3BSMd3]}, {}]",
                "Field[T3Scalar2Minus, Scalar, {Index[s, T3BSMd3]}, {}]",
            ), 24),
            ("E_+0", (
                "Field[T3Scalar1Minus, Scalar, {Index[s, T3BSMd3]}, {}]",
                "Field[T3Scalar1Plus, Scalar, {Index[s, T3BSMd3]}, {}]",
            ), 12),
        )
        for model, fields, expected_count in cases:
            with self.subTest(model=model):
                result = self._project(model, fields)
                self.assertEqual(result["component_count"], expected_count)

    def test_repeated_lepton_scalar_dummy_enforces_equal_components(self):
        scalar_fields = (
            "Field[NewScalar1, Scalar, {Index[li, SU2L[fund]]}, {}]",
            "Field[NewScalar2, Scalar, {Index[s, SU2L[fund]]}, {}]",
        )
        result = self._project("C_-3", scalar_fields)
        self.assertEqual(result["component_count"], 32)
        offset = scalar_basis("C_-3").offsets["NewScalar1"]
        for entry in result["components"]:
            i = entry["lepton_su2"][0]
            aa = (entry["scalar_real"][0] - offset) // 2 + 1
            self.assertEqual(i, aa)

    def test_mismatched_dimensions_remain_blocked(self):
        scalar_fields = (
            "Field[NewScalar1, Scalar, {Index[li, SU2L[fund]]}, {}]",
            "Field[NewScalar2, Scalar, {Index[s, T3BSMd3]}, {}]",
        )
        with self.assertRaisesRegex(ValueError, "Inconsistent dimensions"):
            self._project("E_-4", scalar_fields)


class GammaTests(unittest.TestCase):
    def test_constant_diagonal_gamma_exact_exp(self):
        out = evolve_explicit_gamma(np.array([1 + 0j, 1j]), ["a", "b"],
                                    example_gamma(["a", "b"]), 1e5, 1e3)
        factor = (1e3 / 1e5) ** (2 * LOOP)
        self.assertTrue(np.allclose(np.array(out["end_real"]) + 1j * np.array(out["end_imag"]),
                                    np.array([1 + 0j, 1j]) * factor, rtol=1e-7))
        self.assertFalse(out["physical_matching_certified"])

    def test_gamma_wrong_basis_rejected(self):
        bad = example_gamma(["wrong"])
        with self.assertRaises(ValueError):
            validate_gamma(bad, ["a"], 1e5, 1e3)

    def test_gamma_missing_scales_rejected(self):
        bad = example_gamma(["a"])
        bad["samples"][0]["mu_gev"] = 1e4
        with self.assertRaises(ValueError):
            validate_gamma(bad, ["a"], 1e5, 1e3)

    def test_gamma_no_implicit_zero(self):
        bad = example_gamma(["a", "b"])
        bad["samples"][1]["gamma"]["real"] = [[1]]
        with self.assertRaises(ValueError):
            validate_gamma(bad, ["a", "b"], 1e5, 1e3)


class RunnerTests(unittest.TestCase):
    def test_flatten_retains_term_and_flavour_orientation(self):
        mat = {"real": np.arange(9).reshape(3, 3).tolist(),
               "imag": np.zeros((3, 3)).tolist()}
        terms = [{"source_index": 4, "components": [{
            "lepton_su2": [2, 1], "scalar_real": [5, 8],
            "ordered_flavour_coefficient_gev_inv": mat}]}]
        keys, y = run.flatten_for_gamma(terms)
        self.assertEqual(len(keys), 9)
        self.assertEqual(keys[0], "term4:L21:S5,8:F11")
        self.assertEqual(keys[-1], "term4:L21:S5,8:F33")
        self.assertEqual(y[5], 5)

    def test_mixed_source_validator_fails_if_old_basis(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            d = root / "B_m1"
            d.mkdir()
            (d / "status.json").write_text(json.dumps({"model": "B_-1",
                "status": "CurrentRunningMassBasisFThresholdTreeLLSSExported",
                "historical_mu_S_basis_reused": True,
                "source_operator_matching_at_running_mu_F": True}))
            with self.assertRaisesRegex(ValueError, "current-F"):
                run.mixed("B_-1", root, root / "out")

    def test_cli_summary_with_mocked_sources(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            with patch.object(run, "nonmixed", return_value={"model": "A_-4",
                    "status": "OrderedNumericalRealComponentTensorFromMatchete"}):
                self.assertEqual(run.runt3generalorderedwilsontensor__main(["--model", "A_-4", "--output-root", str(root)]), 0)
            s = json.loads((root / "summary.json").read_text())
            self.assertEqual(s["ordered_real_tensor_count"], 1)
            self.assertFalse(s["physical_sequential_matching_certified"])

# T3 general mixed wilson tensor

"""Regressions for numerical B/C mixed matching; no live Wolfram required."""

import json
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np
import sympy as sp

from validation.rge.mixed_wilson_tensors import split_matchete_sum, factorise_matched_term, build_mixed_source_terms, project_mixed_terms, _cg_used
from validation.matching.fermion.MixedFermionThreshold import instrument_source
from validation.matching.fermion.MixedFermionThreshold import CG_STAGE_ANCHOR


class MixedWilsonTests(unittest.TestCase):
    def test_splits_signed_nested_matchete_plus(self):
        source = '(CG[x, {1, 2}]*GammaCC)/(2*MF) - (CG[y, {1,2}]*GammaCC)/MF + (GammaCC*3)'
        parts=split_matchete_sum(source)
        self.assertEqual(len(parts),3)
        self.assertTrue(parts[1].startswith('-'))
        with self.assertRaises(ValueError):
            split_matchete_sum('(GammaCC + (Broken)')

    def test_instrument_exact_current_source_only(self):
        data='T3MEPerform[]\n llssTerms=Select[something];\n'+CG_STAGE_ANCHOR
        result=instrument_source(data)
        self.assertIn('fermion-first-LLSS-native-CG-registry-exported',result)
        self.assertIn('$CGtensors[name]',result)
        self.assertEqual(result.count(CG_STAGE_ANCHOR),1)
        with self.assertRaises(ValueError):
            instrument_source('changed upstream source')

    def test_reject_unmatched_registry(self):
        terms=[{'chirality':'PL','operator_template_unit_flavor_inputform':'CG[Demo, {}]*GammaCC'}]
        with self.assertRaises(ValueError):
            project_mixed_terms('B_-1',terms,{'format':'bad','model':'B_-1','CGRegistry':[]})

    def test_barred_spurion_recognition(self):
        from validation.rge.mixed_wilson_tensors import _SPURION
        z=complex(0.18,0.24)
        self.assertEqual(_SPURION.findall('Bar[Coupling[T3MEU21, {}, 0]]'), [('Bar[','T3MEU21',']')])
        self.assertAlmostEqual(abs(z),0.3)

    def test_source_chirality_matches_native_runmatching_convention(self):
        from validation.rge.mixed_wilson_tensors import factorise_matched_term
        bare = ("Bar[Coupling[y1, {Index[d$$1, Flavor], Index[d$$9, NFlavor]}, 0]]"
                "*Bar[Coupling[y2, {Index[d$$2, Flavor], Index[d$$9, NFlavor]}, 0]]"
                "*NCM[Transp[Field[l, Fermion, {}, {}]],"
                "DiracProduct[GammaCC, Proj[-1]], Field[l, Fermion, {}, {}]]"
                "/Coupling[MF, {}, 0]")
        conj = ("Coupling[y1, {Index[d$$1, Flavor], Index[d$$9, NFlavor]}, 0]"
                "*Coupling[y2, {Index[d$$2, Flavor], Index[d$$9, NFlavor]}, 0]"
                "*NCM[Bar[Field[l, Fermion, {}, {}]],"
                "DiracProduct[GammaCC, Proj[1]], Transp[Bar[Field[l, Fermion, {}, {}]]]]"
                "/Coupling[MF, {}, 0]")
        self.assertEqual(factorise_matched_term(bare, 1, {})['chirality'], 'PL')
        self.assertEqual(factorise_matched_term(conj, 2, {})['chirality'], 'PR')
        with self.assertRaisesRegex(ValueError, 'projector does not have'):
            factorise_matched_term(bare.replace('Proj[-1]', 'Proj[1]'), 3, {})

    def test_synchronised_benchmark_sources_if_present(self):
        root=Path(__file__).resolve().parents[2]/'output'/'general_observable'
        folder=root/'mixed_f_synchronised_v1'
        if not folder.is_dir():
            self.skipTest('Synchronized F-threshold benchmark outputs not installed')
        for tag,model,count in [('B_m1','B_-1',20),('C_m1','C_-1',24)]:
            with self.subTest(model=model):
                text=(folder/tag/'fermion_tree'/f'{tag}_final_eft1_fermion_first_tree_llss_tree.inputform.txt').read_text()
                basis=json.loads((folder/tag/'mass_basis'/f'{tag}_final_mass_basis.json').read_text())
                run=json.loads((root/'mixed_adapter_v3'/tag/'running.json').read_text())
                def matrix(name):
                    return np.array([[complex(v['real'],v['imag']) for v in r]
                                     for r in run['uv_at_fermion_threshold'][name]])
                mass=matrix('MF')
                self.assertLess(np.max(abs(mass-np.diag(np.diag(mass)))),1e-9)
                self.assertLess(np.max(abs(np.diag(mass).imag)),1e-9)
                terms=build_mixed_source_terms(model,text,basis,np.diag(mass).real,
                                               {'y1':matrix('y1'),'y2':matrix('y2')},
                                               expected_count=count)
                self.assertEqual(len(terms),count)
                self.assertEqual(sum(x['chirality']=='PL' for x in terms),count//2)
                self.assertEqual(sum(x['chirality']=='PR' for x in terms),count//2)
                self.assertTrue(all('Proj[-1]' in t['source_term_inputform']
                                    for t in terms if t['chirality']=='PL'))
                self.assertTrue(all('Proj[1]' in t['source_term_inputform']
                                    for t in terms if t['chirality']=='PR'))
                self.assertEqual(_cg_used(terms),
                    {'T3MENativeY1CG','T3MENativeY2CG'} if model=='B_-1' else
                    {'T3ExtraCGQ020020I1','T3MEBridgeBB','eps[SU2L]'})
                # Test only parser and basis mapping with CG STUBS. These
                # cannot establish numerical Matchete CG phases/norms.
                cg_names=_cg_used(terms)
                fake_registry=[{'Name':name} for name in sorted(cg_names)]
                with patch('RGE.running.intermediate.tensors.WilsonTensorAdapter.load_wilson_cg_registry',
                           return_value={x:object() for x in cg_names}), \
                     patch('RGE.running.intermediate.tensors.WilsonTensorAdapter._wilson_cg_value',
                           return_value=sp.S.One):
                    projected=project_mixed_terms(model,terms,{
                        'format':'t3-mixed-matchete-native-cg-registry-v1',
                        'model':model,'CGRegistry':fake_registry})
                self.assertEqual(len(projected),count//2)
                self.assertGreater(sum(x['component_count'] for x in projected),0)

# T3 general wilson boundary

"""Run with: python -X utf8 -m unittest discover -s tests -p test_t3_general_wilson_boundary.py"""

import importlib.util
from pathlib import Path
import tempfile
import json
from unittest.mock import patch
import unittest

import numpy as np

SOURCE = Path(__file__).resolve().parents[2] / 'validation/rge/wilson/RunT3GeneralWilsonBoundary.py'
spec = importlib.util.spec_from_file_location('RunT3GeneralWilsonBoundary', SOURCE)
mod = importlib.util.module_from_spec(spec)
import sys
sys.modules[spec.name] = mod
spec.loader.exec_module(mod)

P = 'd$$1'
Q = 'd$$2'
R = 'd$$1'

def y(name, ext, bar=True):
    expr = f'Coupling[{name}, {{Index[{ext}, Flavor], Index[{R}, NFlavor]}}, 0]'
    return f'Bar[{expr}]' if bar else expr

def matchete(y_a='y1',y_b='y2',bar=True):
    return (f'({y(y_a,P,bar)}*{y(y_b,Q,bar)}*'
            'CG[T3MixCG, {Index[d$$1, SU2L[fund]]}]*'
            'Field[NewScalar1, Scalar, {}, {}]*Field[NewScalar2, Scalar, {}, {}]*'
            'NCM[DiracProduct[GammaCC, Proj[-1]]])/Coupling[MF, {}, 0]')

class BoundaryTest(unittest.TestCase):
    def test_16_model_registry(self):
        self.assertEqual(len(mod.MODELS),16)
        self.assertEqual(len(set(mod.MODELS)),16)

    def test_factorisation_preserves_source_scalar_cg_and_phase(self):
        expr=matchete()
        x=mod._normalise_term(expr)
        template=x['operator_template_unit_flavor_inputform']
        self.assertIn('CG[T3MixCG',template)
        self.assertIn('Field[NewScalar2',template)
        self.assertNotIn('Coupling[y1',template)
        self.assertNotIn('Coupling[MF',template)
        self.assertEqual([a['name'] for a in x['factors']],['y1','y2'])
        self.assertTrue(all(a['conjugated'] for a in x['factors']))

    def test_complex_flavour_matrix_preserves_bar(self):
        x=mod._normalise_term(matchete())
        a=np.eye(3,dtype=complex)*(1+2j)
        b=np.eye(3,dtype=complex)*(3+4j)
        m=np.array([2.,4.,8.])
        z=mod.flavour_matrix(x,m,{'y1':a,'y2':b})
        expected=(1-2j)*(3-4j)/m
        self.assertTrue(np.allclose(z,np.diag(expected)))

    def test_nonbar_yukawa_and_extra_channel(self):
        x=mod._normalise_term(matchete('y1','y2Conj',bar=False))
        a=np.diag([1+1j,2+1j,3+1j])
        b=np.diag([1-2j,2-2j,3-2j])
        z=mod.flavour_matrix(x,np.array([10.,20.,30.]),{'y1':a,'y2Conj':b})
        self.assertAlmostEqual(z[0,0],(1+1j)*(1-2j)/10)
        self.assertTrue(all(not f['conjugated'] for f in x['factors']))

    def test_bad_heavy_dummy_blocked(self):
        expr=matchete().replace(f'Index[{Q}, Flavor], Index[{R}, NFlavor]',
                               f'Index[{Q}, Flavor], Index[d$$5, NFlavor]')
        with self.assertRaisesRegex(ValueError,'common heavy'):
            mod._normalise_term(expr)

    def test_missing_source_yukawa_blocked(self):
        expr=matchete().replace('Coupling[y2,','Coupling[y3,')
        with self.assertRaisesRegex(ValueError,'two source Yukawa'):
            mod._normalise_term(expr)

    def test_mass_denominator_rejected_when_ambiguous(self):
        expr=matchete().replace(')/Coupling[MF, {}, 0]',')*Coupling[MF, {}, 0]')
        with self.assertRaisesRegex(ValueError,'mass-denominator'):
            mod._normalise_term(expr)

    def test_real_e_family_sqrt3_mass_denominator_preserved(self):
        source=matchete().replace(')/Coupling[MF, {}, 0]',')/(Sqrt[3]*Coupling[MF, {}, 0])')
        template=mod._normalise_term(source)['operator_template_unit_flavor_inputform']
        self.assertIn('/(Sqrt[3]*1)',template)

    def test_seed_inventory_and_chirality(self):
        x=matchete()
        payload={'IntegratedFields':['F'],'ActiveHeavyFields':['S1','S2'],
                 'TreeWilsonTermCount':2,
                 'TreeWilsonTerms':[{'Index':1,'Chirality':'PL','CGNames':['T3MixCG'],'TermInputForm':x},
                                    {'Index':2,'Chirality':'PR','CGNames':['T3MixCG'],'TermInputForm':x.replace('Proj[-1]','Proj[1]')}]}
        items=mod._validate_seed(payload,'A_-4')
        self.assertEqual(len(items),1)
        self.assertEqual(items[0]['source_index'],1)

    def test_broken_seed_blocked(self):
        with self.assertRaises(ValueError):
            mod._validate_seed({'IntegratedFields':['F'], 'ActiveHeavyFields':['S1','S2'],
                                'TreeWilsonTermCount':3,'TreeWilsonTerms':[]},'B_+1')

    def test_nonmixed_file_route_with_mocked_heavy_basis(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            folder=root/'source'/'A_m4'
            (folder/'data').mkdir(parents=True)
            (folder/'status.json').write_text(json.dumps({
                'model':'A_-4','status':'FermionThresholdTreeWilsonExported'
            }),encoding='utf8')
            example={'IntegratedFields':['F'],'ActiveHeavyFields':['S1','S2'],
                     'TreeWilsonTermCount':1,
                     'TreeWilsonTerms':[{'Index':1,'Chirality':'PL','CGNames':['T3MixCG'],
                                         'TermInputForm':matchete()}],
                     'CGRegistry':[{'Name':'T3MixCG','TensorInputForm':'not-evaluated-here'}]}
            (folder/'data'/'eft1_after_F_wilson_seed.json').write_text(json.dumps(example))
            run=root/'running'/'A_m4'
            run.mkdir(parents=True)
            (run/'running.json').write_text(json.dumps({'model':'A_-4'}))
            yy={'y1':np.eye(3,dtype=complex)*0.02,
                'y2':np.eye(3,dtype=complex)*0.03}
            with patch.object(mod,'ROOT',root),patch.object(mod,'_running_basis',
                    return_value=({'scales_gev':{'F':1e5}},np.array([1.5e5,1.8e5,2e5]),yy,{})):
                row=mod.process('A_-4',(Path('source'),),(Path('running'),),root/'out')
            self.assertTrue(row['status'].startswith('SourceFactored'))
            result=mod.read(root/'out'/'A_m4'/'wilson_boundary.json')
            self.assertEqual(result['ordered_flavour_factor_count'],1)
            self.assertTrue(result['numeric_flavour_contractions_computed'])
            self.assertFalse(result['eft1_wilson_rge_computed'])

    def test_mixed_is_source_only_not_misrepresented_as_numeric(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            folder=root/'source'/'B_m1'
            folder.mkdir(parents=True)
            raw=root/'mixed_llss.txt'
            raw.write_text('Source Matchete operator with NewScalarX and NewScalarY')
            (folder/'status.json').write_text(json.dumps({
                'model':'B_-1','status':'FermionThresholdMixedMassTreeLLSSExported',
                'tree_wilson_term_count':20,'llss_operator_file':str(raw),
                'mass_basis':'validated experimental mixed-doublet X,Y'
            }))
            with patch.object(mod,'ROOT',root):
                row=mod.process('B_-1',(Path('source'),),(),root/'out')
            self.assertTrue(row['status'].startswith('VerifiedMixed'))
            info=mod.read(root/'out'/'B_m1'/'wilson_boundary.json')
            self.assertFalse(info['numerical_wilson_boundary_computed'])
            self.assertEqual(info['operator_term_count'],20)

    def test_encoded_matrix_full_3x3(self):
        j=mod.encode_matrix(np.eye(3,dtype=complex)*1e-5)
        self.assertEqual(len(j['real']),3)
        self.assertAlmostEqual(j['frobenius_norm'],np.sqrt(3)*1e-5)
