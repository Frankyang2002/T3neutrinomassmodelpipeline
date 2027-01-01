"""Wilson sources regression checks."""
from __future__ import annotations

# General eft1 c5 mixing

"""Independent arithmetic, normalization and fail-closed EFT1 source tests."""

from itertools import combinations_with_replacement
import copy
import math
import unittest

import numpy as np

from validation.rge.wilson.MasterBoundary import BoundaryError, CERTIFICATES, MODELS, load_boundary
from validation.rge.wilson.FixedOrderWilsonReference import LOOP, _collinear, _weinberg_template, calculate_master_beta, project_c5, solve_boundary
from validation.rge.wilson.FixedOrderWilsonReference import fixture


class SchemaTests(unittest.TestCase):
    def test_16_synthetic_complex_and_separate(self):
        self.assertEqual(len(MODELS), 16)
        for model in MODELS:
            result = solve_boundary(fixture(model), allow_synthetic=True)
            self.assertEqual(result["status"], "SyntheticDiagnostic_NotPhysicalC5")
            self.assertEqual(len(result["operator_results"]), 2)
            self.assertEqual(len(result["summed_by_rge_term_beta_C5_16pi2"]), 7)
            mat = result["total_beta_C5_16pi2"]
            beta = np.array(mat["real"]) + 1j*np.array(mat["imag"])
            self.assertEqual(beta.shape, (3, 3))
            self.assertGreater(np.max(abs(beta.imag)), 0)
            np.testing.assert_allclose(beta, beta.T, rtol=0, atol=1e-26)
            log = result["total_delta_C5_log_gev_inverse"]
            actual = np.array(log["real"]) + 1j*np.array(log["imag"])
            np.testing.assert_allclose(actual, beta * math.log(2000/100000) * LOOP,
                                       rtol=2e-14, atol=1e-28)
            self.assertFalse(result["physics_completeness"]["complete_one_loop_neutrino_mass"])

    def test_scalar_quartic_contraction_has_correct_four_factor(self):
        raw = fixture("A_-4")
        raw["operators"] = [raw["operators"][0]]
        raw["quartic_components"] = [{"indices": [3, 3, 5, 7], "value": 0.125}]
        result = solve_boundary(raw, allow_synthetic=True)
        beta = result["total_beta_C5_16pi2"]
        # C_nu_nu,S1,S2 = c for both scalar permutations;
        # beta_C5 = 4*lambda*(2c) = 8 lambda c.
        initial = complex(2.3e-11, 2.1e-12)
        actual = complex(beta["real"][0][0], beta["imag"][0][0])
        self.assertAlmostEqual(abs(actual / (8 * 0.125 * initial) - 1), 0, places=13)

    def test_missing_and_legacy_certifications_fail_closed(self):
        raw = fixture("A_-4")
        with self.assertRaisesRegex(BoundaryError, "Synthetic inputs require"):
            load_boundary(raw)
        legacy = dict(raw, format="t3-ordered-source-flavour-and-real-scalar-tensor-v1")
        with self.assertRaisesRegex(BoundaryError, "legacy ordered"):
            load_boundary(legacy, allow_synthetic=True)
        raw["authority"] = "certified"
        with self.assertRaisesRegex(BoundaryError, "missing certifications"):
            load_boundary(raw)
        raw["certificates"] = {name: True for name in CERTIFICATES}
        with self.assertRaisesRegex(BoundaryError, r"SU\(2\)"):
            load_boundary(raw)

    def test_scale_and_symmetry_validation(self):
        raw = fixture("A_-4")
        raw["mu_S_gev"] = raw["mu_F_gev"]
        with self.assertRaisesRegex(BoundaryError, "ordering"):
            load_boundary(raw, allow_synthetic=True)
        raw = fixture("A_-4")
        # Same canonical tensor component specified with incompatible value.
        raw["operators"][0]["components"].append(
            {"indices": [1, 1, 7, 5], "value": -1.0})
        with self.assertRaisesRegex(BoundaryError, "conflicting"):
            load_boundary(raw, allow_synthetic=True)

    def test_template_normalization_C5_over_four(self):
        c = load_boundary(fixture("A_-4"), allow_synthetic=True)
        mat = np.array([[1+1j, 2-3j, 0.5], [2-3j, 0, -1j],
                        [0.5, -1j, 1.7]], dtype=complex) * 1e-12
        tensor = _weinberg_template(mat, c)
        recovered, ward, symmetry = project_c5(tensor, c)
        np.testing.assert_allclose(recovered, mat, rtol=5e-16, atol=1e-27)
        self.assertLess(ward, 1e-26)
        self.assertLess(symmetry, 1e-26)
        self.assertAlmostEqual(abs(tensor[0,0,2,2]/(mat[0,0]/4) - 1), 0, places=14)


    def test_chat1_adapter_refuses_uncertified_mixed_boundary(self):
        from validation.rge.wilson.MasterBoundary import (
            adapt_chat1_boundary, CHAT1_FORMAT, CONTEXT_FORMAT,
        )
        base = fixture("A_-4")
        keys = ("model", "mu_F_gev", "n_fermions", "n_real_scalars",
                "lepton_components", "higgs_real_components", "scalar_field_blocks")
        chat1 = {"format": CHAT1_FORMAT, **{k: base[k] for k in keys},
                 "canonical_operators": base["operators"],
                 "certificates": {k: False for k in CERTIFICATES}}
        eft1 = {"format": CONTEXT_FORMAT, **{k: base[k] for k in keys},
                "mu_S_gev": base["mu_S_gev"],
                "yukawa_components": base["yukawa_components"],
                "quartic_components": base["quartic_components"],
                "gauge_sectors": base["gauge_sectors"],
                "certificates": {k: False for k in CERTIFICATES}}
        with self.assertRaisesRegex(BoundaryError, "Only Chat 1"):
            adapt_chat1_boundary(chat1, eft1)
        chat1["certificates"] = {k: True for k in CERTIFICATES}
        eft1["certificates"] = {k: True for k in CERTIFICATES}
        with self.assertRaisesRegex(BoundaryError, "SU\\(2\\)"):
            adapt_chat1_boundary(chat1, eft1)
        eft1["n_real_scalars"] += 2
        with self.assertRaisesRegex(BoundaryError, "disagrees"):
            adapt_chat1_boundary(chat1, eft1)

    def test_cli_exclusive_outputs(self):
        from tempfile import TemporaryDirectory
        from pathlib import Path
        import json
        from validation.rge.wilson.FixedOrderWilsonReference import run_generaleft1c5_mixing_main as run
        with TemporaryDirectory() as td:
            root = Path(td)
            inp = root / "input" / "A_m4" / "boundary.json"
            inp.parent.mkdir(parents=True)
            inp.write_text(json.dumps(fixture("A_-4")), encoding="utf-8")
            args = ["--boundary-root", str(root / "input"),
                    "--output-root", str(root / "result"),
                    "--model", "A_-4", "--allow-synthetic"]
            self.assertEqual(run(args), 0)
            output = root / "result" / "A_m4" / "c5_eft1_log.json"
            old = output.read_bytes()
            with self.assertRaises(FileExistsError):
                run(args)
            self.assertEqual(output.read_bytes(), old)


class IndependentMasterRGETests(unittest.TestCase):
    def test_all_seven_against_direct_component_sums(self):
        """Check exact indexed formula on nontrivial complex synthetic data."""
        raw = fixture("B_+1")
        raw["yukawa_components"] = [
            {"indices":[1,2,3], "value":{"real":0.11,"imag":0.07}},
            {"indices":[2,3,5], "value":{"real":-0.12,"imag":0.02}},
            {"indices":[1,3,6], "value":{"real":0.04,"imag":-0.08}},
        ]
        raw["gauge_sectors"] = [{"coupling":0.47,"generators":[{
            "fermion": np.diag([1,-1,0,0,0,0]).tolist(),
            "scalar": np.diag([1,-1,0,0,0,0,0,0,0,0,0,0]).tolist(),
        }]}]
        c = load_boundary(raw, allow_synthetic=True)
        wilson = c.operators[0][1]
        fast = calculate_master_beta(c, wilson)
        y, lam, gauge = c.yukawa, c.quartic, c.gauge
        gs, gf = _collinear(c)
        i, j, a, b = 0, 2, 2, 2
        # Independent loop-by-loop reference for the seven terms.
        terms = dict.fromkeys(fast, 0j)
        for k in range(c.nf):
            for l in range(c.nf):
                for d in range(c.ns):
                    terms["yukawa_wavefunction"] += (
                        y[i,j,d]*y[k,l,d].conjugate()*wilson[k,l,a,b])
                    terms["conjugate_coefficient_yukawa"] += (
                        2*y[i,l,d]*y[j,k,d]+y[i,j,d]*y[k,l,d]
                    ) * wilson[k,l,a,b].conjugate()
        for aa, bb in ((a,b), (b,a)):
            for d in range(c.ns):
                terms["scalar_anomalous_dimension"] += gs[bb,d]*wilson[i,j,aa,d]
            for cc in range(c.ns):
                for dd in range(c.ns):
                    piece = -lam[aa,bb,cc,dd]
                    for g, gens in gauge:
                        for _, theta in gens:
                            piece += 2*g*g*theta[aa,cc]*theta[bb,dd]
                    terms["scalar_pair"] += -0.5 * piece*wilson[i,j,cc,dd]
        for ii, jj in ((i,j), (j,i)):
            for k in range(c.nf):
                terms["fermion_anomalous_dimension"] += gf[jj,k]*wilson[ii,k,a,b]
        for aa,bb,ii,jj in ((a,b,i,j),(b,a,i,j),(a,b,j,i),(b,a,j,i)):
            for l in range(c.nf):
                for cc in range(c.ns):
                    gauge_piece = 0j
                    for g, gens in gauge:
                        for t, theta in gens:
                            gauge_piece += 4*g*g*t[l,jj]*theta[bb,cc]
                    terms["mixed_yukawa_gauge"] += gauge_piece*wilson[ii,l,aa,cc]
                    for k in range(c.nf):
                        terms["mixed_yukawa_gauge"] += (
                            2*y[jj,k,cc]*y[k,l,bb].conjugate()
                            + y[jj,k,bb]*y[k,l,cc].conjugate()
                        )*wilson[ii,l,aa,cc]
        for aa,bb,ii,jj in ((a,b,i,j),(b,a,j,i)):
            for k in range(c.nf):
                for l in range(c.nf):
                    for cc in range(c.ns):
                        terms["crossed_yukawa"] += (
                            y[jj,l,aa]*y[ii,k,cc]*wilson[l,k,bb,cc])
        for name in fast:
            np.testing.assert_allclose(fast[name][i,j,a,b],terms[name],rtol=4e-12,atol=2e-28,
                                       err_msg=name)

    def test_block_diagonal_gauge_no_LLSS_to_LLHH(self):
        raw=fixture("A_-4")
        raw["quartic_components"]=[]
        f=np.diag([0.5,-0.5]*3)
        # A block-diagonal scalar generator cannot convert S1S2 into HH.
        s=np.diag([0.5,-0.5,0.5,-0.5]+[0.2]*(raw["n_real_scalars"]-4))
        raw["gauge_sectors"]=[{"coupling":0.65,"generators":[
            {"fermion":f.tolist(),"scalar":s.tolist()}]}]
        result=solve_boundary(raw,allow_synthetic=True)
        self.assertEqual(max(abs(z) for arr in result["total_beta_C5_16pi2"].values()
                             for row in arr for z in row),0)


class ScotogenicLimitTests(unittest.TestCase):
    def test_holomorphic_doublet_quartic_SU2_ward_and_sign(self):
        """Exact Ma lambda5 doublet contraction in this master tensor convention."""
        import sympy as sp
        raw = fixture("B_+1")
        raw["n_real_scalars"] = 10  # eta doublet + inert spectator real fields
        raw["scalar_field_blocks"] = [
            {"name":"H", "role":"Higgs", "indices":[1,2,3,4]},
            {"name":"eta", "role":"heavy", "indices":[5,6,7,8]},
            {"name":"spectator", "role":"heavy", "indices":[9,10]},
        ]
        raw["quartic_components"] = []
        raw["operators"] = []
        # H=(H+ , H0), eta=(eta+,eta0), interleaved Re,Im.
        phi=sp.symbols("x0:8",real=True)
        H=[(phi[k]+sp.I*phi[k+1])/sp.sqrt(2) for k in (0,2)]
        S=[(phi[k]+sp.I*phi[k+1])/sp.sqrt(2) for k in (4,6)]
        z=sum(sp.conjugate(H[k])*S[k] for k in range(2))
        lambda5=sp.Rational(1,9)
        potential=sp.expand(lambda5*(z**2+sp.conjugate(z)**2)/2)
        for inds in combinations_with_replacement(range(8),4):
            deriv=sp.diff(potential,*(phi[k] for k in inds))
            if deriv != 0:
                raw["quartic_components"].append({"indices":[k+1 for k in inds],
                                                   "value":float(sp.re(deriv))})
        # C^(0) = kappa (L.eta)^2, therefore canonical C5_eta=2*kappa.
        base = load_boundary(dict(raw, operators=[{"source_id":"placeholder", "components":[
            {"indices":[1,1,7,7],"value":1e-11}]}]), allow_synthetic=True)
        kappa=1.7e-11+2.1e-12j
        k_mat=np.array([[kappa,0.23*kappa,0.41*kappa],
                        [0.23*kappa,0.8*kappa,0.19*kappa],
                        [0.41*kappa,0.19*kappa,1.2*kappa]],complex)
        from dataclasses import replace
        eta_context=replace(base,higgs=(4,5,6,7))
        full=_weinberg_template(2*k_mat,eta_context)
        sparse=[]
        for i in range(6):
            for j in range(i,6):
                for a in range(4,8):
                    for b in range(a,8):
                        z=full[i,j,a,b]
                        if abs(z)>1e-25:
                            sparse.append({"indices":[i+1,j+1,a+1,b+1],
                                           "value":{"real":z.real,"imag":z.imag}})
        raw["operators"]=[{"source_id":"scotogenic_LL_eta_eta", "components":sparse}]
        context=load_boundary(raw,allow_synthetic=True)
        betas=calculate_master_beta(context,context.operators[0][1])
        total=sum(betas.values(),np.zeros_like(context.operators[0][1]))
        got,ward,sym=project_c5(total,context)
        np.testing.assert_allclose(got,4*float(lambda5)*k_mat,rtol=2e-13,atol=1e-26)
        self.assertLess(ward,1e-24,"holomorphic SU2 mixing must be Weinberg shaped")
        self.assertLess(sym,1e-24)
        # A genuinely normalized analytical toy (not a T3 UV prediction) may
        # pass the same strict SU(2)/U(1) and Weinberg Ward gate that is
        # required of a future physical handoff.  This tests the certified
        # execution path without inventing Matchete normalization factors.
        sigma = [np.array([[0,1],[1,0]],complex)/2,
                 np.array([[0,-1j],[1j,0]],complex)/2,
                 np.diag([0.5,-0.5]).astype(complex)]
        def real_rep(t):
            out=np.zeros((4,4),complex)
            for p in range(2):
                for q in range(2):
                    x=t[p,q]
                    out[2*p,2*q] += 1j*x.imag
                    out[2*p,2*q+1] += 1j*x.real
                    out[2*p+1,2*q] -= 1j*x.real
                    out[2*p+1,2*q+1] += 1j*x.imag
            return out
        su2=[]
        for t in sigma:
            f=np.zeros((6,6),complex)
            for p in range(3): f[2*p:2*p+2,2*p:2*p+2]=t
            scalar=np.zeros((10,10),complex)
            scalar[:4,:4]=real_rep(t)
            scalar[4:8,4:8]=real_rep(t)
            su2.append({"fermion":{"real":f.real.tolist(),"imag":f.imag.tolist()},
                        "scalar":{"real":scalar.real.tolist(),"imag":scalar.imag.tolist()}})
        hyper=np.zeros((10,10),complex)
        for start in (0,4): hyper[start:start+4,start:start+4]=real_rep(np.eye(2)*0.5)
        u1=[{"fermion":(-0.5*np.eye(6)).tolist(),
             "scalar":{"real":hyper.real.tolist(),"imag":hyper.imag.tolist()}}]
        physical_toy=copy.deepcopy(raw)
        physical_toy["authority"]="certified"
        physical_toy["certificates"]={k:True for k in CERTIFICATES}
        physical_toy["gauge_sectors"]=[
            {"name":"SU2L","coupling":0.65,"generators":su2},
            {"name":"U1Y","coupling":0.36,"generators":u1},
        ]
        certified_run=solve_boundary(physical_toy)
        self.assertTrue(certified_run["physics_completeness"]["physical_eft1_source_verified"])
        self.assertFalse(certified_run["physics_completeness"]["complete_one_loop_neutrino_mass"])

# T3 eft1 llss isolation

"""Algebraic unit tests for validation/rge/wilson/ward_and_synthetic.py.

Synthetic tensor tests only; not end-to-end physical 16-model integration.
"""
import unittest
from types import SimpleNamespace
import numpy as np

from validation.rge.wilson.ward_and_synthetic import llss_to_llhh_quartic_source
from validation.rge.wilson.ward_and_synthetic import make_llss_off_beta
from validation.rge.wilson.ward_and_synthetic import summarize_model
from validation.rge.wilson.ward_and_synthetic import CASES
from validation.rge.wilson.ward_and_synthetic import make_cached_batch1_verifier
from validation.rge.wilson.ward_and_synthetic import ALLOWED_CACHED_BATCH1_SOURCE_MISMATCH
from Reports.plotting.LLSSIsolationReport import (
    OBSERVABLES, _build_heatmap_matrix, _rederive_heatmap_percentages, _render_heatmaps,
    _write_donor_report, _plot_style,
)


class TestSourceIsolation(unittest.TestCase):
    def setUp(self):
        self.basis = SimpleNamespace(nf=7, ns=6, higgs=(0, 1, 2, 3),
                                     leptons=((0, 1), (2, 3), (4, 5)))
        self.c = np.zeros((7, 7, 6, 6), complex)
        self.lam = np.zeros((6, 6, 6, 6), float)
        self.c[0, 2, 4, 5] = 3e-12
        self.c[2, 0, 4, 5] = 3e-12
        self.c[0, 2, 5, 4] = 3e-12
        self.c[2, 0, 5, 4] = 3e-12
        # lambda_[H0 H2 S4 S5] fully Bose symmetric
        from itertools import permutations
        for key in set(permutations((0, 2, 4, 5))):
            self.lam[key] = 0.1

    def test_source_contraction_and_support(self):
        result = llss_to_llhh_quartic_source(self.c, self.lam, self.basis)
        expected = 2 * 0.1 * 3e-12
        self.assertAlmostEqual(result[0, 2, 0, 2].real / expected, 1.0)
        self.assertAlmostEqual(result[2, 0, 2, 0].real / expected, 1.0)
        self.assertEqual(result[0, 2, 4, 5], 0)
        self.assertEqual(result[6, 0, 0, 2], 0)
        self.assertTrue(np.allclose(result, result.swapaxes(0, 1)))
        self.assertTrue(np.allclose(result, result.swapaxes(2, 3)))
        # Boundary LLHH alone must not generate an LLSS -> LLHH term.
        only_h = np.zeros_like(self.c)
        only_h[0, 0, 2, 2] = 1e-10
        self.assertEqual(np.max(abs(llss_to_llhh_quartic_source(only_h, self.lam, self.basis))), 0)

    def test_beta_isolation_leaves_every_other_term_intact(self):
        baseline = np.ones_like(self.c) * (2 + 1j)
        counter = {"calls": 0}

        def original(c, y, lam, gauge=(), *, variant=None):
            counter["calls"] += 1
            return {"scalar_pair": baseline.copy(),
                    "fermion_anomalous_dimension": 3 * baseline.copy()}, "fixture"

        capture = {}
        isolated = make_llss_off_beta(original, self.basis, capture=capture)
        result, tag = isolated(self.c, None, self.lam, variant="fixture")
        source = llss_to_llhh_quartic_source(self.c, self.lam, self.basis)
        self.assertTrue(np.allclose(result["scalar_pair"], baseline - source))
        self.assertTrue(np.array_equal(result["fermion_anomalous_dimension"], 3 * baseline))
        self.assertEqual(counter["calls"], 1)
        self.assertEqual(capture["rhs_calls"], 1)
        self.assertIn("LLSS_to_LLHH", tag)

    def test_three_way_attribution(self):
        # A clean synthetic example: all running is LLSS mixing, and the
        # finite scalar threshold is kept identical in all three cases.
        zz = np.eye(3, dtype=complex)
        data = {}
        for case in CASES:
            scale = {"W_FROZEN": 0, "LLSS_OFF": 0, "W_FULL": 4}[case]
            data[case] = {
                "matrices": {"eft1": scale * zz, "match": zz,
                             "smeft_ms": (scale + 1) * zz, "low": (scale + 1) * zz},
                "observables": {"dm21_sq_eV2": float((scale + 1)**2),
                                "dm31_sq_eV2": float((scale + 1)**2),
                                "sin2_theta12": 0.3, "sin2_theta13": 0.02,
                                "sin2_theta23": 0.5},
                "chi2": 0.0,
            }
        result, arrays = summarize_model(data)
        self.assertAlmostEqual(result["LLSS_fraction_norm"], 1)
        self.assertAlmostEqual(result["LLSS_all_Wilson_alignment_cosine"], 1)
        self.assertAlmostEqual(result["C5_LLSS_over_scalar_matching"], 4)
        self.assertAlmostEqual(result["dm21_sq_eV2_pct_vs_W_FROZEN"], 2400)
        self.assertAlmostEqual(result["dm21_sq_eV2_pct_LLSS_OFF_vs_W_FROZEN"], 0)
        self.assertAlmostEqual(result["dm21_sq_eV2_pct_LLSS_effect_vs_W_FROZEN"], 2400)
        self.assertTrue(np.array_equal(arrays["C5_effect_LLSS"], 4 * zz))


class TestHeatmapComparisons(unittest.TestCase):
    def _source_row(self, model):
        row = {"model": model, "status": "VALID_EXPLORATORY"}
        for obs in OBSERVABLES:
            row[f"{obs}_W_FROZEN"] = "2.0"
            row[f"{obs}_LLSS_OFF"] = "4.0"
            row[f"{obs}_W_FULL"] = "10.0"
            # Obsolete earlier-version percentage intentionally inconsistent:
            row[f"{obs}_pct_vs_LLSS_OFF"] = "9999"
        return row

    def test_common_frozen_denominator_and_columns(self):
        row = _rederive_heatmap_percentages([self._source_row("A_+0")])[0]
        obs = OBSERVABLES[0]
        self.assertEqual(row[f"{obs}_pct_vs_W_FROZEN"], 400.0)
        self.assertEqual(row[f"{obs}_pct_LLSS_OFF_vs_W_FROZEN"], 100.0)
        self.assertEqual(row[f"{obs}_pct_LLSS_effect_vs_W_FROZEN"], 300.0)
        a, models, labels = _build_heatmap_matrix([row], ("A_+0", "E_-4"))
        self.assertEqual(a.shape, (2, 10))
        self.assertEqual(models, ["A_+0", "E_-4"])
        self.assertAlmostEqual(a[0, 0], 400)
        self.assertAlmostEqual(a[0, 1], 100)
        self.assertTrue(np.isnan(a[1]).all())
        self.assertEqual(labels[0], "Running")
        self.assertEqual(labels[1], "Mixing off")

    def test_a4_and_dm2_reports_from_existing_observables(self):
        from pathlib import Path
        import tempfile
        import json
        converted = _rederive_heatmap_percentages([self._source_row("A_+0")])
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            _write_donor_report(out, converted, ("A_+0", "D_-2"), "A_-4", {})
            _write_donor_report(out, converted, ("A_+0", "D_-2"), "D_-2", {})
            a4 = out / "reports/eft1_llss_A_m4_report.md"
            d2 = out / "reports/eft1_llss_D_m2_report.md"
            self.assertTrue(a4.exists())
            self.assertTrue(d2.exists())
            self.assertIn("A(-4) donor", a4.read_text(encoding="utf-8"))
            self.assertIn("D(-2) donor", d2.read_text(encoding="utf-8"))
            self.assertIn("+400.000", a4.read_text(encoding="utf-8"))
            self.assertTrue((out / "reports/eft1_llss_D_m2_report.tex").exists())
            info = json.loads((out / "reports/eft1_llss_D_m2_summary.json").read_text())
            self.assertEqual(info["completed"], 1)
            self.assertEqual(info["blocked"], ["D_-2"])

    def test_default_matplotlib_font_and_style_validation(self):
        from types import SimpleNamespace
        opts = SimpleNamespace(axis_label_fontsize=13,
            bottom_tick_fontsize=9, top_tick_fontsize=12, y_tick_fontsize=11,
            cell_fontsize=7, colorbar_fontsize=10, figure_width=15,
            row_height=0.5, dpi=300)
        style = _plot_style(opts)
        self.assertNotIn("font_family", style)
        self.assertNotIn("math_fontset", style)
        self.assertEqual(style["cell_fontsize"], 7)
        opts.row_height = 0
        with self.assertRaisesRegex(ValueError, "row_height"):
            _plot_style(opts)

    def test_zero_denominator_blanks_both_columns(self):
        row = self._source_row("A_+0")
        row[f"{OBSERVABLES[0]}_W_FROZEN"] = "0.0"
        converted = _rederive_heatmap_percentages([row])[0]
        self.assertIsNone(converted[f"{OBSERVABLES[0]}_pct_vs_W_FROZEN"])
        self.assertIsNone(converted[f"{OBSERVABLES[0]}_pct_LLSS_OFF_vs_W_FROZEN"])
        array, _, _ = _build_heatmap_matrix([converted], ("A_+0",))
        self.assertTrue(np.isnan(array[0, :2]).all())

    def test_generates_heatmap_files(self):
        from pathlib import Path
        import tempfile
        converted = _rederive_heatmap_percentages([self._source_row("A_+0")])
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            _render_heatmaps(out, converted, ("A_+0", "E_-4"), "all16")
            self.assertTrue((out / "plots/all16_heatmap_percent.png").is_file())
            self.assertTrue((out / "plots/all16_heatmap_percent.pdf").is_file())
            self.assertTrue((out / "plots/all16_masssq_heatmap_percent.png").is_file())
            self.assertTrue((out / "plots/all16_mixing_heatmap_percent.png").is_file())
            self.assertTrue((out / "csv/all16_heatmap_table.csv").is_file())




class TestCachedBatch1Reuse(unittest.TestCase):
    def test_known_source_mismatch_accepted_and_recorded(self):
        calls = []
        known = ALLOWED_CACHED_BATCH1_SOURCE_MISMATCH[0]
        def fake_verifier(*args, strict_sources=True):
            calls.append(strict_sources)
            if strict_sources:
                raise ValueError("old source hash mismatch")
            # stand-in for repository's retained cached beta export validation
            return {"local_sources": {
                known: {"sha256": "newhash", "batch1_sha256": "oldhash",
                        "same_as_batch1": False, "required_for_B_reuse": True},
            }, "uv_export_sha256": "uv_validated", "eft1_export_sha256": "eft_validated"}
        audit = {}
        verifier = make_cached_batch1_verifier(fake_verifier, audit)
        response = verifier(None, None, "A_-4", {}, None, None)
        self.assertEqual(calls, [False])
        self.assertTrue(audit["cached_batch1_export_hashes_verified"])
        self.assertTrue(audit["batch1_source_mismatch_accepted_for_exploratory_use"])
        self.assertEqual(audit["batch1_source_mismatches"][known]["current_sha256"], "newhash")
        self.assertEqual(response["uv_export_sha256"], "uv_validated")

    def test_other_required_source_mismatch_blocked(self):
        def fake_verifier(*args, strict_sources=True):
            return {"local_sources": {
                "Lagrangian/model/T3ModelCatalog.wl": {"sha256": "a", "batch1_sha256": "b",
                     "same_as_batch1": False, "required_for_B_reuse": True}
            }}
        verifier = make_cached_batch1_verifier(fake_verifier, {})
        with self.assertRaisesRegex(ValueError, "unapproved Batch 1 source mismatches"):
            verifier(None, None, "A_-4", {}, None, None)

    def test_cached_beta_verification_failure_not_suppressed(self):
        def fake_verifier(*args, strict_sources=True):
            raise ValueError("Batch 1 cached uv JSON has changed")
        verifier = make_cached_batch1_verifier(fake_verifier, {})
        with self.assertRaisesRegex(ValueError, "cached uv JSON has changed"):
            verifier(None, None, "A_-4", {}, None, None)

# General t3 e f t1 wilson source transport

"""Tests for Stage18 numerical extra scalar-pair source transport."""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from validation.rge.wilson.GeneralT3ExtraWilsonTransport import (
    compile_stage17_sources, frozen_seed_flavor_contractions,
    integrate_source_over_eft1, run_stage18_model,
)


def certified(model='B_m1'):
    # These are synthetic, not the user's actual Stage17 Matchete coefficients.
    suffixes=((1,1),(1,2),(2,2),(3,3))
    expr='(lambdaHHdagS2S2+conjugate(lambdaHHdagS2S2))*conjugate(y2)**2/MF + (lambdaHHdagS1barS1bar+conjugate(lambdaHHdagS1barS1bar))*conjugate(y1)**2/(2*MF)'
    return {'status':'ExtraEFT1ScalarPairMixingDerived','model':model,
            'source_convention':'lambda_Matchete=-lambda_RGBeta, same named scalar field basis',
            'full_eft1_wilson_running_implemented':False,
            'extra_low_energy_neutrino_mass':None,
            'master_rge_term':'delta_beta_ijab^(1) = (1/2) sum_swap(a,b),c,d delta_lambda_abcd C_ijcd',
            'nonzero_weinberg_real_components':4,
            'components':[{'higgs_real_indices':list(k),'beta_16pi2_expression':expr} for k in suffixes]}


def test_compile_certified_sources_and_mapping():
    cs=compile_stage17_sources('B_m1',certified())
    assert len(cs)==4
    assert cs[0].higgs_pair==(1,1)
    yy=np.ones((3,3),dtype=complex)
    matrix=cs[0].evaluate(2+1j,3+2j,yy,yy)
    assert np.allclose(matrix,7*yy)


def test_full_flavor_lift_symmetric_and_heavy_weighted():
    m=np.array([2.,4.,8.])
    y1=np.array([[1,0,0],[2,0,0],[3,0,0]],dtype=complex)
    y2=np.zeros((3,3),dtype=complex)
    x1,x2=frozen_seed_flavor_contractions(m,y1,y2)
    expected=np.outer([1,2,3],[1,2,3])/2.
    assert np.allclose(x1,expected)
    assert np.allclose(x2,0)
    assert np.allclose(x1,x1.T)


def test_complex_yukawas_are_conjugated_without_hermitian_transpose():
    m=[100.,200.,300.]
    y1=np.diag([1+2j,2-1j,3j]);y2=np.eye(3)
    got,_=frozen_seed_flavor_contractions(m,y1,y2)
    assert abs(got[0,0]-(1-2j)**2/100)<1e-15
    assert got[0,1]==0


def test_unmatched_model_rejected():
    with pytest.raises(ValueError,match='Stage17'):
        compile_stage17_sources('C_m1',certified('B_m1'))


def test_mixed_yukawa_monomials_refused():
    p=certified()
    p['components'][0]['beta_16pi2_expression']='conjugate(y1)*conjugate(y2)*lambdaHHdagS2S2/MF'
    with pytest.raises(ValueError,match='Yukawa monomial'):
        compile_stage17_sources('B_m1',p)


def test_nonlinear_quartic_rejected():
    p=certified()
    p['components'][0]['beta_16pi2_expression']='lambdaHHdagS2S2**2*conjugate(y2)**2/MF'
    with pytest.raises(ValueError,match='linear'):
        compile_stage17_sources('B_m1',p)


def test_unresolved_symbol_rejected():
    p=certified()
    p['components'][0]['beta_16pi2_expression']='unknown*lambdaHHdagS2S2*conjugate(y2)**2/MF'
    with pytest.raises(ValueError,match='Unsupported symbols'):
        compile_stage17_sources('B_m1',p)


def test_tree_seed_not_constant_in_extra_coupling():
    p=certified()
    p['components'][0]['beta_16pi2_expression']='conjugate(y2)**2/MF'
    with pytest.raises(ValueError,match='zero at zero'):
        compile_stage17_sources('B_m1',p)


class FakeEFT:
    def __init__(self,mus,l2,l1):
        self.mu_gev=np.asarray(mus,dtype=float)
        self.states=[SimpleNamespace(
            mu_gev=float(mu), lambdaHHdagS2S2=complex(l2[i]),
            lambdaHHdagS1barS1bar=complex(l1[i]),
            representation=SimpleNamespace(shared_scalar=False,d_s1=2,d_s2=2,alpha=-1))
                     for i,mu in enumerate(mus)]
    def state_at_index(self,k):return self.states[k]


def test_integrated_constant_source_sign_and_units():
    mu=np.geomspace(4000,1000,17)
    t=FakeEFT(mu,np.full(17,2.+0j),np.full(17,3.+0j))
    cs=compile_stage17_sources('B_m1',certified())
    y1=np.zeros((3,3),complex);y2=np.zeros((3,3),complex)
    y1[0,0]=1j;y2[0,0]=2
    out=integrate_source_over_eft1(cs,t,np.array([100.,200.,300.]),y1,y2)
    # f1=(lambda1+conj)/2=3, f2=(lambda2+conj)=4.
    # conj(i)^2/100=-.01 ; conj(2)^2/100=.04 -> beta=.13 GeV^-1.
    expected=.13*np.log(1000/4000)/(16*np.pi**2)
    got=out['higgs_real_components'][0]['integrated_delta_C_ijab_gev_inverse']
    assert got['real'][0][0]==pytest.approx(expected,rel=1e-12)
    assert got['imag'][0][0]==pytest.approx(0.,abs=1e-17)
    assert out['extra_physical_c5_at_mu_s'] is None
    assert out['extra_neutrino_mass_low_ev'] is None


def test_time_linear_source_simpson_exact():
    mus=np.geomspace(4000,1000,17); t=np.log(mus/mus[0])
    l2=2.0+3.0*t; l1=np.zeros(17)
    fake=FakeEFT(mus,l2,l1)
    cs=compile_stage17_sources('B_m1',certified())
    y=np.zeros((3,3),complex);y[0,0]=1
    out=integrate_source_over_eft1(cs,fake,np.array([100.,200.,300.]),np.zeros_like(y),y)
    lo=np.log(1000/4000)
    # beta = (4+6*t)/100, integral=(4*lo+3*lo^2)/100/16pi^2
    expected=(4*lo+3*lo**2)/(100*16*np.pi**2)
    got=out['higgs_real_components'][0]['integrated_delta_C_ijab_gev_inverse']['real'][0][0]
    assert got==pytest.approx(expected,rel=1e-12)


def test_insufficient_or_bad_scales_fail_closed():
    cs=compile_stage17_sources('C_m1',certified('C_m1'))
    y=np.eye(3)
    for mus in [np.geomspace(4000,1000,4),np.geomspace(4000,1000,6),np.array([4000,3000,3100,2000,1000])]:
        fake=FakeEFT(mus,np.ones(len(mus)),np.ones(len(mus)))
        with pytest.raises(ValueError,match='odd'):
            integrate_source_over_eft1(cs,fake,np.array([1.,2.,3.]),y,y)


def test_bad_nsave_rejected_early():
    with pytest.raises(ValueError,match='n_save'):
        run_stage18_model('B_m1',{}, {}, {},certified(), n_save=12)


def test_invalid_matrix_and_mass_rejected():
    with pytest.raises(ValueError,match='positive'):
        frozen_seed_flavor_contractions(np.array([0.,1.,2.]),np.eye(3),np.eye(3))
    with pytest.raises(ValueError,match='3x3'):
        frozen_seed_flavor_contractions(np.array([1.,2.,3.]),np.eye(2),np.eye(3))


def test_real_stage17_reports_if_available():
    import json
    for model in ('B_m1','C_m1'):
        path=ROOT/'output/general_t3_stage17'/f'{model}_extra_eft1_scalar_pair_beta.json'
        if not path.exists():
            pytest.skip('Actual Stage17 reports are only in user local repository')
        parsed=compile_stage17_sources(model,json.loads(path.read_text(encoding='utf-8-sig')))
        assert len(parsed)==4
        for c in parsed:
            x=c.evaluate(1e-12+2e-12j,3e-12-1e-12j,np.eye(3)*1e-15,np.eye(3)*1e-15)
            assert x.shape==(3,3)

# General t3 weinberg source transport

"""Stage19 source-selected Weinberg projection tests (no production code changed)."""
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pytest
import sympy as sp

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from validation.rge.wilson import GeneralT3ExtraWilsonTransport as mod


def checked_normalization():
    return {'status':'ProductionDirectC5NormalizationVerified'}


def checked_certificate(model='B_m1'):
    return {'status':'FullExtraWeinbergTensorProjectionVerified',
            'model':model,'independent_components_verified':30,'all_component_residuals_zero':True}


def source_payload(model='B_m1',scale=1e-26):
    k=np.array([[1+2j,2+0.5j,0.7-2j],[2+0.5j,-1j,3+2j],[.7-2j,3+2j,0.5j]])*scale
    t=mod._analytic_mixed_template()
    return {'status':mod.STAGE18_STATUS,'model':model,
            'extra_source_only':True,'eft1_wilson_seed_frozen_at_mu_F':True,
            'full_eft1_wilson_anomalous_dimension_implemented':False,
            'higgs_real_components':[
                {'higgs_real_indices':list(pair),
                 'integrated_delta_C_ijab_gev_inverse':{'real':(z*k).real.tolist(),
                                                      'imag':(z*k).imag.tolist()}}
                 for pair,z in t.items()]}, k


def test_template_matches_production_polynomial_and_derivative_factor():
    r=sp.symbols('r1:5',real=True)
    nu,e=sp.symbols('nu e')
    hp=(r[0]+sp.I*r[1])/sp.sqrt(2)
    h0=(r[2]+sp.I*r[3])/sp.sqrt(2)
    poly=(nu*h0-e*hp)**2
    for (a,b),ratio in mod._analytic_mixed_template().items():
        got=sp.diff(poly,nu,e,r[a-1],r[b-1])/4
        assert sp.simplify(got-sp.sympify(ratio))==0


def test_integration_projects_correct_complex_symmetric_matrix():
    payload,expected=source_payload()
    got,report=mod.project_stage18_integral(payload,'B_m1',checked_certificate(),checked_normalization())
    assert np.allclose(got,expected,atol=1e-40,rtol=1e-14)
    assert report['projection_relative_residual']<1e-13
    assert report['complete_two_loop_prediction'] is False


def test_projection_zero_source_is_zero():
    payload,expected=source_payload(scale=0)
    got,report=mod.project_stage18_integral(payload,'B_m1',checked_certificate(),checked_normalization())
    assert np.count_nonzero(got)==0
    assert report['projection_relative_residual']==0


def test_integration_rejects_wrong_relative_phase():
    payload,_=source_payload()
    c=payload['higgs_real_components'][1]['integrated_delta_C_ijab_gev_inverse']
    c['real'],c['imag']=[[-v for v in row] for row in c['real']],[[-v for v in row] for row in c['imag']]
    with pytest.raises(ValueError,match='phase/sign'):
        mod.project_stage18_integral(payload,'B_m1',checked_certificate(),checked_normalization())


def test_integration_rejects_missing_complex_component():
    payload,_=source_payload()
    payload['higgs_real_components'].pop()
    with pytest.raises(ValueError,match='four'):
        mod.project_stage18_integral(payload,'B_m1',checked_certificate(),checked_normalization())


def test_integration_rejects_unsupported_component():
    payload,_=source_payload()
    payload['higgs_real_components'][0]['higgs_real_indices']=[1,1]
    with pytest.raises(ValueError,match='support'):
        mod.project_stage18_integral(payload,'B_m1',checked_certificate(),checked_normalization())


def test_integration_rejects_wrong_model_and_certificate():
    payload,_=source_payload()
    with pytest.raises(ValueError,match='Stage18'):
        mod.project_stage18_integral(payload,'C_m1',checked_certificate('C_m1'),checked_normalization())
    with pytest.raises(ValueError,match='certificates'):
        mod.project_stage18_integral(payload,'B_m1',checked_certificate('C_m1'),checked_normalization())


def test_integration_rejects_unrecognized_source_ode():
    payload,_=source_payload()
    payload['extra_source_only']=False
    with pytest.raises(ValueError,match='single-insertion'):
        mod.project_stage18_integral(payload,'B_m1',checked_certificate(),checked_normalization())


def test_production_normalization_positive_and_negative_b_c():
    for sign in (1,-1):
        prefactor=f'{sign*4}*sqrt(3)*lambdaT3/3' if sign==1 else '-4*lambdaT3/3'
        b=f'{prefactor}*conjugate(y1)*conjugate(y2)/MF'
        r={'status':'Success','weinberg_subspace_validation':{'matches_weinberg_subspace':True,'beta_kappa_16pi2':b}}
        f={'status':'Success','combined':{'ready_for_physical_majorana_numerics':True},
           'direct_running_contribution':{'manifestly_symmetric_under_pq':True,
                                          'raw_expression':f'({prefactor}*log(MS/MF))*C12[p,q]'}}
        assert mod.verify_production_c5_normalization(r,f)['direct_running_log_coefficient_equals_beta_kappa']


def test_production_normalization_rejects_factor_or_sign_error():
    r={'status':'Success','weinberg_subspace_validation':{'matches_weinberg_subspace':True,'beta_kappa_16pi2':'a*conjugate(y1)*conjugate(y2)/MF'}}
    f={'status':'Success','combined':{'ready_for_physical_majorana_numerics':True},
       'direct_running_contribution':{'manifestly_symmetric_under_pq':True,
                                      'raw_expression':'(-a*log(MS/MF))*C12[p,q]'}}
    with pytest.raises(ValueError,match='mismatch'):
        mod.verify_production_c5_normalization(r,f)


def test_production_normalization_rejects_unsuccessful_final_matching():
    with pytest.raises(ValueError,match='certificate'):
        mod.verify_production_c5_normalization({}, {})


def test_full_symbolic_certification_uses_all_thirty_components(monkeypatch):
    # A fast synthetic module-level test; the real Matchete seed is tested on Windows.
    from itertools import combinations_with_replacement
    template={}
    k=sp.Symbol('k')
    for i,j in combinations_with_replacement((1,2),2):
        for a,b in combinations_with_replacement((1,2,3,4),2):
            # Exact template is nonzero for precisely six (nu,nu)/(e,e) plus
            # four (nu,e) entries. Synthetic has only mixed support.
            if (i,j)==(1,2) and (a,b) in mod._analytic_mixed_template():
                template[(i,j,a,b)]=sp.nsimplify(mod._analytic_mixed_template()[(a,b)])
    monkeypatch.setattr(mod,'_production_template',lambda:template)
    monkeypatch.setattr(mod,'real_quartic_entries',lambda:{})
    monkeypatch.setattr(mod,'extra_scalar_pair_component',lambda quartic,w,i,j,a,b:sp.simplify(k*template.get((i,j,a,b),0)))
    import types
    fake=types.ModuleType('RGE.running.intermediate.tensors.WilsonTensorAdapter')
    fake.build_eft1_wilson_tensor=lambda *a,**kw:object()
    monkeypatch.setitem(sys.modules,'RGE.running.intermediate.tensors.WilsonTensorAdapter',fake)
    source={'status':'ExtraEFT1ScalarPairMixingDerived','model':'B_m1',
            'components':[{'higgs_real_indices':list(pair),
                           'beta_16pi2_expression':sp.sstr(k*val)} for pair,val in mod._analytic_mixed_template().items()]}
    cert=mod.verify_full_seed_weinberg_projection('B_m1',{},source)
    assert cert['independent_components_verified']==30
    assert cert['all_component_residuals_zero'] is True
    source['components'][0]['beta_16pi2_expression']='3*k'
    with pytest.raises(ValueError,match='Stage17 tensor component'):
        mod.verify_full_seed_weinberg_projection('B_m1',{},source)


def test_full_symbolic_rejects_non_weinberg_component(monkeypatch):
    from itertools import combinations_with_replacement
    import types
    k=sp.Symbol('k')
    template={(1,2,*pair):sp.nsimplify(value)
              for pair,value in mod._analytic_mixed_template().items()}
    monkeypatch.setattr(mod,'_production_template',lambda:template)
    monkeypatch.setattr(mod,'real_quartic_entries',lambda:{})
    # Deliberately introduce one extra nu-nu HH tensor entry unsupported by the
    # certified template; checking only four (nu,e) components would miss it.
    def beta(quartic,w,i,j,a,b):
        return sp.simplify(k*template.get((i,j,a,b),0) +
                           (k if (i,j,a,b)==(1,1,3,3) else 0))
    monkeypatch.setattr(mod,'extra_scalar_pair_component',beta)
    fake=types.ModuleType('RGE.running.intermediate.tensors.WilsonTensorAdapter')
    fake.build_eft1_wilson_tensor=lambda *a,**kw:object()
    monkeypatch.setitem(sys.modules,'RGE.running.intermediate.tensors.WilsonTensorAdapter',fake)
    source={'status':'ExtraEFT1ScalarPairMixingDerived','model':'B_m1',
            'components':[{'higgs_real_indices':list(pair),
                           'beta_16pi2_expression':sp.sstr(k*val)}
                          for pair,val in mod._analytic_mixed_template().items()]}
    with pytest.raises(ValueError,match='NOT pure Weinberg'):
        mod.verify_full_seed_weinberg_projection('B_m1',{},source)


def test_local_stage18_if_available():
    import json
    p=ROOT/'output/general_t3_stage18/B_m1_extra_eft1_wilson_source_integral.json'
    if not p.exists():pytest.skip('Actual Stage18 reports only in user local repository')
    j=json.loads(p.read_text(encoding='utf-8-sig'))
    assert len(j['higgs_real_components'])==4
    assert j['status']==mod.STAGE18_STATUS
