"""Regression checks for consolidated UV diagnostics (not native certification)."""
from pathlib import Path
import subprocess
import sys

import pytest

from validation.lagrangian import UVScalarValidation as scalar
from validation.lagrangian import UVNativeValidation as native
from validation.lagrangian import YukawaValidation as yukawa

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("check", [
    scalar.closure_self_test, scalar.evidence_self_test, scalar.exact_self_test,
    native.cg_self_test, native.triplet_self_test, native.symbolic_self_test,
    native.dirac_mass_self_test,
    yukawa.ward_self_test, yukawa.normalization_self_test,
    yukawa.action_self_test, yukawa.spinor_self_test,
], ids=lambda f: f.__module__.split(".")[-1] + "." + f.__name__)
def test_retained_validation_self_tests(check):
    check()


@pytest.mark.parametrize("module,mode", [
    ("UVScalarValidation", "closure"), ("UVScalarValidation", "exact"),
    ("UVNativeValidation", "cg"), ("UVNativeValidation", "dirac-mass"),
    ("YukawaValidation", "ward"), ("YukawaValidation", "normalization"),
])
def test_validation_cli_dispatch(module, mode):
    command = [sys.executable, str(ROOT / "validation" / "lagrangian" / (module + ".py")),
               mode, "--help"]
    result = subprocess.run(command, cwd=ROOT, text=True, capture_output=True, timeout=60)
    assert result.returncode == 0, result.stderr
    assert "--self-test" in result.stdout
    assert "--all" in result.stdout


def test_current_native_registry_does_not_need_retired_report(tmp_path):
    expected = "eps[SU2L[fund], t3ry2, t3ry3]"
    probe = {
        "extra_registration_source": "T3RGBetaAddGeneralFermionYukawas",
        "registered_yukawas_before": 5, "registered_yukawas_after": 6,
        "native_extra_same_invariant_as_baseline": True,
        "rgbeta_native_ward_invoked": False,
    }
    checked = [{"invariant_inputform": expected}, {"invariant_inputform": expected}]
    yukawa.verify_action_registry(tmp_path, probe, checked)
    for field, value in [
        ("registered_yukawas_after", 5),
        ("native_extra_same_invariant_as_baseline", False),
        ("rgbeta_native_ward_invoked", True),
    ]:
        with pytest.raises(yukawa.BridgeError):
            yukawa.verify_action_registry(tmp_path, dict(probe, **{field: value}), checked)
    with pytest.raises(yukawa.BridgeError):
        yukawa.verify_action_registry(tmp_path, probe,
                                      [checked[0], {"invariant_inputform": "wrong"}])
    # A legacy prefactor-only file cannot satisfy the registry check alone.
    with pytest.raises(yukawa.BridgeError, match="Missing prior native evidence"):
        yukawa.verify_action_registry(tmp_path, {}, checked)


def test_native_modes_keep_package_initialization_before_symbol_use():
    lag = ROOT / "validation" / "lagrangian"
    uv = (lag / "NativeUVValidation.wl").read_text(encoding="utf-8")
    rg = (lag / "NativeRGBetaValidation.wl").read_text(encoding="utf-8")
    assert uv.count('Needs["Matchete`"]') == 1
    assert uv.index('Needs["Matchete`"]') < uv.index("GetCGTensor[name]")
    for mode in ("cg", "extra-cg", "z2", "spinor"):
        assert f'If[$T3DiagnosticMode==="{mode}",' in uv
    assert uv.count("T3DiagnosticCG[name_Symbol") == 1
    assert rg.count('Needs["RGBeta`"]') == 1
    assert rg.index('Needs["RGBeta`"]') < rg.index("NOne[sym_Symbol")
    for mode in ("normalization", "triplet", "dirac-mass"):
        assert f'If[$T3DiagnosticMode==="{mode}",' in rg
    assert "T3RGBetaAddGeneralFermionYukawas[d1,d2,df,yF]" in rg
    assert "AddYukawa[extra" not in rg
