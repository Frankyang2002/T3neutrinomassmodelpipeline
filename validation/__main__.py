"""Single, read-only catalogue and dispatch entry point for validation checks.

The check itself owns its input contract and scientific status. This dispatcher
does not turn successful execution into physical certification or combine
incompatible results. Native checks always execute in a fresh process.
"""
from __future__ import annotations

import argparse
import ast
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from common.T3Model import ALL_MODELS, CLASS_DIMS

ROOT = Path(__file__).resolve().parents[1]
VALIDATION = ROOT / "validation"
# These named modes replaced separate source files. Arguments remain owned by
# the original independent calculation, not by a second pipeline.
ALIASES = {
    'conventions/spinor/raw_llhh': ('validation.conventions.spinor.boundary', '_v59_entry_raw_llhh'),
    'direct_uv/BuildT3DirectOneLoopInputs': ('validation.direct_uv.runner', '_v59_entry_BuildT3DirectOneLoopInputs'),
    'rge/c5_llss_mixing': ('validation.rge.wilson.SourceResponse', '_v59_entry_c5_llss_mixing'),
    'matching/fermion/inventory': ('validation.matching.fermion.hard_matching', '_v59_entry_inventory'),
    'matching/RunGeneralT3Observable': ('validation.matching.ReferenceContracts', '_v59_entry_RunGeneralT3Observable'),
    'rge/background/RunSourceAuditedBenchmark': ('validation.rge.background.runner', '_v59_entry_RunSourceAuditedBenchmark'),
    'matching/fermion/RunGeneralDMinus2Stage1': ('validation.matching.scalar.RunGeneralDMinus2ScalarThreshold', '_v59_entry_RunGeneralDMinus2Stage1'),

    'conventions/group_theory/ValidatePortalQuarticFactors': ('validation.conventions.group_theory.PortalQuarticFactors', '_v59_entry_ValidatePortalQuarticFactors'),
    'conventions/group_theory/ValidateDirectWeinbergGroupFactors': ('validation.conventions.group_theory.c12_group_factors', '_v59_entry_ValidateDirectWeinbergGroupFactors'),
    'conventions/group_theory/T3BCSU2ComponentEquivalence': ('validation.conventions.group_theory.bc_quartic_covariance', '_v59_entry_T3BCSU2ComponentEquivalence'),
    'conventions/group_theory/YukawaGroupFactors': ('validation.conventions.group_theory.YukawaBetaGroupFactors', '_v59_entry_YukawaGroupFactors'),
    'conventions/spinor/a_minus4_connected_amplitude_gate': ('validation.conventions.spinor.a_minus4_boundary_verify', '_v59_entry_a_minus4_connected_amplitude_gate'),
    'lagrangian/AuditFull16GeneralSymbolicPhysics': ('validation.lagrangian.cg_diagnostics', '_v59_entry_AuditFull16GeneralSymbolicPhysics'),
    'lagrangian/GenerateGeneralScalarWLManifest': ('validation.lagrangian.UVScalarValidation', '_v59_entry_GenerateGeneralScalarWLManifest'),
    'matching/fermion/bc_native_action': ('validation.lagrangian.bc_registered_cg', '_v59_entry_bc_native_action'),
    'matching/RunGeneralT3NumericalC5': ('validation.matching.NativeCoefficients', '_v59_entry_RunGeneralT3NumericalC5'),
    'matching/CheckT3All16SignedBaselinePortal': ('validation.matching.fixed_order_references', '_v59_entry_CheckT3All16SignedBaselinePortal'),
    'matching/AuditT3SavedStudyScalarBoundaries': ('validation.matching.normalisation_checks', '_v59_entry_AuditT3SavedStudyScalarBoundaries'),
    'matching/fermion/RunGeneralT3EFT1HardPoleAudit': ('validation.matching.fermion.NativeLaurent', '_v59_entry_RunGeneralT3EFT1HardPoleAudit'),
    'matching/fermion/RunT3All16IndexedLLSS': ('validation.matching.fermion.RunT3GeneralFThresholdBatch', '_v59_entry_RunT3All16IndexedLLSS'),
    'matching/fermion/RunT3GeneralMixedWilsonTensor': ('validation.matching.fermion.MixedFermionThreshold', '_v59_entry_RunT3GeneralMixedWilsonTensor'),
    'matching/fermion/RunT3BCMajoranaLLSSQuarticAudit': ('validation.matching.fermion.bc_majorana_llss', '_v59_entry_RunT3BCMajoranaLLSSQuarticAudit'),
    'matching/fermion/RunT3D2NativeLLSSAudit': ('validation.matching.fermion.CheckT3All16LLSSQuartic', '_v59_entry_RunT3D2NativeLLSSAudit'),
    'matching/scalar/RunT3GeneralMatcheteMatching': ('validation.matching.fermion.reference_kernels', '_v59_entry_RunT3GeneralMatcheteMatching'),
    'matching/RunT3BCMassEigenYukawaC5Handoff': ('validation.matching.scalar.MassBasisValidation', '_v59_entry_RunT3BCMassEigenYukawaC5Handoff'),
    'matching/scalar/VerifyA2BilinearNormalization': ('validation.matching.scalar.VerifySixT3SelfBilinearBatch', '_v59_entry_VerifyA2BilinearNormalization'),
    'matching/scalar/majorana_renormalisable_matching': ('validation.matching.fermion.FiniteCorrections', '_v59_entry_majorana_renormalisable_matching'),
    'rge/background/RunGeneralT3GeneralQuarticRGBeta': ('validation.rge.background.GeneralT3ScalarRGState', '_v59_entry_RunGeneralT3GeneralQuarticRGBeta'),
    'rge/background/T3GeneralYukawaCoupledUV': ('validation.rge.background.GeneralT3CoupledUV', '_v59_entry_T3GeneralYukawaCoupledUV'),
    'rge/background/FermionThresholdHandoff': ('validation.rge.background.IntermediateEFTRunning', '_v59_entry_FermionThresholdHandoff'),
    'rge/background/RunT3All16CoupledLLSS': ('validation.rge.background.runner', '_v59_entry_RunT3All16CoupledLLSS'),
    'rge/AuditT3BCNativeQuarticMassBasis': ('validation.rge.VerifyT3BCSU2Basis', '_v59_entry_AuditT3BCNativeQuarticMassBasis'),
    'rge/bc_quartic_invariants': ('validation.rge.native_quartic_action', '_v59_entry_bc_quartic_invariants'),
    'rge/wilson/RunT3GeneralOrderedWilsonTensor': ('validation.rge.wilson.RunT3GeneralWilsonBoundary', '_v59_entry_RunT3GeneralOrderedWilsonTensor'),
    'rge/wilson/c5_mixing_workflows': ('validation.rge.wilson.FixedOrderWilsonReference', '_v59_entry_c5_mixing_workflows'),
    'rge/wilson/wilson_evolution': ('validation.rge.wilson.TransportReference', '_v59_entry_wilson_evolution'),
    'rge/wilson/RunT3EFT1LLSSIsolation': ('validation.rge.wilson.ward_and_synthetic', '_v59_entry_RunT3EFT1LLSSIsolation'),

    'direct_uv/RunT3DirectOneLoop': ('validation.direct_uv.runner', 'component_main'),
    'matching/scalar/RunGeneralT3MassEigenMatchete': ('validation.matching.scalar.MassBasisValidation', 'main'),
    'matching/scalar/RunGeneralT3MixedScalarMassBasis': ('validation.matching.scalar.MassBasisValidation', 'rotation_main'),
    'matching/scalar/VerifyT3BCMixedBilinearMap': ('validation.matching.scalar.bc_mass_checks', 'bilinear_main'),
    'lagrangian/RunGeneralT3QuadraticMatcheteAudit': ('validation.lagrangian.QuadraticValidation', 'main'),
    'lagrangian/RunSixSelfBilinearEigenAudit': ('validation.lagrangian.QuadraticValidation', 'eigen_entry'),

    "direct_uv/source-charge-audit": ("validation.direct_uv.runner", "charge_audit_main"),
    "direct_uv/scalar-quadratic": ("validation.direct_uv.ReviewNativeMajoranaLoop", "scalar_quadratic_main"),
    "conventions/scaling-audit": ("validation.conventions.convention_ledger", "scaling_audit_main"),
}
# Individual native probe modes share a physical driver; each is a fresh process.
NATIVE_ACTION_MODES = {'cc': 'RunPhysicalB1CCConventionProbe.wl', 'action': 'RunPhysicalB1MatcheteAction.wl', 'flavour-mass': 'RunPhysicalB1NativeFlavourMassContract.wl', 'spinor': 'RunPhysicalB1SpinorConventionNative.wl', 'ade-action': 'RunTrackBADENativeAction.wl'}
NATIVE_GEOMETRY_MODES = {'covariance': 'ExportGeneralT3SU2NativeCovariance.wl', 'corrected-covariance': 'ExportGeneralT3BCQuarticCovarianceCorrection.wl', 'assembly': 'ExportGeneralT3NativeQuarticAssembly.wl', 'triplet': 'ExportGeneralT3NativeTripletStructure.wl'}
NATIVE_COMPONENT_MODES = {'lagrangian/ProbeT3BCMatchete110101RegisteredCG.wl': ('native/matchete/NativeQuarticAction.wl', 'registered-cg'), 'matching/ProbeT3BCMatchete110101Action.wl': ('native/matchete/NativeQuarticAction.wl', 'action'), 'matching/ProbeT3BCNativeLam110101Coefficients.wl': ('native/rgbeta/NativeComponentProbes.wl', 'quartic'), 'rge/ProbeT3BCMixedBilinearRGBeta.wl': ('native/rgbeta/NativeComponentProbes.wl', 'bilinear')}
# Included fragments require caller-defined variables, not a standalone kernel.
NATIVE_INCLUDE_NAMES = {
    "RGBetaNativeAccess.wl", "T3RGETensorExport.wl", "ComplexEigenstateChecks.wl",
    "MixedThresholdDiagnostics.wl", "ThresholdDiagnostics.wl",
    "DirectMassBasisReference.wl", "PartialHardSoftMatching.wl",
    "ScalarThresholdProfile.wl", "GeneralScalarVerifiedQuartics.wl",
}


def registry() -> dict[str, tuple[str, ...]]:
    """Discover explicit executable entry points, with no imports or execution."""
    entries = {}
    for path in sorted(VALIDATION.rglob("*.py")):
        if path.name.startswith("__"):
            continue
        tree = ast.parse(path.read_text(encoding="utf-8-sig"))
        def cli_guard(node):
            if not isinstance(node, ast.If):
                return False
            expression = ast.unparse(node.test)
            return "__name__" in expression and "__main__" in expression and "__package__" not in expression
        if not any(cli_guard(node) for node in tree.body):
            continue
        rel = path.relative_to(VALIDATION).with_suffix("").as_posix()
        module = ".".join(path.relative_to(ROOT).with_suffix("").parts)
        entries[rel] = (sys.executable, "-B", "-m", module)
    for path in sorted(VALIDATION.rglob("*.wl")):
        if path.name in NATIVE_INCLUDE_NAMES:
            continue
        source = path.read_text(encoding="utf-8-sig")
        if "$ScriptCommandLine" not in source:
            continue
        rel = path.relative_to(VALIDATION).as_posix()
        entries[rel] = ("wolframscript", "-file", str(path))
    for mode, old_name in NATIVE_ACTION_MODES.items():
        command = ("wolframscript", "-file", str(VALIDATION / "native/matchete/NativeActionProbes.wl"), mode)
        entries["native/matchete/action-probe/" + mode] = command
        entries["native/matchete/" + old_name] = command
    for mode, old_name in NATIVE_GEOMETRY_MODES.items():
        command = ("wolframscript", "-file", str(VALIDATION / "native/rgbeta/NativeQuarticGeometry.wl"), mode)
        entries["native/rgbeta/quartic-geometry/" + mode] = command
        entries["native/rgbeta/" + old_name] = command
    for original, (driver, mode) in NATIVE_COMPONENT_MODES.items():
        command = ("wolframscript", "-file", str(VALIDATION / driver), mode)
        entries[original] = command
        entries[driver.removesuffix(".wl") + "/" + mode] = command
    alias_code = (
        "import importlib,sys; m,f=sys.argv[1:3]; "
        "sys.argv=[m,*sys.argv[3:]]; "
        "raise SystemExit(getattr(importlib.import_module(m),f)())"
    )
    for name, (module, function) in ALIASES.items():
        entries[name] = (sys.executable, "-B", "-c", alias_code, module, function)
    return entries


def background_commands(stage: str, models: tuple[str, ...], directory: Path,
                        *, summary: bool = False) -> list[tuple[str, ...]]:
    """Plan native export plus historical-format independent background reference.

    This replaces only the two removed PowerShell wrappers. No matching or
    physical C5 is asserted. The A(+0) UV reference uses its distinct saved
    format; every other UV model uses the general reference format.
    """
    if stage not in ("uv", "eft1"):
        raise ValueError("stage must be uv or eft1")
    if not models or len(set(models)) != len(models) or any(m not in ALL_MODELS for m in models):
        raise ValueError("expected distinct registered T3 models")
    folder = directory.resolve()
    commands = []
    for model in models:
        family, alpha_text = model.split("_")
        alpha = int(alpha_text)
        tag = model.replace("+", "p").replace("-", "m")
        if stage == "uv":
            a0 = model == "A_+0"
            name = ("stage30_A_p0_full_uv_betas.json" if a0
                    else f"stage31_{tag}_full_uv_betas.json")
            beta = folder / name
            commands.append(("wolframscript", "-file",
                             str(VALIDATION / "native/rgbeta/ExportGeneralUVBetas.wl"), model, str(beta)))
            command = (sys.executable, "-B", "-m",
                       "validation.rge.background.coupled_uv_reference",
                       "CoupledA0UVRunning" if a0 else "CoupledUVRunning",
                       "--input-dir", str(folder))
            if a0:
                command += ("--betas", str(beta), "--output",
                            str(folder / "stage30_A_p0_coupled_uv_running.json"))
            else:
                command += ("--model", model)
            commands.append(command)
        else:
            beta = folder / f"stage34_{tag}_eft1_full_betas.json"
            token = f"m{-alpha}" if alpha < 0 else str(alpha)
            commands.append(("wolframscript", "-file",
                             str(VALIDATION / "native/rgbeta/ExportGeneralEFT1Betas.wl"),
                             *(str(x) for x in CLASS_DIMS[family]), token, str(beta)))
            commands.append((sys.executable, "-B", "-m",
                             "validation.rge.background.IntermediateEFTRunning",
                             "--model", model, "--input-dir", str(folder)))
    if summary:
        if set(models) != set(ALL_MODELS):
            raise ValueError("summary requires all 16 registered cases")
        module = ("validation.rge.background.coupled_uv_reference" if stage == "uv"
                  else "validation.rge.background.IntermediateEFTRunning")
        sub = ("CoupledUVRunning",) if stage == "uv" else ()
        commands.append((sys.executable, "-B", "-m", module, *sub,
                         "--summary", "--input-dir", str(folder)))
    return commands


def execute(command: tuple[str, ...]) -> int:
    if command[0] == "wolframscript" and shutil.which("wolframscript") is None:
        raise RuntimeError("wolframscript is required for this native check")
    return subprocess.run(command, cwd=ROOT, env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"},
                          check=False).returncode


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    listing = sub.add_parser("list", help="List independent checks without importing or running them")
    listing.add_argument("--suite", choices=tuple(sorted({p.name for p in VALIDATION.iterdir() if p.is_dir()})))
    run = sub.add_parser("run", help="Run one registered check; pass its own options after --")
    run.add_argument("check")
    run.add_argument("arguments", nargs=argparse.REMAINDER)
    batch = sub.add_parser("background", help="Preview or run explicit native UV/EFT1 background reference")
    batch.add_argument("--stage", choices=("uv", "eft1"), required=True)
    batch.add_argument("--model", choices=("all", *ALL_MODELS), required=True)
    batch.add_argument("--input-dir", type=Path, default=ROOT / "output/general_t3_stage22")
    batch.add_argument("--summary", action="store_true")
    batch.add_argument("--execute", action="store_true", help="Run the previewed commands; native beta outputs must not already exist")
    args = parser.parse_args(argv)
    try:
        if args.action == "list":
            for name in registry():
                if args.suite is None or name.startswith(args.suite + "/"):
                    print(name)
            return 0
        if args.action == "run":
            command = registry().get(args.check)
            if command is None:
                parser.error("Unknown check; use validation list")
            rest = args.arguments[1:] if args.arguments[:1] == ["--"] else args.arguments
            return execute((*command, *rest))
        selected = tuple(ALL_MODELS) if args.model == "all" else (args.model,)
        commands = background_commands(args.stage, selected, args.input_dir, summary=args.summary)
        print(json.dumps({"candidate_only": True, "stage": args.stage,
                          "models": selected, "commands": commands}, indent=2))
        if not args.execute:
            return 0
        # Native export scripts delete existing destination files. Refuse to
        # invoke them if the selected output already exists.
        for command in commands:
            if command[0] == "wolframscript" and Path(command[-1]).exists():
                parser.error("Refusing to overwrite existing native beta evidence: " + command[-1])
        args.input_dir.mkdir(parents=True, exist_ok=True)
        for command in commands:
            result = execute(command)
            if result != 0:
                return result
        return 0
    except (OSError, RuntimeError, ValueError) as exc:
        parser.exit(2, f"BLOCKED: {exc}\n")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
