"""Independent validation calculations: native generator checks.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from typing import Mapping
from typing import Any
import hashlib
import os
import ast

# CheckAminus4RGBetaOperatorWitness reference
check_aminus4rg_beta_operator_witness_ROOT = Path(__file__).resolve().parents[2]
check_aminus4rg_beta_operator_witness_FORMAT = "a-minus4-rgbeta-operator-witness-v1"
check_aminus4rg_beta_operator_witness_STATUS = "NATIVE_SYMBOLIC_OPERATOR_TENSOR_CAPTURED_COMPONENT_MAP_PENDING"
MODEL_SOURCE = Path("RGE/running/rgbeta/T3RGBetaModel.wl")
QUARTIC_FIELDS = {
    "lambdaH": "{Bar[H],H,Bar[H],H}",
    "lambdaS1": "{Bar[S1],S1,Bar[S1],S1}",
    "lambdaS2": "{Bar[S2],S2,Bar[S2],S2}",
    "lambdaH1": "{Bar[H],H,Bar[S1],S1}",
    "lambdaH2": "{Bar[H],H,Bar[S2],S2}",
    "lambda12": "{Bar[S1],S1,Bar[S2],S2}",
    "lambdaT3": "{H,H,S1,Bar[S2]}",
    "lambdaH2Adj": "{Bar[H],H,Bar[S2],S2}",
    "lambdaS2Adj": "{Bar[S2],S2,Bar[S2],S2}",
}
EXPECTED_GROUP_HEADS = {
    "lambdaH": {"del[SU2L[fund]": 2},
    "lambdaS1": {},
    "lambdaS2": {"del[SU2L[S2]": 2},
    "lambdaH1": {"del[SU2L[fund]": 1},
    "lambdaH2": {"del[SU2L[fund]": 1, "del[SU2L[S2]": 1},
    "lambda12": {"del[SU2L[S2]": 1},
    "lambdaT3": {"delS2[SU2L": 1},
    "lambdaH2Adj": {"tGen[SU2L[fund]": 1, "tGen[SU2L[S2]": 1},
    "lambdaS2Adj": {"tGen[SU2L[S2]": 2},
}
HALVED_INVARIANTS = frozenset({"lambdaH", "lambdaS1", "lambdaS2", "lambdaS2Adj"})


class OperatorWitnessError(ValueError):
    """Unsafe, stale, inconsistent or incomplete native operator record."""


def check_aminus4rg_beta_operator_witness_require(test: Any, message: str) -> None:
    if not test:
        raise OperatorWitnessError(message)


def clean(expression: str) -> str:
    check_aminus4rg_beta_operator_witness_require(isinstance(expression, str), "Native InputForm must be a string")
    return re.sub(r"\s+", "", expression)


def check_invariants(rows: list[Mapping[str, Any]]) -> list[dict[str, Any]]:
    check_aminus4rg_beta_operator_witness_require(isinstance(rows, list) and len(rows) == 9,
            "Native quartic registry must contain exactly nine entries")
    found = set()
    checked = []
    for item in rows:
        check_aminus4rg_beta_operator_witness_require(isinstance(item, Mapping), "Native quartic operator is not a mapping")
        name = item.get("name")
        check_aminus4rg_beta_operator_witness_require(name in QUARTIC_FIELDS and name not in found,
                f"Unexpected/duplicate native quartic {name!r}")
        found.add(name)
        check_aminus4rg_beta_operator_witness_require(item.get("registration_complete") is True,
                f"Incomplete native registry: {name}")
        check_aminus4rg_beta_operator_witness_require(clean(item.get("fields")) == QUARTIC_FIELDS[name],
                f"Incorrect field order for {name}")
        expected_real = name != "lambdaT3"
        check_aminus4rg_beta_operator_witness_require(item.get("self_conjugate") is expected_real,
                f"Incorrect self-conjugation for {name}")
        check_aminus4rg_beta_operator_witness_require(item.get("native_unique_arrangements", 0) > 0
                and isinstance(item["native_unique_arrangements"], int),
                f"Missing unique field arrangements: {name}")
        check_aminus4rg_beta_operator_witness_require(clean(item.get("coupling_inputform")) == f"6*{name}",
                f"Unexpected native quartic internal tensor ratio: {name}")
        bar_expected = f"6*{name}" if expected_real else "6*Bar[lambdaT3]"
        check_aminus4rg_beta_operator_witness_require(clean(item.get("coupling_bar_inputform")) == bar_expected,
                f"Unexpected conjugate quartic tensor ratio: {name}")
        inv = clean(item.get("invariant_inputform"))
        check_aminus4rg_beta_operator_witness_require(inv and not any(bad in inv for bad in ("$Failed", "Missing[")),
                f"Native invariant unavailable for {name}")
        for head, count in EXPECTED_GROUP_HEADS[name].items():
            check_aminus4rg_beta_operator_witness_require(inv.count(head) == count,
                    f"{name}: expected {count} occurrence(s) of {head}")
        if name in HALVED_INVARIANTS:
            # Both Mathematica 1/2 and the trivially equivalent 0.5 are
            # accepted as diagnostics; no numerical index conventions are
            # deduced from this literal source-factor check.
            check_aminus4rg_beta_operator_witness_require("/2" in inv or "0.5" in inv or inv == "1/2",
                    f"Native invariant factor 1/2 missing: {name}")
        checked.append({
            "name": name,
            "field_order_verified": True,
            "symbolic_invariant_group_structure_verified": True,
            "native_internal_coupling_prefactor": 6,
            "physical_action_coefficient_verified": False,
        })
    check_aminus4rg_beta_operator_witness_require(found == set(QUARTIC_FIELDS), "Native registry incomplete")
    return checked


def check_aminus4rg_beta_operator_witness_analyze(native: Mapping[str, Any], root: Path) -> dict[str, Any]:
    check_aminus4rg_beta_operator_witness_require(isinstance(native, Mapping), "Native witness must be a JSON object")
    check_aminus4rg_beta_operator_witness_require(native.get("format") == check_aminus4rg_beta_operator_witness_FORMAT and native.get("status") == check_aminus4rg_beta_operator_witness_STATUS,
            "Native witness missing/blocked or wrong format")
    check_aminus4rg_beta_operator_witness_require(native.get("model") == "A_-4" and native.get("stage") == "EFT1"
            and native.get("dimensions_alpha") == [1, 3, 2, -4],
            "Wrong representation or EFT stage")
    check_aminus4rg_beta_operator_witness_require(native.get("source_model_path") == MODEL_SOURCE.as_posix(),
            "Unexpected model source")
    model_path = Path(root) / MODEL_SOURCE
    check_aminus4rg_beta_operator_witness_require(model_path.is_file(), f"Missing source file: {model_path}")
    local_sha = sha256(model_path.read_bytes()).hexdigest()
    check_aminus4rg_beta_operator_witness_require(native.get("source_model_sha256") == local_sha,
            "Native witness is stale: T3RGBetaModel.wl hash differs")
    package = native.get("rgbeta_package_file")
    check_aminus4rg_beta_operator_witness_require(isinstance(package, str) and "RGBeta" in package,
            "Installed RGBeta package provenance missing")
    symbols = native.get("native_quartic_symbols")
    check_aminus4rg_beta_operator_witness_require(isinstance(symbols, list) and len(symbols) == 9
            and sorted(symbols) == sorted(QUARTIC_FIELDS),
            "Live native quartic symbol inventory mismatch")
    checked = check_invariants(native.get("quartic_operators"))
    species = native.get("scalar_species_indices")
    check_aminus4rg_beta_operator_witness_require(isinstance(species, Mapping) and set(species) ==
            {"H", "Bar[H]", "S1", "Bar[S1]", "S2", "Bar[S2]"},
            "Native real/complex scalar species inventory mismatch")
    indices = list(species.values())
    check_aminus4rg_beta_operator_witness_require(all(isinstance(x, int) and not isinstance(x, bool) and x > 0
                for x in indices) and len(set(indices)) == 6,
            "Native field index map missing/ambiguous")
    check_aminus4rg_beta_operator_witness_require(native.get("native_Lam_symbol_names") == ["RGBeta`PackageScope`Lam"],
            "Internal RGBeta Lam tensor symbol not uniquely resolved")
    check_aminus4rg_beta_operator_witness_require(native.get("native_Lam_formal_tensor_available") is True,
            "The native package did not evaluate Lam[a,b,c,d]")
    formal = native.get("native_Lam_formal_tensor_inputform")
    check_aminus4rg_beta_operator_witness_require(sorted(native.get("native_Lam_visible_quartic_symbols", [])) ==
            sorted(QUARTIC_FIELDS),
            "Native Lam tensor did not visibly contain every quartic coupling")
    check_aminus4rg_beta_operator_witness_require(isinstance(formal, str) and "TStructure[" in formal
            and "SparseArray[" in formal and len(formal) > 50,
            "Native Lam tensor lacks TStructure/SparseArray evidence")
    for name in QUARTIC_FIELDS:
        check_aminus4rg_beta_operator_witness_require(re.search(r"(?<![A-Za-z0-9_$])" + re.escape(name) +
                          r"(?![A-Za-z0-9_$])", formal) is not None,
                f"Native Lam tensor does not contain independent symbol {name}")
    check_aminus4rg_beta_operator_witness_require(native.get("native_Lam_string_length", -1) >= len(formal),
            "Malformed Lam tensor length metadata")
    check_aminus4rg_beta_operator_witness_require(native.get("native_Lam_truncated") is False,
            "Native Lam tensor was truncated; cannot validate full expression")
    # Don't allow a diagnostic JSON to silently state an unsupported physical
    # mapping, irrespective of how convincing the native symbolic material is.
    for field in ("matchete_physical_coupling_map_certified",
                  "native_to_reference_component_axes_certified",
                  "rgbeta_quartic_betas_certified", "production_modified"):
        check_aminus4rg_beta_operator_witness_require(native.get(field) is False,
                f"Unsafe or missing certification/production flag: {field}")
    check_aminus4rg_beta_operator_witness_require(native.get("native_operator_registry_complete") is True,
            "Incomplete source-registered native operator set")
    numeric_triplet = native.get("native_triplet_generator_components_numeric") is True
    numeric_cg = native.get("native_triplet_CG_components_numeric") is True
    numeric_fund = native.get("native_fund_generator_components_numeric") is True
    for key, available in (("native_triplet_generator_components_inputform", numeric_triplet),
                           ("native_triplet_CG_components_inputform", numeric_cg),
                           ("native_fund_generator_components_inputform", numeric_fund)):
        val = native.get(key)
        check_aminus4rg_beta_operator_witness_require(isinstance(val, str) and
                ((val != "unavailable") if available else val == "unavailable"),
                f"Missing native numeric-evidence field: {key}")
    # A numeric matrix in the installed package still does not identify its
    # SU(2) axes with Matchete without an independent CG/generator map.
    return {
        "format": "a-minus4-rgbeta-operator-check-v1",
        "status": "SYMBOLIC_OPERATOR_REGISTRY_VERIFIED_NUMERIC_AXES_PENDING",
        "model": "A_-4", "stage": "EFT1",
        "native_source_sha256_verified": local_sha,
        "installed_rgbeta_source": package,
        "registered_operators_verified": len(checked),
        "operator_results": checked,
        "native_formal_Lam_tensor_recorded": True,
        "native_numeric_fund_generators": numeric_fund,
        "native_numeric_triplet_generators": numeric_triplet,
        "native_numeric_triplet_CG": numeric_cg,
        "native_to_reference_component_axes_certified": False,
        "physical_matchete_quartic_map_certified": False,
        "scalar_beta_polynomials_certified": False,
        "next_gate": (
            "Compare native symbolic Lam quartic kernels and projector "
            "against independent invariant tensors; obtain a native-to-Matchete "
            "component-axis witness before any physical beta certification"
        ),
    }


def check_aminus4rg_beta_operator_witness_main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Validate a fresh A(-4) EFT1 installed-RGBeta operator-level witness.\n\nThis checks RGBeta's live $quartics registry and formal Lam tensor, with\nsource hashing, against the *declared* A(-4) invariants. It never invents a\nnumerical tGen or delS2 basis, changes beta functions or issues a physical\nMatchete-to-RGBeta certificate. Native numerical axes are a separate gate.\n\nUsage:\n python validation/rge/CheckAminus4RGBetaOperatorWitness.py    --native output/a_minus4_eft1_batch2/A_m4_native_operator.json    --report output/a_minus4_eft1_batch2/A_m4_operator_check.json\n")
    parser.add_argument("--native", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.native.resolve() == args.report.resolve():
        parser.error("Native and validation JSON files must differ")
    try:
        raw = json.loads(args.native.read_text(encoding="utf-8-sig"))
        result = check_aminus4rg_beta_operator_witness_analyze(raw, check_aminus4rg_beta_operator_witness_ROOT)
    except (ValueError, OSError, KeyError, TypeError) as exc:
        print(f"BLOCKED: {exc}", file=sys.stderr)
        return 2
    if args.report.exists():
        print(f"BLOCKED: refusing to overwrite {args.report}", file=sys.stderr)
        return 2
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print("Native A(-4) operator registry: 9/9 VERIFIED (symbolic)")
    print("Installed RGBeta Lam tensor: RECORDED (native formal tensor)")
    print("Native numeric triplet generator / CG:",
          "AVAILABLE" if result["native_numeric_triplet_generators"] and
          result["native_numeric_triplet_CG"] else "NOT EXPOSED")
    print("Physical Matchete component/coupling map certified: NO")
    print("Report:", args.report)
    return 0

# InspectAminus4RGBetaGeneratorRuleConflict reference
inspect_aminus4rg_beta_generator_rule_conflict_ROOT = Path(__file__).resolve().parents[2]
inspect_aminus4rg_beta_generator_rule_conflict_FORMAT = "a-minus4-rgbeta-generator-rule-conflict-v1"
EXPECTED_GROUPS_SHA256 = "213a312fae28ad72f738584bacd7985dd1179883523be2f1559723f8c1f8c92a"
STATUSES = frozenset({
    "NATIVE_SAME_ORIENTATION_FIERZ_PATH_DISAGREEMENT",
    "NATIVE_SAME_ORIENTATION_PATHS_AGREE",
    "NATIVE_SAME_ORIENTATION_PATH_COMPARISON_UNRESOLVED",
})


class AuditBlocked(ValueError):
    """Native witness lacks required evidence or has changed source."""


def inspect_aminus4rg_beta_generator_rule_conflict_require(condition: bool, message: str) -> None:
    if not condition:
        raise AuditBlocked(message)


def sha256_file(path: Path) -> str:
    inspect_aminus4rg_beta_generator_rule_conflict_require(path.is_file(), f"missing required source file: {path}")
    return hashlib.sha256(path.read_bytes()).hexdigest()


def installed_groups_default() -> Path:
    roaming = os.environ.get("APPDATA")
    if roaming:
        return (Path(roaming) / "Wolfram" / "Applications" / "RGBeta"
                / "Package" / "GroupsAndIndices.m")
    return (Path.home() / "AppData" / "Roaming" / "Wolfram" /
            "Applications" / "RGBeta" / "Package" / "GroupsAndIndices.m")


def classify_native(data: dict[str, Any]) -> dict[str, Any]:
    inspect_aminus4rg_beta_generator_rule_conflict_require(isinstance(data, dict), "native witness is not a JSON object")
    inspect_aminus4rg_beta_generator_rule_conflict_require(data.get("format") == inspect_aminus4rg_beta_generator_rule_conflict_FORMAT, "unknown native witness format")
    inspect_aminus4rg_beta_generator_rule_conflict_require(data.get("model") == "A_-4" and data.get("stage") == "EFT1",
            "native model/stage mismatch")
    inspect_aminus4rg_beta_generator_rule_conflict_require(data.get("status") in STATUSES, "invalid native status")
    inspect_aminus4rg_beta_generator_rule_conflict_require(data.get("test_kind") ==
            "same-orientation generator contraction; no beta functions",
            "unexpected native test")
    for key in (
        "fund_direct_reduction_inputform",
        "fund_four_distinct_reduction_inputform",
        "fund_fierz_then_contract_reduction_inputform",
        "fund_direct_minus_fierz_path_inputform",
    ):
        inspect_aminus4rg_beta_generator_rule_conflict_require(isinstance(data.get(key), str) and data[key].strip(),
                f"missing native algebra evidence: {key}")
    for key in (
        "native_direct_matches_generic",
        "native_direct_matches_fierz",
        "native_fierz_path_matches_reference",
        "native_two_paths_disagree",
        "physical_scalar_beta_error_proven",
        "physical_matchete_coupling_map_certified",
        "source_modified",
    ):
        inspect_aminus4rg_beta_generator_rule_conflict_require(type(data.get(key)) is bool, f"invalid native flag: {key}")
    inspect_aminus4rg_beta_generator_rule_conflict_require(data["physical_scalar_beta_error_proven"] is False and
            data["physical_matchete_coupling_map_certified"] is False and
            data["source_modified"] is False,
            "native source or certification safety flag violated")
    status = data["status"]
    conflict = data["native_two_paths_disagree"]
    if status == "NATIVE_SAME_ORIENTATION_FIERZ_PATH_DISAGREEMENT":
        inspect_aminus4rg_beta_generator_rule_conflict_require(conflict and data["native_fierz_path_matches_reference"],
                "contradiction claim not supported by two native paths")
        category = "NATIVE_GROUP_REDUCTION_CONFLICT_OBSERVED"
    elif status == "NATIVE_SAME_ORIENTATION_PATHS_AGREE":
        inspect_aminus4rg_beta_generator_rule_conflict_require(not conflict, "native status disagrees with conflict flag")
        category = "NATIVE_PATHS_AGREE_FOR_TESTED_CONTRACTION"
    else:
        inspect_aminus4rg_beta_generator_rule_conflict_require(not conflict, "unresolved status disagrees with conflict flag")
        category = "INCONCLUSIVE_NATIVE_REDUCTION"
    return {
        "native_algebra_status": category,
        "native_direct_matches_generic_rule": data["native_direct_matches_generic"],
        "native_direct_matches_su2_fierz": data["native_direct_matches_fierz"],
        "native_fierz_path_matches_su2_reference":
            data["native_fierz_path_matches_reference"],
        "native_two_paths_disagree": conflict,
        "beta_function_causality_established": False,
        "matchete_physical_basis_certified": False,
    }


def inspect(native_path: Path, model_path: Path,
            installed_source: Path) -> dict[str, Any]:
    inspect_aminus4rg_beta_generator_rule_conflict_require(native_path.is_file(), f"missing native witness: {native_path}")
    data = json.loads(native_path.read_text(encoding="utf-8-sig"))
    inspect_aminus4rg_beta_generator_rule_conflict_require(isinstance(data.get("model_source_sha256"), str),
            "missing model-source digest")
    actual_model = sha256_file(model_path)
    inspect_aminus4rg_beta_generator_rule_conflict_require(actual_model == data["model_source_sha256"],
            "local T3RGBetaModel.wl differs from native witness")
    actual_groups = sha256_file(installed_source)
    inspect_aminus4rg_beta_generator_rule_conflict_require(actual_groups == EXPECTED_GROUPS_SHA256,
            "installed GroupsAndIndices.m differs from uploaded audited source")
    inspect_aminus4rg_beta_generator_rule_conflict_require(actual_groups == data.get("installed_groups_source_sha256"),
            "native kernel and Python observed different GroupsAndIndices.m")
    result = classify_native(data)
    return {
        "format": "a-minus4-rgbeta-generator-rule-conflict-audit-v1",
        "status": result["native_algebra_status"],
        "model": "A_-4",
        "stage": "EFT1",
        "native_file": str(native_path),
        "installed_groups_source": str(installed_source),
        "installed_groups_sha256": actual_groups,
        "model_source_sha256": actual_model,
        "native_algebra": result,
        "known_source_rules": {
            "generic_same_orientation":
                "GroupsAndIndices.m:190-191; -C2(R) delta",
            "fundamental_SU2_fierz":
                "GroupsAndIndices.m:429-431; +1/4 delta for summed same-orientation fundamental pair",
            "one_loop_scalar_contraction":
                "TensorCalculations.m:979 and RGCoefficients.m:54",
        },
        "physical_quartic_beta_certified": False,
        "matchete_coupling_map_certified": False,
        "production_modified": False,
    }


def inspect_aminus4rg_beta_generator_rule_conflict_main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description='Validate a fresh RGBeta v1.2.0 generator-rule conflict witness.\n\nRead-only. No modification of RGBeta, source, scalar betas, or solver.\nThe uploaded installed GroupsAndIndices.m SHA-256 is pinned to prevent\nconfusing this particular source audit with a different package version.\n')
    parser.add_argument("--native", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--installed-source", type=Path,
                        default=installed_groups_default())
    a = parser.parse_args(argv)
    try:
        result = inspect(a.native,
                         inspect_aminus4rg_beta_generator_rule_conflict_ROOT / "RGE" / "running" / "rgbeta" / "T3RGBetaModel.wl",
                         a.installed_source)
        inspect_aminus4rg_beta_generator_rule_conflict_require(not a.report.exists(), f"refusing to overwrite report {a.report}")
        a.report.parent.mkdir(parents=True, exist_ok=True)
        a.report.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    except (OSError, UnicodeError, ValueError, json.JSONDecodeError) as exc:
        print(f"BLOCKED: {exc}", file=sys.stderr)
        return 2
    print("Native algebra status:", result["status"])
    print("Native direct/Fierz path difference:",
          result["native_algebra"]["native_two_paths_disagree"])
    print("Quartic-beta causality certified: NO")
    print("Report:", a.report)
    return 0

# InspectAminus4RGBetaSymbolicContractions reference
inspect_aminus4rg_beta_symbolic_contractions_ROOT = Path(__file__).resolve().parents[2]
SOURCE_REL = Path('RGE/running/rgbeta/T3RGBetaModel.wl')
inspect_aminus4rg_beta_symbolic_contractions_FORMAT = 'a-minus4-rgbeta-symbolic-contractions-v1'
inspect_aminus4rg_beta_symbolic_contractions_STATUS = 'NATIVE_SYMBOLIC_CONTRACTION_DIAGNOSTICS_CAPTURED'
OLD_FORMAT = 'a-minus4-rgbeta-operator-witness-v1'
GROUP_IDS = (
    'fund_casimir_3_over_4',
    'triplet_casimir_2',
    'triplet_fully_contracted_generator_norm_6',
    'fund_fully_contracted_generator_norm_3_over_2',
)
QUARTIC_NAMES = (
    'lambdaS2', 'lambdaS2Adj', 'lambdaH2', 'lambdaH2Adj', 'lambdaT3',
)
GROUP_HEADS = {
    'lambdaS2': ('del[SU2L[S2]',),
    'lambdaS2Adj': ('tGen[SU2L[S2]',),
    'lambdaH2': ('del[SU2L[fund]', 'del[SU2L[S2]'),
    'lambdaH2Adj': ('tGen[SU2L[fund]', 'tGen[SU2L[S2]'),
    'lambdaT3': ('delS2[SU2L',),
}
TARGET_STATUSES = {
    'EVALUATED_MATCH', 'SYMBOLICALLY_UNRESOLVED_OR_DIFFERENT',
    'EVALUATION_BLOCKED', 'TIMED_OUT',
}
# Exact installed RGBeta source signatures to search for. This is a source
# locator, not an assertion about which internal algorithms are implemented.
KEYWORDS = re.compile(
    r'tGen\s*\[|delS2\s*\[|CheckPotentialCouplingMixing|BetaTerm\s*\[|'
    r'Quartic|[Pp]roject|[Ff]ierz|[Cc]ontract|[Cc]asimir|'
    r'Lam\s*\[|[Gg]roup[Ii]nv',
)


class ContractionAuditError(ValueError):
    """Missing/changed native evidence or unsafe certification assertion."""


def inspect_aminus4rg_beta_symbolic_contractions_require(test: Any, message: str) -> None:
    if not test:
        raise ContractionAuditError(message)


def read_json(path: Path) -> dict:
    data = json.loads(path.read_text(encoding='utf-8-sig'))
    inspect_aminus4rg_beta_symbolic_contractions_require(isinstance(data, dict), f'{path}: expected JSON object')
    return data


def sha_file(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def normalize(value: str) -> str:
    inspect_aminus4rg_beta_symbolic_contractions_require(isinstance(value, str), 'Missing native InputForm')
    return re.sub(r'\s+', '', value)


def parse_installed_path(value: str) -> Path:
    inspect_aminus4rg_beta_symbolic_contractions_require(isinstance(value, str) and 'RGBeta' in value,
            'Missing installed RGBeta package provenance')
    # OPString[FindFile["RGBeta`"]] returns an InputForm-quoted string;
    # literal_eval decodes its escaping without executing arbitrary code.
    if '"' in value:
        inspect_aminus4rg_beta_symbolic_contractions_require(value.startswith('"') and value.endswith('"'),
                'Malformed quoted package path InputForm')
        try:
            value = ast.literal_eval(value)
        except (ValueError, SyntaxError, UnicodeError) as exc:
            raise ContractionAuditError('Malformed package path InputForm') from exc
    inspect_aminus4rg_beta_symbolic_contractions_require(isinstance(value, str) and 'RGBeta' in value and
            '"' not in value and '\x00' not in value,
            'Invalid installed package path')
    return Path(value)


def scan_installed_package(package_init: Path) -> dict[str, Any]:
    """Capture bounded snippets from the installed package's exact sources.

    Do not recursively traverse outside the installed RGBeta package root.
    Only inspect .m/.wl files smaller than 2 MB and skip binary/large files.
    """
    if not package_init.is_file():
        return {'status': 'INSTALLED_PACKAGE_NOT_ACCESSIBLE',
                'package_init': str(package_init), 'source_files': [],
                'relevant_source_snippets': []}
    root = package_init.parent.parent if package_init.parent.name.lower() == 'kernel' \
        else package_init.parent
    sources = sorted(set(root.rglob('*.m')) | set(root.rglob('*.wl')))
    sources = [p for p in sources if p.is_file() and 0 < p.stat().st_size <= 2_000_000]
    inspect_aminus4rg_beta_symbolic_contractions_require(len(sources) <= 300,
            'Unexpectedly large installed RGBeta source inventory')
    manifest = []
    snippets = []
    for path in sources:
        content = path.read_text(encoding='utf-8-sig', errors='replace').splitlines()
        relative = path.relative_to(root).as_posix()
        matches = [(i + 1, line.strip()) for i, line in enumerate(content)
                   if KEYWORDS.search(line)]
        manifest.append({'path': relative, 'sha256': sha_file(path),
                         'line_count': len(content), 'matching_lines': len(matches)})
        # Keep lines especially useful for exact generator/projector diagnosis.
        priority = sorted(matches, key=lambda pair: (
            0 if re.search(r'CheckPotentialCouplingMixing|[Pp]roject|[Ff]ierz|'
                           r'tGen\s*\[|delS2\s*\[', pair[1]) else 1,
            pair[0]))
        for number, line in priority[:12]:
            snippets.append({'source': relative, 'line': number,
                             'code_excerpt': line[:400]})
    snippets = sorted(snippets, key=lambda x: (
        0 if re.search(r'[Pp]roject|[Ff]ierz|CheckPotentialCouplingMixing',
                       x['code_excerpt']) else 1,
        x['source'], x['line']))[:120]
    return {'status': 'INSTALLED_PACKAGE_SOURCE_SCANNED',
            'package_init': str(package_init),
            'package_source_root': str(root),
            'source_files': manifest,
            'relevant_source_snippets': snippets}


def inspect_aminus4rg_beta_symbolic_contractions_analyze(data: Mapping[str, Any], previous: Mapping[str, Any],
            root: Path, *, source_scan: bool = True) -> dict[str, Any]:
    inspect_aminus4rg_beta_symbolic_contractions_require(isinstance(data, Mapping) and isinstance(previous, Mapping),
            'Native/previous records must be JSON mappings')
    inspect_aminus4rg_beta_symbolic_contractions_require(data.get('format') == inspect_aminus4rg_beta_symbolic_contractions_FORMAT and data.get('status') == inspect_aminus4rg_beta_symbolic_contractions_STATUS,
            'Wrong/blocked native contraction witness')
    inspect_aminus4rg_beta_symbolic_contractions_require(previous.get('format') == OLD_FORMAT and
            previous.get('status') ==
            'NATIVE_SYMBOLIC_OPERATOR_TENSOR_CAPTURED_COMPONENT_MAP_PENDING',
            'Previous nine-operator witness missing/blocked')
    for record in (data, previous):
        inspect_aminus4rg_beta_symbolic_contractions_require(record.get('model') == 'A_-4' and record.get('stage') == 'EFT1'
                and record.get('dimensions_alpha') == [1, 3, 2, -4],
                'Wrong model or EFT stage')
        inspect_aminus4rg_beta_symbolic_contractions_require(record.get('source_model_path') == SOURCE_REL.as_posix(),
                'Incorrect native model-source path')
    source = root / SOURCE_REL
    inspect_aminus4rg_beta_symbolic_contractions_require(source.is_file(), f'Missing model source {source}')
    source_sha = sha_file(source)
    inspect_aminus4rg_beta_symbolic_contractions_require(data.get('source_model_sha256') == source_sha and
            previous.get('source_model_sha256') == source_sha,
            'Native evidence is stale relative to the current model source')
    pkg = data.get('rgbeta_package_file')
    inspect_aminus4rg_beta_symbolic_contractions_require(pkg == previous.get('rgbeta_package_file'),
            'Native probes used different installed RGBeta package paths')
    init_path = parse_installed_path(pkg)
    inspect_aminus4rg_beta_symbolic_contractions_require(previous.get('native_operator_registry_complete') is True and
            previous.get('native_Lam_formal_tensor_available') is True,
            'Previous native quartic registry or Lam tensor incomplete')
    for flag in ('native_group_reductions_certified',
                 'quartic_projection_certified',
                 'physical_matchete_coupling_map_certified',
                 'native_to_reference_axes_certified', 'source_modified'):
        inspect_aminus4rg_beta_symbolic_contractions_require(data.get(flag) is False,
                f'Unsafe or missing native witness flag: {flag}')
    inspect_aminus4rg_beta_symbolic_contractions_require(previous.get('matchete_physical_coupling_map_certified') is False
            and previous.get('native_to_reference_component_axes_certified') is False,
            'Prior witness claims unsupported physical certification')
    group = data.get('generator_contraction_probes')
    inspect_aminus4rg_beta_symbolic_contractions_require(isinstance(group, list) and len(group) == 4,
            'Expected four native generator probes')
    names = [p.get('id') for p in group if isinstance(p, Mapping)]
    inspect_aminus4rg_beta_symbolic_contractions_require(len(names) == 4 and set(names) == set(GROUP_IDS),
            'Incorrect/duplicate generator probe inventory')
    checked = []
    for probe in group:
        identity = probe['id']
        status = probe.get('status')
        inspect_aminus4rg_beta_symbolic_contractions_require(status in TARGET_STATUSES, f'{identity}: invalid status')
        truth = probe.get('native_exact_target_match')
        inspect_aminus4rg_beta_symbolic_contractions_require(type(truth) is bool and (status == 'EVALUATED_MATCH') == truth,
                f'{identity}: inconsistent native equality claim')
        if truth:
            inspect_aminus4rg_beta_symbolic_contractions_require(normalize(probe.get('native_difference_inputform')) == '0',
                    f'{identity}: exact match without a zero symbolic difference')
        for key in ('source_expression_inputform',
                    'native_evaluated_inputform', 'target_inputform',
                    'native_difference_inputform'):
            val = probe.get(key)
            inspect_aminus4rg_beta_symbolic_contractions_require(isinstance(val, str) and len(val) > 0,
                    f'{identity}: missing native expression {key}')
        src = normalize(probe['source_expression_inputform'])
        inspect_aminus4rg_beta_symbolic_contractions_require('tGen[SU2L[' in src and 'HoldComplete[' in src,
                f'{identity}: not a native held generator contraction')
        checked.append({'id': identity, 'status': status,
                        'native_exact_target_match': truth,
                        'native_difference_inputform':
                        probe['native_difference_inputform']})
    quartic = data.get('quartic_invariant_samples')
    inspect_aminus4rg_beta_symbolic_contractions_require(isinstance(quartic, list) and len(quartic) == 5,
            'Missing A(-4) quartic native invariant samples')
    inspect_aminus4rg_beta_symbolic_contractions_require({r.get('name') for r in quartic if isinstance(r, Mapping)} ==
            set(QUARTIC_NAMES), 'Quartic sample inventory mismatch')
    for row in quartic:
        name = row['name']
        inspect_aminus4rg_beta_symbolic_contractions_require(row.get('captured') is True,
                f'{name}: native quartic invariant could not be read')
        expr = normalize(row.get('native_invariant_inputform'))
        inspect_aminus4rg_beta_symbolic_contractions_require('$Failed' not in expr and '$TimedOut' not in expr,
                f'{name}: uncomputed invariant')
        for head in GROUP_HEADS[name]:
            inspect_aminus4rg_beta_symbolic_contractions_require(head in expr, f'{name}: missing {head} in native invariant')
    double_calls = data.get('native_dummy_index_double_call_probes')
    required_pairs = {
        'S2Adj_times_S2Adj', 'H2Adj_times_H2Adj',
        'S2Adj_times_H2Adj', 'S2Singlet_times_S2Singlet_control',
    }
    inspect_aminus4rg_beta_symbolic_contractions_require(isinstance(double_calls, list) and len(double_calls) == 4 and
            {r.get('id') for r in double_calls if isinstance(r, Mapping)} ==
            required_pairs, 'Missing/duplicate native dummy-index probes')
    dummy_count = 0
    dummy_rows = []
    for row in double_calls:
        sharing = row.get('same_literal_A_present_in_both_raw_calls')
        inspect_aminus4rg_beta_symbolic_contractions_require(type(sharing) is bool,
                'Native dummy-index probe did not report a boolean')
        a = normalize(row.get('first_call_inputform'))
        b = normalize(row.get('second_call_inputform'))
        inspect_aminus4rg_beta_symbolic_contractions_require('$Failed' not in a+b and len(a) > 0 and len(b) > 0,
                'Native double-call invariant unavailable')
        # A shared raw dummy is evidence of an indexing risk, not proof that
        # RGBeta's subsequent quartic projector fails to alpha-rename it.
        if sharing:
            inspect_aminus4rg_beta_symbolic_contractions_require('tGen[' in a and 'tGen[' in b and
                    ',A,' in a and ',A,' in b,
                    'Raw A-sharing claim lacks the literal shared generator A')
        dummy_count += int(sharing)
        dummy_rows.append({'id': row['id'],
                           'same_literal_A_present_in_both_raw_calls': sharing})
    sym_names = data.get('native_projector_related_symbol_names')
    sym_rows = data.get('native_projector_symbol_definitions')
    inspect_aminus4rg_beta_symbolic_contractions_require(isinstance(sym_names, list) and len(sym_names) <= 80 and
            len(sym_names) == len(set(sym_names)) and
            all(isinstance(s, str) and s.startswith('RGBeta`') for s in sym_names),
            'Invalid package projector symbol inventory')
    inspect_aminus4rg_beta_symbolic_contractions_require(isinstance(sym_rows, list) and len(sym_rows) <= 25 and
            [p.get('symbol') for p in sym_rows] == sym_names[:len(sym_rows)],
            'Inconsistent package projector introspection')
    for row in sym_rows:
        inspect_aminus4rg_beta_symbolic_contractions_require(isinstance(row.get('definition_prefix_inputform'), str) and
                isinstance(row.get('full_definition_length'), int) and
                type(row.get('truncated')) is bool,
                'Malformed native projector definition record')
    scan = scan_installed_package(init_path) if source_scan else {
        'status': 'INSTALLED_PACKAGE_SCAN_NOT_REQUESTED', 'source_files': [],
        'relevant_source_snippets': []}
    successful = sum(p['native_exact_target_match'] for p in checked)
    return {
        'format': 'a-minus4-rgbeta-symbolic-contraction-check-v1',
        'status': 'NATIVE_GROUP_AND_PROJECTOR_EVIDENCE_RECORDED_UNCERTIFIED',
        'model': 'A_-4', 'stage': 'EFT1',
        'model_source_sha256': source_sha,
        'native_package_init': str(init_path),
        'native_operator_registry_verified': 9,
        'native_Lam_formal_tensor_recorded': True,
        'generator_probes_evaluated_to_reference_targets': successful,
        'generator_probes_total': 4,
        'generator_probe_details': checked,
        'quartic_native_invariants_recorded': [r['name'] for r in quartic],
        'native_raw_dummy_index_reuse_probes': dummy_rows,
        'native_raw_dummy_index_reuse_count': dummy_count,
        'native_projector_alpha_renaming_verified': False,
        'projector_native_symbol_count': len(sym_names),
        'projector_native_definitions_recorded': len(sym_rows),
        'installed_package_source': scan,
        'native_to_Matchete_component_map_certified': False,
        'scalar_beta_polynomial_certified': False,
        'physical_quartic_normalization_certified': False,
        'production_modified': False,
        'next_gate': 'Inspect installed RGBeta generator contraction and quartic projection definitions; compare raw Lam-loop contraction in native axes to globally projected beta coordinates',
    }


def inspect_aminus4rg_beta_symbolic_contractions_main() -> int:
    parser = argparse.ArgumentParser(description='Read-only A(-4) EFT1 RGBeta group-contraction / quartic-projector audit.\n\nUses the freshly generated native Mathematica diagnostic, the earlier verified\n9-operator witness, and the exact local model source.  Optionally scans the\n*installed* RGBeta .m/.wl package files to locate contraction and projector\nrules; its excerpts are evidence, never assumed executable identities.\n\nNO physics file is modified.  This does not certify a Matchete coupling map.\n')
    parser.add_argument('--native', type=Path, required=True)
    parser.add_argument('--previous-operator', type=Path, required=True)
    parser.add_argument('--report', type=Path, required=True)
    parser.add_argument('--no-package-source-scan', action='store_true')
    args = parser.parse_args()
    try:
        result = inspect_aminus4rg_beta_symbolic_contractions_analyze(read_json(args.native), read_json(args.previous_operator),
                         inspect_aminus4rg_beta_symbolic_contractions_ROOT, source_scan=not args.no_package_source_scan)
        inspect_aminus4rg_beta_symbolic_contractions_require(args.report.resolve() not in {
            args.native.resolve(), args.previous_operator.resolve()},
            'Refusing to overwrite native evidence')
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(result, indent=2) + '\n',
                               encoding='utf-8')
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(f'BLOCKED: {exc}')
        return 2
    print('A(-4) native quartic registry: 9/9 retained')
    print('Native group contractions matching test targets:',
          result['generator_probes_evaluated_to_reference_targets'], '/ 4')
    for row in result['generator_probe_details']:
        print(' ', row['id'], ':', row['status'])
    scan = result['installed_package_source']
    print('Installed RGBeta source:', scan['status'],
          'files=', len(scan['source_files']))
    print('Raw literal adjoint A index reused:',
          result['native_raw_dummy_index_reuse_count'], '/ 4 probes')
    print('Native quartic projector symbols:',
          result['projector_native_symbol_count'])
    print('Physical scalar beta / Matchete map certified: NO')
    print('Report:', args.report)
    return 0


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('CheckAminus4RGBetaOperatorWitness', 'InspectAminus4RGBetaGeneratorRuleConflict', 'InspectAminus4RGBetaSymbolicContractions')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.native_generator_checks <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'CheckAminus4RGBetaOperatorWitness':
        raise SystemExit(check_aminus4rg_beta_operator_witness_main())
    elif check == 'InspectAminus4RGBetaGeneratorRuleConflict':
        raise SystemExit(inspect_aminus4rg_beta_generator_rule_conflict_main())
    elif check == 'InspectAminus4RGBetaSymbolicContractions':
        raise SystemExit(inspect_aminus4rg_beta_symbolic_contractions_main())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
