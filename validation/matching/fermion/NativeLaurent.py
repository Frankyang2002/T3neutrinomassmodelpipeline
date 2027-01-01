"""Source-checked Batch 2 loop-function/Laurent audit and native MF diagnostics.

No physical Matchete/RGBeta dictionary, finite MSbar Wilson matching, or
anomalous-dimension evolution is implied by this module.  The two candidate
matrix contractions below are *diagnostics*, not effective operators.
"""
from __future__ import annotations
import sys as _v59_sys

from hashlib import sha256
import json
from pathlib import Path
from typing import Any, Mapping
from collections.abc import Sequence
from math import isfinite

import numpy as np

from validation.rge.background.contracts import decode_native
from validation.rge.background.contracts import encode_native

REPORT_FORMAT = 't3-batch2-laurent-operator-audit-v2'
PIPELINE_FORMAT = 't3-thesis-full-general-batch2-loop-audit-v1'
RAW_FORMAT = 't3-thesis-full-general-batch2-raw-fermion-v1'
RAW_SUCCESS = 'RawFullGeneralOneLoopFThresholdSourceExported_NotFiniteWilsons'
MODELS = ('A_-4', 'D_-2')


class SourceAuditError(ValueError):
    """Evidence or an explicitly required stage is absent or inconsistent."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise SourceAuditError('Batch2 loop audit: ' + message)


def sha(path: Path) -> str:
    path = Path(path)
    require(path.is_file(), 'file not found: ' + str(path))
    return sha256(path.read_bytes()).hexdigest()


def read_json(path: Path) -> dict:
    value = json.loads(Path(path).read_text(encoding='utf-8-sig'))
    require(isinstance(value, dict), 'expected JSON object: ' + str(path))
    return value


def save_json(path: Path, data: Mapping[str, Any]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.partial')
    tmp.write_text(json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + '\n',
                   encoding='utf-8')
    tmp.replace(path)


def check_saved_raw(model: str, batch1_dir: Path, raw_dir: Path) -> dict:
    """Validate the exact source/raw ledger and hashes against local Batch 1.

    This intentionally does not attempt to validate a physical basis dictionary.
    The archived matched EFT must not be silently overwritten.
    """
    from validation.rge.background.contracts import load_batch1
    from validation.matching.fermion.NativeLaurent import verify_ledger

    require(model in MODELS, 'unknown model')
    b1 = load_batch1(Path(batch1_dir))
    require(b1.model == model, 'Batch 1 model mismatch')
    manifest_file = Path(raw_dir) / 'manifest.json'
    manifest = read_json(manifest_file)
    require(manifest.get('format') == RAW_FORMAT and manifest.get('model') == model,
            'raw matching manifest schema/model mismatch')
    require(manifest.get('status') == RAW_SUCCESS, 'raw matching has not succeeded')
    checks = {
        'batch1_manifest': 'manifest.json',
        'batch1_fermion_matching_input': 'fermion_matching_input.json',
        'batch1_scalar_matching_input': 'scalar_matching_input.json',
        'batch1_trajectory': 'trajectories.npz',
    }
    for key, filename in checks.items():
        require(manifest.get('input_sha256', {}).get(key) == sha(Path(batch1_dir) / filename),
                'Batch 1 source changed since matching: ' + filename)
    one_loop = Path(raw_dir) / 'native_matching/data/eft1_after_F_one_loop_inputform.txt'
    require(one_loop.is_file() and one_loop.stat().st_size > 0,
            'matching one-loop expression absent')
    native = Path(raw_dir) / 'native_matching/native_status.json'
    ledger_file = Path(raw_dir) / 'one_loop_operator_ledger.json'
    source_hashes = manifest.get('output_files_sha256', {})
    require(source_hashes.get('native_status') == sha(native),
            'native status changed after successful matching')
    require(source_hashes.get('operator_ledger') == sha(ledger_file),
            'ledger changed after successful matching')
    native_data = read_json(native)
    require(native_data.get('status') == 'FThresholdTreeWilsonExported'
            and native_data.get('model') == model
            and native_data.get('loop_order') == 1
            and native_data.get('integrated_fields') == ['F']
            and native_data.get('light_bsm_fields') == ['S1', 'S2'],
            'F-only matching did not retain both light scalars')
    ledger = verify_ledger(read_json(ledger_file), one_loop)
    require(ledger['term_count'] > 0, 'empty matched one-loop correction')
    require(manifest.get('native_running_values_inserted_into_Matchete_Lagrangian') is False,
            'unexpected claim of physical Matchete/RGBeta numerical mapping')
    # Verify the saved numerical handover is still exact, not only the hash of Batch 1.
    fsrc = b1.fermion_matching_input()
    saved_numeric = read_json(Path(raw_dir) / 'numerical_fermion_boundary.json')
    expected_native = fsrc['native_uv_rgbeta_couplings_at_muF']
    require(set(expected_native) == set(saved_numeric.get('native_parameter_values', {})),
            'native parameter inventory not complete at F')
    for name, value in expected_native.items():
        stored = saved_numeric['native_parameter_values'][name]
        require(np.allclose(decode_native(value), decode_native(stored),
                            rtol=1e-14, atol=1e-15),
                'saved F-boundary value changed: ' + name)
    return {
        'model': model,
        'one_loop_source': one_loop,
        'one_loop_source_sha256': sha(one_loop),
        'batch1_manifest_sha256': sha(Path(batch1_dir) / 'manifest.json'),
        'raw_manifest_sha256': sha(manifest_file),
        'raw_ledger_sha256': sha(ledger_file),
        'native_matching_status_sha256': sha(native),
        'raw_one_loop_term_count': ledger['term_count'],
        'candidate_sector_counts': ledger['raw_one_loop_operator_sector_counts'],
        'numeric': saved_numeric,
    }


def matrix_spurion_diagnostics(numeric: Mapping[str, Any], model: str) -> dict:
    """Two explicitly convention-UNRESOLVED candidate flavour contractions.

    Both coincide for diagonal real MF. The actual Matchete ΓCC/spinor
    normalization and chiral-index orientation are not inferred here.
    Not a numerical EFT1 Wilson boundary.
    """
    require(model in MODELS and numeric.get('model') == model, 'numeric model mismatch')
    values = numeric.get('native_parameter_values')
    require(isinstance(values, dict), 'missing native parameters')
    for name in ('MF', 'y1', 'y2'):
        require(name in values, 'missing numeric matrix ' + name)
    matrices = {k: np.asarray(decode_native(values[k]), dtype=np.complex128)
                for k in ('MF', 'y1', 'y2')}
    MF = matrices['MF']; y1 = matrices['y1']; y2 = matrices['y2']
    require(all(a.shape == (3, 3) and np.isfinite(a).all() for a in matrices.values()),
            'all heavy-flavour matrices must be finite 3x3')
    cond = float(np.linalg.cond(MF))
    require(np.isfinite(cond) and cond < 1e14,
            'heavy MF cannot safely be inverted in native coordinates')
    masses = np.linalg.svd(MF, compute_uv=False)
    diag = np.diag(MF)
    require(np.min(np.abs(diag)) > 0, 'mass diagonal vanishes')
    offdiag = float(np.linalg.norm(MF - np.diag(diag)) / np.linalg.norm(MF))

    def candidates(rhs: np.ndarray) -> dict:
        require(rhs.shape == (3, 3), 'right Yukawa shape mismatch')
        # Permissible coordinate algebraic forms only. The chiral map determines
        # which one corresponds to actual Matchete coefficient (or neither).
        wa = y1 @ np.linalg.solve(MF, rhs.T)
        wb = y1 @ np.linalg.solve(MF.T, rhs.T)
        wd = (y1 / diag[None, :]) @ rhs.T
        return {
            'Y1_MFinverse_Yright_T_GeVinv': encode_native(wa),
            'Y1_MFtransposeinverse_Yright_T_GeVinv': encode_native(wb),
            'diagonal_MF_reference_GeVinv': encode_native(wd),
            'orientation_max_abs_difference_GeVinv': float(np.max(np.abs(wa - wb))),
            'diagonal_limit_max_abs_difference_GeVinv':
                float(max(np.max(np.abs(wa - wd)), np.max(np.abs(wb - wd)))),
            'candidate_matrix_norms_GeVinv': {
                'inverse': float(np.linalg.norm(wa)),
                'inverse_transpose': float(np.linalg.norm(wb)),
            },
        }
    ans = {
        'model': model,
        'status': 'AlgebraicHeavyFlavourDiagnosticsOnly',
        'heavy_fermion_masses_singular_GeV': sorted(float(m) for m in masses),
        'MF_condition_number': cond,
        'MF_off_diagonal_relative_Frobenius': offdiag,
        'baseline_Y1_Y2': candidates(y2),
        'native_to_Matchete_heavy_chirality_map_verified': False,
        'physical_Wilson_coefficient': False,
        'matchete_spinor_and_CG_normalisation_applied': False,
    }
    if model == 'D_-2':
        require('y2Conj' in values and 'muT3GeneralS2Sq' in values,
                'D(-2) extra Yukawa / self-bilinear omitted')
        extra = np.asarray(decode_native(values['y2Conj']), dtype=np.complex128)
        require(extra.shape == (3, 3) and np.isfinite(extra).all(),
                'invalid D(-2) extra Yukawa')
        ans['extra_Y1_Y2Conj'] = candidates(extra)
        ans['D_self_bilinear_at_F_GeV2'] = values['muT3GeneralS2Sq']
        ans['D_five_extra_quartics_at_F'] = {
            k: v for k, v in values.items() if k.startswith('lambdaT3GeneralQ')}
        require(len(ans['D_five_extra_quartics_at_F']) == 5,
                'missing D(-2) general quartic at F')
    return ans


def check_audit_report(report: Mapping[str, Any], expected_hash: str,
                       output_folder: Path) -> dict:
    require(report.get('format') == REPORT_FORMAT, 'wrong Laurent audit report format')
    require(report.get('status') in {
        'LoopFunctionsEvaluated_ExplicitLaurentSeparated_TreeRemainderPreserved_AuditOnly',
        'LoopFunctionsEvaluated_NoExplicitRegulator_TreeRemainderPreserved_AuditOnly',
    }, 'Wolfram loop-function/Laurent audit did not finish: '
            + str(report.get('reason', report.get('status'))))
    require(report.get('source_sha256') == expected_hash,
            'Wolfram read different one-loop source bytes')
    require(report.get('full_expression_hbar_decomposition_exact') is True and
            report.get('hbar_higher_order_absent') is True and
            report.get('hbar1_nonzero') is True and
            report.get('all_operators_preserved') is True,
            'exact hbar^0 + hbar^1 decomposition or full source preservation failed')
    require(report.get('hbar0_only_recognised_quadratic_mass_terms') is True,
            'hbar^0 remainder has not been checked against the known mass inventory')
    require(report.get('unreconciled_tree_mass_coordinate_identity_verified') is False
            and report.get('tree_mass_remainder_dropped_from_source') is False
            and report.get('tree_mass_remainder_included_in_one_loop_coefficient') is False,
            'unverified tree mass coordinate relation must not be imposed')
    tree_count = report.get('unreconciled_hbar0_mass_term_count')
    loop_count = report.get('raw_hbar1_term_count')
    source_count = report.get('original_source_term_count')
    require(all(type(n) is int and n >= 0 for n in (tree_count,loop_count,source_count))
            and tree_count in (0,4,6) and loop_count > 0
            and source_count == tree_count + loop_count,
            'unexpected hbar^0 inventory or source operator accounting')
    require(report.get('unreconciled_hbar0_mass_remainder_present') is (tree_count > 0)
            and report.get('one_loop_hbar_linearity_exact') is (tree_count == 0),
            'incorrect original hbar-linearity classification')
    require(report.get('native_fermions_absent') is True,
            'heavy fermion left in matched EFT1')
    require(report.get('renormalised_MSbar_Wilson_boundary_computed') is False and
            report.get('source_scale_substitution_performed') is False,
            'raw audit incorrectly claims physical numerical Wilsons')
    files = report.get('output_sha256', {})
    required = {'raw_hbar1_coefficient.wxf',
                'unreconciled_hbar0_mass_remainder.wxf',
                'evaluated_full_hbar1_coefficient.wxf'}
    if 'ExplicitLaurentSeparated' in report['status']:
        required |= {'explicit_pole_residue_unsubtracted.wxf',
                     'epsilon_zero_regular_unsubtracted.wxf'}
        require(report.get('explicit_laurent_reconstruction_exact') is True,
                'the explicit Laurent decomposition is not exact')
    require(isinstance(files, dict) and required <= set(files),
            'audit omitted full Wilson one-loop/zero-order/Laurent WXF expressions')
    for filename, digest in files.items():
        require(isinstance(filename, str) and '/' not in filename and '\\' not in filename
                and filename.endswith('.wxf'), 'invalid Wolfram export name')
        require(sha(output_folder / filename) == digest,
                'Wolfram symbolic output checksum mismatch: ' + filename)
    return {
        'status': report['status'],
        'source_sha256': expected_hash,
        'wolfram_output_sha256': files,
        'regulator_symbol_inputform': report.get('regulator_symbol_inputform'),
        'pole_expression_formal_only': True,
        'unreconciled_hbar0_mass_term_count': tree_count,
        'raw_hbar1_term_count': loop_count,
        'original_expression_hbar_linear': tree_count == 0,
        'full_expression_hbar_decomposition_exact': True,
        'numerical_finite_Wilson_matching_complete': False,
    }

# First-threshold raw source checks for the Laurent diagnostic
# Source-preserving Batch-2 first-threshold adapter (not a physical Wilson solver).
# 
# This module deliberately refuses to call a bare Matchete one-loop EFT a finite
# numerical Wilson coefficient.  Native Matchete, RGBeta, and the flavour basis
# have not been connected by a certified coupling/CG dictionary in this project.

SCHEMA = "t3-thesis-full-general-batch2-raw-fermion-v1"
HEAVY = frozenset(("MF", "y1", "y2", "y1Conj", "y2Conj"))
D_QUARTICS = frozenset((
    "lambdaT3GeneralQ000004I1", "lambdaT3GeneralQ000013I1",
    "lambdaT3GeneralQ001102I1", "lambdaT3GeneralQ020101I1",
    "lambdaT3GeneralQ110002I1",
))
BLOCKERS = (
    "Source-normalised RGBeta to Matchete coupling/CG and heavy-flavour-mass dictionary",
    "Complete one-loop EFT1 operator projection, including all generated operators",
    "MSbar UV-hard minus EFT1-soft subtraction/counterterm with pole cancellation",
    "Full EFT1 one-loop Wilson anomalous dimensions and operator mixing",
    "Full scalar-mass-eigenfield tensor mapping for subsequent scalar threshold",
)


class MatchingIncomplete(RuntimeError):
    """A required physical step cannot be inferred from a symbolic match."""


def require_raw_source(condition: bool, message: str) -> None:
    if not condition:
        raise MatchingIncomplete("Batch2: " + message)


def raw_source_sha(path: Path) -> str:
    path = Path(path)
    require_raw_source(path.is_file(), "missing source file: " + str(path))
    return sha256(path.read_bytes()).hexdigest()


def load_json(path: Path) -> dict:
    data = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    require_raw_source(isinstance(data, dict), "expected JSON object: " + str(path))
    return data


def write_json(path: Path, data: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_suffix(path.suffix + ".partial")
    partial.write_text(json.dumps(data, indent=2, sort_keys=True,
                                  allow_nan=False) + "\n", encoding="utf-8")
    partial.replace(path)


def native_numbers(values: Mapping[str, Any], model: str, *, at_f: bool = True) -> dict:
    """Check every native beta coordinate and retain all permitted interactions.

    The 3x3 MF rotations are exposed without guessing their chiral assignment.
    They are *not* a Matchete/RGBeta physical dictionary.
    """
    require_raw_source(model in MODELS, "unsupported model")
    names = set(values)
    must = {"MF", "y1", "y2", "mS1Sq", "mS2Sq", "lambdaT3"}
    require_raw_source(must <= names, "missing native input(s): " + str(sorted(must - names)))
    expected_extra = {"y2Conj", "muT3GeneralS2Sq"} | D_QUARTICS if model == "D_-2" else set()
    found_extra = {n for n in names if n in {"y1Conj", "y2Conj", "muT3GeneralS1Sq",
                                               "muT3GeneralS2Sq", "muT3GeneralS1S2"}
                   or n.startswith("lambdaT3GeneralQ")}
    require_raw_source(found_extra == expected_extra,
            "incorrect model's symmetry-allowed live inventory: missing="
            + str(sorted(expected_extra - found_extra)) + ", extra="
            + str(sorted(found_extra - expected_extra)))
    native = {key: np.asarray(decode_native(val), dtype=complex)
              for key, val in values.items()}
    require_raw_source(all(np.isfinite(x).all() for x in native.values()), "nonfinite native input")
    require_raw_source(all(native[n].shape == (3, 3) for n in ("MF", "y1", "y2")),
            "heavy flavour matrices must all be 3x3")
    if "y2Conj" in native:
        require_raw_source(native["y2Conj"].shape == (3, 3), "D_-2 y2Conj not 3x3")
    masses = np.linalg.svd(native["MF"], compute_uv=False)
    require_raw_source(np.min(masses) > 0, "MF must be invertible")
    u, singular, vh = np.linalg.svd(native["MF"])
    residual = np.max(abs(u.conj().T @ native["MF"] @ vh.conj().T - np.diag(singular)))
    require_raw_source(residual <= 1e-9 * max(1., float(max(singular))),
            "heavy-mass singular-value decomposition did not reconstruct")
    mu2 = complex(native["muT3GeneralS2Sq"]) if model == "D_-2" else 0j
    # The existing full-general D_-2 Matchete source supports a *real*
    # holomorphic self-bilinear, but not an independent complex phase.
    require_raw_source(abs(mu2.imag) <= 1e-11 * max(1., abs(mu2.real)),
            "D_-2 native holomorphic mass has a physical unimplemented complex phase")
    m1 = complex(native["mS1Sq"]); m2 = complex(native["mS2Sq"])
    require_raw_source(abs(m1.imag) < 1e-7 and abs(m2.imag) < 1e-7,
            "diagonal scalar masses must be real")
    scalar_eigenvalues = ([m1.real] * 2 if model == "A_-4" else [m1.real] * 6)
    if model == "A_-4":
        scalar_eigenvalues += [m2.real] * 6
    else:
        scalar_eigenvalues += [m2.real - 2 * abs(mu2), m2.real + 2 * abs(mu2)]
    require_raw_source(min(scalar_eigenvalues) > 0, "tachyonic scalar input at fermion threshold")
    require_raw_source(len(scalar_eigenvalues) == 8, "wrong number of real scalar components")
    return {
        "model": model,
        "scale_GeV": 1e5 if at_f else None,
        "native_parameter_values": {k: encode_native(v) for k, v in native.items()},
        "native_parameter_names": sorted(native),
        "heavy_fermion_singular_masses_GeV": sorted(float(x) for x in singular),
        "fermion_left_svd_matrix": encode_native(u),
        "fermion_right_svd_matrix": encode_native(vh.conj().T),
        "heavy_svd_is_only_a_diagnostic_not_Matchete_rotation": True,
        "candidate_scalar_quadratic_mass_eigenvalues_GeV2": sorted(scalar_eigenvalues),
        "neutral_scalar_self_bilinear_GeV2": encode_native(mu2),
        "all_f_fermion_modes_still_present": True,
        "scalar_multiplets_light_at_f": ["S1", "S2"],
        "matchete_to_rgbeta_dictionary_applied": False,
        "source_exact_one_loop_wilson_numbers_produced": False,
    }


def verify_native_wolfram(folder: Path, model: str) -> dict:
    """Reuse existing RunT3GeneralFThresholdBatch's source/CG guard."""
    from validation.matching.fermion.RunT3GeneralFThresholdBatch import verify_native_tree
    result = verify_native_tree(folder, model, 1)
    report = load_json(folder / "native_status.json")
    require_raw_source(report.get("raw_one_loop_F_matching_included") is True,
            "Matchete did not request the complete one-loop F threshold")
    data_dir = folder / "data"
    prefix = "eft1_after_F"
    files = {
        "tree": data_dir / f"{prefix}_tree_inputform.txt",
        "one_loop": data_dir / f"{prefix}_one_loop_inputform.txt",
        "compact": data_dir / f"{prefix}_compact_inputform.txt",
        "rge_export": data_dir / f"{prefix}_rge_export.json",
        "tree_wilson_seed": next(iter(data_dir.glob("*wilson_seed.json")), None),
    }
    require_raw_source(all(p is not None and p.is_file() and p.stat().st_size > 0
                for p in files.values()), "incomplete native Matchete matching outputs")
    rge = load_json(files["rge_export"])
    require_raw_source(rge.get("IntegratedFields") == ["F"]
            and rge.get("ActiveHeavyFields") == ["S1", "S2"],
            "one-loop matched EFT is not fermion-first with both scalars light")
    text = files["one_loop"].read_text(encoding="utf-8")
    require_raw_source("hbar" in text, "one-loop matched EFT contains no loop-bookkeeping factor")
    require_raw_source("Field[NewFermion" not in text,
            "one-loop matched EFT retains integrated fermion field")
    return {
        **result,
        "native_source_files_sha256": {n: raw_source_sha(p) for n, p in files.items()},
        "native_rge_export": rge,
        "raw_matchete_loop_different_from_zero": text.strip() not in ("0", "0.")
    }


def verify_ledger(report: Mapping[str, Any], raw_path: Path) -> dict:
    """Full operator ledger must account for the exact unmodified bare source.

    The ledger records ALL terms. It does NOT project to only LLSS/LLHH.
    """
    require_raw_source(report.get("format") == "t3-batch2-complete-loop-operator-ledger-v1",
            "wrong Matchete operator ledger format")
    require_raw_source(report.get("status") == "UnrenormalisedOneLoopTermsEnumerated",
            "Matchete operator ledger did not finish successfully")
    require_raw_source(report.get("source_sha256") == raw_source_sha(raw_path),
            "operator ledger source SHA differs from native one-loop output")
    n = report.get("term_count")
    terms = report.get("terms")
    require_raw_source(type(n) is int and n > 0 and isinstance(terms, list) and len(terms) == n,
            "one-loop terms are missing or incomplete")
    require_raw_source(all(type(v) is dict and type(v.get("raw_inputform")) is str
                and v["raw_inputform"] for v in terms),
            "invalid Matchete full operator term entry")
    require_raw_source(report.get("exact_reconstruction_by_expansion") is True,
            "Matchete full one-loop expression was not reconstructed from every term")
    require_raw_source(report.get("only_fermions_integrated_out") is True,
            "F-only threshold field criterion failed")
    require_raw_source(report.get("finite_msbar_wilson_coefficients_computed") is False,
            "bare one-loop ledger incorrectly promoted to finite Wilson coefficients")
    return {
        "term_count": n,
        "one_loop_input_sha256": raw_source_sha(raw_path),
        "operator_ledger_classification_complete": True,
        "finite_msbar_wilson_coefficients_computed": False,
        "raw_one_loop_operator_sector_counts": report.get("sector_counts", {}),
    }


def batch2_scope() -> dict:
    return {
        "source_interactions": "general symmetry-allowed Matchete native UV",
        "matched_scope": "all heavy fermions simultaneously, all other fields light, through one loop",
        "matching_scale_GeV": 1e5,
        "subtraction_scheme_target": "MSbar: UV one-loop hard - EFT1 soft + counterterms",
        "subtraction_scheme_implemented": False,
        "numerical_complete_Wilson_projection_implemented": False,
        "eft1_all_operator_one_loop_ADM_implemented": False,
        "physical_matching_succeeded": False,
        "missing_physics": list(BLOCKERS),
        "restricted_analytic_triangle_used": False,
    }

# native_pole_closure_batch7 reference
SCHEMA = "t3-native-source-pole-closure-batch7-v1"
STATUS = "NUMERICAL_SOURCE_RESOLVED_COUNTERTERM_AND_POLE_AUDIT_CONDITIONAL"
POLE_WITNESS_MODELS = (
    'A_-4', 'A_-2', 'A_+0', 'B_-3', 'B_-1', 'B_+1',
    'C_-3', 'C_-1', 'C_+1', 'D_-2', 'D_+0', 'D_+2',
    'E_-4', 'E_-2', 'E_+0', 'E_+2',
)
COMPLETE_MATCHING_GATES = (
    "native_expression_proven_bare_UV_1PI",
    "native_UV_counterterms_explicit",
    "complete_hard_topology_inventory",
    "signed_GammaCC_Weyl_normalisation_verified",
    "UV_minus_EFT1_soft_matching_verified",
    "all_scalar_threshold_matching_complete",
)


def _matrix(x: Any, label: str) -> np.ndarray:
    a = np.asarray(x, dtype=np.complex128)
    if a.shape != (3, 3) or not np.isfinite(a).all():
        raise ValueError(f"{label}: expected finite complex 3x3")
    return a


def native_pole_closure_batch7_relative(a: Any, b: Any) -> float:
    x, y = np.asarray(a), np.asarray(b)
    if x.shape != y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("Cannot compute relative norm for different/nonfinite tensors")
    return float(np.linalg.norm(x - y) / max(float(np.linalg.norm(y)), 1e-100))


def symmetry_split(x: Any, label: str = "matrix") -> dict[str, Any]:
    """Keep complex transpose, NEVER Hermitian conjugation for Majorana C5."""
    a = _matrix(x, label)
    s = (a + a.T) / 2
    antisym = (a - a.T) / 2
    return {
        "raw": a, "symmetric": s, "antisymmetric": antisym,
        "raw_norm": float(np.linalg.norm(a)),
        "symmetric_norm": float(np.linalg.norm(s)),
        "antisymmetric_norm": float(np.linalg.norm(antisym)),
        "antisymmetric_fraction": float(np.linalg.norm(antisym) /
                                        max(float(np.linalg.norm(a)), 1e-100)),
        "transpose_residual": native_pole_closure_batch7_relative(a, a.T),
    }


def physical_total(x: Any, label: str, tolerance: float = 1e-9) -> np.ndarray:
    """Only total Wilson coefficients or certified physical tensors use this gate."""
    if not isfinite(tolerance) or tolerance <= 0:
        raise ValueError("Invalid physical symmetry tolerance")
    part = symmetry_split(x, label)
    if part["transpose_residual"] > tolerance:
        raise ValueError(f"{label}: physical C5 violates flavour symmetry, "
                         f"relative={part['transpose_residual']:.6g}")
    return part["symmetric"]


def matrix_record(x: Any, label: str, *, physical: bool = False) -> dict[str, Any]:
    """JSON-ready exact raw matrix, and a NON-DESTRUCTIVE symmetry diagnostic.

    For a source summand with nonzero antisymmetry there is deliberately no
    mass interpretation and no symmetrisation. The raw matrix is unchanged.
    """
    p = symmetry_split(x, label)
    if physical:
        physical_total(x, label)
    a = p["raw"]
    return {
        "real": a.real.tolist(), "imag": a.imag.tolist(),
        "frobenius_GeV_inverse": p["raw_norm"],
        "symmetric_norm": p["symmetric_norm"],
        "antisymmetric_norm": p["antisymmetric_norm"],
        "transpose_residual": p["transpose_residual"],
        "antisymmetric_fraction": p["antisymmetric_fraction"],
        "physical_total_validation_applied": bool(physical),
    }


def _source_stack(arr: Any, names: Sequence[str], label: str) -> np.ndarray:
    x = np.asarray(arr, dtype=complex)
    if x.ndim != 3 or x.shape[1:] != (3, 3) or not len(names) == len(x):
        raise ValueError(f"{label}: require one finite complex 3x3 per source")
    if not np.isfinite(x).all() or not names or len(set(names)) != len(names):
        raise ValueError(f"{label}: invalid finite source tensor/name inventory")
    if any(not isinstance(n, str) or not n for n in names):
        raise ValueError(f"{label}: source names must be nonempty strings")
    return x


def source_cancellation_ledger(source_matrices: Any, names: Sequence[str],
                               expected_total: Any,
                               *, label: str, tolerance: float = 1e-9) -> dict[str, Any]:
    """Check complete source summation, preserving antisymmetric cancellation.

    A per-source antisymmetric contribution is NOT an independently physical
    Wilson coefficient. If their sum is symmetric they can cancel; if their
    sum is not symmetric the aggregate remains blocked.
    """
    arrays = _source_stack(source_matrices, names, label)
    expected = physical_total(expected_total, f"{label} expected total", tolerance)
    summed_raw = arrays.sum(axis=0)
    rel = native_pole_closure_batch7_relative(summed_raw, expected)
    if rel > tolerance:
        raise ValueError(f"{label}: source sum fails total reassembly {rel:.6g}")
    combined = physical_total(summed_raw, f"{label} source sum", tolerance)
    anti_sources = np.asarray([symmetry_split(m)["antisymmetric"] for m in arrays])
    total_source_antisym_norm = float(np.sum(np.linalg.norm(anti_sources, axis=(1, 2))))
    residual_anti_norm = float(np.linalg.norm(anti_sources.sum(axis=0)))
    return {
        "source_count": len(names),
        "source_names": list(names),
        "per_source": {name: matrix_record(value, name) for name, value in zip(names, arrays)},
        "total": matrix_record(combined, label + " total", physical=True),
        "reassembly_residual": rel,
        "sum_abs_antisymmetric_norm": total_source_antisym_norm,
        "net_antisymmetric_norm": residual_anti_norm,
        "antisymmetric_cancellation_fraction": (
            float(1 - residual_anti_norm / total_source_antisym_norm)
            if total_source_antisym_norm > 0 else 1.0),
        "source_matrices_preserved_unsymmetrised": True,
    }


def source_by_native_label(kernels: Any, labels: Sequence[str]) -> dict[str, np.ndarray]:
    """Retain *raw* native quartic grouping before any flavour symmetry gate.

    Native input geometry is [Matchete kernel, 3 heavy F, 3, 3]. A native
    source may not be separately symmetric, while the sum must be.
    """
    z = np.asarray(kernels, complex)
    if z.ndim != 4 or z.shape[1:] != (3, 3, 3) or len(labels) != len(z):
        raise ValueError("Native Matchete source tensor/label mismatch")
    if not np.isfinite(z).all() or not labels:
        raise ValueError("Nonfinite/empty native source tensor")
    grouped: dict[str, np.ndarray] = {}
    for label, piece in zip(labels, z):
        if not isinstance(label, str) or not label.startswith("lambda"):
            raise ValueError("Native quartic label absent")
        if label not in grouped:
            grouped[label] = np.zeros((3, 3), complex)
        grouped[label] += piece.sum(axis=0)
    total = z.sum(axis=(0, 1))
    if native_pole_closure_batch7_relative(sum(grouped.values(), np.zeros((3, 3), complex)), total) > 1e-10:
        raise ValueError("Native labelled source aggregation failed")
    return grouped


def linear_coefficient_diagnostic(reference: Any, candidate: Any) -> dict[str, Any]:
    """Complex least-squares scalar mapping, DIAGNOSTIC ONLY.

    Even a tiny residual is not a derivation of a spinor/Matchete convention;
    fitted coefficients MUST NOT feed the matching or neutrino mass.
    """
    x = _matrix(reference, "reference")
    y = _matrix(candidate, "candidate")
    norm_sq = float(np.vdot(x, x).real)
    if norm_sq <= 1e-200:
        return {"fit_defined": False, "coefficient_real": None,
                "coefficient_imag": None, "postfit_residual_relative": None,
                "fit_used_in_physics": False}
    z = np.vdot(x, y) / norm_sq
    fitted = z * x
    return {"fit_defined": True, "coefficient_real": float(z.real),
            "coefficient_imag": float(z.imag),
            "postfit_residual_relative": native_pole_closure_batch7_relative(y, fitted),
            "candidate_minus_reference_relative": native_pole_closure_batch7_relative(y, x),
            "fit_used_in_physics": False}


def native_pole_evidence(*, native: Any, eft1_ct: Any,
                         candidate_adm: Any,
                         candidate_scalar_adm: Any) -> dict[str, Any]:
    """Quantify, never artificially cancel, all known pole mismatches.

    Matchete MatchedEFT PL expressions have NOT been shown to represent the
    bare UV 1PI amplitude. Thus differences here are comparison diagnostics,
    NOT a sum of renormalized UV + EFT1 counterterms.
    """
    n = physical_total(native, "total native Laurent pole")
    c = physical_total(eft1_ct, "EFT1 scalar bubble CT")
    adm = physical_total(candidate_adm, "seven-channel EFT1 ADM CT")
    scalar = physical_total(candidate_scalar_adm, "EFT1 scalar-pair ADM CT")
    return {
        "native_pole": matrix_record(n, "native pole", physical=True),
        "EFT1_scalar_bubble_CT": matrix_record(c, "EFT1 scalar CT", physical=True),
        "native_minus_EFT1_scalar_CT": matrix_record(n - c, "native - EFT1 scalar CT", physical=True),
        "candidate_EFT1_seven_channel_CT": matrix_record(adm, "EFT1 candidate ADM", physical=True),
        "native_minus_candidate_ADM": matrix_record(n - adm, "native - candidate ADM", physical=True),
        "native_vs_scalar_CT_relative": native_pole_closure_batch7_relative(n, c),
        "native_vs_full_EFT1_ADM_relative": native_pole_closure_batch7_relative(n, adm),
        "explicit_scalar_CT_vs_candidate_scalar_ADM_relative": native_pole_closure_batch7_relative(c, scalar),
        "formal_normalisation_fit_native_vs_scalar_CT": linear_coefficient_diagnostic(c, n),
        "formal_normalisation_fit_native_vs_full_ADM": linear_coefficient_diagnostic(adm, n),
        "native_is_proven_bare_UV_amplitude": False,
        "native_UV_counterterms_calculated": False,
        "UV_pole_cancellation_verified": False,
        "counterterm_fitted_to_cancel_native": False,
    }


def scalar_integral_checks(*, explicit_ct: Any,
                           batch5_soft_pole: Any,
                           b0_scale_ct: Any,
                           atol_relative: float = 1e-8) -> dict[str, Any]:
    c = physical_total(explicit_ct, "explicit scalar CT")
    neg_soft = physical_total(-_matrix(batch5_soft_pole, "soft bare pole"), "negative soft pole")
    slope = physical_total(b0_scale_ct, "finite B0 scale slope")
    r1 = native_pole_closure_batch7_relative(c, neg_soft)
    r2 = native_pole_closure_batch7_relative(c, slope)
    if max(r1, r2) > atol_relative:
        raise ValueError(f"Explicit scalar CT disagrees with B0 or saved soft pole: {r1}, {r2}")
    return {"CT_vs_negative_soft_pole_relative": r1,
            "CT_vs_B0_scale_slope_relative": r2,
            "EFT1_scalar_bubble_self_pole_cancelled": True,
            "complete_UV_pole_cancelled": False}


def certify_matching(evidence: Mapping[str, bool] | None = None) -> dict[str, Any]:
    """Fail closed: no batch is allowed to imply external UV validation."""
    evidence = dict(evidence or {})
    extra = set(evidence) - set(COMPLETE_MATCHING_GATES)
    if extra:
        raise ValueError(f"Unknown certification gate(s): {sorted(extra)}")
    gates = {name: bool(evidence.get(name, False)) for name in COMPLETE_MATCHING_GATES}
    return {"gates": gates, "complete_matching_claim_allowed": all(gates.values()),
            "missing_gates": [name for name, ok in gates.items() if not ok],
            "no_synthetic_UV_counterterm": True}


# RunGeneralT3EFT1HardPoleAudit independent reference
rungeneralt3eft1hardpoleaudit__doc = 'Audit B_-1/C_-1 F-first EFT1 Matchete raw LLHH poles and matching logs.\n\nReads existing *successful* Matchete exports without rerunning Matchete.\nNo field-contraction reduction, MSbar certification, or physical C5 claim.\n\n    python -m validation.matching.fermion.NativeLaurent --all\n    python -m validation.matching.fermion.NativeLaurent --model B_-1\n'



import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import re
from typing import Any, Mapping

ROOT = Path(__file__).resolve().parents[3]
INPUT = ROOT / 'output/general_t3_mass_eigen_matchete/eft1_fermion_first_oneloop'
OUTPUT = ROOT / 'output/general_t3_mass_eigen_matchete/eft1_hard_pole_audit'
rungeneralt3eft1hardpoleaudit__MODELS = ('B_-1', 'C_-1')
INPUT_FORMAT = 't3-mass-eigen-fermion-first-eft1-oneloop-v1'
INPUT_STATUS = 'FermionFirstOneLoopRawSectorsExtractedNotRenormalized'
OUTPUT_FORMAT = 't3-fermion-first-hard-llhh-pole-log-audit-v1'
OUTPUT_STATUS = 'RawHardLLHHOperatorPoleLogFactorizationVerifiedNotPhysicalC5'
REGULATOR = '\u03f5'  # Exact Unicode symbol in the uploaded Matchete InputForm.
MATCH_LOG = 'Log[\u03bcbar2/Coupling[MF, {}, 0]^2]'
ZERO_ERROR = 'T3 EFT1 hard-pole audit fail-closed: '
QUARTICS = (
    'lambdaT3',
    'lambdaT3ExtraQ020020I1',
    'lambdaT3ExtraQ020200I1',
)
COUPLING = re.compile(r'(?:Bar\[)?Coupling\[([A-Za-z][A-Za-z0-9]*),')


def fail(message: str) -> None:
    raise ValueError(ZERO_ERROR + message)


def model_stem(model: str, which: str = 'final') -> str:
    if model not in rungeneralt3eft1hardpoleaudit__MODELS or which not in ('final', 'initial'):
        fail(f'Unsupported model/which: {model!r}/{which!r}')
    return model.replace('-', 'm').replace('+', 'p') + '_' + which + '_eft1_fermion_first_oneloop'


def _balanced_terms(raw: str) -> list[tuple[int, str]]:
    """Losslessly split *top-level* InputForm Plus into signed terms.

    This is a lexical decomposition, not Mathematica evaluation or an
    unsound attempt to parse or simplify internal tensor contractions.
    """
    raw = raw.strip()
    if not raw or raw == '0':
        fail('Raw hard LLHH expression is absent or zero')
    par = square = curly = 0
    start = 0
    sign = 1
    parts: list[tuple[int, str]] = []
    for index, char in enumerate(raw):
        if char == '(':
            par += 1
        elif char == ')':
            par -= 1
        elif char == '[':
            square += 1
        elif char == ']':
            square -= 1
        elif char == '{':
            curly += 1
        elif char == '}':
            curly -= 1
        if min(par, square, curly) < 0:
            fail(f'Unbalanced Mathematica delimiters at offset {index}')
        if (
            char in '+-' and par == square == curly == 0
            and index > 0 and raw[index - 1] == ' '
            and index + 1 < len(raw) and raw[index + 1] == ' '
        ):
            part = raw[start:index].strip()
            if not part:
                fail('Empty top-level term')
            parts.append((sign, part))
            sign = 1 if char == '+' else -1
            start = index + 1
    if (par, square, curly) != (0, 0, 0):
        fail('Unbalanced Mathematica delimiters at end of source')
    part = raw[start:].strip()
    if not part:
        fail('Empty final term')
    parts.append((sign, part))
    if render_terms(parts) != raw:
        fail('Top-level term decomposition is not byte-reconstructible')
    return parts


def render_terms(terms: list[tuple[int, str]]) -> str:
    if not terms:
        return '0'
    result = ''
    for i, (sign, term) in enumerate(terms):
        if sign not in (-1, 1) or not term:
            fail('Malformed signed term')
        if i == 0:
            result = ('- ' if sign < 0 else '') + term
        else:
            result += (' + ' if sign > 0 else ' - ') + term
    return result


def _sector(term: str) -> str:
    pole = REGULATOR in term
    logged = 'Log[' in term
    if pole and logged:
        fail('Term mixes pole and matching-scale log; cannot isolate')
    if pole:
        if term.count(REGULATOR) != 1 or REGULATOR + '*' not in term:
            fail('Unknown regulator representation or multiple poles')
        return 'pole'
    if logged:
        if term.count(MATCH_LOG) != 1 or term.count('Log[') != 1:
            fail('Unknown logarithm or multiple logarithms')
        return 'log'
    return 'finite'


def _operator_coefficient_term(term: str, sector: str) -> str:
    """Remove only known *multiplicative* regulator or logarithm tokens.

    Pole and log residues are still FULL LLHH OPERATORS (with CGs/H/L).
    Nothing is stripped from SU(2), Lorentz or flavour tensor factors.
    """
    if sector == 'pole':
        result = term.replace(REGULATOR + '*', '')
    elif sector == 'log':
        result = term.replace('*' + MATCH_LOG, '')
    else:
        result = term
    # Original B expression stores 1/(ϵ*MF), finite counterpart 1/MF.
    # Parentheses around the *sole* MF denominator do not change content.
    result = result.replace('/(Coupling[MF, {}, 0])', '/Coupling[MF, {}, 0]')
    if REGULATOR in result or 'Log[' in result:
        fail('Residual unprocessed regulator/logarithm after isolation')
    if result == term and sector != 'finite':
        fail(f'Failed to extract the {sector} coefficient')
    return result


def _chirality(term: str) -> str:
    if term.count('Proj[-1]') == 1 and 'Proj[1]' not in term:
        return 'holomorphic_PL'
    if term.count('Proj[1]') == 1 and 'Proj[-1]' not in term:
        return 'conjugate_PR'
    fail('Unrecognized or mixed Majorana projector structure')


def _quartic(term: str) -> str:
    names = [x for x in COUPLING.findall(term) if x in QUARTICS]
    if len(names) != 1:
        fail(f'Expected exactly one quartic source coupling, got {names!r}')
    return names[0]


def _validate_operator(term: str) -> None:
    if (term.count('hbar*') != 1 or 'hbar^' in term or
            term.count('GammaCC') != 1):
        fail('Wrong loop order or Majorana bilinear content')
    if term.count('Field[H, Scalar') != 2 or term.count('Field[l, Fermion') != 2:
        fail('Not exactly two Higgs and two lepton fields')
    if any(f'Field[{s},' in term for s in ('NewFermion', 'NewScalarX', 'NewScalarY')):
        fail('Unexpected heavy/light BSM field in hard LLHH sector')
    if term.count('Coupling[MF, {}, 0]') < 1:
        fail('Missing fermion mass in loop-order dimension-five term')
    _chirality(term)
    _quartic(term)
    if 'ε' in term or '\\[Epsilon]' in term or 'epsilon' in term.lower():
        fail('Unrecognized epsilon-like regulator')


def factorize_hard_sector(raw: str, *, expected_count: int = 204) -> dict[str, Any]:
    terms = _balanced_terms(raw)
    if len(terms) != expected_count:
        fail(f'Expected {expected_count} raw LLHH terms; found {len(terms)}')
    buckets: dict[tuple[int, str], dict[str, list[tuple[int, str]]]] = defaultdict(
        lambda: defaultdict(list)
    )
    by_sector: Counter[str] = Counter()
    by_chirality: Counter[str] = Counter()
    by_quartic: Counter[str] = Counter()
    source_sectors: dict[str, list[tuple[int, str]]] = {
        'finite': [], 'pole': [], 'log': []
    }
    coefficient_sectors: dict[str, list[tuple[int, str]]] = {
        'finite': [], 'pole': [], 'log': []
    }
    chirality_sectors: dict[str, list[tuple[int, str]]] = {
        'holomorphic_PL': [], 'conjugate_PR': []
    }
    for sign, term in terms:
        _validate_operator(term)
        sector = _sector(term)
        coeff = _operator_coefficient_term(term, sector)
        chirality = _chirality(term)
        quartic = _quartic(term)
        key = (sign, coeff)
        buckets[key][sector].append((sign, term))
        source_sectors[sector].append((sign, term))
        coefficient_sectors[sector].append((sign, coeff))
        by_sector[sector] += 1
        by_chirality[f'{chirality}.{sector}'] += 1
        by_quartic[f'{quartic}.{sector}'] += 1
        if sector == 'finite':
            chirality_sectors[chirality].append((sign, coeff))
    if set(by_sector) != {'finite', 'pole', 'log'}:
        fail(f'Unexpected sector inventory: {dict(by_sector)}')
    if len(buckets) * 3 != len(terms):
        fail('Operator structures are not grouped into 3-way triplets')
    for key, sectors in buckets.items():
        if {k: len(v) for k, v in sectors.items()} != {
            'finite': 1, 'pole': 1, 'log': 1
        }:
            fail('Pole/log/finite coefficients do not match termwise')
    n = len(buckets)
    if any(by_sector[k] != n for k in ('finite', 'pole', 'log')):
        fail('Unequal pole/log/finite term counts')
    if by_chirality['holomorphic_PL.finite'] != n // 2 or n % 2:
        fail('Unexpected holomorphic/projector distribution')
    if by_chirality['conjugate_PR.finite'] != n // 2:
        fail('Unexpected conjugate/projector distribution')
    finite_key = Counter(coefficient_sectors['finite'])
    for k in ('pole', 'log'):
        if Counter(coefficient_sectors[k]) != finite_key:
            fail('Pole/log coefficient not equal to finite coefficient')
    source_strings = {k: render_terms(v) for k, v in source_sectors.items()}
    coefficient_strings = {k: render_terms(v) for k, v in coefficient_sectors.items()}
    if any(REGULATOR in v or 'Log[' in v for v in coefficient_strings.values()):
        fail('Non-finite factor in extracted coefficient sector')
    return {
        'term_count': len(terms),
        'independent_signed_operator_structures': n,
        'sector_counts': dict(by_sector),
        'chirality_counts': dict(by_chirality),
        'quartic_source_counts': dict(by_quartic),
        'pole_log_finite_coefficients_identical_termwise': True,
        'original_sector_strings': source_strings,
        'coefficient_sector_strings': coefficient_strings,
        'holomorphic_finite_operator': render_terms(chirality_sectors['holomorphic_PL']),
        'conjugate_finite_operator': render_terms(chirality_sectors['conjugate_PR']),
    }


def _sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _read_report(path: Path, model: str, stem: str) -> dict[str, Any]:
    if not path.is_file():
        fail(f'Input certificate not found: {path}')
    try:
        cert = json.loads(path.read_text(encoding='utf-8'))
    except (ValueError, OSError) as exc:
        fail(f'Unreadable matching certificate {path}: {exc}')
    if not isinstance(cert, Mapping):
        fail('Matchete matching certificate must be a JSON object')
    expected = {
        'format': INPUT_FORMAT, 'status': INPUT_STATUS, 'model': model,
        'matching_approach': 'FermionFirstTreeAndOneLoopScalarsRemainLight',
        'matching_EFT_order': 5, 'matching_loop_order': 1,
        'source_quartic_count': 17, 'source_yukawa_count': 2,
        'fermion_heavy_mass_basis_detailed_check_passed': True,
        'tree_matching_completed': True, 'one_loop_matching_completed': True,
        'raw_hard_llhh_no_fermion_field': True,
        'loop_difference_fermion_absent': True,
        'raw_hard_llhh_scheme_renormalized': False,
        'raw_hard_llhh_pole_rge_certified': False,
        'eft1_rge_performed': False,
        'scalar_threshold_matching_performed': False,
        'one_loop_hard_fermion_matching_performed': False,
        'physical_C5_computed': False,
        'sequential_EFT1_completed': False,
        'physical_matching_performed': False,
    }
    for key, target in expected.items():
        if cert.get(key) != target or type(cert.get(key)) is not type(target):
            fail(f'Invalid input matching certificate {key}: {cert.get(key)!r}')
    required_files = {
        'raw_hard_llhh_file': stem + '_raw_hard_llhh_sector.inputform.txt',
        'one_loop_difference_file': stem + '_eft1_one_loop_correction.inputform.txt',
        'llss_inputform_file': stem + '_llss_tree.inputform.txt',
    }
    for key, expected_name in required_files.items():
        if cert.get(key) != expected_name:
            fail(f'Invalid source filename for {key}')
    if cert.get('raw_hard_llhh_candidate_term_count') != 204:
        fail('Unexpected raw hard term count in input certificate')
    return cert


def audit_model(model: str, *, input_dir: Path = INPUT, output_dir: Path = OUTPUT,
                which: str = 'final') -> dict[str, Any]:
    stem = model_stem(model, which)
    source_path = input_dir / (stem + '.json')
    cert = _read_report(source_path, model, stem)
    raw_path = input_dir / cert['raw_hard_llhh_file']
    difference_path = input_dir / cert['one_loop_difference_file']
    llss_path = input_dir / cert['llss_inputform_file']
    for path in (raw_path, difference_path, llss_path):
        if not path.is_file() or path.stat().st_size == 0:
            fail(f'Missing/empty source artifact: {path}')
    raw = raw_path.read_text(encoding='utf-8').strip()
    full_difference = difference_path.read_text(encoding='utf-8').strip()
    llss = llss_path.read_text(encoding='utf-8').strip()
    if not all(k in llss for k in ('GammaCC', 'Field[NewScalarX', 'Field[NewScalarY')):
        fail('Input LLSS tree expression is incomplete')
    if 'Field[NewFermion' in full_difference or 'hbar' not in full_difference:
        fail('One-loop EFT1 correction violates source certificate')
    source_term_counter = Counter(_balanced_terms(full_difference))
    if len(_balanced_terms(full_difference)) != cert['loop_difference_term_count']:
        fail('One-loop correction term count disagrees with certificate')
    hard_terms = Counter(_balanced_terms(raw))
    if hard_terms - source_term_counter:
        fail('Raw hard sector is not an exact signed subset of the one-loop EFT')
    analyzed = factorize_hard_sector(raw, expected_count=204)
    name = stem + '_hard_pole_audit'
    texts = {
        'raw_pole_sector': analyzed['original_sector_strings']['pole'],
        'raw_log_sector': analyzed['original_sector_strings']['log'],
        'raw_finite_sector': analyzed['original_sector_strings']['finite'],
        'pole_residue_llhh': analyzed['coefficient_sector_strings']['pole'],
        'matching_log_coefficient_llhh': analyzed['coefficient_sector_strings']['log'],
        'finite_at_muF_llhh': analyzed['coefficient_sector_strings']['finite'],
        'holomorphic_finite_at_muF_llhh': analyzed['holomorphic_finite_operator'],
        'conjugate_finite_at_muF_llhh': analyzed['conjugate_finite_operator'],
    }
    files = {k: name + '_' + k + '.inputform.txt' for k in texts}
    report = {
        'format': OUTPUT_FORMAT,
        'status': OUTPUT_STATUS,
        'model': model,
        'source_matching_json': source_path.name,
        'source_sha256': {p.name: _sha(p) for p in
                          (source_path, raw_path, difference_path, llss_path)},
        'raw_hard_term_count': analyzed['term_count'],
        'distinct_signed_llhh_structures': analyzed['independent_signed_operator_structures'],
        'sector_counts': analyzed['sector_counts'],
        'chirality_counts': analyzed['chirality_counts'],
        'quartic_source_counts': analyzed['quartic_source_counts'],
        'pole_log_finite_coefficients_identical_termwise': True,
        'pole_log_coefficient_equality_is_independent_rge_test': False,
        'raw_operator_factorization':
            'A_LLHH * (1 + 1/ϵ + Log[μbar2/MF^2])',
        'A_LLHH_contains_hbar': True,
        'hbar_value_to_use_if_numerical': '1/(16 Pi^2)',
        'matching_scale_scenario': 'μbar2 = MF^2, Log[μbar2/MF^2] = 0',
        'operator_hard_finite_at_muF_is_scheme_certified': False,
        'independent_counterterm_pole_check_performed': False,
        'independent_eft1_llss_to_c5_rge_check_performed': False,
        'flavour_su2_c5_operator_projection_performed': False,
        'physical_majorana_c5_computed': False,
        'eft1_running_performed': False,
        'scalar_threshold_matching_performed': False,
        'sequential_matching_completed': False,
        'output_expression_files': files,
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    for kind, filename in files.items():
        (output_dir / filename).write_text(texts[kind] + '\n', encoding='utf-8')
    report_path = output_dir / (name + '.json')
    report_path.write_text(json.dumps(report, indent=2, ensure_ascii=False) + '\n',
                           encoding='utf-8')
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=rungeneralt3eft1hardpoleaudit__doc)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--model', choices=rungeneralt3eft1hardpoleaudit__MODELS)
    group.add_argument('--all', action='store_true')
    parser.add_argument('--which', choices=('initial', 'final'), default='final')
    parser.add_argument('--input-dir', type=Path, default=INPUT)
    parser.add_argument('--output-dir', type=Path, default=OUTPUT)
    args = parser.parse_args()
    rows = []
    for model in rungeneralt3eft1hardpoleaudit__MODELS if args.all else (args.model,):
        report = audit_model(model, input_dir=args.input_dir,
                             output_dir=args.output_dir, which=args.which)
        rows.append({'model': model, 'status': report['status'],
                     'counts': report['sector_counts'],
                     'termwise_identity_verified': True})
        print(f'{model}: raw LLHH=204, pole=68, log=68, finite=68; '
              'pole/log/finite operator coefficients identical termwise; '
              'physical C5 NOT computed', flush=True)
    summary = {
        'format': OUTPUT_FORMAT, 'status': OUTPUT_STATUS,
        'models': rows, 'independent_pole_rge_certified': False,
        'physical_c5_computed': False,
        'sequential_eft1_matching_performed': False,
    }
    summary_path = args.output_dir / ('summary_' + args.which + '.json')
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + '\n',
                            encoding='utf-8')
    print('Summary:', summary_path)



def _v59_entry_RunGeneralT3EFT1HardPoleAudit():
    main()

