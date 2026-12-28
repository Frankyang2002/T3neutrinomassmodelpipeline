"""Independent validation calculations: laurent subtraction.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

from common.MatchingSource import matching_source_digest
from common.MatchingSource import matching_source_files
from Lagrangian.matching.Runner import native_threshold_command
from hashlib import sha256
import json
from pathlib import Path
from typing import Any
from validation.conventions.spinor.boundary import MODELS
from validation.conventions.spinor.boundary import BoundaryError
from validation.conventions.spinor.boundary import require
from validation.conventions.spinor.boundary import tag
from collections import Counter
from collections import defaultdict
import re
from validation.conventions.spinor.raw_llhh import FORMAT as INVENTORY_FORMAT
from validation.conventions.spinor.raw_llhh import create_inventory
from validation.conventions.spinor.raw_llhh import sha_bytes
from validation.conventions.spinor.raw_llhh import validate_batch_directory
import math

# hard_threshold reference
MIXED = {'B_-1', 'C_-1'}
ORDINARY_DRIVER = 'Lagrangian/matching/Thresholds.wl'
MIXED_DRIVER = 'Lagrangian/matching/Thresholds.wl'
MIXED_INPUT = 'output/general_t3_mass_eigen_matchete/{tag}_final_parameters.json'
hard_threshold_FORMAT = 't3-f-only-raw-one-loop-native-evidence-v1'


def sha(path: Path) -> str:
    if path.suffix.lower() == ".wl":
        return matching_source_digest(path)
    return sha256(path.read_bytes()).hexdigest()


def model_command(root: Path, model: str, directory: Path,
                  executable: str = 'wolframscript') -> list[str]:
    """Native, *single-F-threshold*, one-process-per-model command.

    The drivers are existing repository code. No new matching conventions are
    introduced or guessed here. The two B/C models use their saved numeric
    mixed-doublet mass-eigenstate input; do not use the ordinary driver.
    """
    require(model in MODELS, f'Unknown model: {model}')
    directory = directory.resolve()
    root = root.resolve()
    if model in MIXED:
        driver = root / MIXED_DRIVER
        source = root / MIXED_INPUT.format(tag=tag(model))
        require(source.is_file(), f'{model}: missing mixed-mass input: {source}')
        obj = json.loads(source.read_text(encoding='utf-8-sig'))
        require(obj.get('model') == model and
                obj.get('format') == 't3-experimental-mass-eigen-matchete-parameters-v1' and
                obj.get('status') == 'NumericMassEigenstateBoundaryPreparedMatcheteNotRun',
                f'{model}: wrong saved mixed-mass input schema/status')
        require(obj.get('quartic_source_count') == 17 and
                obj.get('yukawa_source_count') == 2,
                f'{model}: incomplete mixed source interaction inventory')
        return native_threshold_command(root, model, "fermion",
            [source, directory / f"{tag(model)}_native_one_loop.json"],
            executable=executable, driver=driver)
    return native_threshold_command(root, model, "fermion", [directory, model, "1"],
        executable=executable, driver=root / ORDINARY_DRIVER)


def preflight(root: Path, model: str) -> dict:
    """Return a hash-stamped read-only native driver/input plan."""
    cmd = model_command(root, model, root / 'output/general_observable/lo_certification_spinor/dryrun')
    driver = root / (MIXED_DRIVER if model in MIXED else ORDINARY_DRIVER)
    require(driver.is_file(), f'{model}: source driver missing: {driver}')
    return {
        'model': model, 'driver': driver.relative_to(root).as_posix(),
        'driver_sha256': sha(driver),
        'mass_basis_input': (str((root / MIXED_INPUT.format(tag=tag(model))).relative_to(root))
                             if model in MIXED else None),
        'mass_basis_input_sha256': (sha(root / MIXED_INPUT.format(tag=tag(model)))
                                    if model in MIXED else None),
        'evidence_kind': 'native_matchete_run_required',
        'integration': 'all BSM fermions simultaneously at mu_F; both scalar multiplets active',
    }


def hard_threshold_read_json(path: Path) -> dict:
    require(path.is_file(), f'Native Matchete result missing: {path}')
    data = json.loads(path.read_text(encoding='utf-8-sig'))
    require(isinstance(data, dict), f'Native result is not JSON object: {path}')
    return data


def _owned_filename(directory: Path, raw: str) -> Path:
    """Accept only basename output declarations, never absolute/parent paths."""
    require(isinstance(raw, str) and raw and Path(raw).name == raw and
            '/' not in raw and '\\' not in raw and raw not in ('.', '..'),
            'Unsafe native output filename')
    path = (directory / raw).resolve()
    require(path.is_relative_to(directory.resolve()), 'Native file escaped evidence directory')
    return path


def inspect_raw(model: str, directory: Path) -> dict:
    """Inspect actual native results; *never* certify a renormalized C5.

    Ordinary matching's native status says the match was performed at
    LoopOrder=1 but does NOT certify hard LLHH extraction. B/C additionally
    export a raw LLHH candidate sector. A 0 candidate does not prove zero
    physical hard matching: selection/poles/scheme still require checking.
    """
    require(model in MODELS, 'Unknown model')
    directory = directory.resolve()
    if model not in MIXED:
        path = directory / 'native_status.json'
        obj = hard_threshold_read_json(path)
        require(obj.get('model') == model and obj.get('loop_order') == 1 and
                obj.get('status') == 'FThresholdTreeWilsonExported' and
                obj.get('raw_one_loop_F_matching_included') is True and
                obj.get('hard_one_loop_MSbar_certified') is False and
                obj.get('integrated_fields') == ['F'] and
                obj.get('light_bsm_fields') == ['S1', 'S2'] and
                obj.get('heavy_flavour_count') == 3,
                f'{model}: native general F-only LoopOrder=1 evidence invalid')
        # This is the actual matching-generated one-loop *correction* export,
        # not the loop-order flag. Authenticate its presence and hash; do not
        # split Mathematica InputForm on '+' (nested expressions and signs).
        raw = directory / 'data' / 'eft1_after_F_one_loop_inputform.txt'
        require(raw.is_file() and raw.stat().st_size > 0,
                f'{model}: one-loop InputForm export missing; status flag alone insufficient')
        text = raw.read_text(encoding='utf-8-sig').strip()
        require(text and 'Field[NewFermion' not in text,
                f'{model}: exported loop sector empty or still contains heavy F')
        return {
            'status': 'MATCHeTE_F_ONLY_LOOP_ORDER_ONE_RETURNED_RAW_SECTOR_UNRESOLVED',
            'driver_type': 'general_14',
            'native_report_file': path.name,
            'native_report_sha256': sha(path),
            'one_loop_F_native_run_returned': True,
            'raw_loop_inputform_file': 'data/eft1_after_F_one_loop_inputform.txt',
            'raw_loop_inputform_sha256': sha(raw),
            'raw_loop_nonzero': text != '0',
            'raw_loop_contains_GammaCC': 'GammaCC' in text,
            'raw_loop_contains_Higgs_field': 'Field[H,' in text,
            'explicit_hard_LLHH_candidate_terms': None,
            'hard_sector_renormalized': False,
            'physical_wilson_coefficient': None,
        }
    path = directory / f'{tag(model)}_native_one_loop.json'
    obj = hard_threshold_read_json(path)
    require(obj.get('model') == model and
            obj.get('format') == 't3-mass-eigen-fermion-first-eft1-oneloop-v1' and
            obj.get('status') == 'FermionFirstOneLoopRawSectorsExtractedNotRenormalized' and
            obj.get('matching_EFT_order') == 5 and obj.get('matching_loop_order') == 1 and
            obj.get('matching_approach') == 'FermionFirstTreeAndOneLoopScalarsRemainLight' and
            obj.get('integrated_heavy_fields') == ['NewFermion'] and
            obj.get('scalar_light_fields') == ['NewScalarX', 'NewScalarY'] and
            obj.get('one_loop_matching_completed') is True and
            obj.get('loop_difference_hbar_present') is True and
            obj.get('loop_difference_fermion_absent') is True and
            obj.get('raw_hard_llhh_scheme_renormalized') is False and
            obj.get('raw_hard_llhh_pole_rge_certified') is False and
            obj.get('physical_C5_computed') is False,
            f'{model}: mixed native raw one-loop evidence invalid')
    n = obj.get('raw_hard_llhh_candidate_term_count')
    require(isinstance(n, int) and not isinstance(n, bool) and n >= 0,
            f'{model}: invalid raw hard candidate count')
    for key in ('one_loop_difference_file', 'raw_hard_llhh_file'):
        artifact = _owned_filename(directory, obj.get(key))
        require(artifact.is_file() and artifact.stat().st_size > 0,
                f'{model}: missing exported raw Matchete term: {artifact}')
    hard = _owned_filename(directory, obj['raw_hard_llhh_file'])
    hard_text = hard.read_text(encoding='utf-8-sig').strip()
    require('Field[NewFermion' not in hard_text,
            f'{model}: heavy fermion not eliminated from hard candidate')
    if n == 0:
        require(hard_text == '0', f'{model}: zero candidates but raw term is not 0')
    else:
        require(hard_text != '0' and 'GammaCC' in hard_text,
                f'{model}: candidate count but missing GammaCC LLHH terms')
    return {
        'status': 'MATCHeTE_RAW_MIXED_LOOP_LLHH_EXTRACTED_NOT_MSbar',
        'driver_type': 'mixed_BC',
        'native_report_file': path.name,
        'native_report_sha256': sha(path),
        'one_loop_F_native_run_returned': True,
        'explicit_hard_LLHH_candidate_terms': n,
        'raw_hard_llhh_file': hard.name,
        'raw_hard_llhh_sha256': sha(hard),
        'hard_sector_renormalized': False,
        'physical_wilson_coefficient': None,
    }


def blocked_record(model: str, reason: str, run_return_code: int | None = None) -> dict:
    return {
        'status': 'BLOCKED', 'model': model, 'reason': reason,
        'native_exit_code': run_return_code,
        'hard_sector_renormalized': False,
        'physical_wilson_coefficient': None,
    }


PHASE_DRIVER = 'validation/lagrangian/NativeUVValidation.wl'
PHASE_KEYS = (
    'gamma_cc_square_minus_one',
    'gamma_cc_transpose_antisymmetric',
    'cconj_field_definition_in_bilinear',
    'cconj_flips_left_projector',
    'hermitian_conjugate_matches_explicit_cconj',
    'distinct_native_y1_and_y1conj_present',
)


def inspect_native_phase(path: Path) -> dict:
    """Import ABSTRACT Matchete CConj identities; cannot fix absolute C phase."""
    obj = hard_threshold_read_json(path)
    require(obj.get('format') == 't3-workstream-a-a0-native-spinor-algebra-v1'
            and obj.get('model') == 'A_p0'
            and obj.get('status') == 'NativeMatcheteAbstractChargeConjugationAndHcPassed',
            'Native A_p0 abstract phase probe failed or wrong schema')
    checks = obj.get('checks')
    require(isinstance(checks, dict) and
            all(checks.get(name) is True for name in PHASE_KEYS),
            'Incomplete Matchete abstract charge conjugation identities')
    return {
        'status': 'ABSTRACT_MATCHeTE_CHARGE_CONJUGATION_VERIFIED_PHASE_OPEN',
        'native_probe_sha256': sha(path),
        'native_checks_passed': len(PHASE_KEYS),
        'GammaCC_to_master_Weyl_factor': None,
        'native_connected_UV_amplitude_certified': False,
        'numerical_C_matrix_phase_certified': False,
        'physical_master_wilson_boundary': None,
    }


FLAGS = (
    'T3_EXPERIMENTAL_GENERAL_FERMIONS',
    'T3_EXPERIMENTAL_GENERAL_QUARTICS',
    'T3_EXPERIMENTAL_GENERAL_QUADRATICS',
    'T3_EXPERIMENTAL_FLAVOR_MASSES',
)


def native_environment(model: str, parent: dict[str, str]) -> dict[str, str]:
    """Preserve each *existing* driver's independently checked UV build mode.

    The mixed eigenfield driver reconstructs its own seven extra scalar
    quartics and explicitly rejects GENERAL_QUARTICS=1. Keep all baseline
    experimental flags off for those B/C models; a fresh kernel prevents
    state cross-talk. The general nonmixed driver demands all four=1.
    """
    require(model in MODELS, 'Unknown T3 model')
    result = dict(parent)
    setting = '0' if model in MIXED else '1'
    result.update({key: setting for key in FLAGS})
    return result


def phase_environment(parent: dict[str, str]) -> dict[str, str]:
    """Pre-existing A_p0 abstract Matchete phase probe requires this mode."""
    result = dict(parent)
    result.update({
        'T3_EXPERIMENTAL_GENERAL_FERMIONS': '1',
        'T3_EXPERIMENTAL_GENERAL_QUARTICS': '1',
        'T3_EXPERIMENTAL_GENERAL_QUADRATICS': '0',
        'T3_EXPERIMENTAL_FLAVOR_MASSES': '1',
    })
    return result

# pole_log_bridge reference
pole_log_bridge_FORMAT = 't3-f-first-source-resolved-pole-log-bridge-v1'
EXPECTED_SNAPSHOT = 'e515d82d118284bab72dbad6ba593aabc529aea08f0a7e47b08cd5049361cfcd'
EPSILON = re.compile(r'(?<![A-Za-z0-9_])(?:ϵ|ε|\\\[Epsilon\]|\\\[CurlyEpsilon\])(?![A-Za-z0-9_])')
# Matchete's current exact one-loop export uses the literal Greek ϵ. Keep
# other encodings fail-closed until an independently inspected source demands them.
NATIVE_EPSILON = re.compile(r'(?<![A-Za-z0-9_])ϵ(?![A-Za-z0-9_])')
BARE_MF_DENOM = re.compile(r'/\(Coupling\[MF,[^()]+\]\)')


def digest(text: str) -> str:
    return sha256(text.encode('utf-8')).hexdigest()


def _close_square(text: str, at: int) -> int:
    require(text.startswith('Log[', at), 'Expected native Log[ factor')
    depth = 0
    for j in range(at + 3, len(text)):
        if text[j] == '[':
            depth += 1
        elif text[j] == ']':
            depth -= 1
            if depth == 0:
                return j + 1
    raise BoundaryError('Unclosed native mass logarithm')


def normalize_native_kernel(term: str) -> tuple[str, str, str]:
    """Remove exactly one optional multiplicative Log or 1/epsilon factor.

    Return (signed exact shared kernel, kind, log argument). No coefficients,
    signs, flavour indices, barred couplings or CG structures are removed.
    The first InputForm additive term has an implicit leading plus sign.
    """
    require(isinstance(term, str) and bool(term.strip()), 'Empty native LLHH term')
    value = term.strip()
    if not value.startswith(('+ ', '- ')):
        require(not value.startswith(('+', '-')), 'Unsupported initial term sign syntax')
        value = '+ ' + value

    log_argument = ''
    i = value.find('Log[')
    if i != -1:
        require(value.find('Log[', i + 4) == -1, 'More than one mass logarithm in LLHH term')
        end = _close_square(value, i)
        log_argument = value[i:end]
        require(log_argument.startswith('Log[μbar2/Coupling[MF,') and
                log_argument.endswith(']^2]'),
                'Unsupported mass log: not log(mu-bar squared / heavy MF squared)')
        require(i > 0 and value[i - 1] == '*', 'Log is not a multiplicative numerator factor')
        value = value[:i - 1] + value[end:]

    eps_match = list(NATIVE_EPSILON.finditer(value))
    require(len(eps_match) <= 1, 'Multiple epsilon factors in a native LLHH term')
    if EPSILON.search(value) and not eps_match:
        raise BoundaryError('Unsupported regulator token in native LLHH term')
    if eps_match:
        p, end = eps_match[0].span()
        if end < len(value) and value[end] == '*':
            value = value[:p] + value[end + 1:]
        elif p > 0 and value[p - 1] == '*':
            value = value[:p - 1] + value[end:]
        elif p > 0 and value[p - 1] == '/':
            value = value[:p - 1] + value[end:]
        else:
            raise BoundaryError('Epsilon is not an isolated multiplicative denominator factor')
        require(not NATIVE_EPSILON.search(value), 'Epsilon stripping incomplete')

    # Matchete prints /(eps*MF) versus /MF; stripping eps leaves /(MF).
    # Collapse parentheses only for a single heavy-mass Coupling atom.
    def unparenthesize(match: re.Match[str]) -> str:
        return '/' + match.group(0)[2:-1]
    value = BARE_MF_DENOM.sub(unparenthesize, value)

    kind = 'pole' if eps_match else 'scale_log' if log_argument else 'constant'
    require(bool(value.strip()), 'Removed all content from native term')
    return value, kind, log_argument


def validate_and_group(model: str, inventory: dict) -> dict:
    require(model in MODELS and inventory.get('model') == model and
            inventory.get('format') == INVENTORY_FORMAT,
            'Wrong inventory model/format')
    require(inventory.get('MSbar_subtraction_certified') is False and
            inventory.get('physical_C5') is None and
            inventory.get('native_gamma_cc_to_master_weyl_factor') is None,
            'Incoming inventory must remain unrenormalized and phase-uncertified')
    terms = inventory.get('selected_terms')
    require(isinstance(terms, list) and len(terms) == inventory.get('selected_llhh_term_count'),
            'Missing source-resolved LLHH term inventory')
    require(len(terms) == inventory['PL_holomorphic_terms'] +
            inventory['PR_conjugate_terms_excluded_from_PL'], 'Invalid chirality totals')

    groups = defaultdict(dict)
    indices = set()
    source_counts = Counter()
    for entry in terms:
        require(isinstance(entry, dict), 'Invalid native source term record')
        text = entry.get('inputform')
        require(isinstance(text, str) and entry.get('term_sha256') == digest(text),
                'Source term InputForm SHA256 mismatch')
        index = entry.get('source_additive_term_index')
        require(type(index) is int and index > 0 and index <= inventory['native_source_additive_terms']
                and index not in indices, 'Duplicate or invalid native source index')
        indices.add(index)
        chirality = entry.get('chirality')
        require(chirality in ('PL', 'PR') and entry.get('is_LLHH') is True and
                entry.get('is_one_loop_LLHH') is True and entry.get('hbar') is True and
                entry.get('fields') == {'H': 2, 'l': 2},
                'Not an authenticated hbar LLHH candidate')
        # Reverse-check original classification: don't trust arbitrary JSON metadata.
        from validation.conventions.spinor.raw_llhh import classify
        original = classify(text)
        require(original['chirality'] == chirality and original['is_one_loop_LLHH'] and
                original['explicit_epsilon_pole'] == entry['explicit_epsilon_pole'] and
                original['contains_log'] == entry['contains_log'] and
                original['couplings'] == entry['couplings'], 'Term changed since LLHH classification')
        kernel, kind, log_argument = normalize_native_kernel(text)
        require(bool(entry['explicit_epsilon_pole']) == (kind == 'pole') and
                bool(entry['contains_log']) == (kind == 'scale_log'),
                'Regulator/log classification inconsistent with original source')
        require('hbar' in kernel and 'GammaCC' in kernel and 'Coupling[MF,' in kernel,
                'Unexpected loop kernel structure')
        key = (chirality, kernel)
        require(kind not in groups[key],
                'Duplicate pole/constant/log member for same exact native kernel')
        groups[key][kind] = {'source_additive_term_index': index,
                             'term_sha256': entry['term_sha256'],
                             'original_inputform': text,
                             'log_argument': log_argument}
        source_counts[chirality] += 1
        source_counts[kind] += 1

    require(source_counts['PL'] == inventory['PL_holomorphic_terms'] and
            source_counts['PR'] == inventory['PR_conjugate_terms_excluded_from_PL'] and
            source_counts['pole'] == inventory['explicit_epsilon_pole_terms'] and
            source_counts['constant'] + source_counts['scale_log'] ==
            inventory['nonpole_terms_not_yet_MSbar_subtracted'],
            'Pole/constant/log populations disagree with native inventory')

    records = []
    for (chirality, kernel), parts in groups.items():
        require(set(parts) == {'pole', 'constant', 'scale_log'},
                f'{model}: unmatched Laurent triplet in {chirality}; '
                f'present {sorted(parts)}')
        require(parts['scale_log']['log_argument'], 'Missing log(mu^2 / M^2) argument')
        ids = {k: v['source_additive_term_index'] for k, v in parts.items()}
        records.append({
            'chirality': chirality,
            'kernel_inputform': kernel,
            'kernel_sha256': digest(kernel),
            'source_indices': ids,
            'source_term_sha256': {k: v['term_sha256'] for k, v in parts.items()},
            'mass_log_inputform': parts['scale_log']['log_argument'],
            'pole_residue_equals_constant_kernel': True,
            'log_scale_coefficient_equals_pole_residue': True,
            'coefficient_factor': '1 + 1/ϵ + Log[μbar2/MF^2]',
        })
    records.sort(key=lambda r: (r['chirality'], min(r['source_indices'].values())))
    require(len(records) * 3 == len(terms),
            'One-to-one matching of finite/pole/log source terms incomplete')
    require(len(records) * 1 == source_counts['pole'] == source_counts['scale_log'] ==
            source_counts['constant'],
            'Native Laurent triplet counts inconsistent')

    return {
        'format': pole_log_bridge_FORMAT,
        'model': model,
        'status': 'EXACT_NATIVE_POLE_CONSTANT_LOG_TRIPLETS_VERIFIED_NOT_RENORMALIZED',
        'source_raw_inputform_sha256': inventory['native_raw_inputform_sha256'],
        'source_inventory_terms_sha256': None,  # caller fills with on-disk digest
        'source_term_count': len(terms),
        'exact_kernel_groups': len(records),
        'PL_groups': sum(r['chirality'] == 'PL' for r in records),
        'PR_groups': sum(r['chirality'] == 'PR' for r in records),
        'explicit_1_over_epsilon_terms': source_counts['pole'],
        'finite_constant_terms': source_counts['constant'],
        'finite_scale_log_terms': source_counts['scale_log'],
        'all_source_signs_and_complex_flavour_structures_retained': True,
        'raw_pole_residue_equals_finite_constant_equals_log_coefficient': True,
        'physical_MSbar_hard_coefficient': None,
        'master_Weyl_phase': None,
        'EFT1_soft_subtraction_performed': False,
        'counterterm_subtraction_performed': False,
        'records': records,
    }


def pole_log_bridge_expressions_for(record: dict, chirality: str) -> dict[str, str]:
    """Exact native InputForm *formal* combinations, never physical C5."""
    require(chirality in ('PL', 'PR'), 'Invalid chirality')
    selected = [r for r in record['records'] if r['chirality'] == chirality]
    require(len(selected) == record[f'{chirality}_groups'], 'Invalid grouped chirality count')
    def sum_native(items: list[str]) -> str:
        return ' '.join(items) if items else '0'
    kernels = [r['kernel_inputform'] for r in selected]
    log_terms = []
    for r in selected:
        # Keep native log *inside* each exact kernel at its verified position:
        # reconstruct from original term by relying on the validated source
        # indices separately (stored in native terms.json). Here a product
        # kernel * Log is mathematically identical (scalar factor commutes).
        signed = r['kernel_inputform']
        log_terms.append(signed[:1] + ' (' + signed[2:] + ')*' + r['mass_log_inputform'])
    return {
        'pole_residue_raw': sum_native(kernels),
        'finite_constant_raw': sum_native(kernels),
        'scale_log_raw': sum_native(log_terms),
        'formal_pole_drop_NOT_MSbar': sum_native(kernels + log_terms),
    }


def pole_log_bridge_audit_all(repo_root: Path, native_dir: Path, inventory_dir: Path) -> tuple[dict, dict[str, dict]]:
    """Reconstruct and compare *every* inventory against hashed native InputForm."""
    root = repo_root.resolve()
    owned = (root / 'output/general_observable/lo_certification_spinor').resolve()
    native = native_dir.resolve()
    inventories = inventory_dir.resolve()
    require(native.is_relative_to(owned) and inventories.is_relative_to(owned) and
            native.is_dir() and inventories.is_dir(), 'Input must be under owned spinor output')
    native_summary, inputs = validate_batch_directory(native)
    manifest_path = inventories / 'summary.json'
    require(manifest_path.is_file(), 'Inventory summary missing')
    inv_summary = json.loads(manifest_path.read_text('utf-8-sig'))
    require(inv_summary.get('format') == INVENTORY_FORMAT and
            inv_summary.get('status') == 'ALL16_RAW_LLHH_INVENTORIED_NOT_PHYSICAL' and
            inv_summary.get('model_count') == 16 and
            len(inv_summary.get('model_records', [])) == 16,
            'Only the released raw-LLHH inventory is supported')
    require(inv_summary.get('source_native_summary_sha256') == sha_bytes((native / 'summary.json').read_bytes()),
            'Inventory source-native summary has changed')
    require(inv_summary.get('native_gamma_cc_to_master_weyl_factor') is None and
            inv_summary.get('MSbar_subtraction_certified') is False and
            inv_summary.get('physical_C5') is None and
            inv_summary.get('ready_for_physical_EFT1_or_scalar_matching') is False,
            'Unexpected physical certification in inventory')
    require(native_summary['source_release_summary_sha256'] == EXPECTED_SNAPSHOT,
            'Unexpected source-resolved first-threshold snapshot')
    models = {}
    previous = inv_summary['model_records']
    require({x.get('model') for x in previous} == set(MODELS), 'Inventory model coverage invalid')
    for model in MODELS:
        path = inventories / tag(model) / 'terms.json'
        require(path.is_file(), f'{model}: missing terms.json')
        raw = path.read_bytes()
        observed = json.loads(raw.decode('utf-8-sig'))
        expected = create_inventory(model, inputs[model])
        require(observed == expected, f'{model}: inventory disagrees with authenticated native source')
        header = {k: v for k, v in observed.items() if k != 'selected_terms'}
        require(header == next(x for x in previous if x['model'] == model),
                f'{model}: inventory summary header mismatch')
        res = validate_and_group(model, observed)
        res['source_inventory_terms_sha256'] = sha_bytes(raw)
        models[model] = res
    totals = Counter()
    for m in MODELS:
        r = models[m]
        totals['kernels'] += r['exact_kernel_groups']
        totals['PL'] += r['PL_groups']
        totals['PR'] += r['PR_groups']
        totals['pole'] += r['explicit_1_over_epsilon_terms']
        totals['finite_constant'] += r['finite_constant_terms']
        totals['scale_log'] += r['finite_scale_log_terms']
    require(sum((totals['pole'], totals['finite_constant'], totals['scale_log'])) ==
            inv_summary['totals']['candidates'] and
            totals['PL'] * 3 == inv_summary['totals']['PL'] and
            totals['PR'] * 3 == inv_summary['totals']['PR'] and
            totals['pole'] == inv_summary['totals']['pole'] and
            totals['finite_constant'] + totals['scale_log'] == inv_summary['totals']['nonpole'],
            'All-16 inventory totals disagree with matched Laurent triplets')
    summary = {
        'format': pole_log_bridge_FORMAT,
        'status': 'ALL16_EXACT_NATIVE_LAURENT_TRIPLETS_AUDITED_PHYSICAL_BLOCKED',
        'models': len(models),
        'mu_F_gev': native_summary['mu_F_gev'],
        'native_summary_sha256': sha_bytes((native / 'summary.json').read_bytes()),
        'raw_inventory_summary_sha256': sha_bytes(manifest_path.read_bytes()),
        'source_release_summary_sha256': EXPECTED_SNAPSHOT,
        'totals': dict(totals),
        'model_records': [{k: v for k, v in models[m].items() if k != 'records'} for m in MODELS],
        'gamma_cc_to_master_weyl_factor': None,
        'physical_C5': None,
        'MSbar_hard_matching_certified': False,
        'EFT1_soft_subtraction_performed': False,
        'counterterms_verified': False,
        'both_heavy_scalar_multiplets_remain_active': True,
        'SM_fermions_remain_active': True,
        'both_scalars_integrated_only_together_at_later_mu_S': True,
        'meaning_of_formal_pole_drop': 'Bare syntactic discard of 1/epsilon only: NOT a renormalized hard coefficient or SMEFT C5',
    }
    return summary, models

# soft_counterterm reference
BRIDGE_FORMAT = pole_log_bridge_FORMAT
soft_counterterm_audit_all = pole_log_bridge_audit_all
soft_counterterm_expressions_for = pole_log_bridge_expressions_for


soft_counterterm_FORMAT = 't3-f-first-soft-counterterm-readiness-v1'
NATIVE_FORMAT = 't3-f-only-raw-one-loop-native-evidence-v1'
EXPECTED_TOTALS = {'kernels': 176, 'PL': 88, 'PR': 88,
                   'pole': 176, 'finite_constant': 176, 'scale_log': 176}
SCALAR_BUBBLE_FORMULA = (
    'B0(0;a,b;mu2)_MSbar_finite = '
    '1 - [a*Log[a/mu2] - b*Log[b/mu2]]/(a-b); '
    'equal-mass limit = -Log[a/mu2]'
)
SOURCE_SEMANTICS = (
    'Matchete F-only one-loop matched-EFT output; not independently verified '
    'as the un-subtracted UV 1PI amplitude. Do not subtract EFT1 twice.'
)
POLE_CONVENTION = (
    'CONDITIONAL ONLY: if R_native were independently verified as the bare UV '
    'pole residue, an amplitude convention A_UV - A_EFT1_soft + A_CT '
    'would require R_native - R_EFT1_soft + R_CT = 0.'
)


def soft_counterterm_read_json(path: Path) -> dict:
    require(path.is_file(), f'Missing JSON: {path}')
    obj = json.loads(path.read_text(encoding='utf-8-sig'))
    require(isinstance(obj, dict), f'Expected JSON object: {path}')
    return obj


def _inside(root: Path, p: Path) -> Path:
    candidate = p.resolve()
    require(candidate.is_relative_to(root.resolve()), f'Path outside project: {candidate}')
    return candidate


def bubble_b0_finite(a_gev2: float, b_gev2: float, mu2_gev2: float) -> float:
    """Real MSbar finite B0(0;a,b) for nonnegative scalar mass squared.

    Convention: B0 = 1/epsilon-bar + finite, with finite =
    -Integral_0^1 dx ln[(x*a+(1-x)*b)/mu2]. This does NOT specify a
    loop i/(16pi^2) factor, EFT1 contraction or operator sign.
    Stable near a=b via log1p; a=b=0 is infrared singular.
    """
    values = (a_gev2, b_gev2, mu2_gev2)
    require(all(isinstance(v, (float, int)) and not isinstance(v, bool)
                and math.isfinite(v) for v in values), 'Nonfinite/invalid B0 input')
    require(a_gev2 >= 0 and b_gev2 >= 0 and mu2_gev2 > 0,
            'B0 needs nonnegative scalar mass-squared and positive scale-squared')
    a, b = sorted((float(a_gev2), float(b_gev2)), reverse=True)
    require(a > 0, 'B0(0;0,0) has an infrared divergence')
    if b == 0:
        return 1.0 - math.log(a / mu2_gev2)
    r = (a - b) / a
    if r == 0.0:
        return -math.log(a / mu2_gev2)
    if r < 1.0e-6:
        # (1-r)*(-log(1-r))/r = 1 - r/2 - r^2/6 - r^3/12 - ...
        q = 1.0 - r/2.0 - r*r/6.0 - r*r*r/12.0 - r**4/20.0
    else:
        q = (1.0-r) * (-math.log1p(-r)) / r
    return 1.0 - math.log(a / mu2_gev2) - q


def scalar_master_table(mass_sq: list[float], mu_f_gev: float,
                        model: str, input_sha256: str) -> dict:
    require(isinstance(mass_sq, list) and len(mass_sq) == 2,
            'Two scalar mass eigenvalues required')
    require(isinstance(mu_f_gev, (float, int)) and not isinstance(mu_f_gev, bool)
            and math.isfinite(mu_f_gev) and mu_f_gev > 0, 'Invalid mu_F')
    m = [float(x) for x in mass_sq]
    require(all(math.isfinite(x) and x > 0 for x in m),
            'Nonpositive scalar mass eigenvalue squared')
    values = []
    for i, j in ((0, 0), (0, 1), (1, 1)):
        finite = bubble_b0_finite(m[i], m[j], mu_f_gev**2)
        values.append({'scalar_pair': ['X','Y'][i] + ['X','Y'][j],
                       'mass_a_squared_gev2': m[i], 'mass_b_squared_gev2': m[j],
                       'B0_MSbar_finite_at_mu_F': finite,
                       'B0_1_over_epsilon_bar_pole': 1,
                       'd_B0_finite_d_ln_mu_bar_squared': 1})
    return {
        'model': model, 'native_mass_basis_input_sha256': input_sha256,
        'mass_eigen_squared_gev2': m,
        'mu_F_gev': mu_f_gev, 'scalar_pairs': values,
        'evaluated_object': 'Universal scalar B0 master only; not EFT1 operator coefficient',
        'B0_formula': SCALAR_BUBBLE_FORMULA,
        'dimensional_regularization_pole_convention': '+1/epsilon-bar',
        'loop_normalization_and_operator_symmetry_factors_applied': False,
        'EFT1_soft_diagram_calculated': False,
    }


def _validate_mass_basis(root: Path, plan: dict, model: str, mu_f: float) -> dict:
    name = plan.get('mass_basis_input')
    digest = plan.get('mass_basis_input_sha256')
    require(isinstance(name, str) and bool(name) and isinstance(digest, str)
            and re.fullmatch('[a-f0-9]{64}', digest),
            f'{model}: missing matching-verified mass-basis input')
    path = _inside(root, root / Path(name.replace('\\', '/')))
    require(path.is_file() and sha_bytes(path.read_bytes()) == digest,
            f'{model}: mass-basis source hash mismatch')
    data = soft_counterterm_read_json(path)
    require(data.get('model') == model and
            data.get('format') == 't3-experimental-mass-eigen-matchete-parameters-v1' and
            data.get('status') == 'NumericMassEigenstateBoundaryPreparedMatcheteNotRun',
            f'{model}: unexpected native mass-basis schema')
    return scalar_master_table(data.get('heavy_mass_squared_gev2'), mu_f, model, digest)


def validate_bridge_snapshot(repo_root: Path, native_dir: Path, inventory_dir: Path,
                             bridge_dir: Path) -> tuple[dict, dict[str, dict], dict]:
    """Recompute upstream from native hashed sources and compare every bridge export."""
    root = repo_root.resolve()
    owned = (root / 'output/general_observable/lo_certification_spinor').resolve()
    for d in (native_dir, inventory_dir, bridge_dir):
        require(d.resolve().is_relative_to(owned) and d.resolve().is_dir(),
                'Inputs must be existing owned spinor output directories')
    require(len({native_dir.resolve(), inventory_dir.resolve(), bridge_dir.resolve()}) == 3,
            'Native, inventory, and bridge directories must be distinct')
    calculated, models = soft_counterterm_audit_all(root, native_dir, inventory_dir)
    manifest = soft_counterterm_read_json(bridge_dir / 'summary.json')
    require(manifest == calculated, 'Committed bridge summary differs from reconstructed native evidence')
    require(calculated.get('totals') == EXPECTED_TOTALS,
            'Unexpected kernel counts in this exact 16-model release')
    for model in MODELS:
        d = bridge_dir / tag(model)
        recorded = soft_counterterm_read_json(d / 'trios.json')
        require(recorded == models[model], f'{model}: bridge trios mismatch')
        for chirality in ('PL', 'PR'):
            e = soft_counterterm_expressions_for(models[model], chirality)
            for kind, expected in e.items():
                path = d / f'{chirality}_{kind}.inputform.txt'
                require(path.is_file() and path.read_text('utf8') == expected + '\n',
                        f'{model}: bridge expression mismatch {chirality}/{kind}')
    native = soft_counterterm_read_json(native_dir / 'summary.json')
    require(native.get('format') == NATIVE_FORMAT and
            native.get('n_models_with_raw_native_one_loop_evidence') == 16 and
            native.get('hard_one_loop_MSbar_certified') is False and
            native.get('native_GammaCC_to_master_Weyl_phase') is None,
            'Native status unexpectedly changed')
    return calculated, models, native


def build_readiness(root: Path, bridge_summary: dict, models: dict[str, dict],
                    native_summary: dict, native_sha: str, bridge_sha: str) -> tuple[dict, dict]:
    """Create all-16 subtraction constraints, without inventing soft/CT data."""
    root = root.resolve()
    plans = native_summary.get('model_plans')
    require(isinstance(plans, list) and len(plans) == 16 and
            {x.get('model') for x in plans} == set(MODELS),
            'Native plan lacks the 16 model inputs')
    by_model = {p['model']: p for p in plans}
    mu_f = bridge_summary.get('mu_F_gev')
    require(type(mu_f) in (int, float) and math.isfinite(mu_f) and mu_f > 0,
            'Invalid fermion threshold')
    scalar_masters: dict[str, Any] = {}
    ledgers: dict[str, Any] = {}
    counts = Counter()
    for model in MODELS:
        source = models[model]
        records = []
        for t in source['records']:
            chirality = t['chirality']
            require(chirality in ('PL', 'PR'), 'Invalid native chirality')
            kernel = t['kernel_inputform']
            require(sha256(kernel.encode('utf8')).hexdigest() == t['kernel_sha256'],
                    'Modified native pole kernel')
            records.append({
                'chirality': chirality,
                'native_kernel_sha256': t['kernel_sha256'],
                'native_pole_residue_inputform': kernel,
                'native_constant_inputform': kernel,
                'native_mass_log_inputform': t['mass_log_inputform'],
                'source_indices': t['source_indices'],
                'raw_pole_residue_ratio_in_native_kernel_basis': '1',
                'raw_scale_log_derivative_d_ln_mu_bar_squared_ratio': '1',
                'external_EFT1_soft_pole_residue_inputform': None,
                'external_EFT1_soft_finite_inputform': None,
                'native_counterterm_pole_inputform': None,
                'native_counterterm_finite_inputform': None,
                'EFT1_soft_operator_and_CG_contraction_verified': False,
                'native_matching_vs_bare_UV_amplitude_semantics_verified': False,
                'counterterm_MSbar_scheme_verified': False,
                'physical_hard_one_loop_wilson': None,
            })
            counts['kernels'] += 1
            counts[chirality] += 1
        ledgers[model] = {
            'format': soft_counterterm_FORMAT, 'model': model,
            'status': 'NATIVE_POLE_RESIDUES_KNOWN_SOFT_AND_CT_UNCOMPUTED',
            'source_inventory_terms_sha256': source['source_inventory_terms_sha256'],
            'native_kernel_count': len(records), 'records': records,
            'physical_MSbar_hard_matching': None,
            'physical_C5': None,
        }
        if model in ('B_-1', 'C_-1'):
            scalar_masters[model] = _validate_mass_basis(root, by_model[model], model, mu_f)
        else:
            require(by_model[model].get('mass_basis_input') is None,
                    f'{model}: unexpected scalar input ignored')
            scalar_masters[model] = {
                'model': model, 'status': 'SYMBOLIC_SCALAR_MASTER_ONLY',
                'scalar_masses_squared_gev2': None,
                'scalar_masses_from_native_run_available': False,
                'B0_formula': SCALAR_BUBBLE_FORMULA,
                'd_B0_finite_d_ln_mu_bar_squared': 1,
                'EFT1_soft_diagram_calculated': False,
            }
    require(dict(counts) == {'kernels': 176, 'PL': 88, 'PR': 88},
            'Unexpected 16-model pole population')
    payload = {
        'format': soft_counterterm_FORMAT, 'status': 'ALL16_NATIVE_POLE_AND_SCALAR_BUBBLE_MASTERS_READY_SOFT_CT_BLOCKED',
        'mu_F_gev': mu_f, 'models': 16, 'totals': dict(counts),
        'source_release_sha256': bridge_summary['source_release_summary_sha256'],
        'source_native_summary_sha256': native_sha,
        'source_pole_log_bridge_summary_sha256': bridge_sha,
        'native_loop_source_interpretation': SOURCE_SEMANTICS,
        'conditional_pole_balance_equation': POLE_CONVENTION,
        'scalar_bubble_basis': 'B0(0,m_a^2,m_b^2) with a,b active at mu_F',
        'scalar_bubble_MSbar_formula': SCALAR_BUBBLE_FORMULA,
        'mixed_models_with_hashed_mass_eigenvalues': ['B_-1','C_-1'],
        'other_models_scalar_mass_inputs_not_in_native_batch': 14,
        'only_all_BSM_fermions_integrated_at_mu_F': True,
        'both_BSM_scalars_remain_light_in_EFT1': True,
        'SM_fermions_remain_light': True,
        'integrate_both_BSM_scalars_together_only_at_later_mu_S': True,
        'native_one_loop_source_already_soft_subtracted': None,
        'native_CT_witness_available': False,
        'EFT1_soft_loop_matching_amplitude_computed': False,
        'physical_MSbar_hard_matching_certified': False,
        'absolute_matchete_gamma_cc_to_master_weyl_factor': None,
        'physical_C5': None,
        'physical_SMEFT_scalar_threshold_performed': False,
        'needs': [
            'Identify Matchete Match[UV,LoopOrder->1] hard/soft and CT semantics; do NOT double-subtract',
            'Compute signed, SU2-contracted EFT1 soft LLHH loops with both scalars active',
            'Compute native counterterm and pole cancellation in one scheme',
            'Check wavefunction, coupling and mixed-mass-basis contributions as required',
            'Fix independent Matchete GammaCC to master two-component Weyl dictionary',
        ],
    }
    return payload, {'ledgers': ledgers, 'scalar_masters': scalar_masters}
