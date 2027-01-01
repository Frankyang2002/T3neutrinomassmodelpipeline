"""Source-resolved first threshold LLSS validation and fail-closed handoff.

Inputs are the existing immutable ``lo_fermion_boundary/releases/source_*/``
files (not reconstructed from any historical or wrong-chirality data).
No physical phase or additional hard-one-loop matching term is invented.
"""
from __future__ import annotations
import sys as _v59_sys
from collections import defaultdict
import codecs
from hashlib import sha256
from pathlib import Path
import json
import math
import re
from typing import Any

MODELS = tuple(f'{f}_{a:+d}' for f, aa in (
    ('A', (-4, -2, 0)), ('B', (-3, -1, 1)),
    ('C', (-3, -1, 1)), ('D', (-2, 0, 2)),
    ('E', (-4, -2, 0, 2)),
) for a in aa)
# Verified source snapshot inventory from the immutable source_021dcc... summary.
# Fields: PL source terms, excluded PR HC, independent summed rows,
# total source-resolved rows. These are not calculated from assumptions.
EXPECTED = {
    'A_-4': (1, 0, 60, 60), 'A_-2': (4, 0, 40, 120),
    'A_+0': (4, 0, 40, 120), 'B_-3': (1, 0, 48, 48),
    'B_-1': (10, 10, 108, 372), 'B_+1': (1, 0, 48, 48),
    'C_-3': (2, 0, 48, 48), 'C_-1': (12, 12, 108, 372),
    'C_+1': (2, 0, 48, 48), 'D_-2': (4, 0, 30, 120),
    'D_+0': (4, 0, 30, 120), 'D_+2': (1, 0, 60, 60),
    'E_-4': (2, 0, 120, 120), 'E_-2': (8, 0, 60, 240),
    'E_+0': (8, 0, 60, 240), 'E_+2': (2, 0, 120, 120),
}
SOURCE_FORMAT = 't3-lo-fermion-boundary-source-resolved-provisional-v1'
OUTPUT_FORMAT = 't3-lo-spinor-eft1-boundary-provisional-v1'
SUMMARY_FORMAT = 't3-lo-spinor-all16-handoff-v1'
INDEX_ORDER = ['lepton_su2_i', 'lepton_flavour_p', 'lepton_su2_j',
               'lepton_flavour_q', 'real_scalar_a', 'real_scalar_b']
RELEASE_REL = 'output/general_observable/lo_fermion_boundary/releases'
PROVENANCE_REL = {
    'ordered': 'output/general_observable/ordered_wilson_tensor_v4/{tag}/ordered_tensor.json',
    'polynomial': 'output/general_observable/general_wilson_polynomial_batch_v2/{tag}/polynomial_bridge.json',
    'normalization_audit': 'output/general_observable/general_wilson_normalization_audit_v1/{tag}/normalization_audit.json',
}
_GAMMACC = re.compile(r'DiracProduct\[GammaCC,\s*Proj\[-1\]\]')
_PL = re.compile(r'Proj\[\s*-1\s*\]')
_PR = re.compile(r'Proj\[\s*1\s*\]')
_YUK = re.compile(r'(?:Bar\[)?Coupling\[(y[12]),')


class BoundaryError(ValueError):
    pass


def require(ok: bool, why: str) -> None:
    if not ok:
        raise BoundaryError(why)


def tag(model: str) -> str:
    return model.replace('-', 'm').replace('+', 'p')


def file_sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def load(path: Path) -> dict:
    require(path.is_file(), f'Missing source: {path}')
    d = json.loads(path.read_text(encoding='utf-8-sig'))
    require(isinstance(d, dict), f'Expected object: {path}')
    return d


def orbit(key: tuple[int, ...]) -> tuple[tuple[int, ...], ...]:
    i, p, j, q, a, b = key
    return tuple(sorted({(i, p, j, q, a, b), (j, q, i, p, a, b),
                         (i, p, j, q, b, a), (j, q, i, p, b, a)}))


def canonical(k: tuple[int, ...]) -> tuple[int, ...]:
    i, p, j, q, a, b = k
    if (j, q) < (i, p):
        i, p, j, q = j, q, i, p
    return (i, p, j, q, min(a, b), max(a, b))


def extract_rows(rows: list[dict], scalar_dim: int) -> dict[tuple[int, ...], complex]:
    require(isinstance(rows, list), 'Missing canonical coefficient rows')
    dest = {}
    for row in rows:
        k = tuple(row['coordinate'])
        require(len(k) == 6 and all(isinstance(x, int) and not isinstance(x, bool) for x in k),
                'Nonintegral coordinate')
        i, p, j, q, a, b = k
        require(i in (1, 2) and j in (1, 2) and p in (1, 2, 3) and q in (1, 2, 3),
                'Bad SU2 or flavour coordinate')
        require(5 <= a <= scalar_dim and 5 <= b <= scalar_dim,
                'Non-BSM or out-of-range scalar')
        require(k == canonical(k) and k not in dest, 'Duplicate/noncanonical index')
        require(row.get('orbit_size') == len(orbit(k)), 'Wrong 1/2/4 symmetry orbit')
        r, im = row['coefficient_real'], row['coefficient_imag']
        require(isinstance(r, (int, float)) and isinstance(im, (int, float))
                and math.isfinite(r) and math.isfinite(im), 'Bad complex coefficient')
        require(r != 0 or im != 0, 'Explicit zero row should be omitted')
        dest[k] = complex(r, im)
    return dest


def compare_maps(a: dict, b: dict, context: str, tol: float = 5e-12) -> float:
    keys = set(a) | set(b)
    scale = max((abs(x) for x in b.values()), default=0.)
    require(scale > 0, f'{context}: zero total source tensor')
    err = max((abs(a.get(k, 0j) - b.get(k, 0j)) for k in keys), default=0.)
    require(err <= scale*tol, f'{context}: mismatch {err/scale:.3g} relative')
    return err / scale


def validate_model(d: dict, model: str, strict_counts: bool = True) -> dict:
    """Numerically reconstruct every canonical Wilson entry from *all* PL sources.

    No additional orbit factors or Hermitian-conjugate PR terms are summed.
    """
    require(model in MODELS, f'Unknown T3 model {model}')
    require(d.get('model') == model and d.get('format') == SOURCE_FORMAT,
            f'{model}: unexpected historical boundary format')
    require(d.get('status') == 'NumericalLLSSBySourceVerified_SpinorNormalizationOpen',
            f'{model}: source is not the expected independently verified provisional release')
    require(d.get('index_order') == INDEX_ORDER and d.get('index_base') == 1,
            f'{model}: incompatible master coordinate order')
    require(d.get('units') == 'GeV^-1' and d.get('mu_F_gev', 0) > 0,
            f'{model}: missing common fermion scale or units')
    require(d.get('field_content', {}).get('heavy_fermions_integrated_out') == 'all at mu_F'
            and d.get('field_content', {}).get('heavy_scalar_multiplets') == 'both retained in EFT1',
            f'{model}: forbidden partial threshold ordering')
    complete = d.get('completeness', {})
    require(complete.get('F_tree_LLSS_included') is True and
            complete.get('distinct_PL_sources_retained') is True and
            complete.get('PR_Hermitian_conjugate_not_double_counted') is True,
            f'{model}: incomplete first-threshold tree source manifest')
    require(complete.get('one_loop_F_hard_matching_included') is False and
            complete.get('complete_physical_leading_one_loop_neutrino_mass_certified') is False,
            f'{model}: unsupported assertion of hard matching/completeness')
    norm = d.get('spinor_normalization', {})
    require(norm.get('certified') is False and norm.get('gamma_cc_to_master_weyl_factor') is None
            and norm.get('gamma_cc_to_master_weyl_sign') is None,
            f'{model}: external source silently fixed undefined Weyl phase')
    dims = d.get('scalar_field_complex_dimensions')
    offsets = d.get('scalar_field_offsets_one_based')
    require(isinstance(dims, dict) and isinstance(offsets, dict) and
            2 <= len(dims) <= 3 and set(dims) == set(offsets),
            f'{model}: invalid scalar basis block inventory')
    # For charged non-self-conjugate multiplets the original complex field can be
    # represented as separate T3Scalar{1,2}Plus/Minus real blocks. Those named
    # blocks each carry *d* real coordinates, not 2*d. They are NOT an
    # additional independent heavy scalar multiplet or an extra threshold.
    spans = {name: (dims[name] if ('Plus' in name or 'Minus' in name)
                    else 2*dims[name]) for name in dims}
    scalar_dim = d.get('real_scalar_dimension')
    require(scalar_dim == 4 + sum(spans.values()), f'{model}: real scalar basis dimension')
    eligible = set()
    for name, start in offsets.items():
        require(isinstance(start, int) and dims[name] > 0, 'Invalid scalar field block')
        eligible.update(range(start, start+spans[name]))
    require(eligible == set(range(5, scalar_dim+1)), 'Overlapping/missing scalar components')
    sources = d.get('sources')
    require(isinstance(sources, list) and sources, f'{model}: no native sources')
    total_rows = 0
    seen = set()
    sums: dict[tuple[int, ...], list[complex]] = defaultdict(list)
    grouped_sources = []
    for s in sources:
        index = s.get('matchete_source_index')
        require(isinstance(index, int) and index > 0 and index not in seen,
                f'{model}: duplicate native source index')
        seen.add(index)
        native = s.get('inputform_operator', '')
        require(isinstance(native, str) and _GAMMACC.search(native) is not None
                and _PL.search(native) is not None and _PR.search(native) is None
                and 'NCM[Transp[Field[l, Fermion' in native,
                f'{model} source {index}: not a holomorphic Matchete GammaCC PL bilinear')
        require(s.get('native_chirality') == 'PL', 'PR conjugate included as extra C5')
        require(s.get('flavour_permutation_lepton_order') in ([0, 1], [1, 0]),
                f'{model}: unknown native flavour permutation')
        cg = s.get('cg_registry_used')
        require(isinstance(cg, list) and bool(cg) and all(isinstance(x, str) and x for x in cg),
                f'{model}: missing native CG registry')
        source_map = extract_rows(s['independent_symmetric_coordinates'], scalar_dim)
        require((len(source_map) == 0) == bool(s['zero_at_this_benchmark']),
                f'{model}: inconsistent nonzero/zero source label {index}')
        for key, z in source_map.items():
            require(key[4] in eligible and key[5] in eligible, f'{model}: illegal scalar component')
            sums[key].append(z)
        total_rows += len(source_map)
        grouped_sources.append({
            'source_id': f'{tag(model)}:MatchetePL:{index}',
            'matchete_source_index': index, 'chirality': 'PL',
            'native_operator_inputform': native,
            'native_CG_registries': cg,
            'yukawa_channels_in_native_operator': sorted(set(_YUK.findall(native))),
            'lepton_order_flavour_axis_permutation': s['flavour_permutation_lepton_order'],
            'zero_at_benchmark': bool(s['zero_at_this_benchmark']),
            'independent_coordinates': s['independent_symmetric_coordinates'],
        })
    summed = {k: complex(math.fsum(x.real for x in vals), math.fsum(x.imag for x in vals))
              for k, vals in sums.items()}
    summed = {k: v for k, v in summed.items() if v != 0}
    target = extract_rows(d['summed_independent_symmetric_coordinates'], scalar_dim)
    residual = compare_maps(summed, target, model)
    if strict_counts:
        exp_pl, exp_pr, exp_sum, exp_src = EXPECTED[model]
        require((len(sources), len(target), total_rows) == (exp_pl, exp_sum, exp_src),
                f'{model}: native source/coefficient count does not match pinned all16 inventory')
    else:
        exp_pr = EXPECTED[model][1]
    return {
        'model': model,
        'mu_F_gev': d['mu_F_gev'],
        'verified_source_count_PL': len(sources),
        'native_PR_conjugates_excluded_by_upstream': exp_pr,
        'source_coordinate_rows': total_rows,
        'summed_coordinate_rows': len(target),
        'max_relative_source_sum_residual': residual,
        'scalar_multiplets_active_in_EFT1': list(dims),
        'source_terms': grouped_sources,
        'summed_independent_coordinates': d['summed_independent_symmetric_coordinates'],
    }


def verify_reference_hashes(root: Path, model: str, d: dict) -> None:
    checksums = d.get('checksums_sha256')
    require(isinstance(checksums, dict), f'{model}: missing reference SHA256 provenance')
    for key, template in PROVENANCE_REL.items():
        path = root / template.format(tag=tag(model))
        require(path.is_file(), f'{model}: missing checked reference {path}')
        require(file_sha(path) == checksums.get(key), f'{model}: changed source reference {key}')
    # The original source JSON is usually under general_wilson_boundary_v1,
    # while B/C mixed sources are stored in ordered_wilson_tensor_v4.
    if model in ('B_-1', 'C_-1'):
        native_path = root / f'output/general_observable/ordered_wilson_tensor_v4/{tag(model)}/source_flavour.json'
    else:
        native_path = root / f'output/general_observable/general_wilson_boundary_v1/{tag(model)}/wilson_boundary.json'
    require(native_path.is_file(), f'{model}: missing original matched source {native_path}')
    require(file_sha(native_path) == checksums.get('native_source'),
            f'{model}: native source was replaced since original release')


def weave_source_handoff(d: dict, result: dict, source_sha: str) -> dict:
    """Stable, complete numerical three-generation *provisional* interface."""
    return {
        'format': OUTPUT_FORMAT,
        'model': result['model'],
        'status': 'CONDITIONAL_TREE_LLSS_BLOCKED_PHYSICAL_NORMALIZATION',
        'source_boundary_sha256': source_sha,
        'scale_gev': result['mu_F_gev'],
        'matching_history': [
            {'transition': 'UV->EFT1', 'threshold': 'mu_F',
             'heavy_BSM_fermions': 'ALL simultaneously',
             'heavy_BSM_scalars': 'BOTH remain active', 'SM_fermions': 'active'},
            {'transition': 'EFT1->SMEFT', 'threshold': 'mu_S',
             'heavy_BSM_scalars': 'BOTH simultaneously', 'status': 'NOT_PERFORMED'},
        ],
        'operator': 'LLSS',
        'index_order': INDEX_ORDER, 'index_base': 1,
        'flavour_generations': 3,
        'scalar_real_dimension': d['real_scalar_dimension'],
        'scalar_field_offsets_one_based': d['scalar_field_offsets_one_based'],
        'scalar_field_complex_dimensions': d['scalar_field_complex_dimensions'],
        'units': 'GeV^-1',
        'relative_formal_tensor_convention': d['formal_polynomial'],
        'permutation_orbit': 'swap BOTH lepton SU2+flavour legs and/or scalar real indices; no additional orbit factor',
        'source_resolved_unscaled': result['source_terms'],
        'summed_unscaled': result['summed_independent_coordinates'],
        'verified_relative_numeric_checks': {
            'PL_source_count': result['verified_source_count_PL'],
            'PR_excluded': result['native_PR_conjugates_excluded_by_upstream'],
            'source_coordinate_rows': result['source_coordinate_rows'],
            'summed_coordinate_rows': result['summed_coordinate_rows'],
            'max_relative_source_sum_residual': result['max_relative_source_sum_residual'],
        },
        'physical_master_weyl_boundary': None,
        'normalization': {
            'matchete_GammaCC_to_master_Weyl_complex_factor': None,
            'certified': False, 'may_multiply_unscaled_tensor': False,
            'candidate_C_PL_over_epsilon': '+1',
            'candidate_Cinv_PL_over_epsilon': '-1',
            'Matchete_GammaCC_is_C_or_Cinv': None,
        },
        'inclusions': {'fermion_tree_LLSS': True, 'fermion_hard_one_loop': False,
                       'EFT1_running': False, 'scalar_matching': False,
                       'complete_leading_one_loop_mass': False},
        'downstream_usage': {
            'schema': OUTPUT_FORMAT,
            'safe_for_nonphysical_EFT1_operator_structural_tests': True,
            'safe_for_physical_EFT1_or_scalar_matching': False,
            'accept_if_physical_normalization_required': False,
            'requires_original_source_terms_retained': True,
        },
        'blocking_evidence': [
            'No independent installed-Matchete GammaCC to master-Weyl signed bilinear identification',
            'No native all-model connected four-point Dirac+Majorana+CG amplitude certification',
            'Raw hard-one-loop fermion matching not included in source release',
        ],
    }


def checked_write(path: Path, data: dict) -> None:
    """Immutable write, refuse to modify another worker's existing output."""
    rendered = (json.dumps(data, indent=2, sort_keys=True, ensure_ascii=False,
                           allow_nan=False) + '\n').encode('utf-8')
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        require(path.read_bytes() == rendered, f'Refusing to overwrite existing {path}')
        return
    with path.open('xb') as file:
        file.write(rendered)


def certify_source_release(root: Path, release: Path, output: Path | None,
                           strict_references: bool = True,
                           strict_counts: bool = True) -> dict:
    """Check all sixteen models as a single atomic *validation* batch.

    All files are validated before the first output file is written. Unlike
    a physical release, status remains non-certified on every path.
    """
    summary_path = release / 'summary.json'
    upstream = load(summary_path)
    require(upstream.get('format') == SOURCE_FORMAT and
            upstream.get('n_models_verified') == 16 and
            upstream.get('absolute_spinor_normalization_certified') is False and
            upstream.get('complete_leading_one_loop_mass_boundary_certified') is False,
            'Input release is not the sixteen-model provisional source snapshot')
    listed = upstream.get('models')
    require(isinstance(listed, list) and len(listed) == 16 and
            {m.get('model') for m in listed} == set(MODELS), 'Incorrect model inventory')
    mu = set()
    built = {}
    checks = []
    for item in listed:
        model = item['model']
        path = release / item['path']
        require(path.resolve().is_relative_to(release.resolve()), 'Unsafe input release path')
        d = load(path)
        if strict_references:
            verify_reference_hashes(root, model, d)
        result = validate_model(d, model, strict_counts=strict_counts)
        require((result['verified_source_count_PL'], result['native_PR_conjugates_excluded_by_upstream'],
                 result['summed_coordinate_rows'], result['source_coordinate_rows']) ==
                (item['PL_sources'], item['PR_conjugates_excluded'],
                 item['summed_nonzero_coordinates'], item['source_resolved_nonzero_coordinates']),
                f'{model}: upstream summary does not match source')
        mu.add(result['mu_F_gev'])
        checks.append({'model': model, 'PL': result['verified_source_count_PL'],
                       'excluded_PR': result['native_PR_conjugates_excluded_by_upstream'],
                       'summed_rows': result['summed_coordinate_rows'],
                       'source_rows': result['source_coordinate_rows'],
                       'max_relative_residual': result['max_relative_source_sum_residual']})
        built[tag(model)] = weave_source_handoff(d, result, file_sha(path))
    require(len(mu) == 1, 'Fermion thresholds are not simultaneous')
    if strict_counts:
        require(sum(c['PL'] for c in checks) == sum(v[0] for v in EXPECTED.values()),
                'Missing PL terms')
    manifest = {
        'format': SUMMARY_FORMAT,
        'status': '16of16_PROVISIONAL_SOURCE_NUMERICS_CHECKED_PHYSICAL_BLOCKED',
        'source_release_summary_sha256': file_sha(summary_path),
        'source_snapshot_sha256': upstream.get('source_snapshot_sha256'),
        'mu_F_gev': next(iter(mu)),
        'n_models_structurally_verified': len(built),
        'n_models_physically_normalized': 0,
        'n_models_with_complete_fermion_hard_one_loop_matching': 0,
        'n_models_ready_for_physical_EFT1_running': 0,
        'models': checks,
        'model_files': {m: f'{tag(m)}/boundary.json' for m in MODELS},
        'preserves_source_terms': True,
        'gamma_cc_to_master_weyl_factor': None,
        'all_heavy_fermions_one_mu_F': True,
        'both_heavy_scalars_one_later_mu_S': True,
        'SM_fermions_retained': True,
        'no_files_outside_exclusive_worker_paths_changed': True,
    }
    if output is not None:
        # Computed source-addressed path avoids overwriting a parallel worker.
        folder = output / ('source_' + file_sha(summary_path)[:16])
        for model in MODELS:
            checked_write(folder / tag(model) / 'boundary.json', built[tag(model)])
        checked_write(folder / 'summary.json', manifest)
    return manifest


def _decode_native_evidence(raw: bytes) -> tuple[str, str]:
    """Read Mathematica/PowerShell text without silently accepting broken UTF-8.

    Windows PowerShell 5.1 redirection can produce UTF-16LE even when the
    Mathematica text is ASCII. In UTF-8 with errors='replace', every second
    byte then contains NUL, causing all source-convention checks to be false.
    """
    if raw.startswith(codecs.BOM_UTF8):
        return raw.decode('utf-8-sig'), 'utf-8-sig'
    if raw.startswith((codecs.BOM_UTF16_LE, codecs.BOM_UTF16_BE)):
        return raw.decode('utf-16'), 'utf-16'
    head = raw[:1024]
    if len(head) >= 8 and len(raw) % 2 == 0:
        even = head[0::2]
        odd = head[1::2]
        odd_nuls = odd.count(0) / max(len(odd), 1)
        even_nuls = even.count(0) / max(len(even), 1)
        if odd_nuls > 0.4 and even_nuls < 0.1:
            return raw.decode('utf-16-le'), 'utf-16-le'
        if even_nuls > 0.4 and odd_nuls < 0.1:
            return raw.decode('utf-16-be'), 'utf-16-be'
    return raw.decode('utf-8'), 'utf-8'


def native_evidence_probe(path: Path | None) -> dict:
    """Report textual package evidence, NEVER a physical C/GammaCC phase."""
    if path is None or not path.is_file():
        return {'status': 'NOT_AVAILABLE', 'GammaCC_Phase_certified': False,
                'GammaCC_to_master_weyl_factor': None}
    raw_bytes = path.read_bytes()
    provenance = {'source_sha256': sha256(raw_bytes).hexdigest()}
    try:
        raw, encoding = _decode_native_evidence(raw_bytes)
    except UnicodeError:
        return {'status': 'UNDECODABLE_PACKAGE_SOURCE', **provenance,
                'native_items': {}, 'Matchete_pl_is_left_projector': False,
                'GammaCC_Phase_certified': False,
                'GammaCC_to_master_weyl_factor': None}
    found = ['GammaCC::usage =', 'PackageExport["GammaCC"]',
             'CConj[', 'Proj[-1]', 'DiracProduct[GammaCC]']
    presence = {x: x in raw for x in found}
    return {'status': 'PACKAGE_SOURCE_LOCATED_ONLY_NOT_NUMERICAL_MATRIX_PHASE',
            **provenance, 'detected_text_encoding': encoding,
            'native_items': presence,
            # Matchete source usage explicitly specifies the +/- -> R/L mapping.
            'Matchete_pl_is_left_projector':
                'Proj[+/-1]' in raw and 'right/left' in raw,
            'GammaCC_Phase_certified': False,
            'GammaCC_to_master_weyl_factor': None}


# raw_llhh independent reference
rawllhh__doc = 'Audit native Matchete raw LLHH candidate sectors without normalizing C5.\n\nDestination: validation/conventions/spinor/boundary.py\nThe *matched* F-only loop expression is input; its terms are neither assumed\npure hbar nor pole-subtracted. Everything is source-resolved, with exact strings.\n'

from collections import Counter
import argparse
from fractions import Fraction
import sympy as sp
from validation.conventions.spinor.spinors import G, wedge
from hashlib import sha256
import json
from pathlib import Path
import re



FORMAT = 't3-f-first-raw-llhh-term-inventory-v1'
BATCH_FORMAT = 't3-f-only-raw-one-loop-native-evidence-v1'
MIXED = {'B_-1', 'C_-1'}
FIELD_RE = re.compile(r'(?<![A-Za-z0-9_])Field\[\s*([A-Za-z][A-Za-z0-9_]*)\s*,\s*(Fermion|Scalar|Vector)\s*,')
COUPLING_RE = re.compile(r'(?<![A-Za-z0-9_])Coupling\[\s*([A-Za-z][A-Za-z0-9_]*)\s*,')
PL_RE = re.compile(r'DiracProduct\[\s*GammaCC\s*,\s*Proj\[\s*-1\s*\]\s*\]')
PR_RE = re.compile(r'DiracProduct\[\s*GammaCC\s*,\s*Proj\[\s*1\s*\]\s*\]')
POLE_RE = re.compile(r'(?<![A-Za-z0-9_])(?:ϵ|ε|\\\[Epsilon\]|\\\[CurlyEpsilon\])(?![A-Za-z0-9_])')


def sha_bytes(b: bytes) -> str:
    return sha256(b).hexdigest()


def _get_json(path: Path) -> dict:
    require(path.is_file(), f'Missing native JSON: {path}')
    obj = json.loads(path.read_text(encoding='utf-8-sig'))
    require(isinstance(obj, dict), f'Wrong native JSON type: {path}')
    return obj


def split_top_level(text: str) -> list[str]:
    """Lossless split on infix top-level +/-. Nested heads are left untouched.

    Matchete's actual InputForm is infix and uses spaces surrounding top-level
    signs. If it changes representation, refuse to claim an exhaustive split.
    """
    require(isinstance(text, str) and bool(text.strip()), 'Empty native InputForm')
    s = text.strip()
    if s == '0':
        return []
    stack: list[str] = []
    starts = [0]
    in_quote, escaped = False, False
    pairs = {']': '[', ')': '(', '}': '{'}
    for i, c in enumerate(s):
        if in_quote:
            if escaped:
                escaped = False
            elif c == '\\':
                escaped = True
            elif c == '"':
                in_quote = False
            continue
        if c == '"':
            in_quote = True
            continue
        if c in '[({':
            stack.append(c)
        elif c in '])}':
            require(bool(stack) and stack[-1] == pairs[c],
                    f'Unbalanced InputForm at character {i}')
            stack.pop()
        elif not stack and c in '+-' and i > 0 and i + 1 < len(s) and \
                s[i - 1].isspace() and s[i + 1].isspace():
            starts.append(i)
    require(not stack and not in_quote, 'Unclosed Matchete expression/quote')
    pieces = [s[a:b].strip() for a, b in zip(starts, starts[1:] + [len(s)])]
    require(all(p and p not in ('+', '-') for p in pieces), 'Empty additive term')
    # Splitting retains the sign on every later term, never losing negatives.
    require(' '.join(pieces) == s, 'InputForm split is not lossless in normalized spacing')
    return pieces


def _close_square(s: str, start: int) -> int:
    """Closing square bracket for a Field[...], respecting nested brackets."""
    depth, quote, escaped = 0, False, False
    for i in range(start, len(s)):
        c = s[i]
        if quote:
            if escaped:
                escaped = False
            elif c == '\\':
                escaped = True
            elif c == '"':
                quote = False
            continue
        if c == '"':
            quote = True
        elif c == '[':
            depth += 1
        elif c == ']':
            depth -= 1
            if depth == 0:
                return i
    raise BoundaryError('Unterminated Field[...] in candidate term')


def fields_with_powers(s: str) -> list[tuple[str, str, int]]:
    out = []
    for m in FIELD_RE.finditer(s):
        end = _close_square(s, s.index('[', m.start()))
        tail = s[end + 1:]
        exponent = re.match(r'\s*\^\s*(\d+)', tail)
        power = int(exponent.group(1)) if exponent else 1
        require(1 <= power <= 16, 'Unsupported field exponent')
        out.append((m.group(1), m.group(2), power))
    return out


def classify(term: str) -> dict:
    fields = fields_with_powers(term)
    counter: Counter[str] = Counter()
    for name, _, power in fields:
        counter[name] += power
    pl, pr = bool(PL_RE.search(term)), bool(PR_RE.search(term))
    # Strict external species: no new light scalars, SM charged leptons,
    # vectors, etc., even when their name does not begin NewScalar.
    candidate = counter == Counter({'l': 2, 'H': 2}) and (pl != pr)
    if candidate:
        require(term.count('GammaCC') == 1, 'Ambiguous LLHH charge-conjugation structure')
    chirality = 'PL' if candidate and pl else 'PR' if candidate and pr else None
    return {
        'is_LLHH': candidate,
        'is_one_loop_LLHH': candidate and 'hbar' in term,
        'chirality': chirality,
        'fields': dict(sorted(counter.items())),
        'hbar': 'hbar' in term,
        'explicit_epsilon_pole': bool(POLE_RE.search(term)),
        'contains_log': 'Log[' in term,
        'couplings': sorted(set(COUPLING_RE.findall(term))),
    }


def analyze_text(model: str, text: str) -> dict:
    require(model in MODELS, f'Unknown model {model}')
    pieces = split_top_level(text)
    selected = []
    nonloop_llhh = []
    counts = Counter()
    for index, term in enumerate(pieces, start=1):
        entry = classify(term)
        if entry['is_LLHH']:
            entry = {**entry, 'source_additive_term_index': index,
                     'inputform': term,
                     'term_sha256': sha_bytes(term.encode('utf8'))}
            if entry['is_one_loop_LLHH']:
                selected.append(entry)
                counts[entry['chirality']] += 1
                counts['pole' if entry['explicit_epsilon_pole'] else 'no_explicit_pole'] += 1
                counts['with_Log' if entry['contains_log'] else 'no_Log'] += 1
            else:
                # Retain baseline/tree or counterterm pieces separately:
                # their presence cannot be interpreted as a hard loop term.
                nonloop_llhh.append(entry)
                counts['nonloop_LLHH'] += 1
        if not entry['hbar']:
            counts['non_hbar_terms_in_raw_export'] += 1
    require(sum(counts[ch] for ch in ('PL', 'PR')) == len(selected), 'Chirality tally invalid')
    require(counts['PL'] == counts['PR'],
            f'{model}: PL/PR terms disagree; cannot exclude HC safely')
    return {
        'format': FORMAT, 'model': model,
        'classification': 'Raw loop-sector LLHH candidates, NOT renormalized C5',
        'native_source_additive_terms': len(pieces),
        'selected_llhh_term_count': len(selected),
        'PL_holomorphic_terms': counts['PL'],
        'PR_conjugate_terms_excluded_from_PL': counts['PR'],
        'explicit_epsilon_pole_terms': counts['pole'],
        'nonpole_terms_not_yet_MSbar_subtracted': counts['no_explicit_pole'],
        'terms_with_Log': counts['with_Log'],
        'non_hbar_terms_in_raw_export': counts['non_hbar_terms_in_raw_export'],
        'nonloop_LLHH_term_count_retained_separately': counts['nonloop_LLHH'],
        'nonloop_LLHH_terms_not_counted_as_hard_matching': nonloop_llhh,
        'all_scalar_multiplets_active_at_fermion_threshold': True,
        'native_gamma_cc_to_master_weyl_factor': None,
        'MSbar_subtraction_certified': False,
        'physical_C5': None,
        'selected_terms': selected,
    }


def _secure_file(base: Path, rel: str) -> Path:
    require(isinstance(rel, str) and rel and '\\' not in rel and
            not rel.startswith('/') and Path(rel).parts and
            all(x not in ('.', '..') for x in Path(rel).parts),
            'Unsafe native relative source path')
    f = (base / rel).resolve()
    require(f.is_relative_to(base.resolve()) and f.is_file(),
            'Missing or escaped native input file')
    return f


def validate_batch_directory(directory: Path) -> tuple[dict, dict[str, dict]]:
    """Authenticate the pre-existing 16/16 native batch and its per-model SHA."""
    directory = directory.resolve()
    summary = _get_json(directory / 'summary.json')
    require(summary.get('format') == BATCH_FORMAT and
            summary.get('status') == 'RAW_F_FIRST_ONE_LOOP_EVIDENCE_COLLECTED_NOT_PHYSICAL',
            'Only the completed unnormalized F-only native batch is accepted')
    require(summary.get('n_models_with_raw_native_one_loop_evidence') == 16 and
            set(summary.get('models_requested', [])) == set(MODELS) and
            len(summary['models_requested']) == 16,
            'Native batch does not cover all 16 models')
    require(summary.get('single_simultaneous_fermion_threshold') is True and
            summary.get('both_scalar_multiplets_retained_at_F_threshold') is True and
            summary.get('SM_fermions_remain_active') is True and
            summary.get('n_models_with_MSbar_hard_sector_certified') == 0 and
            summary.get('native_GammaCC_to_master_Weyl_phase') is None and
            summary.get('physical_master_wilson_boundary') is None,
            'Unexpected native matching threshold/physical-status claims')
    require(summary.get('mu_F_gev') == 1e5, 'Unsupported mu_F: snapshot-specific native evidence')
    records = summary.get('model_records')
    require(isinstance(records, list) and len(records) == 16 and
            {x.get('model') for x in records} == set(MODELS),
            'Native batch record coverage inconsistent')
    out = {}
    for rec in records:
        model = rec['model']
        place = (directory / tag(model)).resolve()
        require(place.is_relative_to(directory) and place.is_dir(), 'Missing model directory')
        inspect_path = place / 'inspection.json'
        require(_get_json(inspect_path) == rec,
                f'{model}: native inspection disagrees with batch summary')
        log = place / 'wolfram.log'
        require(log.is_file() and sha_bytes(log.read_bytes()) == rec['native_log_sha256'],
                f'{model}: native log hash invalid')
        require(rec['native_exit_code'] == 0 and
                rec['hard_sector_renormalized'] is False and
                rec.get('physical_wilson_coefficient') is None,
                f'{model}: missing raw evidence or invalid physical claim')
        if model in MIXED:
            require(rec['status'] == 'MATCHeTE_RAW_MIXED_LOOP_LLHH_EXTRACTED_NOT_MSbar',
                    f'{model}: invalid mixed raw sector status')
            raw = _secure_file(place, rec['raw_hard_llhh_file'])
            expected_sha = rec['raw_hard_llhh_sha256']
            expected_count = rec['explicit_hard_LLHH_candidate_terms']
            report = _secure_file(place, rec['native_report_file'])
        else:
            require(rec['status'] == 'MATCHeTE_F_ONLY_LOOP_ORDER_ONE_RETURNED_RAW_SECTOR_UNRESOLVED',
                    f'{model}: invalid ordinary loop status')
            raw = _secure_file(place, rec['raw_loop_inputform_file'])
            expected_sha = rec['raw_loop_inputform_sha256']
            expected_count = None
            report = _secure_file(place, rec['native_report_file'])
        require(sha_bytes(raw.read_bytes()) == expected_sha and
                sha_bytes(report.read_bytes()) == rec['native_report_sha256'],
                f'{model}: native raw InputForm/report hash mismatch')
        out[model] = {'input_file': raw, 'native_report': report,
                      'expected_sha': expected_sha, 'expected_count': expected_count}
    return summary, out


def create_inventory(model: str, info: dict) -> dict:
    source = info['input_file']
    text = source.read_text(encoding='utf-8-sig')
    result = analyze_text(model, text)
    if info['expected_count'] is not None:
        require(result['selected_llhh_term_count'] == info['expected_count'],
                f'{model}: mixed native candidate count disagrees with independent audit')
    result['native_raw_inputform_sha256'] = sha_bytes(source.read_bytes())
    result['native_raw_inputform_bytes'] = source.stat().st_size
    result['raw_source_file'] = source.name
    return result

# CheckT3A4DiracWeyl reference
CHAINS = {
    "y1": {
        "PL": "Transp[l],DiracProduct[GammaCC,Proj[-1]],NewFermion",
        "PR": "Bar[l],DiracProduct[GammaCC,Proj[1]],Transp[Bar[NewFermion]]",
    },
    "y2": {
        "PL": "Bar[NewFermion],DiracProduct[Proj[-1]],l",
        "PR": "Bar[l],DiracProduct[Proj[1]],NewFermion",
    },
    "LLSS": {
        "PL": "Transp[l],DiracProduct[GammaCC,Proj[-1]],l",
        "PR": "Bar[l],DiracProduct[GammaCC,Proj[1]],Transp[Bar[l]]",
    },
}


def checkt3a4_dirac_weyl_require(ok, detail):
    if not ok:
        raise ValueError(detail)


def spin_chain(term):
    compact = "".join(term.split())
    checkt3a4_dirac_weyl_require(compact.count("NCM[") == 1, "Expected exactly one spin chain")
    start = compact.index("NCM[") + 3
    chain = compact[start + 1:_close_square(compact, start)]
    return re.sub(r"Field\[(l|NewFermion),Fermion,\{[^{}]*\},\{\}\]", r"\1", chain)


def read_prefactors(native):
    checkt3a4_dirac_weyl_require(native["format"] == "t3-a4-native-lorentz-tree-v1"
            and native["model"] == "A_-4" and native["uv_validated"] is True
            and native["only_integrated_multiplet"] == "F"
            and native["active_heavy_sector_scalars"] == ["S1", "S2"]
            and native["tree_eft_dimension"] == 5,
            "Expected validated A(-4) native tree output with only F removed")
    checkt3a4_dirac_weyl_require(native["native_cc_square_inputform"] == "-1"
            and native["native_cc_transpose_inputform"] == "-GammaCC",
            "Unexpected native charge-conjugation identities")
    for name, signatures in CHAINS.items():
        for chirality, expected in signatures.items():
            row = native["channels"][name][chirality]
            term, = row["terms_inputform"]
            checkt3a4_dirac_weyl_require(spin_chain(term) == expected and row["prefactors"] == [1],
                    f"Native {name} {chirality} spin chain or prefactor changed")
            text = "".join(term.split())
            for spurion in (("y1", "y2") if name == "LLSS" else (name,)):
                checkt3a4_dirac_weyl_require((f"Bar[Coupling[{spurion}," in text) == (chirality == "PL"),
                        f"Unexpected native {name} spurion chirality")
            if name == "LLSS":
                checkt3a4_dirac_weyl_require(re.search(r"\)/Coupling\[MF,", text) is not None,
                        "Expected a single inverse Dirac mass in the tree term")
    mass = native["mass"]
    term, = mass["terms_inputform"]
    checkt3a4_dirac_weyl_require(spin_chain(term) == "Bar[NewFermion],NewFermion"
            and mass["prefactors"] == [-1], "Native Dirac mass changed")


def field(name):
    return tuple(G.var(f"{name}{i}") for i in range(2))


def contract(a, matrix, b):
    return sum(Fraction(matrix[i, j]) * a[i] * b[j]
               for i in range(len(a)) for j in range(len(b)))


def derivative(expression, variable):
    terms = {}
    for key, coefficient in expression.terms.items():
        if variable in key:
            index = key.index(variable)
            terms[key[:index] + key[index+1:]] = (-1)**index * coefficient
    return G(terms)


def substitute(expression, replacement):
    result = G.scalar(0)
    for key, coefficient in expression.terms.items():
        term = G.scalar(coefficient)
        for variable in key:
            term *= replacement.get(variable, G.var(variable))
        result += term
    return result


def solve_heavy(action):
    heavy = ("chi0", "chi1", "eta0", "eta1")
    equations = [derivative(action, variable) for variable in heavy]
    matrix = sp.Matrix([[row.terms.get((variable,), 0) for variable in heavy]
                       for row in equations])
    sources = [substitute(row, dict.fromkeys(heavy, G.scalar(0))) for row in equations]
    coefficients = -matrix.inv()
    solution = dict(zip(heavy, (sum(
        Fraction(coefficients[i, j]) * row for j, row in enumerate(sources)
    ) for i in range(len(heavy)))))
    checkt3a4_dirac_weyl_require(all(substitute(row, solution) == 0 for row in equations),
            "Heavy field solution is not stationary")
    for name in ("chi", "eta"):
        bad = {key: -value if key.startswith(name) else value
               for key, value in solution.items()}
        checkt3a4_dirac_weyl_require(any(substitute(row, bad) != 0 for row in equations),
                f"Regression control failed to detect a flipped {name} field")
    return substitute(action, solution)


def checkt3a4_dirac_weyl_audit(native):
    read_prefactors(native)
    eps = sp.Matrix([[0, 1], [-1, 0]])
    pauli = [sp.Matrix([[0, 1], [1, 0]]), -sp.I*eps, sp.diag(1, -1)]
    zero, eye = sp.zeros(2), sp.eye(2)
    gamma0 = sp.BlockMatrix([[zero, eye], [eye, zero]]).as_explicit()
    gammas = [gamma0, *(sp.BlockMatrix([[zero, s], [-s, zero]]).as_explicit()
                        for s in pauli)]
    gamma5 = sp.I*gammas[0]*gammas[1]*gammas[2]*gammas[3]
    pl, pr = (sp.eye(4)-gamma5)/2, (sp.eye(4)+gamma5)/2
    c0 = sp.I*gammas[2]*gamma0
    checkt3a4_dirac_weyl_require(c0.T == -c0 and c0**2 == -sp.eye(4)
            and all(c0.inv()*g*c0 == -g.T for g in gammas),
            "Declared C fails its matrix identities")

    p, q, chi, eta = map(field, ("p", "q", "chi", "eta"))
    ps, qs, chis, etas = map(field, ("ps", "qs", "chis", "etas"))
    z = (G.scalar(0), G.scalar(0))
    p4, q4 = p + z, q + z
    pbar, qbar = z + ps, z + qs
    # F_D = (chi, -eps eta*) and its Dirac adjoint in the same gamma basis.
    f4 = chi + (-etas[1], etas[0])
    fbar = (-eta[1], eta[0]) + chis
    mass = Fraction(17)
    dirac = -mass * contract(fbar, sp.eye(4), f4)
    checkt3a4_dirac_weyl_require(dirac == -mass*wedge(eta, chi) + mass*wedge(etas, chis),
            "Dirac mass reduction changed")
    y2 = contract(fbar, pl, q4)
    checkt3a4_dirac_weyl_require(y2 == wedge(eta, q) and contract(qbar, pr, f4) == -wedge(etas, qs),
            "Yukawa-2 chiral reduction changed")
    # The barred variables are independent Grassmann generators and conjugate
    # products are compared with reversed order.
    contacts = {}
    for rho in (1, -1):
        c = rho*c0
        y1 = contract(p4, c*pl, f4)
        checkt3a4_dirac_weyl_require(y1 == rho*wedge(p, chi)
                and contract(pbar, c*pr, fbar) == -rho*wedge(ps, chis),
                "Yukawa-1 chiral reduction changed")
        llss = contract(q4, c*pl, p4)
        checkt3a4_dirac_weyl_require(llss == rho*wedge(q, p)
                and contract(pbar, c*pr, qbar) == -rho*wedge(ps, qs),
                "Native LLSS chiral reduction changed")
        action = -mass*wedge(eta, chi) + 2*y1 + 3*y2
        contacts[rho] = solve_heavy(action)
        checkt3a4_dirac_weyl_require(contacts[rho] == Fraction(6, mass)*llss and llss != 0,
                "Stationary UV action does not match the native tree LLSS")
    flipped_y1 = contract(p4, -c0*pl, f4)
    flipped_llss = contract(q4, -c0*pl, p4)
    compensated_action = -mass*wedge(eta, chi) - 2*flipped_y1 + 3*y2
    checkt3a4_dirac_weyl_require(contacts[-1] == -contacts[1]
            and solve_heavy(compensated_action) == contacts[1]
            and -Fraction(6, mass)*flipped_llss == contacts[1],
            "C sign and Yukawa rephasing check failed")
    return {
        "format": "t3-a4-declared-dirac-weyl-tree-v1",
        "model": "A_-4",
        "passed": True,
        "weyl_embedding": "F_D=(chi,-epsilon eta*) with epsilon_12=+1",
        "declared_GammaCC": "rho i gamma^2 gamma^0, rho=+1 chosen",
        "Lorentz_factors_PL": {"y1": "+rho", "y2": "+1", "Dirac_mass": "-1", "LLSS": "+rho"},
        "tree_spinor_factor_relative_to_native": "+1 for rho=+1",
        "native_mass_has_flavour_index":
            re.search(r"Coupling\[MF,\s*\{Index\[", native["mass"]["terms_inputform"][0])
            is not None,
        "stationary_heavy_equations_exact": 4,
        "chiral_spin_chain_products_verified": 7,
        "wrong_stationary_sign_rejected": True,
        "rho_flip_at_fixed_native_parameters_flips_LLSS": True,
        "rho_flip_with_y1_redefinition_preserves_UV_and_LLSS": True,
        "native_GammaCC_numerical_matrix_measured": False,
        "full_one_loop_C5_certified": False,
    }


def checkt3a4_dirac_weyl_main():
    parser = argparse.ArgumentParser(description='Check live A(-4) Matchete tree spin chains in an explicit Weyl convention.\n\nThe charge-conjugation matrix is a declared representation of the native\nabstract algebra. The tree comparison covers the Lorentz structure with the\nweak tensors and Yukawa spurions kept as external factors.\n')
    parser.add_argument("native_tree", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    source = args.native_tree.read_bytes()
    report = checkt3a4_dirac_weyl_audit(json.loads(source.decode("utf-8-sig")))
    report["native_tree_sha256"] = sha256(source).hexdigest()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as output:
        output.write(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print("A(-4) Dirac-to-Weyl reduction and stationary F-only LLSS contact: PASSED")
    print("Report:", args.output)




def _v59_entry_raw_llhh():
    checkt3a4_dirac_weyl_main()

