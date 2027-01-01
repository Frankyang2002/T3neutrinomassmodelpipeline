"""First actual Matchete fermion-first tree EFT1 matching for B_-1 and C_-1.

F is Heavy; mass-eigenstate X,Y are Light. A dimension-five LLSS tree
sector is extracted. This stage alone does NOT give physical C5 or a
complete two-threshold EFT1 prediction.

python -B -m validation.matching.fermion.MixedFermionThreshold --all
For a raw 1-loop matching difference, prepend --one-loop to the arguments.
Neither mode certifies physical C5.
"""
from __future__ import annotations
import sys as _v59_sys

# Direct command-line invocation and python -m resolve the same package root.
if __package__ in (None, ""):
    import sys as _sys
    from pathlib import Path as _Path
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[3]))
from common.MatchingSource import matching_source, matching_source_digest


from Lagrangian.matching.Runner import native_threshold_command

import argparse
import sys
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
from typing import Any, Mapping

from Numerical.matching.mass_basis.ScalarMassBasis import MIXED_MODELS
from validation.matching.scalar.MassBasisValidation import (
    ROOT, INPUT, OUTPUT, _read_json, prepare_model,
    validate_wolfram_output,
)

WOLFRAM = ROOT / 'Lagrangian/matching/Thresholds.wl'
MATCHING_SOURCE = ROOT / 'Lagrangian/matching/RunMatching.wl'
OUTDIR = OUTPUT / 'eft1_fermion_first_tree'
FORMAT = 't3-mass-eigen-fermion-first-eft1-tree-v1'
STATUS = 'FermionFirstTreeLLSSExtractedNotSequentialEFT1'


def fail(message: str) -> None:
    raise ValueError('T3 F-first EFT1 tree fail-closed: ' + message)


def _stem(model: str, which: str) -> str:
    if model not in MIXED_MODELS or which not in {'initial', 'final'}:
        fail(f'Unsupported model/endpoint: {model}, {which}')
    return model.replace('+', 'p').replace('-', 'm') + '_' + which + '_eft1_fermion_first_tree'


def _prior_certificate(model: str, which: str, certificate_dir: Path, unitary: Any) -> Path:
    base = model.replace('+', 'p').replace('-', 'm') + '_' + which
    source = certificate_dir / (base + '_matchete.json')
    if not source.is_file():
        fail(f'{model}: missing prior live Matchete eigenfield check: {source}')
    validate_wolfram_output(_read_json(source), model, unitary)
    return source


def validate_tree_report(report: Mapping[str, Any], model: str,
                         outdir: Path, stem: str) -> tuple[Path, Path]:
    if not isinstance(report, Mapping):
        fail(f'{model}: EFT1 tree report is not a JSON object')
    required = {
        'format': FORMAT, 'status': STATUS, 'model': model,
        'matching_approach': 'FermionFirstTreeOnlyScalarsRemainLight',
        'matching_EFT_order': 5, 'matching_loop_order': 0,
        'mass_basis_ordinary_check_passed': True,
        'fermion_heavy_mass_basis_detailed_check_passed': True,
        'source_quartic_count': 17, 'source_yukawa_count': 2,
        'scalar_light_fields': ['NewScalarX', 'NewScalarY'],
        'integrated_heavy_fields': ['NewFermion'],
        'tree_matching_completed': True,
        'transition_representation': 'EOMEFT',
        'fermion_field_absent': True, 'x_scalar_present': True,
        'y_scalar_present': True, 'llss_contains_x': True,
        'llss_contains_y': True, 'eft1_rge_performed': False,
        'scalar_threshold_matching_performed': False,
        'one_loop_hard_fermion_matching_performed': False,
        'physical_C5_computed': False,
        'sequential_EFT1_completed': False,
        'physical_matching_performed': False,
        'matchete_rgbeta_quartic_normalization_certified': False,
    }
    for key, expected in required.items():
        if report.get(key) != expected or type(report.get(key)) is not type(expected):
            fail(f'{model}: missing/inconsistent stage certificate: {key}')
    n = report.get('llss_term_count')
    if not isinstance(n, int) or isinstance(n, bool) or n <= 0:
        fail(f'{model}: no dimension-five LLSS operators found')
    artefacts = []
    for key, suffix in (
        ('matched_eft_file', '_eft1_tree.inputform.txt'),
        ('llss_inputform_file', '_llss_tree.inputform.txt'),
    ):
        expected = stem + suffix
        if report.get(key) != expected:
            fail(f'{model}: unexpected artifact path for {key}')
        path = outdir / expected
        if not path.is_file() or path.stat().st_size == 0:
            fail(f'{model}: missing or empty artifact: {path}')
        artefacts.append(path)
    transition_name = stem + '_eft1_transition_eom.inputform.txt'
    if report.get('transition_eom_eft1_file') != transition_name:
        fail(f'{model}: missing canonical EOMEFT transition certificate')
    transition = outdir / transition_name
    if not transition.is_file() or transition.stat().st_size == 0:
        fail(f'{model}: missing canonical EOMEFT transition file: {transition}')
    transition_text = transition.read_text(encoding='utf-8')
    if not all(x in transition_text for x in
               ('GammaCC', 'Field[NewScalarX', 'Field[NewScalarY')):
        fail(f'{model}: canonical EOMEFT transition missing operator/field structure')
    if 'Field[NewFermion' in transition_text:
        fail(f'{model}: integrated F unexpectedly present in EOMEFT transition')
    llss_text = artefacts[1].read_text(encoding='utf-8')
    if not all(x in llss_text for x in ('GammaCC', 'NewScalarX', 'NewScalarY')):
        fail(f'{model}: exported LLSS sector lacks certified field signatures')
    if 'Field[NewFermion' in llss_text:
        fail(f'{model}: EFT1 operator still contains integrated fermion field')
    return artefacts[0], artefacts[1]


def run_model(model: str, *, which: str = 'final', folder: Path = INPUT,
              certificate_dir: Path = OUTPUT, outdir: Path = OUTDIR,
              wolframscript: str = 'wolframscript', timeout_sec: int = 3600) -> dict:
    if timeout_sec <= 0:
        fail('timeout_sec must be positive')
    prepared = prepare_model(model, which=which, folder=folder, outdir=certificate_dir)
    prior = _prior_certificate(model, which, certificate_dir, prepared['payload']['unitary_U'])
    if not WOLFRAM.is_file() or not WOLFRAM.with_name('MassBasis.wl').is_file() or not MATCHING_SOURCE.is_file():
        fail(f'Missing source {WOLFRAM} or {MATCHING_SOURCE}')
    if not shutil.which(wolframscript) and not Path(wolframscript).is_file():
        fail('wolframscript not available')
    outdir.mkdir(parents=True, exist_ok=True)
    stem = _stem(model, which)
    target = outdir / (stem + '.json')
    progress = outdir / (stem + '.progress.json')
    log = outdir / (stem + '.log')
    for item in (target, progress, outdir / (stem + '_eft1_tree.inputform.txt'),
                 outdir / (stem + '_llss_tree.inputform.txt'),
                 outdir / (stem + '_eft1_transition_eom.inputform.txt')):
        if item.exists():
            item.unlink()
    env = dict(os.environ)
    env.pop('T3_EXPERIMENTAL_GENERAL_QUARTICS', None)
    command = native_threshold_command(ROOT, model, 'fermion',
        [prepared['parameters'], target], executable=wolframscript, loop_order=0, driver=WOLFRAM)
    try:
        proc = subprocess.run(command, cwd=ROOT, env=env, capture_output=True,
                              text=True, timeout=timeout_sec, check=False)
    except subprocess.TimeoutExpired as e:
        fail(f'{model}: timed out after {timeout_sec}s; check progress {progress}')
    log.write_text('command: ' + ' '.join(command) + '\nreturncode: ' + str(proc.returncode)
                   + '\nstdout:\n' + proc.stdout + '\nstderr:\n' + proc.stderr,
                   encoding='utf-8')
    last = 'unknown'
    if progress.is_file():
        try:
            last = _read_json(progress).get('last_stage', 'unknown')
        except (ValueError, OSError, json.JSONDecodeError):
            last = 'invalid-progress-json'
    tail = (proc.stdout + '\n' + proc.stderr)[-3500:]
    if not target.is_file():
        fail(f'{model}: no EFT1 result JSON, exit={proc.returncode}, stage={last}; see {log}\n{tail}')
    report = _read_json(target)
    if proc.returncode != 0:
        fail(f'{model}: EFT1 incomplete (exit={proc.returncode}, stage={last}, '
             f'status={report.get("status")}); see {log}\n{tail}')
    eft, llss = validate_tree_report(report, model, outdir, stem)
    return {
        'model': model, 'status': STATUS,
        'heavy_basis_certificate': str(prior.relative_to(ROOT)),
        'first_threshold_wolfram_sha256': matching_source_digest(WOLFRAM),
        'mass_basis_source_sha256': sha256(WOLFRAM.with_name('MassBasis.wl').read_bytes()).hexdigest(),
        'existing_matching_source_sha256': matching_source_digest(MATCHING_SOURCE),
        'matched_eft_file': str(eft.relative_to(ROOT)),
        'transition_eom_eft1_file': str((outdir / (stem + '_eft1_transition_eom.inputform.txt')).relative_to(ROOT)),
        'llss_file': str(llss.relative_to(ROOT)),
        'llss_term_count': report['llss_term_count'],
        'physical_C5_computed': False, 'sequential_EFT1_completed': False,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    selector = parser.add_mutually_exclusive_group(required=True)
    selector.add_argument('--model', choices=MIXED_MODELS)
    selector.add_argument('--all', action='store_true')
    parser.add_argument('--which', choices=['initial', 'final'], default='final')
    parser.add_argument('--input-dir', type=Path, default=INPUT)
    parser.add_argument('--certificate-dir', type=Path, default=OUTPUT)
    parser.add_argument('--output-dir', type=Path, default=OUTDIR)
    parser.add_argument('--wolframscript', default='wolframscript')
    parser.add_argument('--timeout-sec', type=int, default=3600)
    args = parser.parse_args()
    if args.timeout_sec <= 0:
        parser.error('--timeout-sec must be positive')
    models = MIXED_MODELS if args.all else (args.model,)
    records = []
    for model in models:
        record = run_model(model, which=args.which, folder=args.input_dir,
                           certificate_dir=args.certificate_dir, outdir=args.output_dir,
                           wolframscript=args.wolframscript, timeout_sec=args.timeout_sec)
        records.append(record)
        print(f'{model}: Matchete F-first EFT1 TREE matching passed; '
              f'LLSS terms={record["llss_term_count"]}; '
              'one-loop hard matching, EFT1 RGEs, scalar threshold C5 NOT performed',
              flush=True)
    summary = {'format': FORMAT, 'status': 'FirstThresholdTreeLLSSObtained',
               'models': records, 'physical_C5_computed': False,
               'one_loop_hard_fermion_matching_performed': False,
               'sequential_EFT1_completed': False}
    path = args.output_dir / ('summary_' + args.which + '.json')
    path.write_text(json.dumps(summary, indent=2) + '\n', encoding='utf-8')
    print('Summary:', path)



# Raw one-loop difference: independent status/schema and mandatory tree certificate.
LOOP_OUTDIR = OUTPUT / 'eft1_fermion_first_oneloop'
LOOP_FORMAT = 't3-mass-eigen-fermion-first-eft1-oneloop-v1'
LOOP_STATUS = 'FermionFirstOneLoopRawSectorsExtractedNotRenormalized'


def _loop_fail(message: str) -> None:
    raise ValueError('T3 F-first EFT1 one-loop fail-closed: ' + message)


def _loop_stem(model: str, which: str) -> str:
    if model not in MIXED_MODELS or which not in ('initial', 'final'):
        _loop_fail(f'Unsupported model/endpoint {model} {which}')
    return model.replace('+', 'p').replace('-', 'm') + '_' + which + '_eft1_fermion_first_oneloop'


def _certify_prior_tree(model: str, which: str, tree_dir: Path) -> Path:
    stem = _stem(model, which)
    source = tree_dir / (stem + '.json')
    if not source.is_file():
        _loop_fail(f'{model}: run the successful tree EFT1 probe first: {source}')
    validate_tree_report(_read_json(source), model, tree_dir, stem)
    return source


def validate_one_loop_report(report: Mapping[str, Any], model: str,
                             outdir: Path, stem: str) -> dict[str, Path]:
    if not isinstance(report, Mapping):
        _loop_fail(f'{model}: one-loop report is not a JSON object')
    required = {
        'format': LOOP_FORMAT, 'status': LOOP_STATUS, 'model': model,
        'matching_approach': 'FermionFirstTreeAndOneLoopScalarsRemainLight',
        'matching_EFT_order': 5, 'matching_loop_order': 1,
        'mass_basis_ordinary_check_passed': True,
        'fermion_heavy_mass_basis_detailed_check_passed': True,
        'source_quartic_count': 17, 'source_yukawa_count': 2,
        'scalar_light_fields': ['NewScalarX', 'NewScalarY'],
        'integrated_heavy_fields': ['NewFermion'],
        'tree_matching_completed': True, 'fermion_field_absent': True,
        'x_scalar_present': True, 'y_scalar_present': True,
        'llss_contains_x': True, 'llss_contains_y': True,
        'one_loop_matching_completed': True,
        'loop_difference_hbar_present': True,
        'loop_difference_fermion_absent': True,
        'raw_hard_llhh_no_fermion_field': True,
        'raw_hard_llhh_scheme_renormalized': False,
        'raw_hard_llhh_pole_rge_certified': False,
        'eft1_rge_performed': False,
        'scalar_threshold_matching_performed': False,
        'one_loop_hard_fermion_matching_performed': False,
        'physical_C5_computed': False,
        'sequential_EFT1_completed': False,
        'physical_matching_performed': False,
        'matchete_rgbeta_quartic_normalization_certified': False,
    }
    for key, expected in required.items():
        observed = report.get(key)
        if observed != expected or type(observed) is not type(expected):
            _loop_fail(f'{model}: invalid result certificate {key}: {observed!r}')
    for key in ('llss_term_count', 'loop_difference_term_count',
                'raw_hard_llhh_candidate_term_count'):
        value = report.get(key)
        if not isinstance(value, int) or isinstance(value, bool):
            _loop_fail(f'{model}: invalid {key}')
        if value < (0 if key.startswith('raw_hard') else 1):
            _loop_fail(f'{model}: invalid term inventory {key}={value}')
    suffixes = {
        'matched_eft_file': '_eft1_tree.inputform.txt',
        'llss_inputform_file': '_llss_tree.inputform.txt',
        'one_loop_matched_eft_file': '_eft1_tree_plus_loop.inputform.txt',
        'one_loop_difference_file': '_eft1_one_loop_correction.inputform.txt',
        'raw_hard_llhh_file': '_raw_hard_llhh_sector.inputform.txt',
    }
    result: dict[str, Path] = {}
    for key, suffix in suffixes.items():
        expected = stem + suffix
        if report.get(key) != expected:
            _loop_fail(f'{model}: unexpected artifact name {key}')
        path = outdir / expected
        if not path.is_file() or path.stat().st_size == 0:
            _loop_fail(f'{model}: missing or empty artifact: {path}')
        result[key] = path
    tree_text = result['llss_inputform_file'].read_text(encoding='utf-8')
    if not all(t in tree_text for t in ('GammaCC', 'Field[NewScalarX', 'Field[NewScalarY')):
        _loop_fail(f'{model}: tree LLSS structure not found')
    difference = result['one_loop_difference_file'].read_text(encoding='utf-8')
    if 'hbar' not in difference or 'Field[NewFermion' in difference or not difference.strip():
        _loop_fail(f'{model}: one-loop difference missing hbar or includes F')
    hard = result['raw_hard_llhh_file'].read_text(encoding='utf-8').strip()
    if 'Field[NewFermion' in hard or 'Field[NewScalarX' in hard or 'Field[NewScalarY' in hard:
        _loop_fail(f'{model}: raw hard sector includes integrated F or unintegrated scalars')
    if report['raw_hard_llhh_candidate_term_count'] == 0:
        if hard != '0':
            _loop_fail(f'{model}: hard sector claimed empty but text nonzero')
    elif not ('GammaCC' in hard and 'Field[H,' in hard and 'hbar' in hard):
        _loop_fail(f'{model}: hard-sector candidate lacks expected operator signatures')
    return result


def run_one_loop(model: str, *, which: str = 'final', folder: Path = INPUT,
              certificate_dir: Path = OUTPUT, tree_dir: Path = OUTDIR,
              outdir: Path = LOOP_OUTDIR, wolframscript: str = 'wolframscript',
              timeout_sec: int = 7200) -> dict[str, Any]:
    if timeout_sec <= 0:
        _loop_fail('timeout_sec must be positive')
    prepared = prepare_model(model, which=which, folder=folder, outdir=certificate_dir)
    prior_mass = _prior_certificate(model, which, certificate_dir,
                                   prepared['payload']['unitary_U'])
    prior_tree = _certify_prior_tree(model, which, tree_dir)
    if not WOLFRAM.is_file() or not WOLFRAM.with_name('MassBasis.wl').is_file() or not MATCHING_SOURCE.is_file():
        _loop_fail(f'Missing Wolfram source {WOLFRAM} or {MATCHING_SOURCE}')
    if not shutil.which(wolframscript) and not Path(wolframscript).is_file():
        _loop_fail('wolframscript not found')
    outdir.mkdir(parents=True, exist_ok=True)
    stem = _loop_stem(model, which)
    target = outdir / (stem + '.json')
    progress = outdir / (stem + '.progress.json')
    log = outdir / (stem + '.log')
    for suffix in ('.json', '.progress.json', '_eft1_tree.inputform.txt',
                   '_llss_tree.inputform.txt', '_eft1_tree_plus_loop.inputform.txt',
                   '_eft1_one_loop_correction.inputform.txt',
                   '_raw_hard_llhh_sector.inputform.txt'):
        path = outdir / (stem + suffix)
        if path.exists():
            path.unlink()
    command = native_threshold_command(ROOT, model, 'fermion',
        [prepared['parameters'], target], executable=wolframscript, loop_order=1, driver=WOLFRAM)
    env = dict(os.environ)
    env.pop('T3_EXPERIMENTAL_GENERAL_QUARTICS', None)
    try:
        completed = subprocess.run(command, cwd=ROOT, env=env, text=True,
                                   capture_output=True, timeout=timeout_sec,
                                   check=False)
    except subprocess.TimeoutExpired:
        _loop_fail(f'{model}: Matchete timed out after {timeout_sec}s; see {progress}')
    log.write_text('command: ' + ' '.join(command) + '\nexit: '
                   + str(completed.returncode) + '\nstdout:\n' + completed.stdout
                   + '\nstderr:\n' + completed.stderr, encoding='utf-8')
    last = 'unknown'
    if progress.is_file():
        try:
            last = _read_json(progress).get('last_stage', 'unknown')
        except (ValueError, OSError, json.JSONDecodeError):
            last = 'invalid-progress-json'
    tail = (completed.stdout + '\n' + completed.stderr)[-4500:]
    if not target.is_file():
        _loop_fail(f'{model}: no one-loop JSON (exit={completed.returncode}, last={last}); '
             f'see {log}\n{tail}')
    report = _read_json(target)
    if completed.returncode != 0:
        _loop_fail(f'{model}: one-loop Matchete incomplete (exit={completed.returncode}, '
             f'last={last}, status={report.get("status")}); see {log}\n{tail}')
    exports = validate_one_loop_report(report, model, outdir, stem)
    return {
        'model': model, 'status': LOOP_STATUS,
        'heavy_mass_basis_certificate': str(prior_mass.relative_to(ROOT)),
        'fermion_first_tree_certificate': str(prior_tree.relative_to(ROOT)),
        'wolfram_source_sha256': matching_source_digest(WOLFRAM),
        'mass_basis_source_sha256': sha256(WOLFRAM.with_name('MassBasis.wl').read_bytes()).hexdigest(),
        'production_matching_source_sha256': matching_source_digest(MATCHING_SOURCE),
        'llss_tree_terms': report['llss_term_count'],
        'loop_difference_terms': report['loop_difference_term_count'],
        'raw_hard_llhh_candidate_terms': report['raw_hard_llhh_candidate_term_count'],
        'exports': {k: str(v.relative_to(ROOT)) for k, v in exports.items()},
        'raw_hard_llhh_scheme_renormalized': False,
        'physical_C5_computed': False, 'sequential_EFT1_completed': False,
    }


def one_loop_main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--model', choices=MIXED_MODELS)
    group.add_argument('--all', action='store_true')
    parser.add_argument('--which', choices=('initial', 'final'), default='final')
    parser.add_argument('--input-dir', type=Path, default=INPUT)
    parser.add_argument('--certificate-dir', type=Path, default=OUTPUT)
    parser.add_argument('--tree-dir', type=Path, default=OUTDIR)
    parser.add_argument('--output-dir', type=Path, default=LOOP_OUTDIR)
    parser.add_argument('--wolframscript', default='wolframscript')
    parser.add_argument('--timeout-sec', type=int, default=7200)
    args = parser.parse_args()
    selected = MIXED_MODELS if args.all else [args.model]
    results = []
    for model in selected:
        result = run_one_loop(model, which=args.which, folder=args.input_dir,
                           certificate_dir=args.certificate_dir,
                           tree_dir=args.tree_dir, outdir=args.output_dir,
                           wolframscript=args.wolframscript, timeout_sec=args.timeout_sec)
        results.append(result)
        print(f'{model}: F-first tree LLSS terms={result["llss_tree_terms"]}; '
              f'one-loop correction terms={result["loop_difference_terms"]}; '
              f'raw LLHH candidates={result["raw_hard_llhh_candidate_terms"]}; '
              'UNRENORMALIZED / not final C5', flush=True)
    summary = {
        'format': LOOP_FORMAT, 'status': 'FermionFirstOneLoopSectorsExtracted',
        'models': results, 'physical_C5_computed': False,
        'sequential_EFT1_completed': False,
    }
    dest = args.output_dir / ('summary_' + args.which + '.json')
    dest.write_text(json.dumps(summary, indent=2) + '\n', encoding='utf-8')
    print('Summary:', dest)





# RunT3GeneralMixedWilsonTensor independent reference
runt3generalmixedwilsontensor__doc = 'B_-1/C_-1 exact Matchete-CG numerical F-threshold Wilson boundaries.\n\nWorks with synchronized mu_F inputs; obtains missing native CG arrays by\ninstrumenting a temporary copy of the *current local* Matchete matching .wl.\nThe original .wl and all existing 14-model results remain unchanged.\n\nExample PowerShell:\n python -X utf8 -m validation.matching.fermion.MixedFermionThreshold --all --source-only\n python -X utf8 -m validation.matching.fermion.MixedFermionThreshold --all\n python -X utf8 -m validation.matching.fermion.MixedFermionThreshold --all --reuse-cg\n'

from common.MatchingSource import matching_source, matching_source_digest

import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import time
from typing import Mapping

import numpy as np

from validation.rge.mixed_wilson_tensors import FORMAT as runt3generalmixedwilsontensor__FORMAT
from validation.rge.mixed_wilson_tensors import MIXED
from validation.rge.mixed_wilson_tensors import build_mixed_source_terms
from validation.rge.mixed_wilson_tensors import project_mixed_terms
from validation.rge.mixed_wilson_tensors import read_json
from validation.rge.mixed_wilson_tensors import save_json
from validation.rge.mixed_wilson_tensors import sha
from validation.rge.wilson.RunT3GeneralWilsonBoundary import _running_basis

runt3generalmixedwilsontensor__ROOT = Path(__file__).resolve().parents[3]
SYNC = Path('output/general_observable/mixed_f_synchronised_v1')
PRIOR = Path('output/general_observable/ordered_wilson_tensor_v2')
runt3generalmixedwilsontensor__OUTPUT = Path('output/general_observable/ordered_wilson_tensor_v3')
WOLFRAM_SOURCE = Path('Lagrangian/matching/Thresholds.wl')
EXPECTED = {"B_-1":20, "C_-1":24}
CG_FORMAT = 't3-mixed-matchete-native-cg-registry-v1'
CG_STAGE_ANCHOR = ' T3MECheckpoint["fermion-first-LLSS-sector-extracted"];'

# Inserted into a fresh temporary copy of the user's local Wolfram program
# immediately after it has matched F and selected the LLSS terms, while
# Matchete still retains the exact CG definitions (including eps[SU2L]).
CG_INSERTION = r'''
 (* Added by RunT3GeneralMixedWilsonTensor to an EPHEMERAL script only.
    Same extraction algorithm as the project's RunMatching.wl. *)
 $T3MEWilsonCGNames = DeleteDuplicates @ Cases[
   HoldComplete @@ llssTerms,
   CG[name_, ___] :> (name /. Bar[z_] :> z), Infinity];
 $T3MEWilsonCGData = DeleteCases[Map[
   Function[name, Module[{reps,tensor},
     reps = Quiet@Check[Matchete`PackageScope`$CGproperties[name, Indices], $Failed];
     tensor = Quiet@Check[Matchete`CGManipulations`PackagePrivate`$CGtensors[name], $Failed];
     If[reps === $Failed || tensor === $Failed || MissingQ[reps] || MissingQ[tensor],
       Nothing,
       <|"Name" -> ToString[Unevaluated[name], InputForm],
         "RepsInputForm" -> ToString[InputForm[reps]],
         "TensorInputForm" -> ToString[InputForm[tensor]]|>]
   ]], $T3MEWilsonCGNames], Nothing];
 If[Length[$T3MEWilsonCGNames] < 1 ||
    Length[$T3MEWilsonCGNames] =!= Length[$T3MEWilsonCGData],
    T3MEFail["MixedWilsonCGRegistryIncomplete",
       ToString[$T3MEWilsonCGNames, InputForm]]];
 $T3MEWilsonCGPath = FileNameJoin[{DirectoryName[outPath],
      FileBaseName[outPath] <> "_llss_cg_registry.json"}];
 If[Quiet@Check[Export[$T3MEWilsonCGPath,
      <|"format" -> "t3-mixed-matchete-native-cg-registry-v1",
        "model" -> modelName,
        "source" -> "Native CG tensors in same F-only Matchete matching run",
        "CGRegistry" -> $T3MEWilsonCGData|>, "RawJSON"], $Failed] === $Failed,
    T3MEFail["MixedWilsonCGRegistryExportFailed"]];
 T3MECheckpoint["fermion-first-LLSS-native-CG-registry-exported"];
'''


def tag(model: str) -> str:
    return model.replace('-', 'm').replace('+', 'p')


def absolute(p: Path | str) -> Path:
    q = Path(p)
    return q.resolve() if q.is_absolute() else (runt3generalmixedwilsontensor__ROOT / q).resolve()


def validate_sync(model: str, sync: Path) -> tuple[dict, Path, Path, Path, dict, dict]:
    s_path = sync / tag(model) / 'status.json'
    status = read_json(s_path)
    if (status.get('format') != 't3-mixed-F-boundary-synchronised-to-running-v1' or
        status.get('status') != 'CurrentRunningMassBasisFThresholdTreeLLSSExported' or
        status.get('model') != model or
        status.get('source_operator_matching_at_running_mu_F') is not True or
        status.get('historical_mu_S_basis_reused') is not False or
        status.get('llss_term_count') != EXPECTED[model]):
        raise ValueError(f'{model}: source is not the verified synchronized F-threshold export')
    llss = absolute(status['matched_llss_file'])
    mass = absolute(status['mass_basis_file'])
    running = absolute(status['running_file'])
    for p in (llss, mass, running):
        if not p.is_file():
            raise FileNotFoundError(f'Missing local synchronized source: {p}')
    basis = read_json(mass)
    provenance = basis.get('running_boundary_provenance', {})
    if (basis.get('model') != model or
        provenance.get('running_sha256') != sha(running) or
        float(provenance.get('boundary_scale_gev', -1)) != float(status['mu_F_gev'])):
        raise ValueError(f'{model}: rotated mass basis is stale relative to numerical mu_F state')
    running_data = read_json(running)
    return status, llss, mass, running, basis, running_data


def instrument_source(wl_source: str) -> str:
    if wl_source.count(CG_STAGE_ANCHOR) != 1:
        raise ValueError('Local Wolfram exporter changed; missing/duplicate injection anchor')
    if 'T3MEPerform[]' not in wl_source or 'llssTerms=Select' not in wl_source:
        raise ValueError('Unexpected Matchete source structure; refusing instrumentation')
    return wl_source.replace(CG_STAGE_ANCHOR, CG_INSERTION + CG_STAGE_ANCHOR, 1)


def new_wolfram_output(workdir: Path) -> tuple[Path, Path, Path]:
    target = workdir / 'mixed_native_tree.json'
    return (target, workdir / 'mixed_native_tree_llss_tree.inputform.txt',
            workdir / 'mixed_native_tree_llss_cg_registry.json')


def verify_native_parameters(model: str, status: Mapping) -> Path:
    """Fail if the Matchete input U differs from the synchronized mu_F U."""
    param = absolute(status['native_parameters_file'])
    mass_path = absolute(status['mass_basis_file'])
    if not param.is_file() or not mass_path.is_file():
        raise FileNotFoundError(f'{model}: missing synchronized native Matchete parameters or basis')
    obj = read_json(param)
    mass = read_json(mass_path)
    if obj.get('model') != model or obj.get('endpoint') != 'final':
        raise ValueError(f'{model}: native parameter model/endpoint mismatch')
    a = obj.get('unitary_U')
    b = mass['basis']['unitary_flavour_rotation_U']
    if not isinstance(a,dict) or not isinstance(b,dict):
        raise ValueError('Uncertified native mass-basis U')
    au = np.asarray(a['real'],float)+1j*np.asarray(a['imag'],float)
    bu = np.asarray(b['real'],float)+1j*np.asarray(b['imag'],float)
    if au.shape != (2,2) or bu.shape != (2,2) or not np.allclose(au,bu,atol=1e-12,rtol=1e-12):
        raise ValueError(f'{model}: native Matchete U is not current running-mass U')
    return param


def run_native_registry(model: str, status: Mapping, workdir: Path, *,
                        source: Path, executable: str, timeout: int) -> tuple[Path,Path]:
    param = verify_native_parameters(model, status)
    if not source.is_file():
        raise FileNotFoundError(f'Current local Wolfram source absent: {source}')
    content = instrument_source(matching_source(source))
    target, llss, registry = new_wolfram_output(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    if not shutil.which(executable) and not Path(executable).is_file():
        raise FileNotFoundError(f'Cannot execute {executable}; this export requires local Wolfram/Matchete')
    # The temporary file must live BESIDE the original WL program because
    # that program resolves its model/RunMatching.wl dependencies from $InputFileName.
    fd, temp_name = tempfile.mkstemp(prefix='__t3_mixed_wilson_cg_', suffix='.wl', dir=str(source.parent))
    try:
        import os
        with os.fdopen(fd,'w',encoding='utf-8') as f:
            f.write(content)
        cmd = [executable, '-file', temp_name, "fermion-tree", str(param), str(target)]
        proc = subprocess.run(cmd, cwd=str(runt3generalmixedwilsontensor__ROOT), capture_output=True, text=True,
                              encoding='utf-8', errors='replace', timeout=timeout, check=False)
        (workdir/'mixed_matchete_cg_export.log').write_text(
            'returncode: '+str(proc.returncode)+'\nstdout:\n'+proc.stdout+'\nstderr:\n'+proc.stderr,
            encoding='utf-8')
    finally:
        Path(temp_name).unlink(missing_ok=True)
    if proc.returncode != 0 or not target.is_file():
        raise RuntimeError(f'{model}: instrumented Matchete matching failed, exit={proc.returncode}; '
                           f'see {workdir / "mixed_matchete_cg_export.log"}')
    result = read_json(target)
    if (result.get('status') != 'FermionFirstTreeLLSSExtractedNotSequentialEFT1' or
        result.get('model') != model or
        result.get('tree_matching_completed') is not True or
        result.get('llss_term_count') != EXPECTED[model] or
        not llss.is_file() or not registry.is_file()):
        raise ValueError(f'{model}: native tree/CG registry output incomplete')
    registry_data = read_json(registry)
    if registry_data.get('format') != CG_FORMAT or registry_data.get('model') != model:
        raise ValueError(f'{model}: bad CG registry schema')
    save_json(workdir / 'mixed_source_cg_certificate.json', {
        'model': model,
        'native_parameters_sha256': sha(param),
        'native_wolfram_source_sha256': matching_source_digest(source),
        'mass_basis_wolfram_source_sha256': sha(source.with_name('MassBasis.wl')),
        'new_llss_sha256': sha(llss),
        'new_native_cg_sha256': sha(registry),
        'matching_report_sha256': sha(target),
    })
    return llss, registry


def reuse_native_registry(model: str, status: Mapping, workdir: Path, source: Path) -> tuple[Path,Path]:
    target, llss, registry = new_wolfram_output(workdir)
    cert = read_json(workdir/'mixed_source_cg_certificate.json')
    params = verify_native_parameters(model,status)
    expected = {'model':model, 'native_parameters_sha256':sha(params),
                'native_wolfram_source_sha256':matching_source_digest(source),
                'mass_basis_wolfram_source_sha256':sha(source.with_name('MassBasis.wl')),
                'new_llss_sha256':sha(llss), 'new_native_cg_sha256':sha(registry),
                'matching_report_sha256':sha(target)}
    if cert != expected:
        raise ValueError(f'{model}: cached Matchete CG registry provenance does not match local sources')
    data = read_json(target)
    if data.get('status') != 'FermionFirstTreeLLSSExtractedNotSequentialEFT1':
        raise ValueError('Cached Matchete matching not successful')
    return llss, registry


def _coefficient_sources(model: str, status: dict, basis: dict, running: Path,
                         llss: Path) -> tuple[list[dict],dict]:
    run, masses, yukawas, diagnostics = _running_basis(model, running, {'y1','y2'})
    if float(run['scales_gev']['F']) != float(status['mu_F_gev']):
        raise ValueError(f'{model}: running mu_F disagrees with matched basis')
    operators = build_mixed_source_terms(
        model, llss.read_text(encoding='utf-8-sig'), basis, masses,
        yukawas, expected_count=EXPECTED[model])
    info = {'mu_F_gev': float(status['mu_F_gev']),
            'heavy_fermion_masses_gev': np.asarray(masses,float).tolist(),
            'heavy_flavour_basis_diagnostics': diagnostics,
            'llss_sha256': sha(llss), 'running_sha256':sha(running)}
    return operators, info


def carry_previous_14(prior: Path, output: Path, selected: set[str]) -> list[dict]:
    if not prior.is_file():
        raise FileNotFoundError(f'Previous 14-model summary missing: {prior}')
    report = read_json(prior)
    rows = report.get('results')
    if (report.get('ordered_real_tensor_count') != 14 or
        report.get('blocked_count') != 0 or not isinstance(rows,list)):
        raise ValueError('Prior output is not the verified 14/16 ordered tensor batch')
    copied=[]
    for entry in rows:
        model = entry['model']
        if model in MIXED or model in selected:
            continue
        if entry.get('status') != 'OrderedNumericalRealComponentTensorFromMatchete':
            raise ValueError('Prior ordinary-model tensor record not successful')
        source=prior.parent / tag(model) / 'ordered_tensor.json'
        payload=read_json(source)
        if payload.get('status') != entry['status'] or payload.get('model') != model:
            raise ValueError('Previous 14-model tensor/source mismatch')
        target=output/tag(model)/'ordered_tensor.json'
        target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(source,target)
        copied.append({**entry, 'tensor_file':str(target), 'carried_previous_batch':True,
                       'tensor_sha256':sha(target)})
    if len(copied)!=14:
        raise ValueError(f'Expected 14 previous tensors, found {len(copied)}')
    return copied


def runt3generalmixedwilsontensor__main(argv: list[str] | None = None) -> int:
    ap=argparse.ArgumentParser(description=runt3generalmixedwilsontensor__doc)
    selection=ap.add_mutually_exclusive_group(required=True)
    selection.add_argument('--all',action='store_true')
    selection.add_argument('--model',choices=MIXED)
    ap.add_argument('--source-only',action='store_true',help='Numerical Yukawa factorization only; no CG certification')
    ap.add_argument('--reuse-cg',action='store_true',help='Reuse registry from this runner only if all SHA checks pass')
    ap.add_argument('--synchronised-root',type=Path,default=SYNC)
    ap.add_argument('--prior-ordered-root',type=Path,default=PRIOR)
    ap.add_argument('--output-root',type=Path,default=runt3generalmixedwilsontensor__OUTPUT)
    ap.add_argument('--wolfram-source',type=Path,default=WOLFRAM_SOURCE)
    ap.add_argument('--wolframscript',default='wolframscript')
    ap.add_argument('--timeout-sec',type=int,default=3600)
    args=ap.parse_args(argv)
    if args.source_only and args.reuse_cg:
        ap.error('--source-only and --reuse-cg are mutually exclusive')
    if args.timeout_sec < 1:
        ap.error('--timeout-sec must be positive')
    selected=MIXED if args.all else (args.model,)
    out=absolute(args.output_root)
    sync=absolute(args.synchronised_root)
    wolfram_source=absolute(args.wolfram_source)
    rows=[]
    if args.all and not args.source_only:
        try:
            rows=carry_previous_14(absolute(args.prior_ordered_root)/'summary.json',out,set(selected))
        except Exception as err:
            ap.error(f'Cannot safely carry existing 14 tensors: {err}')
    for model in selected:
        dest=out/tag(model)
        try:
            status, old_llss, mass, running, basis, _ = validate_sync(model,sync)
            if args.source_only:
                llss, registry = old_llss, None
            elif args.reuse_cg:
                llss, registry=reuse_native_registry(model,status,dest,wolfram_source)
            else:
                llss, registry=run_native_registry(model,status,dest,source=wolfram_source,
                                                 executable=args.wolframscript,timeout=args.timeout_sec)
            terms,info=_coefficient_sources(model,status,basis,running,llss)
            source_payload={'format':'t3-mixed-factorised-LLSS-source-v1','model':model,
                 'status':'NumericalOrderedSourceFlavourNoCG' if registry is None else 'NumericalOrderedSourceFlavourCGExported',
                 'source_status_sha256':sha(sync/tag(model)/'status.json'),
                 'source_mass_basis_sha256':sha(mass), **info,
                 'operator_terms':terms,
                 'canonical_C_ijab_normalization_certified':False,
                 'eft1_wilson_rge_computed':False}
            save_json(dest/'source_flavour.json',source_payload)
            if registry is None:
                row={'model':model,'status':'MixedOrderedFlavourSourcesOnly_CGNotExported',
                     'tree_operator_count_PL':sum(t['chirality']=='PL' for t in terms),
                     'raw_llss_term_count':len(terms), 'real_component_count':None,
                     'flavour_file':str(dest/'source_flavour.json')}
            else:
                cg_data=read_json(registry)
                operators=project_mixed_terms(model,terms,cg_data)
                payload={'format':runt3generalmixedwilsontensor__FORMAT,'model':model,
                         'status':'OrderedNumericalRealComponentTensorFromMatchete',
                         'source_synced_matchete_llss_sha256':sha(old_llss),
                         'source_native_fresh_llss_sha256':sha(llss),
                         'source_native_cg_sha256':sha(registry),
                         'source_status_sha256':sha(sync/tag(model)/'status.json'),
                         'source_mass_basis_sha256':sha(mass),
                         'mu_F_gev':info['mu_F_gev'],
                         'scalar_basis_explicit':True,
                         'matchete_cg_contractions_retained':True,
                         'external_three_family_flavour_order_not_symmetrized':True,
                         'tree_operator_count_PL':len(operators),
                         'total_ordered_real_component_count':sum(x['component_count'] for x in operators),
                         'operators':operators,
                         'canonical_C_ijab_normalization_certified':False,
                         'physical_matchete_rgbeta_coupling_dictionary_certified':False,
                         'full_eft1_wilson_anomalous_dimension_implemented':False,
                         'eft1_wilson_rge_computed':False,
                         'scalar_threshold_c5_computed':False}
                save_json(dest/'ordered_tensor.json',payload)
                row={'model':model, 'status':payload['status'],
                     'tree_operator_count_PL':len(operators),
                     'real_component_count':payload['total_ordered_real_component_count'],
                     'tensor_file':str(dest/'ordered_tensor.json'),
                     'source':str(dest/'source_flavour.json')}
        except Exception as exc:
            row={'model':model,'status':'Blocked','error':f'{type(exc).__name__}: {exc}'}
            save_json(dest/'error.json',row)
        rows.append(row)
        print(f"{model}: {row['status']}" + ('; '+row['error'] if 'error' in row else ''),flush=True)
        summary={'format':'t3-ordered-source-flavour-and-real-scalar-tensor-v1','results':rows,
                 'ordered_real_tensor_count':sum(x.get('status')=='OrderedNumericalRealComponentTensorFromMatchete' for x in rows),
                 'synchronized_mixed_source_pending_count':sum(x.get('status')=='MixedOrderedFlavourSourcesOnly_CGNotExported' for x in rows),
                 'blocked_count':sum(x.get('status')=='Blocked' for x in rows),
                 'physical_sequential_matching_certified':False,
                 'full_eft1_wilson_rge_implemented':False}
        save_json(out/'summary.json',summary)
    print(f"Ordered real tensors: {summary['ordered_real_tensor_count']}; "
          f"pending mixed CG: {summary['synchronized_mixed_source_pending_count']}; "
          f"blocked: {summary['blocked_count']}; EFT1 running NOT CERTIFIED")
    return 1 if summary['blocked_count'] else 0



def _v59_entry_RunT3GeneralMixedWilsonTensor():
    raise SystemExit(runt3generalmixedwilsontensor__main())


if __name__ == "__main__":
    if len(sys.argv)>1 and sys.argv[1]=="--one-loop":
        sys.argv.pop(1)
        one_loop_main()
    else:
        main()

