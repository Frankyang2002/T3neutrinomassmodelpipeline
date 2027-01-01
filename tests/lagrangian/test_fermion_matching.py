"""Fermion matching regression checks."""
from __future__ import annotations

# General t3 fermion first eft1 tree

"""Offline contract tests; these do not claim live Matchete EFT1 success."""
from common.MatchingSource import matching_source, matching_source_digest
import json
from pathlib import Path
from types import SimpleNamespace
import pytest

from validation.matching.fermion import MixedFermionThreshold as task


def certified(model='B_-1', stem='B_m1_final_eft1_fermion_first_tree'):
    return dict(
        format=task.FORMAT, status=task.STATUS, model=model,
        matching_approach='FermionFirstTreeOnlyScalarsRemainLight',
        matching_EFT_order=5, matching_loop_order=0,
        mass_basis_ordinary_check_passed=True,
        fermion_heavy_mass_basis_detailed_check_passed=True,
        source_quartic_count=17, source_yukawa_count=2,
        scalar_light_fields=['NewScalarX','NewScalarY'],
        integrated_heavy_fields=['NewFermion'], tree_matching_completed=True,
        fermion_field_absent=True, x_scalar_present=True,
        y_scalar_present=True, llss_contains_x=True,llss_contains_y=True,
        llss_term_count=4, eft1_rge_performed=False,
        scalar_threshold_matching_performed=False,
        one_loop_hard_fermion_matching_performed=False,
        physical_C5_computed=False, sequential_EFT1_completed=False,
        physical_matching_performed=False,
        matchete_rgbeta_quartic_normalization_certified=False,
        matched_eft_file=stem+'_eft1_tree.inputform.txt',
        transition_representation='EOMEFT',
        transition_eom_eft1_file=stem+'_eft1_transition_eom.inputform.txt',
        llss_inputform_file=stem+'_llss_tree.inputform.txt',
    )


def write_artifacts(directory, stem):
    (directory/(stem+'_eft1_tree.inputform.txt')).write_text('Field[NewScalarX] + Field[NewScalarY]')
    (directory/(stem+'_llss_tree.inputform.txt')).write_text('GammaCC Field[NewScalarX] Field[NewScalarY]')
    (directory/(stem+'_eft1_transition_eom.inputform.txt')).write_text('GammaCC Field[NewScalarX] Field[NewScalarY]')


@pytest.mark.parametrize('model',['B_-1','C_-1'])
def test_stem(model):
    assert task._stem(model,'final')==model.replace('-','m')+'_final_eft1_fermion_first_tree'

@pytest.mark.parametrize('model,endpoint',[('B_+1','final'),('B_-1','banana')])
def test_reject_unsupported(model,endpoint):
    with pytest.raises(ValueError,match='Unsupported'):
        task._stem(model,endpoint)


def test_certificate_and_exports(tmp_path):
    stem='B_m1_final_eft1_fermion_first_tree'
    write_artifacts(tmp_path,stem)
    a,b=task.validate_tree_report(certified(), 'B_-1',tmp_path,stem)
    assert a.name.endswith('_eft1_tree.inputform.txt')
    assert b.name.endswith('_llss_tree.inputform.txt')


@pytest.mark.parametrize('field,wrong',[
    ('status','OneLoopDirectSymbolicWeinbergProbePassedNumericalC5Pending'),
    ('format','wrong'),('model','C_-1'),('matching_EFT_order',6),
    ('matching_loop_order',1),('mass_basis_ordinary_check_passed',False),
    ('fermion_heavy_mass_basis_detailed_check_passed',False),
    ('source_quartic_count',16),('scalar_light_fields',['NewScalarX']),
    ('integrated_heavy_fields',['NewScalarX','NewScalarY','NewFermion']),
    ('tree_matching_completed',False),('fermion_field_absent',False),
    ('x_scalar_present',False),('y_scalar_present',False),
    ('llss_contains_x',False),('llss_contains_y',False),
    ('llss_term_count',0),('eft1_rge_performed',True),
    ('scalar_threshold_matching_performed',True),
    ('one_loop_hard_fermion_matching_performed',True),
    ('physical_C5_computed',True),('sequential_EFT1_completed',True),
    ('physical_matching_performed',True),
    ('matchete_rgbeta_quartic_normalization_certified',True),
])
def test_reject_invalid_result(tmp_path,field,wrong):
    stem='B_m1_final_eft1_fermion_first_tree'
    write_artifacts(tmp_path,stem)
    report=certified()
    report[field]=wrong
    with pytest.raises(ValueError):
        task.validate_tree_report(report,'B_-1',tmp_path,stem)


def test_reject_invalid_artifact(tmp_path):
    stem='B_m1_final_eft1_fermion_first_tree'
    report=certified()
    with pytest.raises(ValueError,match='missing or empty'):
        task.validate_tree_report(report,'B_-1',tmp_path,stem)
    write_artifacts(tmp_path,stem)
    (tmp_path/(stem+'_llss_tree.inputform.txt')).write_text('No scalars')
    with pytest.raises(ValueError,match='lacks certified'):
        task.validate_tree_report(report,'B_-1',tmp_path,stem)
    (tmp_path/(stem+'_llss_tree.inputform.txt')).write_text('GammaCC Field[NewScalarX] Field[NewScalarY] Field[NewFermion]')
    with pytest.raises(ValueError,match='integrated fermion'):
        task.validate_tree_report(report,'B_-1',tmp_path,stem)


def test_wolfram_source_f_first_and_native_invariants():
    s=matching_source(Path(__file__).resolve().parents[2]/'Lagrangian/matching/Thresholds.wl')
    s=s.split('(* BEGIN_T3ME_MASS_BODY *)',1)[1].split('(* END_T3ME_MASS_BODY *)',1)[0]
    s += (Path(__file__).resolve().parents[2]/'Lagrangian/matching/MassBasis.wl').read_text()
    s += matching_source(Path(__file__).resolve().parents[2]/'Lagrangian/matching/Thresholds.wl').split('(* BEGIN_T3ME_COMMON_HEAD *)',1)[0]
    assert 'Mass->{Light,MSX}' in s and 'Mass->{Light,MSY}' in s
    assert 'If[fermionFirst,' in s
    assert 'fermionFirst = MemberQ[{"fermion-tree","fermion-loop"}, matchingMode];' in s
    assert 'RunT3Matching[lag,5,0]' in s
    assert 'matchingResult["EOMEFT"]' in s
    assert 'transition_eom_eft1_file' in s
    assert 'If[matchingMode === "fermion-tree",' in s
    # The tree mode returns before the loop matching call.
    assert s.index('Return[\n <|\n   "format"->"t3-mass-eigen-fermion-first-eft1-tree-v1"') < s.index('RunT3Matching[lag,5,1]')
    assert 'T3MECheckpoint["fermion-first-LLSS-sector-extracted"]' in s
    for f in ('T3MEBuildNativeTopology','T3MEBuildNativeH2Portals',
              'T3MEBuildNativeS2ScalarQuartics','T3MEBuildNativeYukawa1',
              'T3MEBuildNativeYukawa2','T3MEBuildNativeExtraQuartics'):
        assert f in s
    assert '"sequential_EFT1_completed"->False' in s


def test_missing_valid_prior_certificate_fail_closed(monkeypatch,tmp_path):
    monkeypatch.setattr(task,'prepare_model',lambda *a,**k:{'payload':{'unitary_U':{}},'parameters':tmp_path/'parameters.json'})
    monkeypatch.setattr(task,'_prior_certificate',lambda *a,**k: (_ for _ in ()).throw(ValueError('prior check absent')))
    with pytest.raises(ValueError,match='prior check absent'):
        task.run_model('B_-1',outdir=tmp_path/'result')


def test_python_runner_mock_subprocess(tmp_path,monkeypatch):
    root=tmp_path/'project'
    (root/'Lagrangian'/'matching').mkdir(parents=True)
    (root/'output').mkdir()
    wl=root/'Lagrangian/matching/Thresholds.wl';wl.write_text('WL contents')
    wl.with_name('MassBasis.wl').write_text('shared mass basis')
    matching=root/'Lagrangian/matching/RunMatching.wl';matching.write_text('Match[]')
    parms=root/'output/parameters.json';parms.write_text('{}')
    prior=root/'output/prior.json';prior.write_text('CERTIFIED')
    monkeypatch.setattr(task,'ROOT',root)
    monkeypatch.setattr(task,'WOLFRAM',wl)
    monkeypatch.setattr(task,'MATCHING_SOURCE',matching)
    monkeypatch.setattr(task,'prepare_model',lambda *a,**k:{'payload':{'unitary_U':{}},'parameters':parms})
    monkeypatch.setattr(task,'_prior_certificate',lambda *a,**k:prior)
    monkeypatch.setattr(task.shutil,'which',lambda _: 'wolframscript')
    def pretend(command,**kwargs):
        assert 'T3_EXPERIMENTAL_GENERAL_QUARTICS' not in kwargs['env']
        assert command[3] == 'fermion-tree'
        target=Path(command[-1]);target.write_text(json.dumps(certified(stem=target.stem)))
        write_artifacts(target.parent,target.stem)
        return SimpleNamespace(returncode=0,stdout='tree EFT1 passed',stderr='')
    monkeypatch.setattr(task.subprocess,'run',pretend)
    result=task.run_model('B_-1',outdir=root/'output/eft1')
    assert result['llss_term_count']==4
    assert result['sequential_EFT1_completed'] is False
    assert result['physical_C5_computed'] is False
    assert (root/'output/eft1/B_m1_final_eft1_fermion_first_tree.log').exists()


def test_nonzero_process_error_refused(monkeypatch,tmp_path):
    root=tmp_path/'project';(root/'Lagrangian'/'matching').mkdir(parents=True);(root/'output').mkdir()
    wl=root/'Lagrangian/matching/Thresholds.wl';wl.write_text('wl')
    wl.with_name('MassBasis.wl').write_text('shared mass basis')
    mt=root/'Lagrangian/matching/RunMatching.wl';mt.write_text('matching')
    parms=root/'output/input.json';parms.write_text('{}')
    prior=root/'output/prior.json';prior.write_text('check')
    for field,value in [('ROOT',root),('WOLFRAM',wl),('MATCHING_SOURCE',mt)]:monkeypatch.setattr(task,field,value)
    monkeypatch.setattr(task,'prepare_model',lambda *a,**k:{'payload':{'unitary_U':{}},'parameters':parms})
    monkeypatch.setattr(task,'_prior_certificate',lambda *a,**k:prior)
    monkeypatch.setattr(task.shutil,'which',lambda _:'wolframscript')
    def nope(command,**kwargs):
        target=Path(command[-1]);target.write_text(json.dumps(certified(stem=target.stem)))
        return SimpleNamespace(returncode=5,stdout='',stderr='Failed to match')
    monkeypatch.setattr(task.subprocess,'run',nope)
    with pytest.raises(ValueError,match='EFT1 incomplete'):
        task.run_model('B_-1',outdir=root/'output/eft1')


def test_eom_transition_required_and_clean(tmp_path):
    stem='B_m1_final_eft1_fermion_first_tree'
    write_artifacts(tmp_path,stem)
    p=tmp_path/(stem+'_eft1_transition_eom.inputform.txt')
    p.unlink()
    with pytest.raises(ValueError,match='missing canonical'):
        task.validate_tree_report(certified(), 'B_-1',tmp_path,stem)
    p.write_text('GammaCC Field[NewScalarX] Field[NewScalarY] Field[NewFermion]')
    with pytest.raises(ValueError,match='integrated F'):
        task.validate_tree_report(certified(), 'B_-1',tmp_path,stem)
    p.write_text('GammaCC Field[NewScalarX] Field[NewScalarY]')
    bad=certified()
    bad['transition_representation']='MatchedEFT'
    with pytest.raises(ValueError):
        task.validate_tree_report(bad,'B_-1',tmp_path,stem)

# General t3 fermion first eft1 one loop

"""Offline contracts only; full Matchete Match requires the user's local kernel."""
from common.MatchingSource import matching_source, matching_source_digest

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from validation.matching.fermion import MixedFermionThreshold as general_t3_fermion_first_eft1_one_loop_task


def certificate(model='B_-1', stem='B_m1_final_eft1_fermion_first_oneloop', n=2):
    return {
        'format': general_t3_fermion_first_eft1_one_loop_task.LOOP_FORMAT,
        'status': general_t3_fermion_first_eft1_one_loop_task.LOOP_STATUS, 'model': model,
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
        'llss_term_count': 20, 'one_loop_matching_completed': True,
        'loop_difference_hbar_present': True,
        'loop_difference_fermion_absent': True,
        'loop_difference_term_count': 7,
        'raw_hard_llhh_candidate_term_count': n,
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
        'matched_eft_file': stem + '_eft1_tree.inputform.txt',
        'llss_inputform_file': stem + '_llss_tree.inputform.txt',
        'one_loop_matched_eft_file': stem + '_eft1_tree_plus_loop.inputform.txt',
        'one_loop_difference_file': stem + '_eft1_one_loop_correction.inputform.txt',
        'raw_hard_llhh_file': stem + '_raw_hard_llhh_sector.inputform.txt',
    }


def general_t3_fermion_first_eft1_one_loop_write_artifacts(folder: Path, stem: str, n: int = 2):
    folder.mkdir(parents=True, exist_ok=True)
    (folder/(stem+'_eft1_tree.inputform.txt')).write_text('Field[NewScalarX] + Field[NewScalarY]')
    (folder/(stem+'_llss_tree.inputform.txt')).write_text('GammaCC Field[NewScalarX] Field[NewScalarY]')
    (folder/(stem+'_eft1_tree_plus_loop.inputform.txt')).write_text('Field[NewScalarX] + hbar F')
    (folder/(stem+'_eft1_one_loop_correction.inputform.txt')).write_text('hbar GammaCC Field[H, Scalar] Field[H, Scalar]')
    (folder/(stem+'_raw_hard_llhh_sector.inputform.txt')).write_text('hbar GammaCC Field[H, Scalar] Field[H, Scalar]' if n else '0')


@pytest.mark.parametrize('model', ['B_-1','C_-1'])
def test_allowed_stems(model):
    assert general_t3_fermion_first_eft1_one_loop_task._loop_stem(model, 'final') == model.replace('-','m') + '_final_eft1_fermion_first_oneloop'


@pytest.mark.parametrize('model,which', [('A_+0','final'),('B_-1','wrong')])
def test_other_models_refused(model,which):
    with pytest.raises(ValueError,match='Unsupported'):
        general_t3_fermion_first_eft1_one_loop_task._loop_stem(model,which)


def test_valid_certificate_and_artifacts(tmp_path):
    stem=general_t3_fermion_first_eft1_one_loop_task._loop_stem('B_-1','final')
    general_t3_fermion_first_eft1_one_loop_write_artifacts(tmp_path,stem)
    result=general_t3_fermion_first_eft1_one_loop_task.validate_one_loop_report(certificate(), 'B_-1',tmp_path,stem)
    assert len(result)==5
    assert result['raw_hard_llhh_file'].is_file()


def test_zero_hard_sector_is_explicit_and_accepted(tmp_path):
    stem=general_t3_fermion_first_eft1_one_loop_task._loop_stem('B_-1','final')
    general_t3_fermion_first_eft1_one_loop_write_artifacts(tmp_path,stem,n=0)
    assert len(general_t3_fermion_first_eft1_one_loop_task.validate_one_loop_report(certificate(n=0),'B_-1',tmp_path,stem))==5


@pytest.mark.parametrize('key,bad', [
    ('format','wrong'), ('status','Success'),('model','C_-1'),
    ('matching_EFT_order',6),('matching_loop_order',0),
    ('fermion_field_absent',False),('x_scalar_present',False),
    ('y_scalar_present',False),('llss_term_count',0),
    ('one_loop_matching_completed',False),('loop_difference_hbar_present',False),
    ('loop_difference_fermion_absent',False),('loop_difference_term_count',0),
    ('raw_hard_llhh_candidate_term_count',-1),
    ('raw_hard_llhh_scheme_renormalized',True),
    ('raw_hard_llhh_pole_rge_certified',True),
    ('physical_C5_computed',True),('eft1_rge_performed',True),
    ('scalar_threshold_matching_performed',True),
    ('sequential_EFT1_completed',True),('physical_matching_performed',True),
    ('matchete_rgbeta_quartic_normalization_certified',True),
])
def test_report_fail_closed(tmp_path,key,bad):
    stem=general_t3_fermion_first_eft1_one_loop_task._loop_stem('B_-1','final')
    general_t3_fermion_first_eft1_one_loop_write_artifacts(tmp_path,stem)
    report=certificate()
    report[key]=bad
    with pytest.raises(ValueError):
        general_t3_fermion_first_eft1_one_loop_task.validate_one_loop_report(report,'B_-1',tmp_path,stem)


@pytest.mark.parametrize('filename,newtext',[
    ('_eft1_one_loop_correction.inputform.txt','GammaCC'),
    ('_eft1_one_loop_correction.inputform.txt','hbar Field[NewFermion]'),
    ('_llss_tree.inputform.txt','No GammaCC'),
    ('_raw_hard_llhh_sector.inputform.txt','hbar Field[NewScalarY]'),
    ('_raw_hard_llhh_sector.inputform.txt','hbar Field[H]'),
])
def test_bad_artifact_refused(tmp_path,filename,newtext):
    stem=general_t3_fermion_first_eft1_one_loop_task._loop_stem('B_-1','final')
    general_t3_fermion_first_eft1_one_loop_write_artifacts(tmp_path,stem)
    (tmp_path/(stem+filename)).write_text(newtext)
    with pytest.raises(ValueError):
        general_t3_fermion_first_eft1_one_loop_task.validate_one_loop_report(certificate(),'B_-1',tmp_path,stem)


def test_script_has_matching_power_counting_and_no_physical_claim():
    script=matching_source(Path(__file__).resolve().parents[2]/'Lagrangian/matching/Thresholds.wl')
    script=script.split('(* BEGIN_T3ME_MASS_BODY *)',1)[1].split('(* END_T3ME_MASS_BODY *)',1)[0]
    assert 'Mass->{Light,MSX}' in script and 'Mass->{Light,MSY}' in script
    assert 'RunT3Matching[lag,5,0]' in script
    assert 'RunT3Matching[lag,5,1]' in script
    assert 'loopDifference=Expand[oneLoopMatchedEFT-matchedEFT]' in script
    assert 'raw_hard_llhh_scheme_renormalized"->False' in script
    assert '"physical_C5_computed"->False' in script
    assert 'RunSequentialT3Matching[lag' not in script
    assert 'T3MECheckpoint["fermion-first-one-loop-Match-started"]' in script
    assert 'T3MECheckpoint["fermion-first-one-loop-sector-extracted"]' in script


def test_tree_dependency_fail_closed(monkeypatch,tmp_path):
    monkeypatch.setattr(general_t3_fermion_first_eft1_one_loop_task,'prepare_model',lambda *a,**k: {'payload':{'unitary_U':{}},'parameters':tmp_path/'parameters.json'})
    monkeypatch.setattr(general_t3_fermion_first_eft1_one_loop_task,'_prior_certificate',lambda *a,**k:tmp_path/'prior.json')
    with pytest.raises(ValueError,match='run the successful tree EFT1 probe'):
        general_t3_fermion_first_eft1_one_loop_task.run_one_loop('B_-1',tree_dir=tmp_path/'missing',outdir=tmp_path/'out')


def test_fake_successful_wolfram_execution(monkeypatch,tmp_path):
    root=tmp_path/'repo';(root/'Lagrangian'/'matching').mkdir(parents=True);(root/'output').mkdir()
    wl=root/'Lagrangian/matching/Thresholds.wl';wl.write_text('Matchete matching script')
    wl.with_name('MassBasis.wl').write_text('shared mass basis')
    match=root/'Lagrangian/matching/RunMatching.wl';match.write_text('MatchingStages[]')
    parms=root/'output/input.json';parms.write_text('{}')
    cert=root/'output/mass.json';cert.write_text('{}')
    tree=root/'output/tree.json';tree.write_text('{}')
    for key,value in [('ROOT',root),('WOLFRAM',wl),('MATCHING_SOURCE',match)]:
        monkeypatch.setattr(general_t3_fermion_first_eft1_one_loop_task,key,value)
    monkeypatch.setattr(general_t3_fermion_first_eft1_one_loop_task,'prepare_model',lambda *a,**k:{'payload':{'unitary_U':{}},'parameters':parms})
    monkeypatch.setattr(general_t3_fermion_first_eft1_one_loop_task,'_prior_certificate',lambda *a,**k:cert)
    monkeypatch.setattr(general_t3_fermion_first_eft1_one_loop_task,'_certify_prior_tree',lambda *a,**k:tree)
    monkeypatch.setattr(general_t3_fermion_first_eft1_one_loop_task.shutil,'which',lambda _:'wolframscript')
    def fake_run(command,**kwargs):
        assert 'T3_EXPERIMENTAL_GENERAL_QUARTICS' not in kwargs['env']
        assert command[3] == 'fermion-loop'
        target=Path(command[-1]);stem=target.stem
        target.write_text(json.dumps(certificate(stem=stem)))
        general_t3_fermion_first_eft1_one_loop_write_artifacts(target.parent,stem)
        return SimpleNamespace(returncode=0,stdout='one-loop completed',stderr='')
    monkeypatch.setattr(general_t3_fermion_first_eft1_one_loop_task.subprocess,'run',fake_run)
    result=general_t3_fermion_first_eft1_one_loop_task.run_one_loop('B_-1',outdir=root/'output/eft1_oneloop')
    assert result['loop_difference_terms']==7
    assert result['raw_hard_llhh_candidate_terms']==2
    assert not result['physical_C5_computed']


def test_nonzero_exit_refused(monkeypatch,tmp_path):
    root=tmp_path/'repo';(root/'Lagrangian'/'matching').mkdir(parents=True);(root/'output').mkdir()
    wl=root/'Lagrangian/matching/Thresholds.wl';wl.write_text('Matchete script')
    wl.with_name('MassBasis.wl').write_text('shared mass basis')
    match=root/'Lagrangian/matching/RunMatching.wl';match.write_text('MatchingStages[]')
    parms=root/'output/input.json';parms.write_text('{}')
    cert=root/'output/mass.json';cert.write_text('{}')
    tree=root/'output/tree.json';tree.write_text('{}')
    for k,v in [('ROOT',root),('WOLFRAM',wl),('MATCHING_SOURCE',match)]:
        monkeypatch.setattr(general_t3_fermion_first_eft1_one_loop_task,k,v)
    monkeypatch.setattr(general_t3_fermion_first_eft1_one_loop_task,'prepare_model',lambda *a,**k:{'payload':{'unitary_U':{}},'parameters':parms})
    monkeypatch.setattr(general_t3_fermion_first_eft1_one_loop_task,'_prior_certificate',lambda *a,**k:cert)
    monkeypatch.setattr(general_t3_fermion_first_eft1_one_loop_task,'_certify_prior_tree',lambda *a,**k:tree)
    monkeypatch.setattr(general_t3_fermion_first_eft1_one_loop_task.shutil,'which',lambda _:'wolframscript')
    def failed(command,**kwargs):
        target=Path(command[-1]);stem=target.stem
        target.write_text(json.dumps(certificate(stem=stem)))
        general_t3_fermion_first_eft1_one_loop_write_artifacts(target.parent,stem)
        return SimpleNamespace(returncode=5,stdout='',stderr='Matchete failed')
    monkeypatch.setattr(general_t3_fermion_first_eft1_one_loop_task.subprocess,'run',failed)
    with pytest.raises(ValueError,match='one-loop Matchete incomplete'):
        general_t3_fermion_first_eft1_one_loop_task.run_one_loop('B_-1',outdir=root/'output/eft1')

# General t3 fermion first thresholds

"""Stage 16 scope and threshold-ordering regression tests (no production solver mocked as proof)."""
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from validation.rge.background.GeneralT3CoupledUV import construct_uv_state, ALL_COMPLEX
from validation.rge.background.GeneralT3CoupledUV import (
    _threshold_scales, _guard_running_hierarchy, _validate_payload,
    _transport_summary, _matrix_json, _complex_json, ThresholdScales,
)


def bench():
    return json.loads((ROOT/'docs/general_t3_threshold_benchmark.json').read_text())

def initial_proxy(config):
    return SimpleNamespace(mu_gev=float(config['scale_uv_gev']),
        MF=np.diag(np.asarray(config['MF'],dtype=complex)),
        mS1Sq=float(config['MS1'])**2, mS2Sq=float(config['MS2'])**2)


@pytest.mark.parametrize('model', ['B_m1','C_m1'])
def test_good_hierarchy_and_fields(model):
    config=bench()
    t=_threshold_scales(config,initial_proxy(config))
    assert t.mu_f > t.mu_s > t.mu_low
    assert min(config['MF'])>t.mu_f>max(config['MS1'],config['MS2'])
    if (ROOT/'Numerical/State.py').exists():
        state=construct_uv_state(model,config)
        assert state.representation.alpha==-1
        assert all(getattr(state,name)==0 for name in ALL_COMPLEX)


def test_previous_nonhierarchical_benchmark_rejected():
    data=json.loads((ROOT/'docs/general_c5_toy_benchmark.json').read_text())
    data['thresholds']={'mu_F':1900.,'mu_S':1100.,'mu_low':246.22}
    with pytest.raises(ValueError,match='fermion-first mass hierarchy'):
        _threshold_scales(data,initial_proxy(data))


@pytest.mark.parametrize('bad', [
    {'mu_F':1200,'mu_S':1100,'mu_low':246.22},
    {'mu_F':4500,'mu_S':1900,'mu_low':246.22},
    {'mu_F':4400,'mu_S':1100,'mu_low':2000},
    {'mu_F':float('nan'),'mu_S':1100,'mu_low':246.22},
])
def test_invalid_hierarchy_rejected(bad):
    data=bench();data['thresholds']=bad
    with pytest.raises(ValueError):
        _threshold_scales(data,initial_proxy(data))


def test_eft1_requires_all_six_beta_functions():
    payload={'status':'Success', 'metadata':{'ReportBetaConvention':'16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g',
        'dS1':2,'dS2':2,'dF':1,'alpha':-1, 'IntegratedField':'F', 'ActiveBSMFields':['S1','S2']},
             'report_betas':{name:'0' for name in ALL_COMPLEX}}
    _validate_payload(payload,'EFT1','B_m1')
    del payload['report_betas']['lambdaHHdagS2S2']
    with pytest.raises(ValueError,match='missing'):
        _validate_payload(payload,'EFT1','B_m1')


def test_wrong_beta_convention_rejected():
    payload={'status':'Success','metadata':{'ReportBetaConvention':'wrong'},
             'report_betas':{name:'0' for name in ALL_COMPLEX}}
    with pytest.raises(ValueError,match='convention'):
        _validate_payload(payload,'UV','B_m1')


def test_running_threshold_mass_order_guard():
    t=ThresholdScales(4400.,1100.,246.22)
    trajectory=SimpleNamespace(fermion_threshold=SimpleNamespace(masses_gev=np.array([5000.,6000.,7000.])),
                               scalar_threshold=SimpleNamespace(masses_gev=(1350.,1780.)))
    assert _guard_running_hierarchy(trajectory,t)['heavy_at_mu_f_gev'][0]==5000.
    trajectory.scalar_threshold.masses_gev=(1350.,4600.)
    with pytest.raises(ValueError,match='Running masses violate'):
        _guard_running_hierarchy(trajectory,t)


def test_no_wilson_insertion_even_when_baseline_available():
    a=bench(); t=ThresholdScales(4400.,1100.,246.22)
    def state(scale,val):
        return SimpleNamespace(mu_gev=scale,**{name:complex(val) for name in ALL_COMPLEX})
    uv=state(20000.,0)
    f=state(4400.,-1e-12)
    eft=state(4400.,-1e-12)
    s=state(1100.,-1.2e-12)
    fake=SimpleNamespace(uv_initial_state=uv,uv_threshold_state=f,
        intermediate_initial_state=eft,eft1_threshold_state=s,
        fermion_threshold=SimpleNamespace(masses_gev=[5000.,6000.,7000.]),
        scalar_threshold=SimpleNamespace(masses_gev=[1350.,1780.]),
        uv=SimpleNamespace(nfev=23),eft1=SimpleNamespace(nfev=31))
    k=np.eye(3,dtype=complex)*1e-15
    r=_transport_summary(fake,k,k,'B_m1',a,t)
    assert r['baseline_hierarchical_c5_included']
    assert r['extra_c5_at_mu_s_gev_inverse'] is None
    assert r['extra_neutrino_mass_low_ev'] is None
    assert r['extra_c5_status']=='BlockedMissingExtraEFT1WilsonMatchingAndAnomalousDimensions'
    assert r['quartics_rgbeta']['lambdaHHdagS2S2']['eft1_at_mu_s']['real']==-1.2e-12
    assert not r['strict_per_mass_thresholds']


def test_f_boundary_discontinuity_rejected():
    a=bench();t=ThresholdScales(4400.,1100.,246.22)
    def state(scale,value):
        return SimpleNamespace(mu_gev=scale,**{name:complex(value) for name in ALL_COMPLEX})
    fake=SimpleNamespace(uv_initial_state=state(20000.,0),
        uv_threshold_state=state(4400.,1e-12),
        intermediate_initial_state=state(4400.,2e-12),
        eft1_threshold_state=state(1100.,2e-12),
        fermion_threshold=SimpleNamespace(masses_gev=[5000.,6000.,7000.]),
        scalar_threshold=SimpleNamespace(masses_gev=[1350.,1780.]),
        uv=SimpleNamespace(nfev=23),eft1=SimpleNamespace(nfev=31))
    with pytest.raises(ValueError,match='unaccounted discontinuity'):
        _transport_summary(fake,None,None,'C_m1',a,t)


def test_nonfinite_matrix_rejected():
    with pytest.raises(ValueError):
        _matrix_json(np.eye(3)*float('nan'))
    with pytest.raises(ValueError):
        _complex_json(complex(float('inf'),0))


def test_production_scalar_eft_beta_files_if_available():
    for m in 'BC':
        f=ROOT/f'output/T3_{m}_alpha_m1/data/eft1_rgbeta_rge.json'
        if not f.exists():
            pytest.skip('Only user local repository contains EFT1 beta exports')
        _validate_payload(json.loads(f.read_text(encoding='utf-8-sig')),'EFT1',f'{m}_m1')


def test_wrong_model_and_wrong_active_fields_fail():
    payload={'status':'Success','metadata':{'ReportBetaConvention':'16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g',
            'dS1':2,'dS2':2,'dF':1,'alpha':-1,'IntegratedField':'F','ActiveBSMFields':['S1','S2']},
             'report_betas':{name:'0' for name in ALL_COMPLEX}}
    with pytest.raises(ValueError,match='metadata'):
        _validate_payload(payload,'EFT1','C_m1')
    payload['metadata']['ActiveBSMFields']=['S1','F']
    with pytest.raises(ValueError,match='only S1/S2'):
        _validate_payload(payload,'EFT1','B_m1')

# General t3 running fermion thresholds

"""Workstream D Stage 2: synthetic heavy-mass crossing tests (not T3 predictions)."""

import math
import unittest
from types import SimpleNamespace

import numpy as np

from validation.matching.scalar.GeneralT3SpectrumThresholdAdapter import (
    mass_matrix_from_vector, singular_masses, locate_fermion_crossings,
)


class TestRunningFermionThresholds(unittest.TestCase):
    def test_singular_values_are_takagi_masses_for_symmetric_complex_mf(self):
        phi=np.exp(1j*np.array([.4,1.2,-.6]))
        m=np.diag(np.array([200.,300.,500.])*phi)
        np.testing.assert_allclose(singular_masses(m,majorana=True),[200,300,500],atol=1e-11)
        u=np.array([[1,0,0],[0,np.sqrt(.5),1j*np.sqrt(.5)],
                    [0,1j*np.sqrt(.5),np.sqrt(.5)]],complex)
        m=u.conj()@m@u.conj().T
        self.assertTrue(np.allclose(m,m.T))
        np.testing.assert_allclose(singular_masses(m,majorana=True),[200,300,500],atol=1e-10)

    def test_majorana_rejects_nonsymmetric_but_vectorlike_accepts(self):
        m=np.diag([100.,200.,300.]).astype(complex)
        m[0,1]=4j
        with self.assertRaisesRegex(ValueError,'symmetric'):
            singular_masses(m,majorana=True)
        self.assertEqual(len(singular_masses(m,majorana=False)),3)

    def test_degenerate_and_nonpositive_fail_closed(self):
        with self.assertRaisesRegex(ValueError,'degenerate'):
            singular_masses(np.diag([100.,100.,200.]),majorana=False)
        with self.assertRaisesRegex(ValueError,'nonpositive'):
            singular_masses(np.diag([0.,100.,200.]),majorana=True)

    def test_all_three_constant_crossings_mass_sorted(self):
        m=np.diag([2e5,4e5,6e5])
        r=locate_fermion_crossings(lambda t:m,1e7,1e5,majorana=True)
        self.assertTrue(r['all_three_crossings_bracketed'])
        self.assertFalse(r['sequential_heavy_field_decoupling_performed'])
        self.assertEqual([x['particle'] for x in r['crossings']],
                         ['fermion:2','fermion:1','fermion:0'])
        np.testing.assert_allclose([x['scale_gev'] for x in r['crossings']],
                                   [6e5,4e5,2e5],rtol=1e-12)
        self.assertLess(max(x['relative_mass_scale_residual'] for x in r['crossings']),1e-10)

    def test_running_masses_evaluated_at_root_not_frozen(self):
        ref=1e6
        power=.15
        base=np.array([2e5,4e5,6e5])
        fn=lambda t: np.diag(base*(math.exp(t)/ref)**power)
        r=locate_fermion_crossings(fn,1e7,1e5,majorana=True)
        expected=(base/ref**power)**(1/(1-power))
        np.testing.assert_allclose([e['scale_gev'] for e in r['crossings']],
                                   expected[::-1],rtol=1e-12)

    def test_below_grouped_endpoint_not_extrapolated(self):
        m=np.diag([99999.99962690244,110000.,120000.])
        r=locate_fermion_crossings(lambda t:m,1e7,1e5,majorana=True)
        self.assertEqual(len(r['crossings']),2)
        self.assertFalse(r['all_three_crossings_bracketed'])
        self.assertEqual(r['unresolved_crossings'][0]['particle'],'fermion:0')
        self.assertEqual(r['unresolved_crossings'][0]['status'],
                         'below_saved_UV_stop_undetermined')

    def test_above_uv_start_not_extrapolated(self):
        m=np.diag([2e5,4e5,2e7])
        r=locate_fermion_crossings(lambda t:m,1e7,1e5,majorana=False)
        self.assertEqual([x['particle'] for x in r['crossings']],['fermion:1','fermion:0'])
        self.assertEqual(r['unresolved_crossings'][0]['status'],
                         'above_saved_UV_start_undetermined')

    def test_inverse_crossing_rejected(self):
        # Mass grows toward high scales faster than mu: descending trajectory
        # would carry this state from below to above mu (inverse decoupling).
        def fn(t):
            mu=math.exp(t)
            m0=(mu/1e6)**2*1e6
            return np.diag([m0,1e10,2e10])
        with self.assertRaisesRegex(ValueError,'inverse crossing'):
            locate_fermion_crossings(fn,1e7,1e5,majorana=False)

    def test_double_crossing_rejected(self):
        def fn(t):
            mu=math.exp(t)
            f=1+0.3*math.sin(4*math.pi*(t-math.log(1e5)) / math.log(100)+0.2)
            return np.diag([mu*f,2e8,4e8])
        with self.assertRaises(ValueError):
            locate_fermion_crossings(fn,1e7,1e5,majorana=False,scan_points=129)

    def test_layout_real_imag_matrix_is_read_correctly(self):
        class Layout:
            size=20
            def block(self,name):
                self_name=name
                if self_name!='MF':raise KeyError(name)
                return SimpleNamespace(name='MF',kind='complex_matrix',shape=(3,3),start=2,stop=20)
        m=np.array([[1+2j,3+4j,5+6j],[7+8j,9+10j,11+12j],[13+14j,15+16j,17+18j]])
        vec=np.r_[[-1.,-2.],m.real.ravel(),m.imag.ravel()]
        np.testing.assert_allclose(mass_matrix_from_vector(vec,Layout()),m)
        with self.assertRaisesRegex(ValueError,'packed'):
            mass_matrix_from_vector(np.zeros(19),Layout())

    def test_full_uv_state_with_self_or_mixed_bilinear(self):
        """A full UV ODE has two extra coordinates in all eight bilinear models."""
        class Layout:
            size = 20
            def block(self, name):
                if name != 'MF':
                    raise KeyError(name)
                return SimpleNamespace(name='MF', kind='complex_matrix',
                                       shape=(3,3), start=2, stop=20)

        mass = np.array([[1+2j, 0, 0], [0, 2+3j, 0], [0, 0, 3+4j]])
        packed = np.r_[[5.0, -7.0], mass.real.ravel(), mass.imag.ravel()]
        mu2 = np.array([1234.5, -98.7])  # mass dimension 2 (GeV^2)
        full_ode = np.r_[packed, mu2]

        # The exact bug reported for A_+0, B_-1, C_-1, etc.
        with self.assertRaisesRegex(ValueError, 'Invalid packed RGBeta MF/layout'):
            mass_matrix_from_vector(full_ode, Layout())
        np.testing.assert_allclose(
            mass_matrix_from_vector(full_ode, Layout(), trailing_components=2), mass)
        # The same interpretation is required at every dense-solution sample.
        for z in (0.1, 0.5, 0.9):
            sample = np.r_[packed, z*mu2]
            np.testing.assert_allclose(
                mass_matrix_from_vector(sample, Layout(), trailing_components=2), mass)

    def test_bilinear_suffix_fails_closed_on_shape_or_nonfinite(self):
        class Layout:
            size=20
            def block(self, name):
                if name!='MF':raise KeyError(name)
                return SimpleNamespace(kind='complex_matrix',shape=(3,3),
                                       start=2,stop=20)
        base=np.r_[[0.0,0.0], np.eye(3).ravel(), np.zeros(9)]
        with self.assertRaisesRegex(ValueError, 'Invalid packed'):
            mass_matrix_from_vector(np.r_[base, 1.0], Layout(), trailing_components=2)
        with self.assertRaisesRegex(ValueError, 'Invalid packed'):
            mass_matrix_from_vector(np.r_[base, 1.0, 2.0, 3.0], Layout(),
                                    trailing_components=2)
        with self.assertRaisesRegex(ValueError, 'Invalid packed'):
            mass_matrix_from_vector(np.r_[base, 1.0, float('nan')], Layout(),
                                    trailing_components=2)
        with self.assertRaisesRegex(ValueError, 'Invalid packed'):
            mass_matrix_from_vector(np.r_[base, 1.0, 2.0], Layout(),
                                    trailing_components=3)

    def test_invalid_ode_span_and_scan_rejected(self):
        f=lambda t:np.diag([2e5,4e5,6e5])
        with self.assertRaisesRegex(ValueError,'bounds'):
            locate_fermion_crossings(f,1e5,1e7,majorana=True)
        with self.assertRaisesRegex(ValueError,'scan_points'):
            locate_fermion_crossings(f,1e7,1e5,majorana=True,scan_points=4)
