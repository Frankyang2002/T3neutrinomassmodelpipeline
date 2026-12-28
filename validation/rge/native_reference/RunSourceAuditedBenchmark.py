"""Source-audited conditional fermion-first all-16 benchmark.

Two explicit modes: source-audited (zero hard C5 boundary) and hard-triangle
(one computed fermion-hard triangle, NOT a complete one-loop match).
Both use saved Workstream B inputs and a common all-scalar threshold.
Original output formats, source checks and conditional classifications remain.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import shutil
import sys
from dataclasses import dataclass

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

import numpy as np

from validation.matching.rough_inputs import builder
from validation.matching.background.contracts import tag
from validation.rge.wilson.basis import ALL_MODELS
from validation.rge.wilson.coordinates import embed_formal_llss
from validation.rge.wilson.rough_stream2 import load_canonical, write_c_endpoint
from validation.rge.wilson.workflow import run_wilson
from validation.rge.wilson.adm import beta, total_beta
from validation.rge.wilson.ward_and_synthetic import _gauge_norm
from validation.rge.wilson.matchete_a4_map_v8 import (
    convert_a4_boundary, SOURCE_REL)
from validation.rge.wilson.source_audited_all16 import (
    _json, _npz, _load_npz, _update_boundary, _update_mass,
    _BASE_QUARTIC_UNITS, assert_source_rgbeta_definition, hash_file,
    source_invariant_units, source_scalar_map, mass_ward_report,
    validated_wilson_map,covariance_corrected_mass)
from validation.matching.scalar_thresholds.rough_ward_gate_v6 import gauge_ward_report
from validation.matching.scalar_thresholds.rough_adapter import prepare_pair
from validation.matching.scalar_thresholds.preflight import preflight_pair
from validation.matching.scalar_thresholds.rough_numerics import run_rough_case
from validation.rge.wilson.fermion_hard_triangle_batch1 import install_hard_boundary

@dataclass(frozen=True)
class BenchmarkMode:
    format: str
    delivery: str
    run_id: str
    classification: str
    complete_status: str
    eft_status: str
    scalar_status: str
    hard_triangle: bool

    @property
    def output(self):
        return Path('output/parallel_t3') / self.run_id

    @property
    def inputs(self):
        return Path('output/parallel_t3/rough_inputs') / self.run_id


MODES = {
    'source-audited': BenchmarkMode(
        't3-source-audited-conditional-all16-v1', 'source-corrected-all16-batch-v2',
        'source_audited_all16_v1', 'SourceCGAndInvariantMappedNumericalCandidateNotCertified',
        'NUMERICAL_CANDIDATE_NOT_CERTIFIED', 'PASS_FULL_COUPLED_DOP853',
        'PASS_ONE_COMMON_MS_COMPLETE_MASS_MATRIX', False),
    'hard-triangle': BenchmarkMode(
        't3-fhard-triangle-conditional-all16-batch1-v1', 'fermion-hard-triangle-batch1-v1',
        'fhard_triangle_all16_batch1_v1', 'FermionHardOneLoopTriangleConditionalNumericalCandidateNotCertified',
        'NUMERICAL_FHARD_TRIANGLE_CANDIDATE_NOT_CERTIFIED',
        'PASS_FULL_COUPLED_DOP853_WITH_F_HARD_TRIANGLE',
        'PASS_ONE_COMMON_MS_SCALAR_BUBBLE_ONLY', True),
}


def _preflight_source_case(project:Path, model:str, folder:Path,
                           tol:float, *, unit_source:dict, mode:BenchmarkMode) -> tuple[object,dict]:
    case=load_canonical(project,folder,model,c5_boundary='require' if mode.hard_triangle else 'zero')
    b=case.basis
    report={'source_invariant_definition':unit_source}
    report['MF_Wilson_Ward']=_gauge_norm(case.initial,b)
    if max(report['MF_Wilson_Ward'].values())>tol:
        raise ValueError('MF source Wilson not gauge invariant: '+repr(report['MF_Wilson_Ward']))
    # The underlying native trajectories remain those saved by Workstream B.
    for label,tensor,sector in (
        ('MF_Yukawa',case.background.y[-1],'yukawa'),
        ('MS_Yukawa',case.background.y[0],'yukawa'),
        ('MF_quartic',case.background.quartic[-1],'quartic'),
        ('MS_quartic',case.background.quartic[0],'quartic')):
        w=gauge_ward_report(tensor,b,sector=sector)
        report[label+'_Ward']=w['ward_relative']
        if not w['passed'] or w['max_relative']>tol:
            raise ValueError(f'{label} source component gauge Ward failed: {w["ward_relative"]}')
    # Check full coupled scalar quadratic mixing, including B/C special X/Y.
    sc=project/mode.inputs/'c'/tag(model)/'background.npz'
    if not sc.is_file():
        raise ValueError('Common-scalar matching background missing')
    mass=_load_npz(sc)['mass_squared_gev2_ms']
    mw=mass_ward_report(mass,b)
    report['MS_full_heavy_mass_Ward']=mw
    if max(mw.values())>tol:
        raise ValueError('MS scalar mass mixing not canonical gauge invariant: '+repr(mw))
    if np.min(np.linalg.eigvalsh(mass)) <= 0:
        raise ValueError('MS scalar mass matrix has nonpositive mass-squared eigenvalues')
    b0,backend=beta(case.initial,*case.background.at(np.log(case.mf)),
                    variant='fonseca_eq22_six_term')
    report['MF_beta_backend']=backend
    report['MF_beta_Ward']=_gauge_norm(total_beta(b0),b)
    if max(report['MF_beta_Ward'].values())>tol:
        raise ValueError('Candidate full ADM fails source-corrected MF beta Ward')
    return case,report


def run_one(project:Path, out:Path, model:str, *, mode:BenchmarkMode,tol:float,steps:int,
            rtol:float,atol:float,gamma_factor:float,skip_ode:bool=False) -> dict:
    item={'model':model,'slug':tag(model),'status':'BLOCKED',
          'classification':'BlockedUnresolvedNativeSourceConvention',
          'source_map':'BLOCKED','boundary_Ward':'BLOCKED','quartic_Ward':'BLOCKED',
          'EFT1':'NOT_RUN','scalar_matching':'NOT_RUN','neutrino_masses':'NOT_RUN'}
    folder=project/mode.inputs/'a'/tag(model)
    try:
        opt=builder.Options(root=project,B_run_id=builder.B_RUN,out_run_id=mode.run_id,
                            gamma_factor=gamma_factor, assume_formal_identity=True,
                            assume_sm_weyl_yukawa=True,reduced_potential=True,
                            hard_c5_zero_benchmark=True,overwrite=True)
        # Local in-process injection into the EXISTING Stream1 builder. Not a
        # new RGE, not a replacement of the saved Workstream B trajectory.
        original=builder.quartic_unit_tensors
        if original is not _BASE_QUARTIC_UNITS:
            raise ValueError('Unexpected runtime quartic builder already modified')
        try:
            builder.quartic_unit_tensors=source_invariant_units
            built=builder.build_model(model,opt)
        finally:
            builder.quartic_unit_tensors=original
        item['source_builder']=built['status']
        src,correction=_update_boundary(project,folder,model,tol)
        item['source_map']='VERIFIED_ORTHOGONAL_OR_WARD_GATED_IDENTITY'
        item['boundary_Ward']=correction['ward']
        item['source_CG']=src
        item['source_boundary_norm']=correction
        item['scalar_mass_transform']=_update_mass(project,model,mode.inputs)
        if mode.hard_triangle:
            item['hard_fermion_triangle']=install_hard_boundary(
                project,model,input_run_id=mode.run_id,
                output=out/'hard_fermion'/tag(model),gamma_factor=gamma_factor)
            item['stage']='F_HARD_TRIANGLE_COMPUTED_AND_INJECTED'
        case,pre=_preflight_source_case(project,model,folder,tol,
                   unit_source=assert_source_rgbeta_definition(project),mode=mode)
        item['quartic_Ward']={
            'MF':pre['MF_quartic_Ward'],'MS':pre['MS_quartic_Ward']}
        item['preflight_Ward']=pre
        item['stage']='SOURCE_AND_MF_VALIDATED'
        if skip_ode:
            item.update(status='BOUNDARY_ONLY',classification=mode.classification)
            return item
        result=run_wilson(case.basis,case.initial,case.background,
                          case.mf,case.ms,adm_variant='fonseca_eq22_six_term',
                          solver='DOP853',steps=steps,rtol=rtol,atol=atol)
        item['MS_Wilson_Ward']=_gauge_norm(result['C_final'],case.basis)
        if max(item['MS_Wilson_Ward'].values())>tol:
            raise ValueError('Full coupled EFT1 Wilson fails MS Ward')
        item['EFT1']=mode.eft_status
        case.source['source_CG_evidence']=src
        case.source['RGBeta_invariant_status']='conditional_native_normalisation'
        dest=out/'wilson'/tag(model)
        write_c_endpoint(case,result,dest,adm_variant='fonseca_eq22_six_term',
                         rtol=rtol,atol=atol,steps=steps,overwrite=False)
        wpath=dest/'wilson.json'
        wm=json.loads(wpath.read_text(encoding='utf-8'))
        wm.update({'output_status':mode.classification,'source_CG_map':src,
                   'not_a_certified_prediction':True})
        _json(wpath,wm)
        bpath=project/mode.inputs/'c'/tag(model)/'background.json'
        pair=prepare_pair(model,wpath,bpath,out/'adapted'/tag(model))
        pf=preflight_pair(pair.wilson,pair.background,expected_model=model)
        item['C_preflight']=pf
        if pf['status']!='ready_conditional':
            raise ValueError('Common MS scalar matching preflight: '+repr(pf['blockers']))
        stage=out/'_unclassified'/tag(model)
        info=run_rough_case(model,pair,stage,allow_projection_residual=False)
        manifest=stage/'manifest.json'
        observables=stage/'observables.json'
        m=json.loads(manifest.read_text(encoding='utf-8'))
        o=json.loads(observables.read_text(encoding='utf-8'))
        m.update({'status':mode.classification,'classification':mode.classification,
                  'source_CG_map':src,'not_a_certified_prediction':True})
        o.update({'status':mode.classification,'not_a_certified_prediction':True})
        _json(manifest,m);_json(observables,o)
        target=out/'results'/tag(model)
        target.parent.mkdir(parents=True,exist_ok=True)
        stage.rename(target)
        item['scalar_matching']=mode.scalar_status
        item['neutrino_masses']='CONDITIONAL_NUMERICAL_ONLY'
        item['masses_eV_CONDITIONAL']=info['masses_eV']
        item['dm21_sq_eV2_CONDITIONAL']=info['dm21_sq_eV2']
        item['classification']=mode.classification
        item['status']=mode.complete_status
        item['stage']='FULL_EFT_CHAIN'
    except Exception as exc:
        item['blocker']=f'{type(exc).__name__}: {exc}'
        item['blocked_at_stage']=item.get('stage','SOURCE_INPUT_OR_MAPPING')
        item['status']='BLOCKED'
        print(model,'BLOCKED',item['blocker'],file=sys.stderr)
    return item



def _record_baseline_comparison(project:Path, out:Path, summary:dict)->None:
    """Numerical delta to frozen v2 benchmark; this is not physics validation."""
    old=project/'output/parallel_t3/source_audited_all16_v1/summary.json'
    if not old.is_file():
        summary['comparison_to_v2']={'status':'BASELINE_NOT_AVAILABLE',
                                      'reference_path':str(old)}
        return
    ref=json.loads(old.read_text(encoding='utf-8-sig'))
    if ref.get('format')!='t3-source-audited-conditional-all16-v1':
        summary['comparison_to_v2']={'status':'UNRECOGNISED_BASELINE',
                                      'reference_path':str(old)}
        return
    rows=[]
    for model in ALL_MODELS:
        record=summary['results'].get(model,{})
        baseline=ref.get('results',{}).get(model,{})
        mb=np.asarray(baseline.get('masses_eV_CONDITIONAL',[]),float)
        mn=np.asarray(record.get('masses_eV_CONDITIONAL',[]),float)
        if mb.shape!=(3,) or mn.shape!=(3,) or not np.isfinite(mb).all() or not np.isfinite(mn).all():
            continue
        d=mn-mb
        rel=d/np.maximum(np.abs(mb),1e-100)
        record['reference_v2_mass_shift_eV']=d.tolist()
        record['reference_v2_mass_relative_shift']=rel.tolist()
        row={'model':model}
        for i in range(3):
            row.update({f'm{i+1}_baseline_eV':float(mb[i]),
                        f'm{i+1}_batch1_eV':float(mn[i]),
                        f'm{i+1}_delta_eV':float(d[i]),
                        f'm{i+1}_relative_shift':float(rel[i])})
        row['C5_hard_F_triangle_norm_gev_inverse']=record['hard_fermion_triangle']['MF_hard_C5_frobenius']
        rows.append(row)
    if rows:
        csv_path=out/'mass_comparison_vs_source_audited_v2.csv'
        with csv_path.open('w',encoding='utf-8',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
            writer.writeheader();writer.writerows(rows)
    summary['comparison_to_v2']={
        'status':'MATCHED_MODELS_COMPARED' if rows else 'NO_OVERLAPPING_COMPLETED_MODELS',
        'baseline_relative_path':str(old.relative_to(project)),
        'baseline_sha256':hash_file(old),
        'models_compared':len(rows),
        'table_relative_path':str((out/'mass_comparison_vs_source_audited_v2.csv').relative_to(project)) if rows else None,
        'comparison_not_physics_certification':True}


def execute(project:Path,*,mode:BenchmarkMode,output:Path|None=None,models=ALL_MODELS,
            overwrite:bool=False,boundary_only:bool=False,steps:int=6,
            rtol:float=1e-6,atol:float=1e-21,ward_tol:float=1e-7,
            gamma_factor:float=1.,resume:bool=False)->dict:
    project=Path(project).resolve()
    output=mode.output if output is None else Path(output)
    out=output if output.is_absolute() else project/output
    if out.resolve()==project or not (project/'validation/matching/rough_inputs/builder.py').is_file():
        raise ValueError('Project root / output path is not a valid local checkout')
    if overwrite and resume:
        raise ValueError('--overwrite and --resume cannot be combined')
    present=out.exists() and any(out.iterdir())
    if present and not (overwrite or resume):
        raise FileExistsError('Output exists; pass --resume to retry blocked models, or --overwrite to rerun all')
    old_summary=None
    if present:
        check=out/'summary.json'
        if not check.is_file():
            raise FileExistsError('Existing output lacks summary; cannot safely resume/overwrite')
        old_summary=json.loads(check.read_text(encoding='utf-8'))
        if old_summary.get('format')!=mode.format:
            raise FileExistsError('Refusing an unrecognised summary output directory')
    if overwrite and present:
        shutil.rmtree(out)
    out.mkdir(parents=True,exist_ok=True)
    summary=(old_summary if resume and old_summary else {
             'format':mode.format,'classification':mode.classification,
             'run_id':mode.run_id,'mf_gev':100000.,'ms_gev':1000.,
             'models_requested':list(models),'results':{},
             'eft_order':'UV -> ALL fermions -> EFT1 with BOTH scalars -> ALL scalars -> SMEFT',
             'candidate_ADM':'fonseca_eq22_six_term',
             'full_NPZ_outputs_from_genuine_saved_Workstream_B':True,
             'source_mapping_convention_status':'CG-derived, RGBeta quartic coefficients conditional',
             'gamma_cc_to_weyl_factor_certified':False,
             'scalar_coupling_normalisations_certified':False,
             'candidate_ADM_certified':False,
             'not_certified_physical_predictions':True})
    if mode.hard_triangle:
        summary.update(hard_fermion_triangle_one_loop_subset_included=True,
                       hard_fermion_other_topologies_not_computed=True)
    summary['delivery_revision']=mode.delivery
    summary['resume_last_requested']=bool(resume)
    summary['models_requested']=list(ALL_MODELS) if resume else list(models)
    _json(out/'summary.json',summary)
    if resume:
        selected=[model for model in models if summary['results'].get(model,{}).get('status')
                  !=mode.complete_status]
        print('Resume selected:',', '.join(selected) if selected else '(none)')
    else:
        selected=list(models)
    for model in selected:
        if resume:
            # Clear only this model's previous partial outputs. Completed models
            # are never touched; rerunning a blocked model is deterministic.
            for kind in ('wilson','adapted','results','_unclassified'):
                owned=out/kind/tag(model)
                if owned.is_dir():shutil.rmtree(owned)
        summary['results'][model]=run_one(project,out,model,mode=mode,tol=ward_tol,
            steps=steps,rtol=rtol,atol=atol,gamma_factor=gamma_factor,
            skip_ode=boundary_only)
        _json(out/'summary.json',summary)
        r=summary['results'][model]
        if 'masses_eV_CONDITIONAL' in r:
            print(model,r['status'],'masses_eV:',r['masses_eV_CONDITIONAL'])
        elif r['status']=='BOUNDARY_ONLY':
            print(model,'MF SOURCE AND WARD PASS')
    if mode.hard_triangle:
        _record_baseline_comparison(project,out,summary)
    summary['executed_this_call']=list(selected)
    summary['complete_count']=sum(v['status']==mode.complete_status
                                  for v in summary['results'].values())
    summary['blocked_count']=sum(v['status']=='BLOCKED' for v in summary['results'].values())
    summary['boundary_only_count']=sum(v['status']=='BOUNDARY_ONLY'
                                    for v in summary['results'].values())
    _json(out/'summary.json',summary)
    return summary


def show(output:Path,mode:BenchmarkMode) -> None:
    data=json.loads((output/'summary.json').read_text(encoding='utf-8'))
    if data.get('format')!=mode.format:
        raise ValueError('Unrecognized all-16 summary')
    print('Model   Status                              Conditional masses (eV) or exact blocker')
    print('-'*120)
    for m,record in data['results'].items():
        if 'masses_eV_CONDITIONAL' in record:
            message=', '.join(f'{x:.8g}' for x in record['masses_eV_CONDITIONAL'])
        else:
            message=record.get('blocker',record.get('stage','not run'))
        print(f'{m:7} {record["status"]:35} {message}')
    if mode.hard_triangle:
        print('Hard MF triangle INCLUDED; other hard topologies NOT computed. Conditional only.')
    else:
        print('Conditional numerical, NOT certified physical masses.')


def main(argv=None) -> int:
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project-root',type=Path,default=ROOT)
    p.add_argument('--mode',choices=MODES,required=True)
    p.add_argument('--output',type=Path)
    p.add_argument('--overwrite',action='store_true')
    p.add_argument('--resume',action='store_true',help='Only retry blocked/missing models from existing batch')
    p.add_argument('--boundary-only',action='store_true')
    p.add_argument('--show',action='store_true')
    p.add_argument('--model',choices=ALL_MODELS,help='Optional isolated regression case')
    p.add_argument('--steps',type=int,default=6)
    p.add_argument('--rtol',type=float,default=1e-6)
    p.add_argument('--atol',type=float,default=1e-21)
    p.add_argument('--ward-tolerance',type=float,default=1e-7)
    p.add_argument('--gamma-factor',type=float,default=1.)
    args=p.parse_args(argv)
    mode=MODES[args.mode]
    if args.output is None: args.output=mode.output
    try:
        output=args.output if args.output.is_absolute() else args.project_root/args.output
        if args.show:
            show(output,mode)
            return 0
        summary=execute(args.project_root,mode=mode,output=args.output,
                        models=[args.model] if args.model else ALL_MODELS,
                        overwrite=args.overwrite,boundary_only=args.boundary_only,
                        steps=args.steps,rtol=args.rtol,atol=args.atol,
                        ward_tol=args.ward_tolerance,gamma_factor=args.gamma_factor,
                        resume=args.resume)
        print('Batch summary:',output/'summary.json',
              'complete=',summary['complete_count'],
              'blocked=',summary['blocked_count'])
        return 0 if summary['blocked_count']==0 else 2
    except Exception as e:
        print('ALL16 SOURCE-AUDITED RUNNER ERROR:',type(e).__name__,str(e),file=sys.stderr)
        return 1

if __name__=='__main__':
    raise SystemExit(main())
