"""Independent all-16 direct UV benchmarks: component-input and source-gated modes."""
from __future__ import annotations
import sys as _v59_sys
import argparse
import csv
import json
from pathlib import Path
from typing import Any

from validation.direct_uv.core import evaluate, _complex
from validation.direct_uv.core import compare_same_point
from validation.direct_uv.certification import (all_models, CLASSES, validate_components,
                            source_evidence, load, digest)
from validation.direct_uv.certification import partition_exact
from validation.direct_uv.certification import convention_scan, ConventionError


def _save(path:Path,value:Any):
    path.parent.mkdir(parents=True,exist_ok=True)
    candidate=path.with_suffix(path.suffix+'.tmp')
    candidate.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    candidate.replace(path)


def _perhaps(path:Path):
    return load(path) if path.is_file() else None


def verify_source_charge_support(structural:dict[str,Any], data:dict[str,Any],
                                 kind:str, alpha:int, charge_entry:dict|None,
                                 cg_entry:dict|None) -> dict[str,Any]:
    """Check source T3 *mixed* charge support, not every Yukawa-only charge.

    Source `charge_resolved_loop_weights` records charges in the simultaneous
    Y1 x Y2 x T3MixCG contraction. Individual Yukawa vertices can have additional
    SU(2)-allowed components that do not participate in this topology. Those
    components remain present in the exact full-UV calculation.
    """
    vertex_rows={v['name']:v for v in structural['vertex_dictionary']}
    y1={float(q) for q in vertex_rows['y1_HC']['charge_channels']}
    y2={float(q) for q in vertex_rows['y2_HC']['charge_channels']}
    observed={float(q) for q in structural['observed_scalar_charge_channels']}
    common=y1 & y2

    expected=(None if charge_entry is None else
              {float(q) for q in charge_entry['internal_charge_channels']})
    cg_charges=(None if cg_entry is None else
                {float(ch['charge']) for ch in cg_entry['channels'] if ch.get('nonzero')})
    # Independent source audits must agree on *topology* channel support.
    if expected is not None and cg_charges is not None and cg_charges != expected:
        raise ValueError('Native CG and source T3 topology charge audits disagree: '
                         f'allowed={sorted(expected)}, weights={sorted(cg_charges)}')
    target=expected if expected is not None else cg_charges
    if target is not None and not target.issubset(common):
        raise ValueError('Missing source T3 topology charge in one or both Yukawas: '
                         f'expected={sorted(target)}, Y1={sorted(y1)}, Y2={sorted(y2)}')
    if not (y1|y2).issubset(observed):
        raise ValueError('Observed vertex charge union is internally inconsistent')

    # Charge-preserving S1/S2 quadratic mixing can be read separately without
    # falsely calling a Yukawa-only charge an additional topology contribution.
    from validation.direct_uv.certification import charge_bases
    import numpy as np
    d1=CLASSES[kind][0]
    scalar_charges=charge_bases(kind,alpha)['scalar']
    A=_complex(data['scalar_A_gev2'],'scalar A')
    cross=np.abs(A[:d1,d1:])
    cutoff=1e-12*max(float(np.max(cross,initial=0.)),1e-100)
    mixing={float(scalar_charges[i]) for i,j in np.argwhere(cross>cutoff)}
    # Never infer the source lambdaT3 coupling dictionary from the Hessian.
    info={
        'source_yukawa1_charge_support':sorted(y1),
        'source_yukawa2_charge_support':sorted(y2),
        'source_yukawa_union_charge_support':sorted(y1|y2),
        'all_component_vertex_charge_support':sorted(observed),
        'both_yukawa_charge_support':sorted(common),
        'source_expected_internal_charge_channels':None if expected is None else sorted(expected),
        'native_CG_candidate_charge_support':None if cg_charges is None else sorted(cg_charges),
        'source_expected_channel_coverage_checked':expected is not None and expected.issubset(common),
        'native_CG_candidate_channel_coverage_checked':cg_charges is not None and cg_charges.issubset(common),
        'yukawa_only_charge_channels_not_in_T3_contraction':(
            None if target is None else sorted((y1|y2)-target)),
        'candidate_scalar_A_cross_mixing_charge_support':sorted(mixing),
        'source_charge_contract':'T3 weights refer to Y1 x Y2 x scalar-mixing intersection, not Y1/Y2 union',
        'all_original_vertices_retained_in_exact_loop':True,
    }
    if cg_entry is not None:
        info.update({
            'native_source_CG_candidate_weights':{
                str(ch['charge']):str(ch['complex_weight']) for ch in cg_entry['channels']},
            'native_source_CG_candidate_total_coefficient':cg_entry.get('total_group_coefficient'),
            'native_CG_algebraic_evidence_only_not_physical_normalization':True,
            'verified_physical_loop_multiplicity':cg_entry.get('verified_physical_loop_multiplicity'),
        })
    return info


def run(root:Path, output:Path, input_dir:Path|None=None,
        eft_dir:Path|None=None, weak_fraction:float=.01,
        convention_scan_enabled:bool=False) -> dict:
    root=root.resolve(); output=output.resolve()
    if not output.is_relative_to((root/'output/general_observable/lo_certification_direct_uv').resolve()):
        raise ValueError('Output must remain inside owned output/general_observable/lo_certification_direct_uv')
    if ((output/'all_16_certification_status.json').exists()
        or (output/'all_16_convention_scan_summary.csv').exists()
        or any((output/'models').glob('*.json'))
        or any((output/'convention_scan').glob('*.json'))):
        raise FileExistsError('Existing certification output found; use a NEW --output-dir within the owned output tree')
    if input_dir is None:
        input_dir=root/'output/general_observable/lo_direct_one_loop/provisional_inputs'
    source=root/'output/general_observable/lo_direct_one_loop'
    audits={
        'prior':_perhaps(source/'convention_batch1/integrated_convention_audit.json'),
        'portal':_perhaps(source/'source_audits/native_portal_identity_decomposition.json'),
        'charges':_perhaps(source/'source_audits/charge_channels.json'),
        'cg_weights':_perhaps(source/'source_audits/charge_resolved_loop_weights.json'),

    }
    rows=[]
    for short,key in all_models():
        result={'model':short,'status':'not_evaluated','certified':False,
                'benchmark':f'configs/benchmarks/{key}.json',
                'input':str(input_dir/(short+'.json')),
                'blocking':[]}
        try:
            bench_path=root/result['benchmark']
            inp_path=input_dir/(short+'.json')
            if not bench_path.is_file() or not inp_path.is_file():
                raise FileNotFoundError('Missing frozen source benchmark or pre-existing component input')
            bench=load(bench_path); inp=load(inp_path)
            if inp.get('model')!=short: raise ValueError('Input model id disagrees with catalogue')
            kind,alpha=short[0],int(short[2:])
            structural=validate_components(inp,kind,alpha)
            evidence=source_evidence(root,short,key,inp,bench,audits['prior'],audits['portal'],
                                   {'benchmark':bench_path})
            if not all(evidence['checks'][x] for x in
                       ('source_benchmark_matches','source_representation_matches','input_at_source_base_scale')):
                raise ValueError('Source benchmark provenance or UV input scale mismatch')
            # Source charge audit: expected charges describe the nonzero
            # Y1 x Y2 x T3MixCG topology, NOT the union of all vertices.
            rep=bench['representation']
            def matching_entry(audit):
                return next((entry for entry in (audit or {}).get('models',[])
                             if all(entry['model'][k]==rep[r] for k,r in
                                    [('dS1','d_s1'),('dS2','d_s2'),('dF','d_f'),
                                     ('alpha','alpha')])),None)
            structural.update(verify_source_charge_support(
                structural,inp,kind,alpha,
                matching_entry(audits['charges']),
                matching_entry(audits['cg_weights'])))
            direct=evaluate(inp,retain_individual_terms=True)
            if not direct['diagnostics']['uv_finite']:
                raise ValueError('The exact loop has an uncancelled UV pole')
            if not direct['diagnostics']['neutrino_mass_matrix_symmetric']:
                raise ValueError('The full UV neutrino mass is not symmetric')
            channels=partition_exact(inp,kind,alpha,direct,weak_fraction=weak_fraction)
            scan_report={'status':'not_requested'}
            if convention_scan_enabled:
                portal_report=audits['portal'] or {}
                valid_portal_report=(portal_report.get('status')==
                    'all_32_geometric_identities_representable_physical_dictionary_pending'
                    and portal_report.get('models_checked')==16
                    and portal_report.get('scalar_portal_sectors_checked')==32
                    and portal_report.get('full_tensor_identities_representable')==32)
                portal_entry=next((e for e in portal_report.get('models',[])
                                   if e.get('model')==short),None) if valid_portal_report else None
                if portal_entry is None:
                    scan_report={'status':'blocked_missing_native_portal_identity',
                                 'reason':'No source-exported native all-index portal tensor geometry'}
                elif portal_entry.get('frozen_sha256')!=digest(bench_path):
                    scan_report={'status':'blocked_stale_native_portal_benchmark_hash',
                                 'reason':'Native portal tensor source entry tied to different benchmark bytes'}
                else:
                    try:
                        scan_report=convention_scan(inp,kind,alpha,bench,portal_entry,direct,
                                                     suppressed_fraction=weak_fraction)
                        _save(output/'convention_scan'/f'{short}.json',scan_report)
                    except (ConventionError,ValueError,RuntimeError,TypeError,KeyError,ArithmeticError) as err:
                        scan_report={'status':'blocked_convention_scan',
                                     'reason':type(err).__name__+': '+str(err)}
            physically=evidence['physically_certified']
            # Even if an external input sets a certification boolean, no source
            # stage is promoted without independent cross-package witnesses.
            assert not physically
            comparison={'status':'not_requested'}
            if eft_dir is not None:
                p=eft_dir/(short+'.json')
                if p.is_file():
                    comparison=compare_same_point(direct,load(p))
                else:comparison={'status':'same_input_eft_reference_not_supplied'}
            result.update(status='exact_uv_provisional',certified=False,
                          masses_ev=direct['total']['neutrino_masses_ev'],
                          cancellation_ratio=direct['diagnostics']['cancellation_ratio_total_over_sum'],
                          observed_charge_channels=structural['observed_scalar_charge_channels'],
                          blocking=evidence['blocking_physical_conventions'],
                          convention_scan_status=scan_report['status'])
            _save(output/'models'/f'{short}.json',{
                'format':'t3-direct-uv-lo-certification-v1',
                'status':'provisional_not_physical_certification',
                'model':short,'representation':bench['representation'],
                'source_files':{
                    'benchmark':str(bench_path.relative_to(root)),
                    'benchmark_sha256':digest(bench_path),
                    'component_input':str(inp_path),
                    'component_input_sha256':digest(inp_path)},
                'EFT_two_thresholds':{
                    'UV_to_EFT1':'integrate ALL heavy BSM fermions together at mu_F',
                    'EFT1_to_SMEFT':'integrate BOTH heavy BSM scalars together at mu_S',
                    'mu_F_gev':bench['scales']['mu_fermion_threshold_gev'],
                    'mu_S_gev':bench['scales']['mu_scalar_threshold_gev'],
                    'UV_reference_mu_gev':bench['base_state']['mu_gev'],
                    'same_scale_as_EFT_threshold':False,
                    'SM_fermions_retained':True},
                'structural':structural,'source_certification':evidence,
                'exact_direct_one_loop':direct,'charge_and_suppression':channels,
                'convention_scan':{'status':scan_report['status'],
                    'report_path':('convention_scan/'+short+'.json' if scan_report['status']==
                       'conditional_exact_mass_variants_not_physical_certification' else None),
                    'reason':scan_report.get('reason')},
                'eft_comparison':comparison})
        except (ValueError,FileNotFoundError,KeyError,IndexError,TypeError,
                RuntimeError,ArithmeticError) as exc:
            result.update(status='blocked',blocking=[type(exc).__name__+': '+str(exc)])
        rows.append(result)
        print(f'{short:5s} {result["status"]} '
              + ('m3={:.6g} eV'.format(result['masses_ev'][-1]) if 'masses_ev' in result else
                 '; '.join(result['blocking'])[:100]),flush=True)
    summary={
        'format':'t3-direct-uv-lo-all16-v1',
        'counts':{
            'catalogue':len(rows),
            'exact_uv_provisional':sum(r['status']=='exact_uv_provisional' for r in rows),
            'physical_source_certified':sum(r['certified'] for r in rows),
            'blocked':sum(r['status']=='blocked' for r in rows),
            'convention_scan_completed':sum(r.get('convention_scan_status')==
               'conditional_exact_mass_variants_not_physical_certification' for r in rows),
            'convention_scan_blocked':sum(str(r.get('convention_scan_status','')).startswith('blocked_') for r in rows)},
        'benchmark_provenance':'frozen fitted_reference at base_state.mu_gev; no invented additional couplings',
        'baseline_unmodified':True,
        'models':rows,
    }
    _save(output/'all_16_certification_status.json',summary)
    if convention_scan_enabled:
        with (output/'all_16_convention_scan_summary.csv').open('w',encoding='utf-8',newline='') as fp:
            wr=csv.writer(fp)
            wr.writerow(['model','scan_status','physical_certified',
                         'baseline_m3_ev','portal_minus_m3_ev','T3_mixing_flip_m3_ev',
                         'portal_minus_relative_matrix_shift','T3_mixing_relative_matrix_shift',
                         'blocking'])
            for row in rows:
                if row.get('convention_scan_status')==                     'conditional_exact_mass_variants_not_physical_certification':
                    sc=load(output/'convention_scan'/f"{row['model']}.json")
                    v=sc['variants']
                    vals=[v['baseline_native_plus']['takagi_masses_ev'][-1],
                          v['conditional_native_minus_RGBeta_portals']['takagi_masses_ev'][-1],
                          v['conditional_opposite_T3_mixing_sign']['takagi_masses_ev'][-1],
                          sc['relative_shift_from_portal_hypothesis'],
                          sc['relative_shift_from_topology_mixing_hypothesis']]
                else:vals=[None]*5
                wr.writerow([row['model'],row.get('convention_scan_status'),False,
                             *vals,'; '.join(row['blocking'])])
    output.mkdir(parents=True,exist_ok=True)
    with (output/'all_16_summary.csv').open('w',encoding='utf-8',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow(['model','status','source_certified','m1_ev','m2_ev','m3_ev','full_over_sum','blocking'])
        for row in rows:
            wr.writerow([row['model'],row['status'],row['certified'],
                         *row.get('masses_ev',[None]*3),row.get('cancellation_ratio'),
                         '; '.join(row['blocking'])])
    return summary

# Component-input benchmark (strict unless explicitly opted into provisional mode).
ROOT = Path(__file__).resolve().parents[2]

# Identical model order, benchmark names and byte-wise SHA across both modes.
models = all_models
atomic_json = _save
source_sha256 = digest


def run_component(project: Path, physical: Path, output: Path, *, allow_uncertified: bool=False,
        retain_individual_terms: bool=True, eft_reference: Path | None=None) -> dict:
    if project.resolve()==output.resolve():
        raise ValueError('Output must be a dedicated subdirectory, not repository root')
    if not (project/"configs" / "benchmarks").is_dir():
        raise FileNotFoundError('Missing source frozen benchmark directory under '+str(project))
    output.mkdir(parents=True,exist_ok=True)
    records=[]
    for short,key in models():
        reference=project/"configs" / "benchmarks"/f'{key}.json'
        source=physical/f'{short}.json'
        status={'model':short,'source_benchmark':str(reference.relative_to(project)),
                'source_benchmark_sha256':None,'component_input':str(source),
                'status':'input_missing','reason':None,'output_file':None}
        if not reference.is_file():
            status.update(status='benchmark_missing',reason='No frozen reference benchmark')
        else:
            status['source_benchmark_sha256']=source_sha256(reference)
            benchmark=json.loads(reference.read_text(encoding='utf-8-sig'))
            expected=CLASSES[short[0]]
            rep=benchmark['representation']
            if (rep['d_s1'],rep['d_s2'],rep['d_f'],rep['alpha']) != (*expected[:3],int(short[2:])):
                status.update(status='source_mismatch',reason='Frozen representation metadata mismatch')
            elif not source.is_file():
                status['reason']='Source-derived, convention-verified component tensor input not supplied'
            else:
                try:
                    uv=json.loads(source.read_text(encoding='utf-8-sig'))
                    provenance=uv.get('provenance') or {}
                    if provenance.get('benchmark_sha256')!=status['source_benchmark_sha256']:
                        raise ValueError('Physical component input does not match frozen benchmark bytes')
                    if uv.get('model')!=short:
                        raise ValueError('Wrong model id in physical component input')
                    if provenance.get('validated_uv_component_conventions') is not True and not allow_uncertified:
                        raise ValueError('Missing explicit validation of CG, spinor and scalar-potential conventions')
                    answer=evaluate(uv,retain_individual_terms=retain_individual_terms)
                    if not answer['diagnostics']['uv_finite']:
                        raise ValueError('Uncancelled UV pole: incomplete or inconsistent source vertices')
                    answer['status']=('uv_mass_evaluated_source_certified' if
                        provenance.get('validated_uv_component_conventions') is True
                        else 'uv_mass_evaluated_uncertified_source_mapping')
                    if eft_reference is not None:
                        eft_path=eft_reference/(short+'.json')
                        if eft_path.is_file():
                            eft=json.loads(eft_path.read_text(encoding='utf-8-sig'))
                            answer['eft_comparison']=compare_same_point(answer,eft)
                        else:
                            answer['eft_comparison']={'status':'no_same_point_eft_reference'}
                    name=f'{short}_direct_one_loop.json'
                    atomic_json(output/name,answer)
                    status.update(status=answer['status'],output_file=name,reason=None,
                                  masses_ev=answer['total']['neutrino_masses_ev'],
                                  cancellation_ratio=answer['diagnostics']['cancellation_ratio_total_over_sum'])
                except (ValueError,KeyError,RuntimeError,TypeError,ArithmeticError) as err:
                    status.update(status='not_evaluable',reason=str(err))
        records.append(status)
        print(f"{short:6s} {status['status']:45s} {status['reason'] or ''}",flush=True)
    report={'purpose':'independent_UV_direct_one_loop_benchmark',
            'count':16,'evaluated':sum('uv_mass_evaluated' in v['status'] for v in records),
            'no_parameters_fabricated':True,
            'models':records,
            'limitations':('Benchmark numerical inputs and source-generated component CG tensors '
               'are distinct prerequisites. No result is marked certified without an '
               'explicit source-specific convention audit. This calculation does not '
               'include EFT matching or RGE running.')}
    atomic_json(output/'all_16_status.json',report)
    return report


def component_main() -> int:
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--project-root',type=Path,default=ROOT)
    ap.add_argument('--physical-input',type=Path,default=ROOT/'input'/'lo_direct_one_loop')
    ap.add_argument('--output',type=Path,default=ROOT/'output'/'general_observable'/'lo_direct_one_loop')
    ap.add_argument('--allow-uncertified',action='store_true',help='For explicitly provisional diagnostics only')
    ap.add_argument('--no-individual-terms',action='store_true')
    ap.add_argument('--eft-reference-dir',type=Path,help='Optional same-scale, same-benchmark 3x3 EFT mass-matrix reference directory')
    a=ap.parse_args()
    p=run_component(a.project_root,a.physical_input,a.output,allow_uncertified=a.allow_uncertified,
          retain_individual_terms=not a.no_individual_terms,eft_reference=a.eft_reference_dir)
    certified = sum(row["status"] == "uv_mass_evaluated_source_certified"
                    for row in p["models"])
    print(f"Direct UV numerical results: {p['evaluated']}/16; "
          f"physically source-certified: {certified}/16; "
          f"status: {a.output/'all_16_status.json'}")
    return 0 if p['evaluated']==16 else 2

def source_gated_main():
    parser = argparse.ArgumentParser(description="Independent source-gated direct UV benchmark")
    parser.add_argument("--project-root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--input-dir", type=Path)
    parser.add_argument("--eft-dir", type=Path)
    parser.add_argument("--weak-fraction", type=float, default=.01)
    parser.add_argument("--convention-scan", action="store_true")
    args = parser.parse_args()
    result = run(args.project_root, args.output, args.input_dir, args.eft_dir,
                 args.weak_fraction, args.convention_scan)
    return 0 if result["counts"]["physical_source_certified"] == 16 else 2

def dispatch(argv=None):
    import sys
    if argv is None:
        argv = sys.argv[1:]
    if not argv or argv[0] in ("-h", "--help"):
        print("Usage: python -m validation.direct_uv.runner components|source-gated [options]")
        return 0 if argv else 2
    mode = argv[0]
    if mode not in ('components', 'source-gated'):
        print("Unknown validation mode: " + mode, file=sys.stderr)
        return 2
    sys.argv[1:] = list(argv[1:])
    if mode == 'components': return component_main()
    if mode == 'source-gated': return source_gated_main()



# BuildT3DirectOneLoopInputs independent reference
buildt3directoneloopinputs__doc = 'Build PROVISIONAL all-16 UV Weyl-component inputs from existing Matchete CG audits.\n\nReads frozen benchmark JSONs and repository-generated group-component audits;\nnever invents UV masses or Yukawa entries. Source tensor rotation and charge\nselection are exact, but 4-component -> two-component spinor phases and the\nsource mass/potential normalization still require independent certification.\nTherefore every generated input is marked UNVERIFIED and cannot pass the\nstrict RunT3DirectOneLoop gate without an explicit convention audit.\n'
import argparse
import hashlib
import json
from pathlib import Path
import sys
from itertools import product
import numpy as np
import sympy as sp

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from validation.direct_uv.core import encoded # noqa: E402
 # noqa: E402

FLAGS={'T3Y1CG':(True,True,False),
       'T3Y2CG':(True,False,True),
       'T3MixCG':(False,False,False,True)}


def _spmat(raw):
    return sp.Matrix([[sp.sympify(z,locals={'I':sp.I}) for z in row] for row in raw])


def _cnumber(z):
    return complex(sp.N(z,16))


def _number(v):
    return complex(v['real'],v['imag']) if isinstance(v,dict) else complex(v)


def _matrix(v):
    if isinstance(v,dict):
        return np.asarray(v['real'],float)+1j*np.asarray(v['imag'],float)
    return np.asarray(v,complex)


def _rotations(analysis):
    if analysis.get('status') not in ('generator_algebra_verified_CG_basis_unverified','generator_algebra_verified','all_representations_verified',None):
        # Individual representation rows are the authoritative check.
        raise ValueError('Unknown generator audit status')
    us={1:sp.eye(1)}
    for e in analysis['representations']:
        if e.get('status')!='generator_algebra_verified':
            raise ValueError('Unverified SU(2) generator basis: '+str(e.get('dimension')))
        d=int(e['dimension'])
        U=_spmat(e['U_columns_are_weight_eigenvectors'])
        if sp.simplify(U.H*U-sp.eye(d))!=sp.zeros(d):
            raise ValueError('Nonunitary SU(2) generator diagonalization')
        us[d]=U
    if set(us)!={1,2,3}:
        raise ValueError('Expected SU(2) 1,2,3 generator rotations')
    return us


def _tensor(vertex, flags, us):
    dims=vertex['dimensions']
    if len(flags)!=len(dims):raise ValueError('Wrong CG tensor dimensions')
    maps=[us[d].conjugate() if c else us[d] for d,c in zip(dims,flags)]
    data=np.zeros(tuple(dims),complex)
    for component in vertex['components']:
        old=tuple(i-1 for i in component['indices'])
        val=sp.sympify(component['cg'],locals={'I':sp.I})
        for new in product(*(range(d) for d in dims)):
            coeff=val
            for axis in range(len(dims)):
                coeff*=maps[axis][old[axis],new[axis]]
            if coeff != 0:
                data[new]+=_cnumber(coeff)
    return data


def _charge(d,y,index):
    return (d-1)/2-index+y


def _source_hash(path:Path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def construct(case,benchmark,us,model,source_benchmark:Path,source_cg_audit:Path,
              generator_audit:Path, covariant:bool) -> dict:
    """Source-auditable provisional basis translation for the restricted fit.

    This does NOT assert equivalence of spinor mass/phase conventions to the
    live Matchete UV Lagrangian. It is deliberately not a certified result.
    """
    if not covariant:raise ValueError('Source CG tensors not SU2 covariant')
    m=case['model'];ds1,ds2,df,a=(int(m[k]) for k in ('dS1','dS2','dF','alpha'))
    info=benchmark['representation']
    if (ds1,ds2,df,a)!=(info['d_s1'],info['d_s2'],info['d_f'],info['alpha']):
        raise ValueError('Source CG model and source benchmark disagree')
    cg={name:_tensor(case['vertices'][name],f,us) for name,f in FLAGS.items()}
    o=benchmark['base_state']['ordinary']
    y1=_matrix(o['y1']);y2=_matrix(o['y2']);mf=_matrix(o['MF'])
    if y1.shape!=(3,3) or y2.shape!=(3,3) or mf.shape!=(3,3):
        raise ValueError('Invalid source flavour shape')
    v=float(benchmark['numerical']['vev_gev'])
    if v<=0:raise ValueError('Invalid source vev')
    maj=(df%2==1 and a==-1)
    nc=3*df;nf=nc if maj else 2*nc;ns=ds1+ds2
    mm=np.zeros((nf,nf),complex)
    metric=np.asarray(us[df].T*us[df],complex)
    # Matchete's self-conjugate integer-isospin fermions have a nontrivial
    # charge-pairing metric when expressed in a T3 weight basis.
    if maj:
        for r in range(3):
            for t in range(3):
                mm[r*df:(r+1)*df,t*df:(t+1)*df]=mf[r,t]*metric
    else:
        for r in range(3):
            for t in range(3):
                for w in range(df):
                    mm[r*df+w,nc+t*df+w]=mf[r,t]
                    mm[nc+t*df+w,r*df+w]=mf[r,t]
    if np.linalg.norm(mm-mm.T)>1e-9*max(1.,np.linalg.norm(mm)):
        raise ValueError('Input fermion mass not symmetric in constructed Weyl basis')
    m1=float(o['mS1Sq']);m2=float(o['mS2Sq'])
    # Source Lagrangian uses +lambda_Hi (H^dag H)(Si^dag Si), with V=-L.
    # This exact sign is provisional until tested with the UV quadratic action.
    A=np.diag([m1-float(o['lambdaH1'])*v*v/2]*ds1+
              [m2-float(o['lambdaH2'])*v*v/2]*ds2).astype(complex)
    lam=_number(o['lambdaT3'])
    for s in range(ds1):
        for t in range(ds2):
            if abs(cg['T3MixCG'][1,1,s,t])<1e-13:continue
            if abs(_charge(ds1,a/2,s)-_charge(ds2,(a+2)/2,t))>1e-12:
                raise ValueError('VEV mixing connects scalars of different electric charge')
            # L includes +lambdaT3 H^0 H^0 S1 S2^dag +h.c.
            Vcoeff=-lam*v*v*cg['T3MixCG'][1,1,s,t]/2
            A[ds1+t,s]+=Vcoeff
            A[s,ds1+t]+=Vcoeff.conjugate()
    B=np.zeros((ns,ns),complex)
    # Source frozen benchmarks contain no extra quadratic inputs. The
    # generated point is the restricted benchmark with those set to zero.
    for extra in ('lambdaHHdagS2S2','lambdaHHdagS1barS1bar',
                  'lambdaHHdagS1barS2barCross'):
        if extra in o and abs(_number(o[extra]))>0:
            raise ValueError('Nonzero additional Higgs portal requires a source CG component map: '+extra)
    for extra in ('lambdaH1Adj','lambdaH2Adj','lambdaS1Adj','lambdaS2Adj'):
        if extra in o and abs(_number(o[extra]))>0:
            raise ValueError('Nonzero adjoint portal requires component normalization: '+extra)
    # The HC of Bar[L] F^c S1 and Bar[L] F S2^dag is represented in an
    # all-left-handed Weyl basis. Complex-conjugation and chiral phases need
    # a further independent Feynman-rule check against native Matchete.
    y1dag=np.zeros((3,nf,ns),complex)
    y2plain=np.zeros((3,nf,ns),complex)
    for r in range(3):
        for f in range(df):
            q=_charge(df,(a+1)/2,f)
            for s in range(ds1):
                factor=cg['T3Y1CG'][0,f,s].conjugate()
                if abs(factor)<1e-14:continue
                if abs(q-_charge(ds1,a/2,s))>1e-11:
                    raise ValueError('Charge mismatch at Yukawa1 vertex')
                index=r*df+f if maj else nc+r*df+f
                y1dag[:,index,s]+=np.conjugate(y1[:,r])*factor
            for s in range(ds2):
                factor=cg['T3Y2CG'][0,f,s].conjugate()
                if abs(factor)<1e-14:continue
                if abs(q-_charge(ds2,(a+2)/2,s))>1e-11:
                    raise ValueError('Charge mismatch at Yukawa2 vertex')
                if maj:
                    for j in range(df):
                        y2plain[:,r*df+j,ds1+s]+=np.conjugate(y2[:,r])*factor*metric[f,j]
                else:
                    y2plain[:,r*df+f,ds1+s]+=np.conjugate(y2[:,r])*factor
    provenance={
        'benchmark_path':str(source_benchmark),
        'benchmark_sha256':_source_hash(source_benchmark),
        'cg_support_path':str(source_cg_audit),
        'cg_support_sha256':_source_hash(source_cg_audit),
        'generator_analysis_path':str(generator_audit),
        'generator_analysis_sha256':_source_hash(generator_audit),
        'cg_generator_covariance_checked':True,
        'validated_uv_component_conventions':False,
        'unverified_items':['source lambdaT3 mixing normalization/sign',
                            'Matchete four-spinor to Weyl phase convention',
                            'self-conjugate fermion charge-pairing phase',
                            'extra symmetry-allowed Yukawas/quadratics not supplied by the restricted benchmark'],
        'input_assumptions':['frozen fitted_reference benchmark evaluated at base_state.mu_gev',
                             'all unspecified UV general-coupling extras set to zero',
                             'source Yukawas at the same UV scale; no RGE running']}
    return {'model':model,'renormalization_scale_gev':float(benchmark['base_state']['mu_gev']),
            'provenance':provenance,'fermion_mass_gev':encoded(mm),
            'scalar_A_gev2':encoded(A),'scalar_B_gev2':encoded(B),
            'vertices':[{'name':'y1_HC','conjugate':encoded(y1dag)},
                        {'name':'y2_HC','field':encoded(y2plain)}],
            'suppression_mass_ratios':{'max_scalar_mass_over_min_fermion_mass':
                float(np.sqrt(max(np.linalg.eigvalsh(A)))/min(np.linalg.svd(mf)[1])),
                'mS1Sq_over_MFminSq':m1/min(np.linalg.svd(mf)[1])**2,
                'mS2Sq_over_MFminSq':m2/min(np.linalg.svd(mf)[1])**2}}


def main():
    ap=argparse.ArgumentParser(description=buildt3directoneloopinputs__doc)
    ap.add_argument('--project-root',type=Path,default=ROOT)
    ap.add_argument('--audit-dir',type=Path,default=None)
    ap.add_argument('--output',type=Path,default=ROOT/'input'/'lo_direct_one_loop')
    args=ap.parse_args()
    proj=args.project_root
    audit=args.audit_dir or (proj/'Reports'/'output'/'full'/'multiplicity')
    cp=audit/'component_support_audit.json'
    gp=audit/'matchete_generator_analysis.json'
    cv=audit/'cg_covariance_audit.json'
    for p in (cp,gp,cv):
        if not p.is_file():ap.error('Missing source audit file: '+str(p))
    cases=json.loads(cp.read_text(encoding='utf-8'))
    analysis=json.loads(gp.read_text(encoding='utf-8'))
    covariance=json.loads(cv.read_text(encoding='utf-8'))
    if cases.get('errors') or len(cases.get('cases',[]))!=16:
        ap.error('CG source does not have 16 error-free models')
    if covariance.get('status')!='cg_generator_covariance_verified':
        ap.error('CG covariance was not verified')
    us=_rotations(analysis)
    lookup={tuple(case['model'][k] for k in ('dS1','dS2','dF','alpha')):case
            for case in cases['cases']}
    valid={tuple((m['model'][k] for k in ('dS1','dS2','dF','alpha'))):m['all_covariant']
           for m in covariance['models']}
    problems=[]
    for short,key in models():
        dims=CLASSES[short[0]][:3]+(int(short[2:]),)
        bench=proj/"configs" / "benchmarks"/(key+'.json')
        try:
            case=lookup[dims]
            base=json.loads(bench.read_text(encoding='utf-8-sig'))
            obj=construct(case,base,us,short,bench,cp,gp,bool(valid.get(dims)))
            atomic_json(args.output/(short+'.json'),obj)
            print(short,'provisional component input built; NOT source-certified')
        except (ValueError,KeyError,IndexError,OSError,TypeError) as e:
            problems.append({'model':short,'error':str(e)})
            print(short,'BLOCKED:',e)
    atomic_json(args.output/'build_status.json',{'count':16,'failed':problems,
                'all_inputs_certified':False})
    return 2 if problems else 0

# Native source charge audit preparation for provisional UV input construction
import argparse
import json
from pathlib import Path
from typing import Any

from validation.direct_uv.charge_basis import analyse as analyse_generators
from validation.direct_uv.charge_basis import auditt3_charge_spectrum_audit as audit_spectrum
from validation.direct_uv.charge_basis import auditt3_charge_channels_audit as audit_channels
from validation.direct_uv.charge_basis import audit as audit_covariance
from validation.direct_uv.charge_basis import run as resolve_weights

EXPECTED_CG_NAMES = frozenset(("T3Y1CG", "T3Y2CG", "T3MixCG"))
EXPECTED_COUNT = 16


def generator_candidate() -> dict[str, Any]:
    """Generators from checked-in test fixtures, *not* a live Matchete probe.

    Source: tests/test_t3_matchete_generator_analysis.py.
    Original ordering is G1, G2(Cartan), G3; SU(2) positive orientation uses
    G1, G3, G2 in AnalyseMatcheteGenerators and VerifyT3CGCovariance.
    """
    return {
        "status": "candidate_from_repository_test_fixtures_not_live_export",
        "candidate_provenance": "tests/test_t3_matchete_generator_analysis.py",
        "generator_basis_is_live_export": False,
        "representations": [
            {
                "dimension": 2,
                "generators_input_form": [
                    [["0", "1/2"], ["1/2", "0"]],
                    [["1/2", "0"], ["0", "-1/2"]],
                    [["0", "-I/2"], ["I/2", "0"]],
                ],
            },
            {
                "dimension": 3,
                "generators_input_form": [
                    [["0", "0", "0"], ["0", "0", "I"], ["0", "-I", "0"]],
                    [["0", "0", "-I"], ["0", "0", "0"], ["I", "0", "0"]],
                    [["0", "I", "0"], ["-I", "0", "0"], ["0", "0", "0"]],
                ],
            },
        ],
    }


def _load(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise ValueError(f"Missing required file: {path}")
    obj = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(obj, dict):
        raise ValueError(f"Expected JSON object: {path}")
    return obj


def _model_key(obj: dict[str, Any], names: tuple[str, ...]) -> tuple[int, ...]:
    return tuple(int(obj[name]) for name in names)


def verify_source_inventory(
    project_root: Path, cg_root: Path, components: dict[str, Any]
) -> list[tuple[int, int, int, int]]:
    """Cross-check every export and existing component audit against frozen inputs.

    Prevents accidental acceptance of 16 duplicated/wrong-alpha outputs, even
    if the upstream audit reported 16 records and no parse failures.
    """
    benchmark_dir = project_root / "configs" / "benchmarks"
    benchmarks = sorted(benchmark_dir.glob("T3_*.json"))
    if len(benchmarks) != EXPECTED_COUNT:
        raise ValueError(f"Expected 16 frozen benchmarks, found {len(benchmarks)}")
    source_keys: set[tuple[int, int, int, int]] = set()
    for path in benchmarks:
        representation = _load(path)["representation"]
        expected = _model_key(representation, ("d_s1", "d_s2", "d_f", "alpha"))
        exported = _load(cg_root / path.stem / "uv_cg_registry.json")
        if exported.get("status") != "Success":
            raise ValueError(f"Native CG export not successful: {path.stem}")
        got = _model_key(exported["metadata"], ("dS1", "dS2", "dF", "alpha"))
        if got != expected:
            raise ValueError(f"CG metadata mismatch for {path.stem}: {got} != {expected}")
        names = [str(x["Name"]).split("`")[-1] for x in exported["CGRegistry"]]
        if set(names) != EXPECTED_CG_NAMES or len(names) != 3:
            raise ValueError(f"Unexpected/duplicate native CG tensors for {path.stem}: {names}")
        if got in source_keys:
            raise ValueError(f"Duplicate native model: {got}")
        source_keys.add(got)
    if components.get("errors"):
        raise ValueError("Existing component audit contains errors")
    cases = components.get("cases")
    if not isinstance(cases, list) or len(cases) != EXPECTED_COUNT:
        raise ValueError("Existing component audit must contain exactly 16 cases")
    audit_keys = [_model_key(c["model"], ("dS1", "dS2", "dF", "alpha")) for c in cases]
    if len(set(audit_keys)) != EXPECTED_COUNT or set(audit_keys) != source_keys:
        raise ValueError("Component-audit metadata does not match the frozen 16-model input set")
    for case in cases:
        if set(case["vertices"]) != EXPECTED_CG_NAMES:
            raise ValueError("One or more native CG vertices are absent from component audit")
    return sorted(source_keys)


def _write_new_or_identical(path: Path, obj: dict[str, Any]) -> None:
    """Never silently overwrite any pre-existing source or numerical evidence."""
    contents = json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if path.read_text(encoding="utf-8-sig") == contents:
            return
        raise FileExistsError(f"Refusing to overwrite a different existing audit: {path}")
    # Exclusive creation prevents accidental overwriting by concurrent runs.
    with path.open("x", encoding="utf-8") as f:
        f.write(contents)


def run_charge_audits(project_root: Path, cg_root: Path, audit_dir: Path) -> dict[str, Any]:
    components = _load(audit_dir / "component_support_audit.json")
    expected = verify_source_inventory(project_root, cg_root, components)
    print(f"Native CG registry metadata independently checked: {len(expected)}/16")

    spectrum = audit_spectrum(components)
    charges = audit_channels(spectrum)
    if len(spectrum["models"]) != EXPECTED_COUNT or len(charges["models"]) != EXPECTED_COUNT:
        raise ValueError("Spectrum/charge inventory incomplete")
    _write_new_or_identical(audit_dir / "charge_spectrum_audit.json", spectrum)
    _write_new_or_identical(audit_dir / "charge_channels.json", charges)
    print("Charge spectra and allowed channels: 16/16 (not physical loop multiplicities)")

    candidate = generator_candidate()
    analysis = analyse_generators(candidate)
    if any(row["status"] != "generator_algebra_verified" for row in analysis["representations"]):
        raise ValueError("Repository test-fixture generators failed SU(2) algebra checks")
    _write_new_or_identical(audit_dir / "generator_candidate_probe.json", candidate)
    _write_new_or_identical(audit_dir / "matchete_generator_analysis.json", analysis)
    covariance = audit_covariance(components, candidate)
    _write_new_or_identical(audit_dir / "cg_covariance_audit.json", covariance)
    if (covariance.get("status") != "cg_generator_covariance_verified" or
        len(covariance.get("models", [])) != EXPECTED_COUNT or
        not all(row.get("all_covariant") is True for row in covariance["models"])):
        raise ValueError(
            "Candidate generators are NOT verified against all 16 native CG tensors. "
            "See cg_covariance_audit.json. No charge weights were produced."
        )
    print("SU(2) generator-candidate covariance against source Matchete CGs: 16/16")
    weights = resolve_weights(components, analysis, covariance, charges)
    if len(weights.get("models", [])) != EXPECTED_COUNT:
        raise ValueError("Charge-resolved CG contraction inventory incomplete")
    _write_new_or_identical(audit_dir / "charge_resolved_loop_weights.json", weights)
    print("Charge-resolved CG coefficients: 16/16 (not normalized physical UV masses)")
    return {"models": len(expected), "covariant": True, "physical_normalization_certified": False}


def charge_audit_main() -> int:
    p = argparse.ArgumentParser(description=buildt3directoneloopinputs__doc)
    p.add_argument("--project-root", type=Path, default=Path.cwd())
    p.add_argument("--cg-root", type=Path)
    p.add_argument("--audit-dir", type=Path)
    a = p.parse_args()
    project = a.project_root.resolve()
    cg_root = a.cg_root or project / "output/general_observable/lo_direct_one_loop/source_cg_all16"
    audit_dir = a.audit_dir or project / "output/general_observable/lo_direct_one_loop/source_audits"
    try:
        run_charge_audits(project, cg_root.resolve(), audit_dir.resolve())
    except (OSError, ValueError, KeyError, TypeError, IndexError) as exc:
        p.exit(2, f"BLOCKED: {exc}\n")
    print("Status: source CG charge audit complete; physical UV vertex conventions pending")
    return 0


def _v59_entry_BuildT3DirectOneLoopInputs():
    raise SystemExit(main())


if __name__ == "__main__":
    raise SystemExit(dispatch())

