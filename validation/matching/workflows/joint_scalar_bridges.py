"""Independent validation calculations: joint scalar bridges.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import json
from pathlib import Path
import sys
from RGE.running.intermediate.CertifiedFermionBoundaryAdapter import adapt_chat1_boundary
from validation.matching.joint_scalar.adapter import ALL_MODELS
from validation.matching.joint_scalar.adapter import load_input
from validation.matching.joint_scalar.adapter import normalize_model
from validation.matching.joint_scalar.adapter import save_input
from validation.matching.joint_scalar.fermion_boundary_bridge import BRIDGE_FORMAT
from validation.matching.joint_scalar.fermion_boundary_bridge import load_eft1_endpoint
from validation.matching.joint_scalar.fermion_boundary_bridge import load_release_manifest
from validation.matching.joint_scalar.fermion_boundary_bridge import load_source
from validation.matching.joint_scalar.fermion_boundary_bridge import slug
from validation.matching.joint_scalar.fermion_boundary_bridge import write_provisional_source
from validation.matching.workflows.RunT3JointScalarMatching import compute
from validation.rge.source_response.ProvisionalSourceKernel import MODELS
from validation.rge.source_response.ProvisionalSourceKernel import tag
from validation.rge.source_response.ProvisionalSourceKernel import SourceKernelError
from validation.rge.source_response.SourceBackedEFT1Batch import read_json
from validation.rge.source_response.SourceBackedEFT1Batch import digest
from validation.rge.source_response.IntegratedEFT1JointScalarBridge import FORMAT
from validation.rge.source_response.IntegratedEFT1JointScalarBridge import CONTRACT_FORMAT
from validation.rge.source_response.IntegratedEFT1JointScalarBridge import contracts
from validation.rge.source_response.IntegratedEFT1JointScalarBridge import evaluate

# AdaptCertifiedEFT1Boundary reference
adapt_certifiedeft1_boundary_ROOT=Path(__file__).resolve().parents[3]




def adapt_certifiedeft1_boundary_main(argv=None):
    p=argparse.ArgumentParser(description='Validate and merge Chat1 certified canonical tensor + EFT1 couplings into one file.')
    p.add_argument("--chat1", type=Path, required=True)
    p.add_argument("--eft1-couplings", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a=p.parse_args(argv)
    with a.chat1.open(encoding="utf-8-sig") as f:
        chat1=json.load(f)
    with a.eft1_couplings.open(encoding="utf-8-sig") as f:
        eft1=json.load(f)
    result=adapt_chat1_boundary(chat1,eft1)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open("x", encoding="utf-8") as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write("\n")
    print("Created certified boundary",a.output)
    return 0

# BridgeT3JointScalarEFT1 reference
bridget3_joint_scalareft1_ROOT = Path(__file__).resolve().parents[3]






DEFAULT_RELEASE = (bridget3_joint_scalareft1_ROOT / 'output/general_observable/lo_fermion_boundary/releases/'
                   'source_021dcc1e8fe8ba0f')
SAFE_OUTPUT = (bridget3_joint_scalareft1_ROOT / 'output/general_observable/lo_joint_scalar_matching').resolve()
DEFAULT_OUTPUT = SAFE_OUTPUT / 'fermion_boundary_bridge_v1'


def bridget3_joint_scalareft1_main(argv=None) -> int:
    p=argparse.ArgumentParser(description='Bridge all-16 read-only fermion-first source release to joint scalar matching.\n\nWithout --endpoint-dir, only exports an *uncertified formal muF tensor audit*.\nWith --endpoint-dir, requires a separately signed/checked normalized muS EFT1\nhandoff, then runs the EXISTING joint-scalar engine at one scalar threshold.\nNo fermion threshold, EFT1 evolution, or scalar EFT2 is executed here.\n')
    p.add_argument('--release-dir',type=Path,default=DEFAULT_RELEASE,
                   help='Existing read-only fermion-first 16-model source release')
    p.add_argument('--endpoint-dir',type=Path,
                   help='Optional independent full EFT1 muS endpoint JSON/NPZ handoffs')
    p.add_argument('--output-dir',type=Path,default=DEFAULT_OUTPUT)
    p.add_argument('--model',help='Single model (default all 16)')
    args=p.parse_args(argv)
    selected=[normalize_model(args.model)] if args.model else list(ALL_MODELS)
    dest=args.output_dir.resolve()
    if dest != SAFE_OUTPUT and SAFE_OUTPUT not in dest.parents:
        p.error(f'Output must remain inside {SAFE_OUTPUT}')
    if (dest/'summary.json').exists():
        p.error('Output summary exists. Use a new --output-dir to preserve previous results.')
    # Existing release and endpoints are read-only; never write there.
    try:
        source_files=load_release_manifest(args.release_dir)
    except (OSError,ValueError,KeyError,TypeError) as err:
        p.error(f'Invalid source release: {err}')
    dest.mkdir(parents=True,exist_ok=True)
    reports=[]
    for model in selected:
        row={'model':model,'source_file':str(source_files[model]),
             'status':'blocked','physical_full_one_loop_certified':False}
        try:
            source=load_source(source_files[model],expected_model=model)
            row.update({'source_boundary_sha256':source.hash,
                'mu_f_gev':source.mu_f_gev,
                'n_formal_source_PL_contributions':len(source.source_indices),
                'nonzero_formal_LLSS_components':int((abs(source.raw)>0).sum()),
                'source_GammaCC_Weyl_certified':source.normalization_certified})
            formal=dest/'muF_formal_sources'/f'{slug(model)}.npz'
            write_provisional_source(formal,source)
            row['formal_muF_npz']=str(formal)
            if args.endpoint_dir is None:
                row['status']='formal_muF_exported__muS_endpoint_missing__normalization_open'
                row['blockers']=[
                    'absolute signed GammaCC to Weyl normalization not certified in source release',
                    'no independently renormalized full EFT1 tensors at common muS',
                    'independent complete finite scalar matching not certified']
            else:
                endpoint=Path(args.endpoint_dir).resolve()/f'{slug(model)}.json'
                if not endpoint.is_file():
                    raise ValueError(f'missing EFT1 endpoint metadata {endpoint}')
                inp=load_eft1_endpoint(endpoint,source)
                meta=save_input(dest/'normalized_muS_inputs'/f'{slug(model)}.json',inp)
                # Exercise the actual stable public JSON/NPZ adapter, not a parallel math kernel.
                reloaded=load_input(meta)
                result=compute(reloaded)
                result['joint_scalar_bridge']={
                    'source_boundary_sha256':source.hash,
                    'endpoint_metadata_path':str(endpoint),
                    'source_resolved_PL_terms':len(source.source_indices),
                    'independent_normalization_evidence_declared':True,
                    'physical_full_one_loop_matching_certified':False}
                target=dest/'candidate_C5'/f'{slug(model)}_c5.json'
                target.parent.mkdir(parents=True,exist_ok=True)
                target.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
                row.update({'status':'conditional_joint_scalar_bubble_candidate',
                            'normalized_input':str(meta),'C5_result':str(target),
                            'mu_s_gev':inp.mu_s_gev,
                            'weinberg_projection_residual':result['weinberg_projection_residual'],
                            'blockers':['complete full-theory finite one-loop scalar matching not independently certified']})
        except (OSError,ValueError,KeyError,IndexError,TypeError,RuntimeError) as err:
            row['status']='blocked'
            row['error']=f'{type(err).__name__}: {err}'
        reports.append(row)
        print(f'{model}: {row["status"]}',flush=True)
        if 'error' in row:
            print('  '+row['error'],flush=True)
    n_ready=sum(x['status']=='conditional_joint_scalar_bubble_candidate' for x in reports)
    n_formal=sum('formal_muF_npz' in x for x in reports)
    n_blocked=sum(x['status']=='blocked' for x in reports)
    summary={'format':BRIDGE_FORMAT,'source_release':str(Path(args.release_dir).resolve()),
             'eft1_endpoint_dir':str(Path(args.endpoint_dir).resolve()) if args.endpoint_dir else None,
             'models_requested':len(selected),'source_muF_exported':n_formal,
             'conditional_matching_candidates':n_ready,'blocked_count':n_blocked,
             'physical_C5_certified':False,
             'status':('FormalMuFSourceAuditOnly' if args.endpoint_dir is None and n_blocked==0
                       else 'CandidateMatchingCompleted' if args.endpoint_dir is not None and n_ready==len(selected)
                       else 'ExplicitModelBlockers'),
             'sequence':'UV -> all F at muF -> EFT1(S1,S2) -> both scalars at one muS -> SMEFT',
             'single_scalar_threshold_only':True,
             'models':reports}
    (dest/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('Summary:',dest/'summary.json',flush=True)
    return 2 if n_blocked or (args.endpoint_dir is not None and n_ready!=len(selected)) else 0

# RunIntegratedEFT1JointScalarBridge reference
run_integratedeft1_joint_scalar_bridge_ROOT=Path(__file__).resolve().parents[3]






RELEASE=Path('output/general_observable/lo_fermion_boundary/releases/source_021dcc1e8fe8ba0f')
OUTPUT=Path('output/general_observable/lo_eft1_mixing/integrated_eft1_joint_v1')


def run_integratedeft1_joint_scalar_bridge_main(argv=None) -> int:
    parser=argparse.ArgumentParser(description='All-16 conditional EFT1 seven-term source + one two-scalar threshold.\n\nWithout --coupling-root and --background-root: write 16 source-checked input\ncontracts, no physical numbers.  With BOTH roots: validate all external tensors\nbefore exclusive writes, then output one conditional O(hbar) result per model.\n')
    parser.add_argument('--release-root',type=Path,default=RELEASE)
    parser.add_argument('--coupling-root',type=Path,default=None,
                        help='Read-only <tag>/couplings.json, exact source SHA in each file')
    parser.add_argument('--background-root',type=Path,default=None,
                        help='Read-only <tag>.json + <tag>.npz, same muS / quartics')
    parser.add_argument('--output-root',type=Path,default=OUTPUT)
    parser.add_argument('--model',choices=MODELS)
    parser.add_argument('--trajectory-points',type=int,default=21)
    parser.add_argument('--check-only',action='store_true')
    a=parser.parse_args(argv)
    if (a.coupling_root is None)!=(a.background_root is None):
        parser.error('--coupling-root and --background-root must be supplied together')
    out=a.output_root.resolve()
    allowed=(run_integratedeft1_joint_scalar_bridge_ROOT/'output/general_observable/lo_eft1_mixing').resolve()
    if out==allowed or allowed not in out.parents:
        parser.error(f'Outputs restricted to a NEW subdirectory under {allowed}')
    release=a.release_root.resolve()
    source_summary=read_json(release/'summary.json')
    if source_summary.get('format') != 't3-lo-fermion-boundary-source-resolved-provisional-v1' or \
       source_summary.get('n_models_verified') != 16 or \
       source_summary.get('absolute_spinor_normalization_certified') is not False or \
       source_summary.get('physical_eft1_workers_must_reject_this_as_certified_input') is not True:
        raise SourceKernelError('Source release certification/format changed; must re-audit')
    records=source_summary.get('models')
    if not isinstance(records,list) or len(records)!=16 or \
       {r.get('model') for r in records}!=set(MODELS):
        raise SourceKernelError('Expected exactly the sixteen known fermion-first boundaries')
    by_model={r['model']:r for r in records}
    selected=[a.model] if a.model else list(MODELS)
    numerical=a.coupling_root is not None
    prepared=[]
    rows=[]
    for model in selected:
        s=by_model[model]
        path=Path(s['path'])
        if path!=Path(tag(model))/'boundary.json':
            raise SourceKernelError(f'{model}: unsafe or unexpected release path')
        full=release/path
        boundary=read_json(full)
        if boundary.get('model')!=model or \
           len(boundary.get('sources',[]))!=s['PL_sources'] or \
           boundary.get('mu_F_gev')!=s['mu_F_gev']:
            raise SourceKernelError(f'{model}: source release manifest does not match boundary')
        sha=digest(full)
        contract=contracts(boundary,sha)
        prepared.append((out/tag(model)/'integrated_input_contract.json',contract))
        row={'model':model,'source_boundary_sha256':sha,
             'source_count':len(boundary['sources']),
             'status':'CrossWorkstreamContractOnly_MissingActualCouplingsAndScalarBackgrounds'}
        if numerical:
            coupling_path=a.coupling_root/tag(model)/'couplings.json'
            background_path=a.background_root/f'{tag(model)}.json'
            result=evaluate(full,coupling_path,background_path,
                            trajectory_points=a.trajectory_points)
            prepared.append((out/tag(model)/'conditional_eft1_joint_scalar.json',result))
            row['status']=result['status']
            row['quartic_scale_cancellation_residual']=result['quartic_muS_log_cancellation_relative_residual']
            row['full_SU2_quartic_residual']=result['full_SU2_quartic_residual']
            row['full_SU2_bubble_residual']=result['full_SU2_joint_bubble_residual']
        rows.append(row)
    summary={'format':FORMAT,'status':('ConditionalAllModelsProcessed_NotPhysicalC5' if numerical else
            'AllSourceBackedContractsPrepared_NoPhysicalInputs'),
            'source_release_summary_sha256':digest(release/'summary.json'),
            'model_count':len(rows),'models_evaluated_conditionally':len(rows) if numerical else 0,
            'physical_C5_computed':False,'GammaCC_factor':None,
            'seven_term_eft1_running_included':numerical,
            'one_joint_two_scalar_threshold_included':numerical,
            'source_boundary_contains_tree_LLSS_only':True,
            'hard_fermion_one_loop_matching_included':False,
            'complete_dim5_operator_inventory_certified':False,
            'renormalization_convention':'(1/2) C5 (L.H)(L.H); MSbar; real scalar quartic V=lambda*phi4/4!',
            'models':rows}
    prepared.append((out/'summary.json',summary))
    if a.check_only:
        print(json.dumps(summary,indent=2,allow_nan=False));return 0
    if out.exists():
        raise FileExistsError('Refusing existing output directory; choose a new --output-root')
    # Every model has been validated before writing anything.
    out.mkdir(parents=True,exist_ok=False)
    for path,obj in prepared:
        path.parent.mkdir(parents=True,exist_ok=True)
        with path.open('x',encoding='utf8') as stream:
            json.dump(obj,stream,indent=2,allow_nan=False)
            stream.write('\n')
    print(f'Wrote {len(rows)} '+('conditional joint EFT1 results' if numerical else
                                'cross-workstream input contracts')+f' to {out}')
    print('Physical C5 computed: false; signed GammaCC, hard F and full EFT1 physical inputs unverified')
    return 0


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('AdaptCertifiedEFT1Boundary', 'BridgeT3JointScalarEFT1', 'RunIntegratedEFT1JointScalarBridge')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.matching.workflows.joint_scalar_bridges <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'AdaptCertifiedEFT1Boundary':
        raise SystemExit(adapt_certifiedeft1_boundary_main())
    elif check == 'BridgeT3JointScalarEFT1':
        raise SystemExit(bridget3_joint_scalareft1_main())
    elif check == 'RunIntegratedEFT1JointScalarBridge':
        try:
            raise SystemExit(run_integratedeft1_joint_scalar_bridge_main())
        except (SourceKernelError, ValueError, KeyError, FileNotFoundError, FileExistsError, RuntimeError, ImportError) as error:
            print('BLOCKED:', error, file=sys.stderr)
            raise SystemExit(2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
