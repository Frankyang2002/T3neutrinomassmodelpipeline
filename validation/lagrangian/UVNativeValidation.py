"""Native CG, triplet coordinate, and symbolic UV closure checks.

Each mode retains its original evidence scope and arguments.
"""
from __future__ import annotations

from collections import defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path
from typing import Any
import argparse
import json
import os
import re
import subprocess
import sympy as sp
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from validation.conventions.group_factors import QuarticActionIdentity as ACTION

# Live Matchete CG inventory and cross-model consistency, with physical bridge gate.

def exact_number(raw: str) -> sp.Expr:
    """Read only exact finite Wolfram-style numeric constants from CG exports."""
    if not isinstance(raw, str) or len(raw)>512:
        raise ValueError('Malformed native CG scalar')
    s=raw.strip().replace('Sqrt[','sqrt(').replace(']',')').replace('^','**')
    if not re.fullmatch(r'[\d\s+\-*/().sqrtI]+',s) or re.search(r'\d+\.\d+',s):
        raise ValueError('Non-exact or unsupported native scalar: '+repr(raw))
    try: v=sp.sympify(s,locals={'sqrt':sp.sqrt,'I':sp.I},evaluate=True)
    except (sp.SympifyError,ValueError,TypeError,SyntaxError) as exc:
        raise ValueError('Could not parse native CG scalar: '+repr(raw)) from exc
    if v.has(sp.Float) or v.free_symbols or v.is_finite is not True:
        raise ValueError('Non-exact or non-finite native CG scalar')
    return v


def exact_zero(v: sp.Expr) -> bool:
    return sp.simplify(v)==0

MODELS = {
    'A': {-4: (1,3,2), -2: (1,3,2), 0: (1,3,2)},
    'B': {-3: (2,2,1), -1: (2,2,1), 1: (2,2,1)},
    'C': {-3: (2,2,3), -1: (2,2,3), 1: (2,2,3)},
    'D': {-2: (3,1,2), 0: (3,1,2), 2: (3,1,2)},
    'E': {-4: (3,3,2), -2: (3,3,2), 0: (3,3,2), 2: (3,3,2)},
}
QUARTICS = {'A': {-4:0,-2:5,0:5}, 'B':{-3:1,-1:7,1:1},
            'C':{-3:1,-1:7,1:1}, 'D':{-2:5,0:5,2:0},
            'E':{-4:0,-2:6,0:6,2:0}}
LABELS = [f'{f}_{"m" if a < 0 else "p"}{abs(a)}' for f in MODELS for a in MODELS[f]]
SCRIPT = ROOT/'validation/lagrangian/NativeUVValidation.wl'
OUT = ROOT/'Reports/output/workstream_a/native_cg_bridge'
EVIDENCE = ROOT/'Reports/output/workstream_a/exact_uv_equivalence/exact_uv_equivalence.json'
FINAL = ROOT/'Reports/output/workstream_a/final_uv_evidence/final_uv_evidence.json'
CLOSURE = ROOT/'Reports/output/workstream_a/uv_closure_stage/uv_closure_stage.json'
ST23 = ROOT/'output/general_t3_stage22/stage23_quartic_prefactor_candidates.json'
ST27 = ROOT/'output/general_t3_stage22/stage27_triplet_generator_witness.json'
ST28 = ROOT/'output/general_t3_stage22/stage28_live_rgbeta_triplet_structure.json'
RGBETA_SOURCE = ROOT/'RGE/running/rgbeta/T3RGBetaModel.wl'
CG_KEYS = ('Yukawa1', 'Yukawa2', 'TopologyHHSS')
STATUS = 'LiveMatcheteBaselineCGsPassedRGBetaPhysicalBridgeUncertified'


def require(ok: bool, msg: str) -> None:
    if not ok:
        raise ValueError(msg)


def read(path: Path) -> dict[str, Any]:
    require(path.is_file(), 'Missing prerequisite: '+str(path))
    with path.open(encoding='utf-8') as handle:
        obj=json.load(handle)
    require(isinstance(obj,dict), f'Malformed JSON: {path}')
    return obj


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def model_specs(label: str) -> tuple[str,int,tuple[int,int,int]]:
    require(label in LABELS,'Unknown model '+label)
    family, tag=label.split('_')
    alpha=(-1 if tag.startswith('m') else 1)*int(tag[1:])
    return family,alpha,MODELS[family][alpha]


def expected_shape(d1: int, d2: int, df: int, key: str) -> list[int]:
    if key=='Yukawa1': return [x for x in (2,df,d1) if x>1]
    if key=='Yukawa2': return [x for x in (2,df,d2) if x>1]
    if key=='TopologyHHSS': return [x for x in (2,2,d1,d2) if x>1]
    raise ValueError('Unknown CG type')


def flatten_cg(record: dict[str,Any], dims: list[int], label: str) -> tuple[sp.Expr,...]:
    require(record.get('dimensions')==dims, label+': incorrect component dimensions')
    n=sp.prod(dims)
    raw=record.get('components_inputform')
    require(isinstance(raw,list) and len(raw)==n and record.get('component_count')==n,
            label+': incorrect component count')
    require(record.get('tensor_accessor')=='Matchete`GetCGTensor'
            and record.get('source')=='live registered Matchete CG'
            and record.get('registered_in_assembled_interaction') is True,
            label+': no proof of registered native tensor')
    vals=tuple(exact_number(str(x)) for x in raw)
    require(any(not exact_zero(x) for x in vals),label+': zero CG tensor')
    return vals


def norm_sq(xs: tuple[sp.Expr,...]) -> sp.Expr:
    val=sp.simplify(sum(sp.conjugate(x)*x for x in xs))
    require(val.is_positive is True, 'Non-positive CG Hermitian norm')
    return val


def projectively_equal(xs:tuple[sp.Expr,...],ys:tuple[sp.Expr,...])->bool:
    if len(xs)!=len(ys):return False
    k=next((i for i,v in enumerate(xs) if not exact_zero(v)),None)
    if k is None or exact_zero(ys[k]):return False
    return all(exact_zero(sp.simplify(xs[i]*ys[k]-ys[i]*xs[k])) for i in range(len(xs)))


def hh_symmetric(flat: tuple[sp.Expr,...], dims: list[int]) -> bool:
    # Native first two slots are the identical Higgs doublets.
    assert dims[:2]==[2,2]
    strides=[]
    for i in range(len(dims)):
        p=1
        for d in dims[i+1:]:p*=d
        strides.append(p)
    for idx in product(*(range(d) for d in dims)):
        flipped=(idx[1],idx[0],*idx[2:])
        a=sum(i*s for i,s in zip(idx,strides))
        b=sum(i*s for i,s in zip(flipped,strides))
        if not exact_zero(flat[a]-flat[b]): return False
    return True


def check_model(label:str, report:dict[str,Any]) -> tuple[dict[str,Any],dict[str,tuple[sp.Expr,...]]]:
    f,a,(d1,d2,df)=model_specs(label)
    require(report.get('format')=='t3-workstream-a-live-baseline-cg-v1'
            and report.get('status')=='LiveRegisteredBaselineCGsCaptured'
            and report.get('model')==label
            and report.get('dimensions')==[d1,d2,df]
            and report.get('alpha')==a
            and report.get('full_matchete_check_passed') is True
            and report.get('indexed_flavour_mf') is True
            and report.get('quartics_included')==QUARTICS[f][a]
            and report.get('extra_yukawas_included')==int(a in (-2,0) and f in ('A','D','E'))
            and report.get('rgbeta_component_basis_aligned') is False
            and report.get('signed_physical_coupling_map_certified') is False
            and report.get('matching_performed') is False,
            f'{label}: malformed/unverified native CG report')
    cg=report.get('native_tensors')
    require(isinstance(cg,dict) and set(cg)==set(CG_KEYS),label+': expected 3 native CGs')
    tensors={}
    gram={}
    for key in CG_KEYS:
        expected={'Yukawa1':'T3Y1CG','Yukawa2':'T3Y2CG','TopologyHHSS':'T3MixCG'}[key]
        require(cg[key].get('symbol')==expected, f'{label}: unexpected native symbol for {key}')
        dims=expected_shape(d1,d2,df,key)
        tensors[key]=flatten_cg(cg[key],dims,f'{label}/{key}')
        gram[key]=str(norm_sq(tensors[key]))
    require(hh_symmetric(tensors['TopologyHHSS'],expected_shape(d1,d2,df,'TopologyHHSS')),
            label+': HH exchange symmetry failed for live topology tensor')
    return ({'model':label,'dimensions':[d1,d2,df],
             'registered_baseline_cg_count':3,'component_count':sum(map(len,tensors.values())),
             'native_gram_norms':gram,'higgs_exchange_symmetric':True,
             'matchete_builder_passed':True},tensors)


def check_source_evidence(root:Path=ROOT)->dict[str,Any]:
    prev=read(root/'Reports/output/workstream_a/exact_uv_equivalence/exact_uv_equivalence.json')
    require(prev.get('status')=='ExactScalarIdentityAndConditionalNormalizationPassedNotFullPhysicalCertificate',
            'Prior exact UV equivalence report not passing')
    fin=read(root/'Reports/output/workstream_a/final_uv_evidence/final_uv_evidence.json')
    require(fin.get('status')=='ConditionalUVOperatorEvidencePassedNotFullCompleteness',
            'Prior final UV operator evidence not passing')
    closure=read(root/'Reports/output/workstream_a/uv_closure_stage/uv_closure_stage.json')
    require(closure.get('status')=='StructuralAndNumericalStagePassed',
            'Prior UV closure not passing')
    stage23=read(root/'output/general_t3_stage22/stage23_quartic_prefactor_candidates.json')
    require(stage23.get('status')=='SourceQuarticNormalisationVerifiedConditionalSignedMapsNotPhysicalCertification'
            and stage23.get('totals',{}).get('slots')==50
            and stage23.get('totals',{}).get('blocks')==46
            and stage23.get('signed_physical_coupling_map_certified') is False,
            'Stage23 is not the expected conditional normalization baseline')
    stage27=read(root/'output/general_t3_stage22/stage27_triplet_generator_witness.json')
    stage28=read(root/'output/general_t3_stage22/stage28_live_rgbeta_triplet_structure.json')
    require(stage27.get('source_native_matchete_tensor_count')==6
            and stage27.get('global_matchete_rgbeta_cartesian_basis_certified') is False
            and stage27.get('physical_coupling_mapping_certified') is False,
            'Stage27 common-basis status changed: reassess certification')
    require(stage28.get('models_checked')==6
            and stage28.get('native_numerical_triplet_generators_available') is False
            and stage28.get('physical_cross_package_component_basis_certified') is False
            and stage28.get('physical_coupling_mapping_certified') is False,
            'Stage28 triplet native evidence changed: reassess certification')
    source=root/'RGE/running/rgbeta/T3RGBetaModel.wl'
    code=source.read_text(encoding='utf-8')
    snippets=('T3RGBetaYukawaInvariant[2, 1]', 'T3RGBetaYukawaInvariant[1, 2]',
              'T3RGBetaYukawaInvariant[2, 3]', 'T3RGBetaYukawaInvariant[3, 2]',
              'T3RGBetaMixInvariant[1, 3]', 'T3RGBetaMixInvariant[3, 1]',
              'T3RGBetaMixInvariant[2, 2]', 'T3RGBetaMixInvariant[3, 3]',
              '{Bar @ S1, l, F}', '{S2, l, secondHeavy}',
              '{H, H, S1, Bar @ S2}')
    require(all(code.count(s)>=1 for s in snippets),
            'RGBeta native baseline Yukawa/topology definitions changed')
    files=[root/p for p in ('Reports/output/workstream_a/exact_uv_equivalence/exact_uv_equivalence.json',
        'Reports/output/workstream_a/final_uv_evidence/final_uv_evidence.json',
        'Reports/output/workstream_a/uv_closure_stage/uv_closure_stage.json',
        'output/general_t3_stage22/stage23_quartic_prefactor_candidates.json',
        'output/general_t3_stage22/stage27_triplet_generator_witness.json',
        'output/general_t3_stage22/stage28_live_rgbeta_triplet_structure.json',
        'RGE/running/rgbeta/T3RGBetaModel.wl')]
    return {'source_sha256':{str(p.relative_to(root)):digest(p) for p in files},
            'prior_exact_scalar_identity_passed':True,
            'native_extra_quartic_slots_conditional_map':50,
            'conditional_quartic_conversion_blocks':46,
            'rgbeta_baseline_operator_definitions_present':11,
            'rgbeta_triplet_numeric_generators_available':False,
            'matchete_rgbeta_common_triplet_basis_certified':False,
            'signed_physical_quartic_dictionary_certified':False}


def make_report(raw:dict[str,dict[str,Any]], *, source:dict[str,Any]|None=None)->dict[str,Any]:
    require(set(raw)==set(LABELS),'Need exactly 16 model-specific Matchete records')
    byfam=defaultdict(list)
    byshape=defaultdict(list)
    out=[]
    allcg={}
    for label in LABELS:
        row,tensors=check_model(label,raw[label])
        out.append(row)
        allcg[label]=tensors
        f,a,(d1,d2,df)=model_specs(label)
        byfam[f].append(label)
        byshape[(d1,d2)].append(label)
    comparisons=[]
    for f,labels in byfam.items():
        ref=labels[0]
        for label in labels[1:]:
            for name in CG_KEYS:
                require(projectively_equal(allcg[ref][name],allcg[label][name]),
                        f'{ref} vs {label} {name}: native CG changed with alpha')
                comparisons.append({'reference':ref,'model':label,'tensor':name,
                                    'projective_CG_identity':True})
    # B/C have the same scalar dimensions but different fermion dimensions;
    # compare the topology tensor only, not Yukawa tensors.
    for i in range(3):
        b=byfam['B'][i];c=byfam['C'][i]
        require(projectively_equal(allcg[b]['TopologyHHSS'],allcg[c]['TopologyHHSS']),
                f'{b}/{c}: scalar topology native CG depends on fermion rep')
        comparisons.append({'reference':b,'model':c,'tensor':'TopologyHHSS',
                            'projective_CG_identity':True})
    return {'format':'t3-workstream-a-native-cg-bridge-v1',
            'status':STATUS, 'models_checked':16,'native_registered_CG_count':48,
            'higgs_exchange_symmetric_models':16,
            'cross_model_projective_CG_comparisons_passed':len(comparisons),
            'model_rows':out,'cross_model_comparisons':comparisons,
            'source_evidence':source or {'synthetic_test_only':True},
            'all_matchete_registered_CG_sources_verified':True,
            'matchete_rgbeta_component_basis_certified':False,
            'physical_signed_coupling_dictionary_certified':False,
            'rgbeta_native_triplet_generators_available':False,
            'explicit_z2_registration_certified':False,
            'physical_matching_performed':False}


def write_report(out:Path,report:dict[str,Any])->None:
    out.mkdir(parents=True,exist_ok=True)
    (out/'native_cg_bridge.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    lines=['# Workstream A — Live baseline Matchete CG bridge', '',
        f'**Status:** `{report["status"]}`', '',
        f'- Live registered baseline CGs: **{report["native_registered_CG_count"]}/48**.',
        f'- Symmetric Higgs-Higgs topology CGs: **{report["higgs_exchange_symmetric_models"]}/16**.',
        f'- Exact projective cross-model comparisons: **{report["cross_model_projective_CG_comparisons_passed"]}**.',
        '- Independent source: installed Matchete `GetCGTensor` (not generated tensor candidates).',
        '- Native RGBeta baseline vertex definitions: checked against `T3RGBetaModel.wl`.', '',
        '| Model | CGs | Components | HH symmetric |',
        '|---|---:|---:|---|']
    for row in report['model_rows']:
        lines.append(f'| {row["model"]} | {row["registered_baseline_cg_count"]} | {row["component_count"]} | PASS |')
    lines+=['','## What is not certified','',
        'Matchete registered CGs now have a direct live extraction and exact internal',
        'consistency checks. This is **not** an independent RGBeta component-level',
        'comparison or a physical signed coupling dictionary. The prior RGBeta native',
        '`S2` generator evidence remains symbolic (no numerical triplet matrices),',
        'and the required conjugate-representation/Bar field intertwiners have not',
        'been identified in a common basis. Therefore **cross-package normalization',
        'and full physical UV equivalence remain unresolved**.', '',
        'The 46 Stage23 / 50-slot quartic map is conditional. This stage neither',
        'calls `Match[]` nor registers an exact discrete `Z2` symmetry in Matchete.',
        'It leaves Workstreams B, C and D and existing output files unchanged.', '']
    (out/'native_cg_bridge.md').write_text('\n'.join(lines),encoding='utf-8')


def cg_self_test()->None:
    # Small exact tensors with genuine HH symmetry. Projective/scaling tests.
    from sympy import sqrt
    v=(sp.Integer(1),sp.Integer(0),sqrt(2))
    require(projectively_equal(v,tuple(3*x for x in v)), 'Projective CG test failed')
    require(not projectively_equal(v,(sp.Integer(1),1,sqrt(2))), 'Projective mismatch was accepted')
    require(hh_symmetric((sp.Integer(1),0,0,1),[2,2]),'HH identity tensor should be symmetric')
    require(not hh_symmetric((0,1,0,0),[2,2]),'HH antisymmetric test was accepted')
    require(norm_sq(v)==3, 'CG norm incorrect')
    for label in LABELS:
        f,a,(d1,d2,df)=model_specs(label)
        for key in CG_KEYS:
            dims=expected_shape(d1,d2,df,key)
            require(len(dims)>=2,'Expected at least 2 live CG indices')
    print('PASS: 16-model shapes; exact projective CG comparison and HH symmetry tests')
    print('NOTE: --all executes the actual installed Matchete and inspects RGBeta source evidence')


def run(args:argparse.Namespace)->int:
    if args.self_test:
        cg_self_test()
        return 0
    if not args.all and not args.from_existing:
        raise ValueError('Use --self-test, --all or --from-existing')
    source=check_source_evidence()
    out=Path(args.output_dir).resolve()
    raw={}
    for label in LABELS:
        family,alpha,_=model_specs(label)
        tag=f'{"m" if alpha<0 else "p"}{abs(alpha)}'
        js=out/'native'/f'{label}.json';log=out/'native'/f'{label}.log'
        if args.from_existing:
            require(js.is_file(),f'{label}: missing native JSON report')
        else:
            require(args.overwrite or (not js.exists() and not log.exists()),
                    f'{label}: native output exists. Use --from-existing or --overwrite')
            js.parent.mkdir(parents=True,exist_ok=True)
            env=os.environ.copy()
            env.update({'T3_EXPERIMENTAL_FLAVOR_MASSES':'1',
                        'T3_EXPERIMENTAL_GENERAL_FERMIONS':'1',
                        'T3_EXPERIMENTAL_GENERAL_QUARTICS':'1',
                        'T3_EXPERIMENTAL_GENERAL_QUADRATICS':'0'})
            cmd=[args.wolframscript,'-file',str(SCRIPT),"cg",str(js),family,tag]
            print(f'Matchete registered CG {label}',flush=True)
            try:
                proc=subprocess.run(cmd,env=env,cwd=ROOT,text=True,stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT,timeout=args.timeout_seconds,check=False)
                log.write_text(proc.stdout,encoding='utf-8')
                require(proc.returncode==0,f'{label}: Wolfram exit {proc.returncode}; inspect {log}')
            except subprocess.TimeoutExpired as exc:
                log.write_text(f'TIMEOUT after {args.timeout_seconds} seconds\n'+str(exc),encoding='utf-8')
                raise ValueError(f'{label}: Wolfram timed out; inspect {log}') from exc
        raw[label]=read(js)
        row,_=check_model(label,raw[label])
        print(f'  {label}: 3/3 registered native CGs, {row["component_count"]} exact components, HH symmetry PASS',flush=True)
    final=make_report(raw,source=source)
    write_report(out,final)
    print(f'RESULT: {final["status"]} | 48/48 live CGs | '
          f'{final["cross_model_projective_CG_comparisons_passed"]} projective comparisons')
    print('JSON:',out/'native_cg_bridge.json')
    print('REPORT:',out/'native_cg_bridge.md')
    return 0


def cg_main()->int:
    parser=argparse.ArgumentParser(description='Live Matchete CG inventory and cross-model consistency, with physical bridge gate.')
    act=parser.add_mutually_exclusive_group(required=True)
    act.add_argument('--self-test',action='store_true')
    act.add_argument('--all',action='store_true')
    act.add_argument('--from-existing',action='store_true')
    parser.add_argument('--overwrite',action='store_true')
    parser.add_argument('--output-dir',default=str(OUT))
    parser.add_argument('--wolframscript',default='wolframscript')
    parser.add_argument('--timeout-seconds',type=int,default=900)
    args=parser.parse_args()
    try:
        return run(args)
    except (ValueError,FileNotFoundError,KeyError,TypeError,subprocess.SubprocessError) as exc:
        print('FAILED:',exc,file=sys.stderr)
        return 1

def cg_entry():
    sys.exit(cg_main())


# Workstream A: live Matchete triplet intertwiner + independent RGBeta coordinate gate.

CG_ROOT = ROOT / 'Reports/output/workstream_a/native_cg_bridge'
TRIPLET_OUT = ROOT / 'Reports/output/workstream_a/triplet_coordinate_gate'
TRIPLET_SCRIPT = ROOT / 'validation/lagrangian/NativeRGBetaValidation.wl'
STATUS_BLOCKED = 'LiveMatcheteTripletRepresentationVerifiedRGBetaCoordinatesUnavailable'
STATUS_CANDIDATE = 'CrossPackageTripletCoordinateCandidateVerifiedNotPhysicalDictionary'
MODEL_KEYS = ('A_m4','A_m2','A_p0','D_m2','D_p0','D_p2')
E_KEYS = ('E_m4','E_m2','E_p0','E_p2')
I = sp.I
SQRT2 = sp.sqrt(2)
ZERO3 = sp.zeros(3)
E = sp.Matrix([[1, 0, 0], [0, 1/SQRT2, 0],
               [0, 1/SQRT2, 0], [0, 0, 1]])
JREF = sp.Matrix([[0, 0, 1], [0, -1, 0], [1, 0, 0]])
TF = (
    sp.Matrix([[0,1],[1,0]])/2,
    sp.Matrix([[0,-I],[I,0]])/2,
    sp.diag(1,-1)/2,
)
D = tuple(sp.kronecker_product(t.T,sp.eye(2)) +
          sp.kronecker_product(sp.eye(2),t.T) for t in TF)


def need(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError('Triplet coordinate gate: '+message)


def triplet_zero(expr: Any) -> bool:
    if isinstance(expr, sp.MatrixBase):
        return all(sp.simplify(v) == 0 for v in expr)
    return sp.simplify(expr) == 0


def number(s: str) -> sp.Expr:
    return exact_number(s)


def source_sha256(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def mat_json(mat: sp.MatrixBase) -> list[list[str]]:
    return [[str(sp.simplify(mat[i,j])) for j in range(mat.cols)] for i in range(mat.rows)]


def verify_triplet(q: sp.MatrixBase) -> dict[str,Any]:
    """Triplet in the dual contraction of two ordinary (unbarred) H doublets.

    Q[(i,j),a] = CG[H_i,H_j,(S or Sdag)_a]. Literal field index order is
    supplied by the saved live Matchete topology tensor, not a guessed CG.
    D is the transposed fundamental generator acting on two covariant H slots.
    """
    need(q.shape == (4,3), '2x2x3 HH-triplet tensor required')
    need(any(not triplet_zero(v) for v in q), 'zero topology tensor')
    need(all(triplet_zero(q[1,k]-q[2,k]) for k in range(3)),
         'topology tensor is not HH-symmetric')
    gram = sp.simplify(q.H*q)
    g = sp.simplify(gram[0,0])
    need(g.is_positive is True and triplet_zero(gram-g*sp.eye(3)),
         'native HH-triplet Gram matrix is not positive scalar identity')
    f = q/sp.sqrt(g)
    # E is a declared independent orthonormal symmetric-doublet reference.
    u = sp.simplify(E.H*f)
    need(triplet_zero(u.H*u-sp.eye(3)) and triplet_zero(E*u-f),
         'native triplet subspace not related to symmetric pair by a unitary')
    reps = tuple(sp.simplify(-f.H*d*f) for d in D)
    for d,r in zip(D,reps):
        need(triplet_zero(d*f+f*r), 'native topology fails exact SU2 generator covariance')
        need(triplet_zero(r.H-r) and triplet_zero(r.trace()),
             'triplet generators not Hermitian/traceless')
    for a,b,c in ((0,1,2),(1,2,0),(2,0,1)):
        need(triplet_zero(reps[a]*reps[b]-reps[b]*reps[a]-I*reps[c]),
             'triplet generator Lie algebra failed')
    need(triplet_zero(sum((r*r for r in reps), ZERO3)-2*sp.eye(3)),
         'triplet quadratic Casimir != 2')
    for a in range(3):
        for b in range(3):
            need(triplet_zero(sp.trace(reps[a]*reps[b])-(2 if a==b else 0)),
                 'triplet Dynkin/trace normalization != 2 delta')
    metric = sp.simplify(u.T*JREF*u)
    need(triplet_zero(metric.T-metric) and triplet_zero(metric.H*metric-sp.eye(3)),
         'derived conjugate-intertwiner metric not symmetric unitary')
    for r in reps:
        need(triplet_zero(r.T*metric+metric*r),
             'triplet invariant bilinear metric does not intertwine conjugate')
    scalar_identity = triplet_zero(metric-metric[0,0]*sp.eye(3)) and not triplet_zero(metric[0,0])
    return {'native_topology_norm_squared':str(g),
            'reference_to_matchete_triplet_unitary':mat_json(u),
            'derived_cartesian_triplet_generators':[mat_json(r) for r in reps],
            'derived_triplet_symmetric_bilinear_metric':mat_json(metric),
            'bilinear_metric_scalar_identity_in_this_basis':bool(scalar_identity),
            'fundamental_generator_convention':'sigma_a/2; H covariant-index contraction',
            'unitarity_su2_commutator_casimir_metric_exact':True,
            'matchete_triplet_generator_independently_exported':False}


def q_from_live(report: dict[str,Any], label: str) -> sp.Matrix:
    _, tensors = check_model(label,report)
    # Only A/D topology has exactly one triplet index: H_i H_j T_a.
    _,_,(d1,d2,_) = model_specs(label)
    need(sorted((d1,d2))==[1,3],label+': not a single-triplet topology')
    values = tensors['TopologyHHSS']
    need(len(values)==12,label+': topology tensor should have 12 components')
    return sp.Matrix(4,3,list(values))


def e_two_triplet_covariance(report:dict[str,Any], label:str,
                             rd:tuple[sp.Matrix,...], ra:tuple[sp.Matrix,...])->dict[str,Any]:
    """Check E topology under native A/D-derived S1 and S2dag triplet action.

    This is an exact consistency probe across representation registrations,
    not an independent native RGBeta generator export. An obstruction is
    reported, not silently repaired by choosing a new field-basis phase.
    """
    _, tensors=check_model(label,report)
    flat=tensors['TopologyHHSS']
    need(len(flat)==36, label+': E topology expected 2x2x3x3 components')
    ce=sp.Matrix(4,9,list(flat))
    rr=tuple(sp.kronecker_product(rd[k],sp.eye(3)) +
             sp.kronecker_product(sp.eye(3),ra[k]) for k in range(3))
    residuals=[sp.simplify(D[k]*ce + ce*rr[k]) for k in range(3)]
    nonzero=[sum(not triplet_zero(v) for v in r) for r in residuals]
    return {'model':label, 'components_checked':36,
            'common_matchete_A_D_triplet_generators_su2_covariant':all(x==0 for x in nonzero),
            'nonzero_residual_entries_per_generator':nonzero,
            'conjugate_triplet_field_assignment':'S1 unbarred / S2 barred',
            'cross_package_rgbeta_tested':False}


def read_json(path: Path) -> dict[str,Any]:
    return read(path)


def validate_live_source(native_root: Path=CG_ROOT) -> dict[str,Any]:
    old = read_json(native_root/'native_cg_bridge.json')
    need(old.get('status')==STATUS and old.get('native_registered_CG_count')==48 and
         old.get('cross_model_projective_CG_comparisons_passed')==36 and
         old.get('matchete_rgbeta_component_basis_certified') is False,
         'preceding 16-model live Matchete CG audit not passing')
    samples={}
    results={}
    digests={}
    for label in MODEL_KEYS:
        p=native_root/'native'/f'{label}.json'
        document=read_json(p)
        q=q_from_live(document,label)
        samples[label]=q
        results[label]=verify_triplet(q)
        digests[label]=source_sha256(p)
    # All three hypercharges within each family must implement the same SU(2)
    # representation up to the projective CG normalization (prior audit proof).
    for f in ('A','D'):
        labels=[m for m in MODEL_KEYS if m.startswith(f+'_')]
        ref=samples[labels[0]]
        for label in labels[1:]:
            need(projectively_equal(tuple(ref),tuple(samples[label])),
                 label+': changed SU2 HH-triplet tensor across hypercharges')
    ad=tuple(sp.Matrix([[number(v) for v in row] for row in mat])
             for mat in results['D_m2']['derived_cartesian_triplet_generators'])
    aa=tuple(sp.Matrix([[number(v) for v in row] for row in mat])
             for mat in results['A_m2']['derived_cartesian_triplet_generators'])
    e_rows={}
    for label in E_KEYS:
        p=native_root/'native'/f'{label}.json'
        e_rows[label]=e_two_triplet_covariance(read_json(p),label,ad,aa)
        digests[label]=source_sha256(p)
    return {'six_models':results,
            'four_E_model_cross_family_covariance_probes':e_rows,
            'E_model_cross_family_covariance_pass_count':sum(
                bool(x['common_matchete_A_D_triplet_generators_su2_covariant'])
                for x in e_rows.values()),
            'ten_native_report_sha256':digests,
            'previous_native_cg_summary_sha256':source_sha256(native_root/'native_cg_bridge.json'),
            'all_six_exact_triplet_witnesses_passed':True}


def probe_value(record: dict[str,Any], shape: list[int], name: str) -> list[sp.Expr]|None:
    need(isinstance(record,dict) and record.get('expected_shape')==shape and
         record.get('shape')==shape, name+': malformed native shape')
    exposed=record.get('exact_numeric_components_exposed')
    need(type(exposed) is bool,name+': native availability is not boolean')
    arr=record.get('components_inputform')
    need(isinstance(arr,list),name+': malformed native components')
    if not exposed:
        need(arr==[],name+': non-numeric native probe cannot supply components')
        return None
    need(len(arr)==int(sp.prod(shape)),name+': incomplete native numeric array')
    return [number(x) for x in arr]


def compare_rgbeta(probe:dict[str,Any], matchete:dict[str,Any])->dict[str,Any]:
    need(probe.get('format')=='t3-workstream-a-rgbeta-triplet-coordinate-probe-v1' and
         probe.get('source')=='installed RGBeta runtime after T3RGBetaBuild[1,3,2,-2]' and
         probe.get('model')=='A_-2' and
         probe.get('integer_index_probe_only') is True and
         probe.get('production_modified') is False and
         all(probe.get(k) is False for k in ('cross_package_component_basis_certified',
                  'barred_field_map_certified','signed_physical_coupling_dictionary_certified')),
         'unexpected RGBeta native probe provenance or certification')
    vals=probe_value(probe['native_triplet_CG_delS2'],[3,2,2],'delS2')
    genvals=probe_value(probe['native_triplet_generators_tGen'],[3,3,3],'tGen')
    epsvals=probe_value(probe['native_fundamental_epsilon'],[2,2],'eps')
    both=vals is not None and genvals is not None
    need(probe.get('numeric_triplet_CG_and_generators_both_exposed') is both,
         'RGBeta numeric availability flag inconsistent')
    if not both:
        return {'status':'RGBetaNativeNumericalTripletCoordinatesUnavailable',
                'native_rgbeta_delS2_component_array_available':vals is not None,
                'native_rgbeta_tGen_component_array_available':genvals is not None,
                'native_rgbeta_epsilon_component_array_available':epsvals is not None,
                'cross_package_triplet_generator_identity_verified':False,
                'native_RGBeta_coordinates_inserted_by_hand':False}
    # A native numerical array is not automatically a valid SU2 representation:
    # assert its exact algebra and compatibility with the native delS2 tensor.
    rg=[sp.Matrix(3,3,genvals[9*k:9*(k+1)]) for k in range(3)]
    for k,r in enumerate(rg):
        need(triplet_zero(r.H-r) and triplet_zero(r.trace()),f'native RGBeta tGen[{k+1}] not Hermitian/traceless')
    for a,b,c in ((0,1,2),(1,2,0),(2,0,1)):
        need(triplet_zero(rg[a]*rg[b]-rg[b]*rg[a]-I*rg[c]),
             'native RGBeta tGen does not have standard oriented su2 algebra')
    need(triplet_zero(sum((x*x for x in rg),ZERO3)-2*sp.eye(3)),
         'native RGBeta tGen triplet Casimir != 2')
    # RGBeta delS2 uses the first slot for S2; matrix ordering k,i,j.
    q=sp.Matrix(4,3,lambda ij,k:vals[k*4+ij])
    rgbeta=verify_triplet(q)
    ma=matchete['six_models']['A_m2']
    um=sp.Matrix([[number(x) for x in row] for row in ma['reference_to_matchete_triplet_unitary']])
    ur=sp.Matrix([[number(x) for x in row] for row in rgbeta['reference_to_matchete_triplet_unitary']])
    w=sp.simplify(ur.H*um)
    need(triplet_zero(w.H*w-sp.eye(3)),'Matchete/RGBeta triplet basis change not unitary')
    rref=[sp.Matrix([[number(v) for v in row] for row in mat])
          for mat in rgbeta['derived_cartesian_triplet_generators']]
    # Literal integer RGBeta indices may not be physical index coordinates.
    # Accept both expected dual-generator orientations but do not promote
    # to a physical coupling dictionary without live action agreement.
    direct=all(triplet_zero(rg[k]-rref[k]) for k in range(3))
    conjugated=all(triplet_zero(rg[k]+rref[k].T) for k in range(3))
    need(direct or conjugated,
         'native RGBeta tGen does not match delS2 generator under direct/conjugate orientation')
    return {'status':'NativeRGBetaCGAndGeneratorsInternallyConsistent',
            'native_rgbeta_delS2_component_array_available':True,
            'native_rgbeta_tGen_component_array_available':True,
            'native_rgbeta_epsilon_component_array_available':epsvals is not None,
            'native_rgbeta_generator_orientation':('direct' if direct else 'minus_transpose'),
            'matchete_to_rgbeta_triplet_unitary_candidate':mat_json(w),
            'matchete_rgbeta_unitary_intertwiner_exact':True,
            'native_RGBeta_coordinates_inserted_by_hand':False,
            'physical_signed_coupling_map_certified':False}


def triplet_self_test() -> None:
    # Synthetic EXACT 2x2 -> 3 standard SU2 embedding with complex unitary.
    unitary=sp.Matrix([[1,0,0],[0,0,I],[0,1,0]])
    fake=sp.simplify(E*unitary)
    result=verify_triplet(fake)
    need(result['unitarity_su2_commutator_casimir_metric_exact'],
         'synthetic exact triplet proof failed')
    bad=sp.Matrix(fake)
    bad[0,0]=2
    try:
        verify_triplet(bad)
    except ValueError:
        pass
    else:
        raise AssertionError('non-unitary/anisotropic native CG falsely accepted')
    probe={'format':'t3-workstream-a-rgbeta-triplet-coordinate-probe-v1',
           'source':'installed RGBeta runtime after T3RGBetaBuild[1,3,2,-2]',
           'model':'A_-2','integer_index_probe_only':True,'production_modified':False,
           'cross_package_component_basis_certified':False,
           'barred_field_map_certified':False,
           'signed_physical_coupling_dictionary_certified':False,
           'native_triplet_CG_delS2':{'shape':[3,2,2],'expected_shape':[3,2,2],
              'exact_numeric_components_exposed':False,'components_inputform':[]},
           'native_triplet_generators_tGen':{'shape':[3,3,3],'expected_shape':[3,3,3],
              'exact_numeric_components_exposed':False,'components_inputform':[]},
           'native_fundamental_epsilon':{'shape':[2,2],'expected_shape':[2,2],
              'exact_numeric_components_exposed':False,'components_inputform':[]},
           'numeric_triplet_CG_and_generators_both_exposed':False}
    checked=compare_rgbeta(probe,{'six_models':{'A_m2':result}})
    need(checked['status']=='RGBetaNativeNumericalTripletCoordinatesUnavailable',
         'missing native components were incorrectly accepted')
    # Synthetic fully numeric RGBeta reference data with direct generator match.
    q0=sp.Matrix(E)
    cg0=[str(q0[ij,k]) for k in range(3) for ij in range(4)]
    gr0=[-E.H*d*E for d in D]
    probe['native_triplet_CG_delS2']['exact_numeric_components_exposed']=True
    probe['native_triplet_CG_delS2']['components_inputform']=cg0
    probe['native_triplet_generators_tGen']['exact_numeric_components_exposed']=True
    probe['native_triplet_generators_tGen']['components_inputform']=[str(m[i,j]) for m in gr0 for i in range(3) for j in range(3)]
    probe['numeric_triplet_CG_and_generators_both_exposed']=True
    checked=compare_rgbeta(probe,{'six_models':{'A_m2':result}})
    need(checked['status']=='NativeRGBetaCGAndGeneratorsInternallyConsistent',
         'synthetic known-good native component bridge failed')
    probe['native_triplet_generators_tGen']['components_inputform'][0]='7'
    try:
        compare_rgbeta(probe,{'six_models':{'A_m2':result}})
    except ValueError:
        pass
    else:
        raise AssertionError('tampered native RGBeta generator falsely accepted')
    print('PASS: exact SU2 triplet generator, Casimir, conjugate metric and basis intertwiner')
    print('PASS: native RGBeta missing-data gate; synthetic valid/invalid numerical native probes')
    print('NOTE: synthetic tests are not evidence that installed RGBeta exports numerical components')


def triplet_run(args:argparse.Namespace) -> None:
    actual=validate_live_source()
    print('Matchete live HH-triplet: 6/6 exact SU2 representation and conjugation-metric witnesses PASS',flush=True)
    out=Path(args.output_dir).resolve()
    out.mkdir(parents=True,exist_ok=True)
    js=out/'rgbeta_native_probe.json'
    log=out/'rgbeta_native_probe.log'
    if args.use_existing:
        need(js.is_file(),'RGBeta native probe does not exist: '+str(js))
    else:
        need(not js.exists() and not log.exists(),
             'Native probe already exists; use --use-existing or choose new --output-dir')
        cmd=[args.wolframscript,'-file',str(TRIPLET_SCRIPT),"triplet",str(js)]
        env=os.environ.copy()
        print('Probing installed RGBeta native delS2 and tGen integer-index components',flush=True)
        try:
            res=subprocess.run(cmd,cwd=ROOT,env=env,text=True,stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,timeout=args.timeout_seconds,check=False)
        except subprocess.TimeoutExpired as exc:
            log.write_text('Timeout: '+str(exc),encoding='utf-8')
            raise ValueError('RGBeta probe timed out: '+str(log)) from exc
        log.write_text(res.stdout,encoding='utf-8')
        need(res.returncode==0,'RGBeta Wolfram probe failed (exit '+str(res.returncode)+'): '+str(log))
    probe=read_json(js)
    checked=compare_rgbeta(probe,actual)
    is_candidate=checked['status']=='NativeRGBetaCGAndGeneratorsInternallyConsistent'
    status=STATUS_CANDIDATE if is_candidate else STATUS_BLOCKED
    all_results={'format':'t3-workstream-a-triplet-coordinate-gate-v1',
                 'status':status, 'matchete_native_baseline_CGs_in_previous_stage':48,
                 'matchete_HH_triplet_models_exactly_checked':6,
                 'E_two_triplet_topology_covariance_probes':4,
                 'matchete_triplet_S2_generators_independently_native_exported':False,
                 'matchete_triplet_witness':actual,
                 'native_RGBeta_coordinate_probe':checked,
                 'native_RGBeta_probe_sha256':source_sha256(js),
                 'rgbeta_native_numeric_triplet_basis_available':is_candidate,
                 'matchete_rgbeta_physical_component_identification_certified':False,
                 'signed_physical_coupling_dictionary_certified':False,
                 'full_UV_physical_normalization_certified':False,
                 'explicit_Z2_registration_certified':False,
                 'matching_performed':False,'production_modified':False}
    (out/'triplet_coordinate_gate.json').write_text(json.dumps(all_results,indent=2)+'\n',encoding='utf-8')
    lines=['# Workstream A — native triplet coordinate gate', '',
           '**Status:** `'+status+'`', '',
           '- Native Matchete HH-triplet CG representation: **6/6**, exact SU(2) tests.',
           '- Previous baseline native Matchete CGs: **48/48**.',
           '- E-family cross-representation covariance probes passed: **'+str(actual['E_model_cross_family_covariance_pass_count'])+'/4** (diagnostic).',
           '- RGBeta `delS2` exact numerical components exposed: **'+str(checked['native_rgbeta_delS2_component_array_available'])+'**.',
           '- RGBeta `tGen` exact numerical components exposed: **'+str(checked['native_rgbeta_tGen_component_array_available'])+'**.',
           '- Installed RGBeta is probed directly; **no numerical component assignments injected**.', '',
           '## Verified/conditional distinction', '',
           'The Matchete triplet representation, SU(2) Casimir, generator algebra, conjugate',
           'bilinear metric and exact unitary map to the declared symmetric-doublet reference',
           'are established from the **live registered** A/D topology Clebsch–Gordan tensors.',
           'This fixes a Matchete-side reference convention, **not an RGBeta physical basis**.',
           'Literal integer indices are only a diagnostic probe of RGBeta. A failure to',
           'resolve numeric components does not invalidate its abstract group algebra.',
           'Even if the diagnostic exports arrays, the candidate is not a certified',
           'cross-package full Lagrangian identity, signed quartic/Yukawa dictionary,',
           'or Matchete matching. The source Stage23 maps remain conditional.', '',
           '| Model | Native CG norm squared | Metric scalar identity | SU2 exact |',
           '|---|---|---|---|']
    for model, row in actual['six_models'].items():
        lines.append(f'| {model} | `{row["native_topology_norm_squared"]}` | '
                     f'{row["bilinear_metric_scalar_identity_in_this_basis"]} | PASS |')
    lines += ['', '## E-family cross-representation diagnostic', '',
              'This separately checks HH S1 S2dag against the A-derived S2dag and',
              'D-derived S1 triplet generators. Any nonzero residual is retained',
              'rather than fixed with an assumed phase or basis rotation.', '',
              '| Model | Exact generator covariance | Nonzero residual counts |',
              '|---|---|---|']
    for model,row in actual['four_E_model_cross_family_covariance_probes'].items():
        lines.append(f'| {model} | {row["common_matchete_A_D_triplet_generators_su2_covariant"]} | '+
                     f'`{row["nonzero_residual_entries_per_generator"]}` |')
    lines += ['', 'No production files, RGE beta functions or EFT outputs were modified.', '']
    (out/'triplet_coordinate_gate.md').write_text('\n'.join(lines),encoding='utf-8')
    print('RESULT:',status,flush=True)
    print('JSON:',out/'triplet_coordinate_gate.json')
    print('REPORT:',out/'triplet_coordinate_gate.md')


def triplet_main() -> int:
    p=argparse.ArgumentParser(description='Workstream A: live Matchete triplet intertwiner + independent RGBeta coordinate gate.')
    action=p.add_mutually_exclusive_group(required=True)
    action.add_argument('--self-test',action='store_true')
    action.add_argument('--all',action='store_true')
    p.add_argument('--use-existing',action='store_true',help='Validate a saved probe without running Wolfram')
    p.add_argument('--output-dir',default=str(TRIPLET_OUT))
    p.add_argument('--wolframscript',default='wolframscript')
    p.add_argument('--timeout-seconds',type=int,default=900)
    args=p.parse_args()
    try:
        if args.self_test:triplet_self_test()
        else:triplet_run(args)
        return 0
    except (ValueError, FileNotFoundError, TypeError, KeyError, subprocess.SubprocessError) as exc:
        print('FAILED:',exc,file=sys.stderr)
        return 1

def triplet_entry():
    sys.exit(triplet_main())


# Workstream A: independent abstract SU(2) triplet reference, replay of the native conditional signed-action identity, and final evidence classification.

DATA = ROOT / 'output/general_t3_stage22'
REPORTS = ROOT / 'Reports/output/workstream_a'
SYMBOLIC_OUTPUT = REPORTS / 'symbolic_uv_closure'
SYMBOLIC_STATUS = 'ConditionalSymbolicUVClosurePassedPhysicalRGBetaDictionaryBlocked'


def symbolic_require(check: Any, message: str) -> None:
    if not check:
        raise ValueError('Workstream A symbolic closure: ' + message)


def load(path: Path) -> dict[str, Any]:
    symbolic_require(path.is_file(), f'missing prerequisite {path}')
    x = json.loads(path.read_text(encoding='utf-8-sig'))
    symbolic_require(isinstance(x,dict),f'expected JSON object at {path}')
    return x


def symbolic_digest(path: Path) -> dict[str,str]:
    return {'path':str(path.relative_to(ROOT)),
            'sha256':sha256(path.read_bytes()).hexdigest()}


def symbolic_zero(expr: Any) -> bool:
    if isinstance(expr,sp.MatrixBase):
        return all(sp.simplify(v)==0 for v in expr)
    return sp.simplify(expr)==0


def symmetric_doublet_reference() -> dict[str, Any]:
    """Derive a declared *reference* spin-1 irrep from Sym^2(2).

    This has no assumed RGBeta numeric basis; uses only Pauli/2.  Its
    unbarred triplet and conjugate are related by the invariant metric K.
    Every identity is exact in Q(sqrt(2),i).
    """
    I=sp.I
    sq=sp.sqrt(2)
    t=(sp.Matrix([[0,1],[1,0]])/2,
       sp.Matrix([[0,-I],[I,0]])/2,
       sp.diag(1,-1)/2)
    e=sp.Matrix([[1,0,0],[0,1/sq,0],[0,1/sq,0],[0,0,1]])
    # Coordinates: (H_0 H_0, H_0 H_1, H_1 H_0, H_1 H_1).
    perm=sp.Matrix([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]])
    projector=(sp.eye(4)+perm)/2
    symbolic_require(symbolic_zero(e.H*e-sp.eye(3)) and symbolic_zero(e*e.H-projector),
            'symmetric doublet projector or orthogonality failed')
    j=tuple(sp.simplify(e.H*(sp.kronecker_product(x,sp.eye(2))+
                            sp.kronecker_product(sp.eye(2),x))*e) for x in t)
    for k,x in enumerate(j):
        symbolic_require(symbolic_zero((sp.kronecker_product(t[k],sp.eye(2))+
                      sp.kronecker_product(sp.eye(2),t[k]))*e-e*x),
                'delS2 symmetric-doublet covariance failed')
        symbolic_require(symbolic_zero(x-x.H) and symbolic_zero(sp.trace(x)),
                'spin-one generator Hermiticity or trace failed')
    for a,b,c in ((0,1,2),(1,2,0),(2,0,1)):
        symbolic_require(symbolic_zero(j[a]*j[b]-j[b]*j[a]-I*j[c]),
                'spin-one commutator failed')
    symbolic_require(symbolic_zero(sum((x*x for x in j),sp.zeros(3))-2*sp.eye(3)),
            'quadratic Casimir is not C2=2')
    for a in range(3):
        for b in range(3):
            symbolic_require(symbolic_zero(sp.trace(j[a]*j[b])-(2 if a==b else 0)),
                    'triplet trace normalization failed')
    metric=sp.Matrix([[0,0,1],[0,-1,0],[1,0,0]])
    symbolic_require(symbolic_zero(metric*metric.H-sp.eye(3)) and symbolic_zero(metric.T-metric),
            'reference triplet conjugation metric not symmetric/unitary')
    for x in j:
        symbolic_require(symbolic_zero(x.T*metric+metric*x),
                'triplet invariant bilinear covariance failed')
        symbolic_require(symbolic_zero(metric*(-x.conjugate())*metric.inv()-x),
                'barred-triplet generator -conj(J) not equivalent through metric')
    return {'status':'ExactAbstractSymmetricDoubletTripletReferenceVerified',
            'basis':['H0 H0','(H0 H1+H1 H0)/sqrt(2)','H1 H1'],
            'spin_one_generators':[[[str(v) for v in row] for row in x.tolist()] for x in j],
            'conjugation_intertwiner_K':[[str(v) for v in row] for row in metric.tolist()],
            'delS2_symmetric_doublet_projector_exact':True,
            'delS2_spin_one_covariance_exact':True,
            'triplet_su2_commutators_casimir_trace_exact':True,
            'barred_tGen_minus_complex_conjugate_equivalence_exact':True,
            'native_RGBeta_triplet_component_basis_extracted':False,
            'physical_intertwiner_to_RGBeta_verified':False}


def symbolic_rgbeta_source_guard(source: str) -> dict[str,Any]:
    """A guarded *source* audit, not a runtime RGBeta group-component test.

    Strip Wolfram comments before asserting built definitions, otherwise a
    commented-out AddYukawa would give false evidence of implementation.
    """
    text=re.sub(r'\(\*.*?\*\)','',source,flags=re.DOTALL)
    anchors={
      'triplet_representation':r'T3RGBetaRep\[3\]\s*:=\s*SU2L\[S2\]',
      'triplet_yukawa_singlet':r'T3RGBetaYukawaInvariant\[2,\s*3\]',
      'triplet_yukawa_doublet':r'T3RGBetaYukawaInvariant\[3,\s*2\]',
      'topology_13':r'T3RGBetaMixInvariant\[1,\s*3\]',
      'topology_31':r'T3RGBetaMixInvariant\[3,\s*1\]',
      'topology_22':r'T3RGBetaMixInvariant\[2,\s*2\]',
      'topology_33':r'T3RGBetaMixInvariant\[3,\s*3\]',
      'native_triplet_CG':r'delS2\[SU2L,',
      'native_triplet_generators':r'tGen\[SU2L\s*@\s*S2,',
      'rgbeta_baseline_y1':r'AddYukawa\[\s*y1\s*,',
      'rgbeta_baseline_y2':r'AddYukawa\[\s*y2\s*,',
    }
    for label,pat in anchors.items():
        symbolic_require(re.search(pat,text) is not None, f'RGBeta source anchor changed: {label}')
    baseline={k:len(re.findall(r'AddYukawa\[\s*'+k+r'\s*,',text)) for k in ('y1','y2')}
    extras={k:len(re.findall(r'AddYukawa\[\s*'+k+r'\s*,',text)) for k in ('y1Conj','y2Conj')}
    symbolic_require(baseline=={'y1':1,'y2':1},'RGBeta baseline Yukawa registrations changed')
    symbolic_require(extras=={'y1Conj':0,'y2Conj':0},
            'RGBeta extra Yukawa registration changed; reassess this report')
    return {'rgbeta_source_native_delS2_tGen_used':True,
            'rgbeta_baseline_yukawa_registration_count':2,
            'rgbeta_extra_conjugate_scalar_yukawa_registrations':0,
            'matchete_extra_yukawa_matrix_types_outside_current_rgbeta_builder':6,
            'rgbeta_matchete_complete_fermionic_dictionary_certified':False,
            'proof_type':'guarded source inspection; not live independent native component proof'}


def conditionals_rerun(data:Path=DATA) -> dict[str,Any]:
    """Recompute, do not merely trust, all 46 full action polynomial blocks.

    Uses existing Stage26 reconstructed tensor convention.  It includes real
    field polynomials and H.c. and has negative sign/1/4 controls. RGBeta
    native invariant components are *not* independently available for triplet.
    """
    source_names=('matchete_tensors.json','rgbeta_native_invariants.json',
                  'stage23_quartic_prefactor_candidates.json',
                  'stage25_native_quartic_assembly_diagnostics.json',
                  'stage26_conditional_quartic_action.json')
    docs={name:load(data/name) for name in source_names}
    out=ACTION.audit({'matchete_tensors.json':docs['matchete_tensors.json'],
                      'rgbeta_native_invariants.json':docs['rgbeta_native_invariants.json']},
                      docs['stage23_quartic_prefactor_candidates.json'],
                      docs['stage25_native_quartic_assembly_diagnostics.json'])
    reference=docs['stage26_conditional_quartic_action.json']
    symbolic_require(out['status']=='SourceSignAndConditionalQuarticActionCheckedGlobalBasisStillUncertified'
            and out['blocks_checked']==46 and out['slots_checked']==50,
            'fresh signed-action polynomial audit failed')
    symbolic_require(reference['status']==out['status'] and
            reference.get('models_checked')==out['models_checked'] and
            reference.get('blocks_checked')==out['blocks_checked'] and
            reference.get('slots_checked')==out['slots_checked'],
            'saved Stage26 report incomplete or inconsistent')
    refblocks={(x['model'],x['block']):x for x in reference['blocks']}
    symbolic_require(len(refblocks)==46,'duplicate/missing saved Stage26 block')
    for block in out['blocks']:
        key=(block['model'],block['block'])
        symbolic_require(block==refblocks.get(key),'saved Stage26 signed-action polynomial differs: '+str(key))
        symbolic_require(block['physical_mapping_certified'] is False and
                block['global_component_basis_verified'] is False,
                'unexpected physical normalization claim')
    return {'recomputed_signed_action_blocks':46,
            'native_quartic_coupling_slots_covered':50,
            'models_with_native_scalar_inventories':16,
            'rgbeta_live_native_permutation_rules_checked':out['native_stage25_permutation_rules_checked'],
            'hermitian_conjugate_terms_included':out['hermitian_conjugate_formal_polynomial_checked'],
            'negative_controls_from_stage26':'wrong sign and spurious 1/4 rejected',
            'all_recomputed_blocks_identical_to_saved_stage26':True,
            'reconstruction_basis_conditional':True,
            'global_rgbeta_matchete_physical_component_basis_certified':False,
            'physical_signed_coupling_map_certified':False}


def validate_prior() -> dict[str,Any]:
    statuses={
      'uv_closure_stage/uv_closure_stage.json':'StructuralAndNumericalStagePassed',
      'final_uv_evidence/final_uv_evidence.json':'ConditionalUVOperatorEvidencePassedNotFullCompleteness',
      'exact_uv_equivalence/exact_uv_equivalence.json':'ExactScalarIdentityAndConditionalNormalizationPassedNotFullPhysicalCertificate',
      'native_cg_bridge/native_cg_bridge.json':'LiveMatcheteBaselineCGsPassedRGBetaPhysicalBridgeUncertified',
      'triplet_coordinate_gate/triplet_coordinate_gate.json':'LiveMatcheteTripletRepresentationVerifiedRGBetaCoordinatesUnavailable',
    }
    for relative,expected in statuses.items():
        doc=load(REPORTS/relative)
        symbolic_require(doc.get('status')==expected, 'prior report did not pass: '+relative)
    t=load(REPORTS/'triplet_coordinate_gate/triplet_coordinate_gate.json')
    symbolic_require(t.get('matchete_HH_triplet_models_exactly_checked')==6 and
            t.get('rgbeta_native_numeric_triplet_basis_available') is False and
            t.get('signed_physical_coupling_dictionary_certified') is False,
            'current RGBeta coordinate blocker changed: investigate before certification')
    return {'previous_closure_models':16,
            'independent_fermionic_matrix_types':38,
            'previous_native_yukawa_and_topology_CGs':48,
            'previous_exact_scalar_basis_models':8,
            'previous_native_triplet_witness_models':6,
            'previous_native_RGBeta_numeric_triplet_components':False}


def validate_triplet_native_runtime_evidence() -> dict[str,Any]:
    stage28=load(DATA/'stage28_live_rgbeta_triplet_structure.json')
    symbolic_require(stage28.get('models_checked')==6 and
            stage28.get('all_group_representation_checks_passed') is True and
            stage28.get('all_native_barred_generator_rules_passed') is True and
            stage28.get('all_native_delS2_contractions_passed') is True and
            stage28.get('native_numerical_triplet_generators_available') is False and
            stage28.get('physical_cross_package_component_basis_certified') is False,
            'live native RGBeta symbolic SU2 audit changed')
    rows=stage28.get('models',[])
    symbolic_require(len(rows)==6 and all(row.get('native_generator_is_symbolic') is True
             and row.get('native_conjugate_generator_minus_transpose') is True
             and row.get('native_delS2_orthogonality') is True for row in rows),
            'native RGBeta six-model symbolic tensor probe altered')
    return {'live_rgbeta_abstract_triplet_representation_probed':True,
            'native_symbolic_representation_models':6,
            'symbolic_barred_generator_and_delS2_probes':True,
            'native_numeric_component_matrices_available':False,
            'abstract_reference_is_not_independently_matched_to_RGBeta_basis':True}


def symbolic_self_test() -> None:
    ref=symmetric_doublet_reference()
    symbolic_require(ref['triplet_su2_commutators_casimir_trace_exact'],
            'spin-one reference selftest failed')
    # A non-physical toy tensor: signed Lagrangian and full H.c. identity.
    mat={'species':['H','Hdag','S1','S1dag'],
         'dimensions':[1,1,1,1], 'components':['2']}
    pol=ACTION.assemble_action([mat],[sp.Symbol('g',complex=True)],plus_hc=True)
    rpc=ACTION.assemble_action([mat],[-sp.Symbol('g',complex=True)],plus_hc=True)
    symbolic_require(ACTION.actions_equal(pol,{k:-v for k,v in rpc.items()}),
            'signed action selftest failed')
    symbolic_require(not ACTION.actions_equal(pol,rpc), 'incorrect sign passed synthetic control')
    src='''T3RGBetaRep[3] := SU2L[S2];
     T3RGBetaYukawaInvariant[2, 3] := delS2[SU2L, #3,#1,#2] &;
     T3RGBetaYukawaInvariant[3, 2] := delS2[SU2L, #1,#2,#3] &;
     T3RGBetaMixInvariant[1, 3] := tGen[SU2L @ S2, A, i,j] &;
     T3RGBetaMixInvariant[3, 1] := 1 &;
     T3RGBetaMixInvariant[2, 2] := 1 &;
     T3RGBetaMixInvariant[3, 3] := 1 &;
     AddYukawa[y1,foo]; AddYukawa[y2,foo];'''
    symbolic_rgbeta_source_guard(src)
    try:
        symbolic_rgbeta_source_guard(src.replace('AddYukawa[y2','AddYukawa[y2Conj'))
    except ValueError:
        pass
    else:
        raise AssertionError('Missing Yukawa coverage detected incorrectly')
    print('PASS: exact symmetric-doublet triplet, generators, barred metric and symbolic covariance')
    print('PASS: signed H.c. polynomial identity and negative controls')
    print('PASS: source/Yukawa guard negative control')
    print('NOTE: --all recomputes live-source-evidence-dependent 46-block Stage26 action identities')


def all_stage(outdir:Path, overwrite:bool) -> dict[str,Any]:
    targets=(outdir/'symbolic_uv_closure.json',outdir/'symbolic_uv_closure.md')
    symbolic_require(overwrite or not any(path.exists() for path in targets),
            'output already exists: back up and use --overwrite')
    old=validate_prior()
    abstract=symmetric_doublet_reference()
    rgbeta_symbolic=validate_triplet_native_runtime_evidence()
    source=ROOT/'RGE/running/rgbeta/T3RGBetaModel.wl'
    symbolic_require(source.is_file(),'missing current RGBeta model source')
    source_info=symbolic_rgbeta_source_guard(source.read_text(encoding='utf-8-sig'))
    print('SU2: exact Sym^2 fundamental delS2/tGen reference + conjugate metric PASS',flush=True)
    print('RGBeta: native symbolic triplet structure 6/6; numerical component basis unavailable',flush=True)
    print('Recomputing 46 exact signed full-action polynomial identities (50 extra quartic slots)',flush=True)
    polys=conditionals_rerun()
    symbolic_require(polys['recomputed_signed_action_blocks']==46 and
            polys['native_quartic_coupling_slots_covered']==50,
            'conditional signed-action polynomial coverage missing')
    print('Quartics: 46/46 signed action and H.c. identities in provisional basis PASS',flush=True)
    evidence_paths=[source,DATA/'stage23_quartic_prefactor_candidates.json',
      DATA/'stage25_native_quartic_assembly_diagnostics.json',
      DATA/'stage26_conditional_quartic_action.json',
      DATA/'stage28_live_rgbeta_triplet_structure.json',
      REPORTS/'native_cg_bridge/native_cg_bridge.json',
      REPORTS/'triplet_coordinate_gate/triplet_coordinate_gate.json']
    report={
      'format':'t3-workstream-a-symbolic-uv-closure-v1','status':SYMBOLIC_STATUS,
      'source_sha256':[symbolic_digest(p) for p in evidence_paths],
      'previous_stage_evidence':old,
      'derived_reference_triplet':abstract,
      'live_rgbeta_symbolic_representation_evidence':rgbeta_symbolic,
      'guarded_rgbeta_model_source_coverage':source_info,
      'full_signed_quartic_action_recomputation':polys,
      'source_includes_separately_implemented_extra_yukawa_matrices_in_rgbeta':False,
      'full_matchete_rgbeta_physical_component_basis_certified':False,
      'full_matchete_rgbeta_signed_physical_coupling_dictionary_certified':False,
      'exact_original_vs_rotated_full_wolfram_lagrangian_identity_certified':False,
      'explicit_Z2_registered_in_matchete':False,
      'full_renormalizable_uv_completeness_unconditional_certificate':False,
      'physical_matching_performed':False, 'production_modified':False,
      'remaining_blockers':[
        'RGBeta does not expose independent triplet CG/generator numeric component coordinates; Sym^2 reference is an explicit candidate, not a runtime basis identification',
        'Stage23/26 signed maps are exact only in the declared provisional/common SU(2) component convention',
        'The current RGBeta UV model registers y1,y2 but not all six conjugate-neutral-scalar Yukawa matrix types present in generalized Matchete UV models',
        'No one-session equality of the complete native Matchete and RGBeta actions, including full baseline Yukawa/topology normalization, has been certified',
        'Z2 is checked as parity of actual assembled terms, not explicitly registered in Matchete',
      ],
    }
    lines=['# Workstream A — final symbolic UV evidence and normalization boundary','',
           f'**Status:** `{SYMBOLIC_STATUS}`','',
           '## Evidence matrix','',
           '| Audit | Result | Nature |','|---|---|---|',
           '| Scalar and Z2 structural closure | 16/16 | Previous local Matchete audit |',
           '| Independent Yukawa inventory | 16/16, 38 matrix types | Previous independent census |',
           '| Exceptional scalar mass/kinetic basis | 8/8 | Previous exact scalar identities |',
           '| Live baseline Matchete CGs | 48/48 | Previous native registration |',
           '| Triplet from live Matchete CGs | 6/6 | Previous native-CG derivation |',
           '| Symmetric-doublet reference triplet, barred metric | PASS | **Exact abstract construction**, not native RGBeta components |',
           '| Native RGBeta `delS2`/`tGen` symbolic rules | 6/6 | Saved live symbolic structure probes |',
           '| Quartic signed Lagrangian/potential/H.c. polynomials | 46/46 blocks, 50/50 slots | **Recomputed conditional action identity** |',
           '| Physical Matchete–RGBeta coupling dictionary | **BLOCKED** | No independently certified common triplet basis |',
           '| Generalized RGBeta Yukawas | **GAP** | Six extra matrix types absent from current source builder |',
           '', '## Conventions and meaning', '',
           'The exact reference uses `Sym^2(2)` with basis `(00,(01+10)/sqrt(2),11)`,',
           'Pauli fundamental generators `sigma_a/2`, and triplet conjugation metric',
           '`K = [[0,0,1],[0,-1,0],[1,0,0]]`. Its generator action,',
           'the symmetric projector, `Tr(T_a T_b)=2 delta_ab`,',
           '`C2=2`, and `K (-conjugate(T_a)) K^-1=T_a` all hold exactly.',
           'This **constructs a consistent reference**; RGBeta has not exported',
           'the independent numerical components needed to identify it with its own basis.',
           '', 'The previously source-derived Stage23 signed quartic maps were checked again',
           'as **complete commuting component polynomials with H.c.** via the existing',
           'Stage26 tensor reconstruction. Wrong relative sign and a spurious 1/4',
           'are rejected. RGBeta triplet tensors still depend on a provisional',
           'component-coordinate identification; this does not certify a physical map.',
           '', '## Unresolved requirements (not test failures)', '']
    lines.extend('- '+x for x in report['remaining_blockers'])
    lines += ['', '## Final classification', '',
              '**Conditional UV operator evidence passes. An unconditional physical',
              'Matchete–RGBeta normalization certificate is not established.**',
              'No production RGE, matching or numerical code has been modified.', '']
    outdir.mkdir(parents=True,exist_ok=True)
    for p in targets:
        if p.exists() and not overwrite:
            raise ValueError('Unexpected existing report '+str(p))
    targets[0].write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    targets[1].write_text('\n'.join(lines),encoding='utf-8')
    print('RESULT:',SYMBOLIC_STATUS,flush=True)
    print('JSON:',targets[0],flush=True)
    print('REPORT:',targets[1],flush=True)
    return report


def symbolic_main() -> int:
    parser=argparse.ArgumentParser(description='Workstream A: independent abstract SU(2) triplet reference, replay of the native conditional signed-action identity, and final evidence classification.')
    act=parser.add_mutually_exclusive_group(required=True)
    act.add_argument('--self-test',action='store_true')
    act.add_argument('--all',action='store_true')
    parser.add_argument('--overwrite',action='store_true')
    parser.add_argument('--output-dir',default=str(SYMBOLIC_OUTPUT))
    args=parser.parse_args()
    try:
        if args.self_test:
            symbolic_self_test()
        else:
            all_stage(Path(args.output_dir).resolve(),args.overwrite)
        return 0
    except (OSError,ValueError,KeyError,TypeError,IndexError,AssertionError) as exc:
        print('FAILED:',exc,file=sys.stderr)
        return 1

def symbolic_entry():
    sys.exit(symbolic_main())


# Workstream A: actual RGBeta A(0) Dirac mass SU(2) covariance gate.

DIRAC_MASS_SCRIPT = Path('validation/lagrangian/NativeRGBetaValidation.wl')
SOURCE = Path('RGE/running/rgbeta/T3RGBetaModel.wl')
DIRAC_MASS_OUTPUT = Path('Reports/output/workstream_a/a0_dirac_mass_ward')
NATIVE = DIRAC_MASS_OUTPUT / 'native_rgbeta/A_p0.json'
REPORT = DIRAC_MASS_OUTPUT / 'a0_dirac_mass_ward.json'
NATIVE_STATUS = 'NativeA0FandFcMassTensorCaptured'
STATUS_FAIL = 'NativeA0DiracMassSU2WardViolationConfirmed'
STATUS_PASS = 'NativeA0DiracMassSU2WardPassed'


class AuditError(RuntimeError):
    pass


def dirac_mass_require(condition: bool, reason: str) -> None:
    if not condition:
        raise AuditError(reason)


def matrices() -> tuple[sp.Matrix, sp.Matrix, sp.Matrix]:
    return (sp.Matrix([[0, 1], [1, 0]]) / 2,
            sp.Matrix([[0, -sp.I], [sp.I, 0]]) / 2,
            sp.Matrix([[1, 0], [0, -1]]) / 2)


def residuals(c: sp.Matrix, conjugate_second: bool = False) -> list[sp.Matrix]:
    dirac_mass_require(c.shape == (2, 2), 'Expected a 2x2 mass contraction tensor')
    return [sp.simplify(t.T * c + c * (-sp.conjugate(t) if conjugate_second else t))
            for t in matrices()]


def dirac_mass_zero(m: sp.Matrix) -> bool:
    return all(sp.simplify(x) == 0 for x in m)


def source_guard(root: Path) -> str:
    p = root / SOURCE
    dirac_mass_require(p.is_file(), 'Missing current RGBeta model source: ' + str(p))
    s = p.read_text(encoding='utf-8')
    compact = re.sub(r'\s+', '', re.sub(r'\(\*.*?\*\)', '', s, flags=re.S))
    # Guard the specific model-definition claims with the installed local file.
    for token in (
        'T3RGBetaAddHeavyFermion[dF_Integer,yF_]',
        'T3RGBetaGaugeRep[dF,yF]',
        'T3RGBetaGaugeRep[dF,-yF]',
        'AddFermionMass[MF,{F,Fc}',
        'del[T3RGBetaRep[dF],#1,#2]',
        'Chirality->Right',
    ):
        dirac_mass_require(token in compact, 'RGBeta source changed; inspect '+str(p)+' (missing '+token+')')
    return sha256(p.read_bytes()).hexdigest()


def check_native(r: dict[str, Any]) -> str:
    dirac_mass_require(r.get('format') == 't3-workstream-a-native-a0-mass-gauge-tensor-v1'
            and r.get('status') == NATIVE_STATUS and r.get('model') == 'A_p0',
            'Native RGBeta probe did not capture the actual A(0) mass tensor')
    for field, expected in (
        ('F_gauge_rep_inputform', '{U1Y[1/2], SU2L[fund]}'),
        ('Fc_gauge_rep_inputform', '{U1Y[-1/2], SU2L[fund]}'),
        ('MF_fields_inputform', '{F, Fc}'),
        ('MF_chirality', 'Right'),
        ('MF_internal_mass_tensor_prefactor', '2'),
    ):
        dirac_mass_require(r.get(field) == expected,
                'Native A(0) mass registration changed: '+field+' = '+str(r.get(field)))
    dirac_mass_require(r.get('both_fields_in_SU2_fundamental') is True
            and r.get('F_and_Fc_have_opposite_U1_hypercharge') is True
            and r.get('native_invariant_checked_by_rgbeta') is False
            and r.get('component_ward_evaluated_by_native_package') is False
            and r.get('mass_beta_evaluated') is False
            and r.get('production_files_modified') is False,
            'Unexpected native mass-probe metadata')
    inv = r.get('MF_group_invariant_kind')
    dirac_mass_require(inv in ('delta', 'epsilon', 'other'), 'Native mass invariant kind missing')
    expected = {
        'delta': 'del[SU2L[fund], dm1, dm2]',
        'epsilon': 'eps[SU2L[fund], dm1, dm2]',
    }
    if inv in expected:
        dirac_mass_require(r.get('MF_group_invariant_inputform') == expected[inv],
                'Native invariant expression does not match its stated kind')
    return inv


def analyze(r: dict[str, Any], source_hash: str) -> dict[str, Any]:
    invariant = check_native(r)
    dirac_mass_require(invariant != 'other',
            'Native MF invariant not recognized: cannot map to a physical tensor')
    delta, eps = sp.eye(2), sp.Matrix([[0, 1], [-1, 0]])
    c = delta if invariant == 'delta' else eps
    ward = residuals(c)
    passed = all(dirac_mass_zero(x) for x in ward)
    # Independent controls: only epsilon is invariant between two SU2 fundamentals.
    dirac_mass_require(all(dirac_mass_zero(x) for x in residuals(eps)),
            'Internal SU2 epsilon Ward reference is wrong')
    dirac_mass_require(not all(dirac_mass_zero(x) for x in residuals(delta)),
            'Internal SU2 delta Ward negative control unexpectedly passed')
    dirac_mass_require(all(dirac_mass_zero(x) for x in residuals(delta, conjugate_second=True)),
            'Fundamental versus antifundamental delta control unexpectedly failed')
    dirac_mass_require(passed == (invariant == 'epsilon'),
            'Native tensor classification inconsistent with exact SU2 Ward identity')
    return {
        'format': 't3-workstream-a-a0-native-dirac-mass-ward-v1',
        'status': STATUS_PASS if passed else STATUS_FAIL,
        'model': 'A_p0',
        'registered_F_representation': r['F_gauge_rep_inputform'],
        'registered_Fc_representation': r['Fc_gauge_rep_inputform'],
        'registered_MF_invariant': r['MF_group_invariant_inputform'],
        'native_MF_internal_prefactor': '2',
        'local_rgbeta_source_sha256': source_hash,
        'a0_hypercharge_sum_zero': True,
        'native_add_fermion_mass_registered': True,
        'actual_su2_mass_ward_passed': passed,
        'nonzero_SU2_generator_residuals': [i + 1 for i, x in enumerate(ward) if not dirac_mass_zero(x)],
        'su2_residual_matrices': [[[str(sp.simplify(v)) for v in row]
                                  for row in x.tolist()] for x in ward],
        'su2_epsilon_positive_control_passed': True,
        'su2_delta_negative_control_detected': True,
        'fundamental_antifundamental_delta_control_passed': True,
        'source_model_is_physically_mass_invariant': passed,
        'a0_yukawa_spinor_phase_mass_transport_certified': False,
        'physical_matchete_rgbeta_coupling_dictionary_certified': False,
        'production_files_modified': False,
        'next_gate': ('Mass tensor already SU2 covariant; proceed to one common spinor/mass phase map'
                      if passed else
                      'Before phase transport, correct the production SU2 mass invariant with a separate validated change; then rerun Ward and beta calculations'),
    }


def execute(root: Path) -> dict[str, Any]:
    source_hash = source_guard(root)
    out = root / DIRAC_MASS_OUTPUT
    (out / 'native_rgbeta').mkdir(parents=True, exist_ok=True)
    native = root / NATIVE
    if native.exists():
        native.unlink()  # prevent stale JSON being accepted
    cmd = ['wolframscript', '-file', str(root / DIRAC_MASS_SCRIPT), "dirac-mass", str(native)]
    try:
        proc = subprocess.run(cmd, cwd=root, capture_output=True, text=True,
                              errors='replace', check=False)
    except OSError as exc:
        raise AuditError('Could not launch wolframscript: ' + str(exc)) from exc
    log = out / 'native_rgbeta/A_p0.log'
    log.write_text(proc.stdout + '\nSTDERR:\n' + proc.stderr, encoding='utf-8')
    if proc.returncode != 0:
        details = ''
        if native.is_file():
            try:
                nr = json.loads(native.read_text(encoding='utf-8'))
                details = ': '+str(nr.get('failed_step', ''))+' '+str(nr.get('reason', ''))
            except (OSError, ValueError):
                pass
        raise AuditError(f'Native RGBeta mass registration failed (exit {proc.returncode})'
                         +details+'; see '+str(log))
    dirac_mass_require(native.is_file(), 'Wolfram returned success but native JSON missing: '+str(native))
    result = analyze(json.loads(native.read_text(encoding='utf-8')), source_hash)
    (root / REPORT).write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    return result


def dirac_mass_self_test() -> None:
    raw = {
        'format': 't3-workstream-a-native-a0-mass-gauge-tensor-v1',
        'status': NATIVE_STATUS, 'model': 'A_p0',
        'F_gauge_rep_inputform': '{U1Y[1/2], SU2L[fund]}',
        'Fc_gauge_rep_inputform': '{U1Y[-1/2], SU2L[fund]}',
        'both_fields_in_SU2_fundamental': True,
        'F_and_Fc_have_opposite_U1_hypercharge': True,
        'MF_fields_inputform': '{F, Fc}', 'MF_chirality': 'Right',
        'MF_group_invariant_inputform': 'del[SU2L[fund], dm1, dm2]',
        'MF_group_invariant_kind': 'delta',
        'MF_internal_mass_tensor_prefactor': '2',
        'native_invariant_checked_by_rgbeta': False,
        'component_ward_evaluated_by_native_package': False,
        'mass_beta_evaluated': False,
        'production_files_modified': False,
    }
    test = analyze(raw, 'fixture')
    dirac_mass_require(test['status'] == STATUS_FAIL and
            test['nonzero_SU2_generator_residuals'] == [1, 3],
            'Expected native delta mass violation not detected')
    good = dict(raw, MF_group_invariant_kind='epsilon',
                MF_group_invariant_inputform='eps[SU2L[fund], dm1, dm2]')
    dirac_mass_require(analyze(good, 'fixture')['actual_su2_mass_ward_passed'] is True,
            'Epsilon positive control failed')
    for name, value in (
        ('Fc_gauge_rep_inputform','{U1Y[-1/2], Bar[SU2L[fund]]}'),
        ('both_fields_in_SU2_fundamental', False),
        ('MF_internal_mass_tensor_prefactor', '1'),
    ):
        bad = dict(raw, **{name: value})
        try:
            analyze(bad, 'fixture')
        except AuditError:
            pass
        else:
            raise AuditError('Did not reject corrupt native fixture: '+name)
    print('PASS: exact SU2 mass Ward; delta fails generators 1,3; epsilon passes; conjugate-rep delta passes; negative controls')


def dirac_mass_main() -> int:
    ap = argparse.ArgumentParser(description='Workstream A: actual RGBeta A(0) Dirac mass SU(2) covariance gate.')
    ap.add_argument('--self-test', action='store_true')
    ap.add_argument('--all', action='store_true')
    ap.add_argument('--repo-root', type=Path, default=ROOT)
    args = ap.parse_args()
    try:
        if args.self_test:
            dirac_mass_self_test()
            return 0
        dirac_mass_require(args.all, 'Specify --all or --self-test')
        r = execute(args.repo_root.resolve())
        print(r['status'])
        print('Native RGBeta MF tensor: '+r['registered_MF_invariant'])
        print('Independent SU(2) Ward residuals: '+str(r['nonzero_SU2_generator_residuals']))
        print('Mass phase transport / physical dictionary: NOT CERTIFIED')
        print('Report: '+str(args.repo_root.resolve()/REPORT))
        return 0 if r['actual_su2_mass_ward_passed'] else 4
    except (AuditError, ValueError, KeyError, OSError, TypeError) as exc:
        print('A(0) mass gauge covariance audit BLOCKED: '+str(exc), file=sys.stderr)
        return 2

def dirac_mass_entry():
    sys.exit(dirac_mass_main())


MODES = {
    'cg': cg_entry,
    'triplet': triplet_entry,
    'symbolic': symbolic_entry,
    'dirac-mass': dirac_mass_entry
}


def main():
    """Dispatch one explicit validation mode; its remaining arguments are unchanged."""
    if len(sys.argv) == 1 or sys.argv[1] in ("-h", "--help"):
        print("Usage: python "+Path(__file__).name+" MODE [options]")
        print("Modes: "+", ".join(MODES))
        return 0 if len(sys.argv)>1 else 2
    mode = sys.argv.pop(1)
    if mode not in MODES:
        print("Unknown mode: "+mode, file=sys.stderr)
        return 2
    return MODES[mode]()


if __name__ == "__main__":
    sys.exit(main())
