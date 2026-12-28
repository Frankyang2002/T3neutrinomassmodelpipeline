"""Independent validation calculations: bc quartic covariance.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
from collections import defaultdict
import hashlib
from itertools import product
import json
from pathlib import Path
import sympy as sp
from validation.conventions.group_factors.rgbeta_geometry import rg_beta_explicit_basis_parse_fields as parse_fields
from validation.conventions.group_factors.rgbeta_geometry import rg_beta_explicit_basis_eval_component as eval_component
from validation.conventions.group_factors.rgbeta_geometry import rg_beta_explicit_basis_SOURCE_ORDER as SOURCE_ORDER
from validation.conventions.group_factors.rgbeta_geometry import reindexed_doublet_tensor
from validation.conventions.group_factors.quartic_basis_algebra import solve_basis
from validation.conventions.group_factors.quartic_basis_algebra import TensorCertificateError
from validation.conventions.group_factors.quartic_basis_algebra import exact
from validation.rge.native_quartic_action import quartic_prefactor_audit_FOLDER as FOLDER
from validation.rge.native_quartic_action import quartic_prefactor_audit_run as run_stage23
from validation.rge.native_quartic_action import quartic_prefactor_audit_compact as compact
from validation.conventions.group_factors.rgbeta_geometry import rg_beta_explicit_basis_verify_sources as verify_sources

# BCQuarticRemainderCovariance reference
MODELS = ('B_-1', 'C_-1')
# A *source fingerprint*: refuse unreviewed modifications or stale exports.
OLD = {
 'lambdaS1barS2S2bar2': '(del[SU2L[fund],t3i1,t3i4]*del[SU2L[fund],t3i2,t3i3])/2+(del[SU2L[fund],t3i1,t3i3]*del[SU2L[fund],t3i2,t3i4])/2',
 'lambdaS1bar2S2bar2': '(del[SU2L[fund],t3i1,t3i4]*del[SU2L[fund],t3i2,t3i3])/2+(del[SU2L[fund],t3i1,t3i3]*del[SU2L[fund],t3i2,t3i4])/2',
 'lambdaS1S1bar2S2bar': '(del[SU2L[fund],t3i1,t3i3]*del[SU2L[fund],t3i2,t3i4])/2+(del[SU2L[fund],t3i1,t3i2]*del[SU2L[fund],t3i3,t3i4])/2',
 'lambdaHHdagS1barS1bar': '(del[SU2L[fund],t3i1,t3i4]*del[SU2L[fund],t3i2,t3i3])/2+(del[SU2L[fund],t3i1,t3i3]*del[SU2L[fund],t3i2,t3i4])/2',
}
# Tensors proposed for correction; functions are tested against the native
# Matchete component basis, NOT inferred to be registered in current RGBeta.
bc_quartic_remainder_covariance_PROPOSED = {
 'lambdaS1barS2S2bar2': '(eps[SU2L[fund],t3i1,t3i4]*del[SU2L[fund],t3i2,t3i3]+eps[SU2L[fund],t3i1,t3i3]*del[SU2L[fund],t3i2,t3i4])/2',
 'lambdaS1bar2S2bar2': '(eps[SU2L[fund],t3i1,t3i4]*eps[SU2L[fund],t3i2,t3i3]+eps[SU2L[fund],t3i1,t3i3]*eps[SU2L[fund],t3i2,t3i4])/2',
 'lambdaS1S1bar2S2bar': '(del[SU2L[fund],t3i1,t3i3]*eps[SU2L[fund],t3i2,t3i4]+del[SU2L[fund],t3i1,t3i2]*eps[SU2L[fund],t3i3,t3i4])/2',
 'lambdaHHdagS1barS1bar': '(eps[SU2L[fund],t3i1,t3i4]*eps[SU2L[fund],t3i2,t3i3]+eps[SU2L[fund],t3i1,t3i3]*eps[SU2L[fund],t3i2,t3i4])/2',
}
bc_quartic_remainder_covariance_FIELDS = {
 'lambdaS1barS2S2bar2': ['S1dag','S2','S2dag','S2dag'],
 'lambdaS1bar2S2bar2': ['S1dag','S1dag','S2dag','S2dag'],
 'lambdaS1S1bar2S2bar': ['S1','S1dag','S1dag','S2dag'],
 'lambdaHHdagS1barS1bar': ['Hdag','Hdag','S1dag','S1dag'],
}
GENS = (sp.Matrix([[0,1],[1,0]])/2,
        sp.Matrix([[0,-sp.I],[sp.I,0]])/2,
        sp.diag(sp.Rational(1,2), -sp.Rational(1,2)))
INDEXES = tuple(product(range(2), repeat=4))


def fail(msg):
    raise ValueError('Stage24 fail-closed: '+msg)


def bc_quartic_remainder_covariance_components(expr):
    return {i:sp.simplify(eval_component(expr,i)) for i in INDEXES}


def bc_quartic_remainder_covariance_covariance(expr, fields):
    if len(fields) != 4 or any(x not in SOURCE_ORDER for x in fields):
        fail('Unsupported field representation for B/C SU2 covariance')
    tensor = bc_quartic_remainder_covariance_components(expr)
    failures = []
    witnesses = []
    for g in GENS:
        gs = tuple(-sp.conjugate(g) if f.endswith('dag') else g for f in fields)
        residual = {}
        for i in INDEXES:
            val = sp.simplify(sum(gs[axis][j,i[axis]] * tensor[i[:axis]+(j,)+i[axis+1:]]
                                  for axis in range(4) for j in range(2)))
            if val != 0: residual[i] = val
        failures.append(len(residual))
        witnesses.append({'indices_0_based':list(next(iter(residual))),
                          'exact_residual':str(next(iter(residual.values())))} if residual else None)
    return {'su2_covariant': failures == [0,0,0],
            'nonzero_residuals_T1_T2_T3':failures,
            'first_counterexamples_T1_T2_T3':witnesses}


def group_blocks(mat_model, inv_model):
    m=defaultdict(list); r=defaultdict(list)
    for t in mat_model['tensors']:
        m[''.join(map(str,t['counts']))].append(t)
    for t in inv_model['invariants']:
        species=parse_fields(t['native_fields_inputform'])
        r[''.join(str(species.count(k)) for k in SOURCE_ORDER)].append(t)
    return m,r


def global_doublet_scan(m,r):
    # A *restricted* but physically coherent test: each complex doublet and its
    # conjugate are reindexed by the same real epsilon matrix J. No independent
    # field-specific, block-specific, or arbitrary unitary transformations.
    scores=[]
    for bits in product((0,1), repeat=3):
        selected=tuple(field for i,field in enumerate(SOURCE_ORDER) if bits[i//2])
        aligned=[]
        for block in sorted(m):
            if any(t['dimensions'] != [2,2,2,2] for t in m[block]):
                fail('Unexpected non-doublet in B/C global scan')
            cols=[]
            for v in r[block]:
                v=dict(v)
                if v['symbol']=='lambdaHHdagS1barS2barCross':
                    v['native_invariant_expression_inputform']='del[SU2L[fund],t3i1,t3i3]*eps[SU2L[fund],t3i2,t3i4]'
                cols.append(reindexed_doublet_tensor(v,m[block][0],selected))
            try:
                solve_basis(m[block],cols)
                aligned.append(block)
            except (TensorCertificateError,ValueError):
                pass
        scores.append({'rotated_species':list(selected),'aligned_blocks':aligned})
    return {'choices':len(scores),'maximum_aligned_blocks':max(len(x['aligned_blocks']) for x in scores),
            'common_global_basis_exists':any(len(x['aligned_blocks'])==len(m) for x in scores),
            'witnesses':scores}


def calculate(mat, inv, stage23):
    if stage23.get('totals',{}).get('slots') != 50 or stage23.get('totals',{}).get('blocks') != 46 or stage23.get('signed_physical_coupling_map_certified') is not False:
        fail('Expected Stage23 uncertified 50/46 evidence')
    results={}
    for model in MODELS:
        m,r=group_blocks(mat['models'][model],inv['models'][model])
        rr={v['symbol']:v for records in r.values() for v in records}
        if len(m) != 6 or sum(map(len,r.values())) != 7 or len(rr) != 7:
            fail(model+': native six-block/seven-slot inventory changed')
        checks=[]
        for symbol in OLD:
            rec=rr.get(symbol)
            if not rec or parse_fields(rec['native_fields_inputform']) != bc_quartic_remainder_covariance_FIELDS[symbol]:
                fail(model+'/'+symbol+': field order or registration changed')
            if compact(rec['native_invariant_expression_inputform']) != OLD[symbol]:
                fail(model+'/'+symbol+': stale or unexpectedly changed source expression')
            old=bc_quartic_remainder_covariance_covariance(OLD[symbol],bc_quartic_remainder_covariance_FIELDS[symbol]); new=bc_quartic_remainder_covariance_covariance(bc_quartic_remainder_covariance_PROPOSED[symbol],bc_quartic_remainder_covariance_FIELDS[symbol])
            if old['su2_covariant'] or not new['su2_covariant']:
                fail(model+'/'+symbol+': unexpected SU2 covariance audit')
            key=''.join(str(bc_quartic_remainder_covariance_FIELDS[symbol].count(f)) for f in SOURCE_ORDER)
            mats=m[key]
            if len(mats) != 1:
                fail(model+'/'+key+': unexpected Matchete basis count')
            candidate={**{k:mats[0][k] for k in ('counts','dimensions')},
                       'species':bc_quartic_remainder_covariance_FIELDS[symbol],'symbol':symbol,
                       'components':[str(bc_quartic_remainder_covariance_components(bc_quartic_remainder_covariance_PROPOSED[symbol])[i]) for i in INDEXES]}
            geo=solve_basis(mats,[candidate])
            if geo['r_in_m'] != [['1']]:
                fail(model+'/'+symbol+': proposed replacement changes expected Matchete normalisation')
            twisted=reindexed_doublet_tensor(rec,mats[0],('S1','S1dag'))
            if [exact(x) for x in candidate['components']] != [exact(x) for x in twisted['components']]:
                fail(model+'/'+symbol+': proposed tensor differs from prior J reindex witness')
            checks.append({'symbol':symbol,'block':key,'native':old,'proposed':new,
                           'proposed_invariant_expression':bc_quartic_remainder_covariance_PROPOSED[symbol],
                           'exact_matchete_geometry_r_in_m':geo['r_in_m'],
                           'physical_coupling_certified':False})
        scan=global_doublet_scan(m,r)
        if scan['common_global_basis_exists'] or scan['maximum_aligned_blocks'] != 5:
            fail(model+': global coherent I/J obstruction changed')
        results[model]={'quartics':checks,'global_basis_scan':scan}
    return {'format':'stage24-bc-reused-quartic-su2-covariance-v1',
            'status':'AdditionalReusedInvariantCovarianceFailuresAndConditionalRepairCandidates',
            'source_phase':'after 110101 fix, before four additional native fixes',
            'field_convention':'fundamental U; conjugate fields conjugate(U); epsilon[0,1]=+1',
            'models':results,
            'totals':{'models':2,'old_non_covariant_slots':8,'proposed_covariant_slots':8,
                      'proposed_exact_matchete_1d_matches':8,
                      'restricted_global_I_or_J_basis_exists':False},
            'global_su2_component_basis_verified':False,
            'live_wolfram_candidate_covariance_checked':False,
            'physical_coupling_mapping_certified':False,'production_modified':False}


def run(base=FOLDER, output=None):
    stage23=run_stage23(base)
    names=('matchete_tensors.json','rgbeta_native_invariants.json')
    evidence={f:json.loads((base/f).read_text(encoding='utf-8-sig')) for f in names}
    res=calculate(evidence[names[0]],evidence[names[1]],stage23)
    res['input_sha256']={f:hashlib.sha256((base/f).read_bytes()).hexdigest() for f in names}
    if output:
        output.parent.mkdir(parents=True,exist_ok=True)
        output.write_text(json.dumps(res,indent=2)+'\n',encoding='utf-8')
    return res


def bc_quartic_remainder_covariance_main():
    ap=argparse.ArgumentParser(description='Stage 24 read-only B/C SU(2) audit of four additionally reused quartics.\n\nSource: fresh Stage22 Matchete/RGBeta native exports and Stage23 provenance.\nTests canonical U / conjugate(U) action on four fields, independent\nproposed del/eps substitutions, and exact native Matchete tensor spans.\nNo RGBeta/Matchete production source is modified or certified.\n\npython -m validation.conventions.group_factors.bc_quartic_covariance BCQuarticRemainderCovariance\n')
    ap.add_argument('--input-dir',type=Path,default=FOLDER)
    ap.add_argument('--output',type=Path,default=FOLDER/'stage24_bc_reused_covariance.json')
    args=ap.parse_args()
    try:res=run(args.input_dir,args.output)
    except (KeyError,IndexError,ValueError,TypeError,OSError,TensorCertificateError) as ex:ap.exit(2,str(ex)+'\n')
    print('Stage 24 B/C native SU2 failures:',res['totals']['old_non_covariant_slots'],'of 8')
    print('Proposed invariant SU2 + exact Matchete matches:',res['totals']['proposed_covariant_slots'],'of 8')
    print('Global coherent I/J reindexing:',res['totals']['restricted_global_I_or_J_basis_exists'])
    print('Physical coupling mapping: UNCERTIFIED')
    print('Report:',args.output)

# RGBeta110101Covariance reference
COUNTS = (1, 1, 0, 1, 0, 1)
rg_beta110101_covariance_FIELDS = ('H', 'Hdag', 'S1dag', 'S2dag')
ORIGINAL_FIRST = 'lambdaT3GeneralQ110101I1'
ORIGINAL_REUSED = 'lambdaHHdagS1barS2barCross'
# The expected native expressions are checked explicitly. Do NOT silently
# accept a changed or non-matching source, or infer native source from a fix.
EXPECTED = {
    ORIGINAL_FIRST: 'del[SU2L[fund],t3i1,t3i4]*eps[SU2L[fund],t3i2,t3i3]',
    ORIGINAL_REUSED: 'eps[SU2L[fund],t3i1,t3i3]*eps[SU2L[fund],t3i2,t3i4]',
}
rg_beta110101_covariance_PROPOSED = 'del[SU2L[fund],t3i1,t3i3]*eps[SU2L[fund],t3i2,t3i4]'
# Post-fix exports must match PROPOSED exactly, not a loose tensor equivalent.
_SIGMA = (
    sp.Matrix([[0, 1], [1, 0]]),
    sp.Matrix([[0, -sp.I], [sp.I, 0]]),
    sp.Matrix([[1, 0], [0, -1]]),
)
INDEX_GRID = tuple(product(range(2), repeat=4))


def rg_beta110101_covariance_components(expression: str) -> dict[tuple[int, ...], sp.Expr]:
    return {idx: sp.simplify(eval_component(expression, idx)) for idx in INDEX_GRID}


def generator_residual(tensor: dict[tuple[int,...], sp.Expr], generator: sp.Matrix):
    """Exact Lie-algebra variation of T_ijkl Phi^i (Phi*)^j (Phi*)^k (Phi*)^l.

    Each field index contracts its generator on the *right*: sum_j T_j G_ji.
    The three conjugate fields use -conjugate(G). All indices are native order.
    """
    gs = (generator, -sp.conjugate(generator), -sp.conjugate(generator), -sp.conjugate(generator))
    out = {}
    for idx in INDEX_GRID:
        res = sp.Integer(0)
        for axis, g in enumerate(gs):
            for b in range(2):
                other = list(idx)
                other[axis] = b
                res += g[b,idx[axis]] * tensor[tuple(other)]
        res = sp.simplify(res)
        if res != 0:
            out[idx] = res
    return out


def rg_beta110101_covariance_covariance(expression: str) -> dict:
    tensor = rg_beta110101_covariance_components(expression)
    witnesses = {}
    for i,sigma in enumerate(_SIGMA, start=1):
        res = generator_residual(tensor,sigma/2)
        witnesses[f'T{i}'] = {
            'nonzero_residual_components': len(res),
            'first_nonzero': [
                {'indices_1_based': [j+1 for j in idx], 'residual': str(value)}
                for idx,value in list(res.items())[:4]
            ],
        }
    return {
        'su2_covariant': all(x['nonzero_residual_components']==0 for x in witnesses.values()),
        'generator_checks':witnesses,
        'field_transformations': ['U', 'conjugate(U)', 'conjugate(U)', 'conjugate(U)'],
    }


def _native_tensor(native: dict, mat_ref: dict, expression: str):
    if tuple(parse_fields(native['native_fields_inputform'])) != rg_beta110101_covariance_FIELDS:
        raise ValueError('Native field order changed; do not assume covariance convention')
    if tuple(mat_ref['species']) != rg_beta110101_covariance_FIELDS or tuple(mat_ref['dimensions']) != (2,2,2,2):
        raise ValueError('Matchete field/component order changed; diagnostic not applicable')
    return {
        'symbol':native['symbol'], 'counts':list(COUNTS), 'dimensions':[2,2,2,2],
        'components':[str(rg_beta110101_covariance_components(expression)[idx]) for idx in INDEX_GRID],
    }


def analyze(matchete: dict, invariants: dict, declarations: dict) -> dict:
    verify_sources(matchete,invariants,declarations)
    result={
        'format':'stage22-su2-110101-native-covariance-diagnostic-v1',
        'status':'NativeExpressionSU2CovarianceAndProposedGeometryNotPhysicalCertification',
        'source':'Wolfram-exported native RGBeta invariant expressions and Matchete tensors',
        'component_convention':'Fundamental H transforms U; Bar[H], Bar[S1], Bar[S2] transform conjugate(U); epsilon[1,2]=+1',
        'native_wolfram_runtime_covariance_checked':False,
        'native_rgbeta_component_basis_verified':False,
        'potential_prefactors_verified':False,
        'physical_coupling_mapping_certified':False,
        'production_modified':False,
        'source_transition':'Pre-fix epsilon-epsilon OR post-fix delta-epsilon; checked explicitly',
        'models':{},
    }
    phases = []
    for label in MODELS:
        mt = [t for t in matchete['models'][label]['tensors'] if tuple(t['counts'])==COUNTS]
        nt = [t for t in invariants['models'][label]['invariants']
              if t['symbol'] in EXPECTED]
        if len(mt)!=2 or len(nt)!=2 or {t['symbol'] for t in nt}!=set(EXPECTED):
            raise ValueError(f'{label}: 110101 block inventory unexpected')
        nt = sorted(nt,key=lambda t:[ORIGINAL_FIRST,ORIGINAL_REUSED].index(t['symbol']))
        for t in nt:
            current=''.join(t['native_invariant_expression_inputform'].split())
            options = {EXPECTED[t['symbol']]}
            if t['symbol'] == ORIGINAL_REUSED:
                options.add(rg_beta110101_covariance_PROPOSED)
            if current not in options:
                raise ValueError(f'{label}/{t["symbol"]}: source invariant changed; inspect before trusting diagnosis')
        phase = ('PostFix' if ''.join(nt[1]['native_invariant_expression_inputform'].split()) == rg_beta110101_covariance_PROPOSED else 'PreFix')
        phases.append(phase)
        c0,c1=(rg_beta110101_covariance_covariance(t['native_invariant_expression_inputform']) for t in nt)
        cp=rg_beta110101_covariance_covariance(rg_beta110101_covariance_PROPOSED)
        if not c0['su2_covariant'] or c1['su2_covariant'] != (phase=='PostFix') or not cp['su2_covariant']:
            raise ValueError(f'{label}: native SU2 covariance result differs from verified case')
        original_records=[_native_tensor(t,mt[0],t['native_invariant_expression_inputform']) for t in nt]
        proposed_records=[original_records[0],_native_tensor(nt[1],mt[0],rg_beta110101_covariance_PROPOSED)]
        # Existing pair cannot be compared as an invertible basis without
        # changing a species' index convention; candidate MUST match exactly.
        old_M=sp.Matrix.hstack(*(sp.Matrix([exact(v) for v in x['components']]) for x in mt))
        old_R=sp.Matrix.hstack(*(sp.Matrix([exact(v) for v in x['components']]) for x in original_records))
        old_column_in_mat_span=[old_M.row_join(old_R[:,i]).rank()==old_M.rank() for i in range(2)]
        expected_span = [True, True] if phase == 'PostFix' else [True, False]
        if old_column_in_mat_span != expected_span:
            raise ValueError(f'{label}: native geometry status changed')
        new_map=solve_basis(mt,proposed_records)
        expect=[['1/2','1'],['-sqrt(3)/2','0']]
        A=sp.Matrix([[exact(x) for x in row] for row in new_map['r_in_m']])
        E=sp.Matrix([[exact(x) for x in row] for row in expect])
        if any(sp.simplify(x)!=0 for x in A-E):
            raise ValueError(f'{label}: candidate changed geometry; verify independently')
        if sp.simplify(A.det()-sp.sqrt(3)/2)!=0:
            raise ValueError(f'{label}: candidate determinant changed')
        result['models'][label]={
            'native_source_phase':phase,
            'block':'110101', 'matchete_symbols':[t['symbol'] for t in mt],
            'registered_rgbeta_symbols':[t['symbol'] for t in nt],
            'native_first':c0,
            'native_reused':c1,
            'proposed_replacement':{'expression_inputform':rg_beta110101_covariance_PROPOSED, **cp},
            'original_rgbeta_columns_in_matchete_span':old_column_in_mat_span,
            'proposed_exact_geometry':new_map,
            'proposed_matrix_determinant':str(sp.simplify(A.det())),
            'physical_mapping_certified':False,
        }
    if len(set(phases)) != 1:
        raise ValueError('B_-1 and C_-1 native source versions differ; refuse mixed-phase certification')
    result['native_source_phase'] = phases[0]
    result['counts']={'models_checked':2,'native_symbols_checked':4,
                      'native_pass':4 if phases[0]=='PostFix' else 2,
                      'native_fail':0 if phases[0]=='PostFix' else 2,
                      'proposed_pass':2,
                      'proposed_full_rank_geometry_blocks':2}
    return result


def rg_beta110101_covariance_main():
    parser=argparse.ArgumentParser(description="Stage 22 SU(2) covariance audit for B_-1/C_-1 quartic block 110101.\n\nReads the native RGBeta invariant expressions exported by Wolfram, checks exact\ninfinitesimal SU(2) covariance under H -> U H and conjugate -> U* conjugate,\nand tests a proposed replacement for one *reused* RGBeta invariant against\nMatchete's native component tensors. This produces diagnostic evidence ONLY.\nNo running code, vertices, or physical coupling maps are changed/certified.\n\npython -m validation.conventions.group_factors.bc_quartic_covariance RGBeta110101Covariance\n")
    parser.add_argument('--input-dir',type=Path,default=Path('output/general_t3_stage22'))
    parser.add_argument('--output',type=Path,default=None)
    args=parser.parse_args()
    files=['matchete_tensors.json','rgbeta_native_invariants.json','rgbeta_native_declarations.json']
    values=[json.loads((args.input_dir/f).read_text(encoding='utf-8-sig')) for f in files]
    report=analyze(*values)
    report['input_sha256']={f:hashlib.sha256((args.input_dir/f).read_bytes()).hexdigest() for f in files}
    output=args.output or args.input_dir/'stage22_110101_su2_covariance.json'
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print('Stage 22 native-expression SU2 covariance:', report['counts'])
    print('RGBeta source phase:',report['native_source_phase'])
    print('110101 basis transformation (conditional geometry):',report['models']['B_-1']['proposed_exact_geometry']['r_in_m'])
    print('Physical coupling mapping: UNCERTIFIED; production unchanged')
    print('Report:',output)


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('BCQuarticRemainderCovariance', 'RGBeta110101Covariance')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.conventions.group_factors.bc_quartic_covariance <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'BCQuarticRemainderCovariance':
        bc_quartic_remainder_covariance_main()
    elif check == 'RGBeta110101Covariance':
        rg_beta110101_covariance_main()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
