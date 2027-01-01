"""Independent validation calculations: bc quartic covariance.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations
import sys as _v59_sys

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
from validation.conventions.group_theory.rgbeta_geometry import rg_beta_explicit_basis_parse_fields as parse_fields
from validation.conventions.group_theory.rgbeta_geometry import rg_beta_explicit_basis_eval_component as eval_component
from validation.conventions.group_theory.rgbeta_geometry import rg_beta_explicit_basis_SOURCE_ORDER as SOURCE_ORDER
from validation.conventions.group_theory.rgbeta_geometry import reindexed_doublet_tensor
from validation.conventions.group_theory.quartic_basis_algebra import solve_basis
from validation.conventions.group_theory.quartic_basis_algebra import TensorCertificateError
from validation.conventions.group_theory.quartic_basis_algebra import exact
from validation.rge.native_quartic_action import quartic_prefactor_audit_FOLDER as FOLDER
from validation.rge.native_quartic_action import quartic_prefactor_audit_run as run_stage23
from validation.rge.native_quartic_action import quartic_prefactor_audit_compact as compact
from validation.conventions.group_theory.rgbeta_geometry import rg_beta_explicit_basis_verify_sources as verify_sources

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
    ap=argparse.ArgumentParser(description='Stage 24 read-only B/C SU(2) audit of four additionally reused quartics.\n\nSource: fresh Stage22 Matchete/RGBeta native exports and Stage23 provenance.\nTests canonical U / conjugate(U) action on four fields, independent\nproposed del/eps substitutions, and exact native Matchete tensor spans.\nNo RGBeta/Matchete production source is modified or certified.\n\npython -m validation.conventions.group_theory.bc_quartic_covariance BCQuarticRemainderCovariance\n')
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
    parser=argparse.ArgumentParser(description="Stage 22 SU(2) covariance audit for B_-1/C_-1 quartic block 110101.\n\nReads the native RGBeta invariant expressions exported by Wolfram, checks exact\ninfinitesimal SU(2) covariance under H -> U H and conjugate -> U* conjugate,\nand tests a proposed replacement for one *reused* RGBeta invariant against\nMatchete's native component tensors. This produces diagnostic evidence ONLY.\nNo running code, vertices, or physical coupling maps are changed/certified.\n\npython -m validation.conventions.group_theory.bc_quartic_covariance RGBeta110101Covariance\n")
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
        print("Usage: python -m validation.conventions.group_theory.bc_quartic_covariance <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'BCQuarticRemainderCovariance':
        bc_quartic_remainder_covariance_main()
    elif check == 'RGBeta110101Covariance':
        rg_beta110101_covariance_main()
    return 0




# T3BCSU2ComponentEquivalence independent reference
t3bcsu2componentequivalence__doc = 'Exact component-level residual constraints for Workstream C (B(-1), C(-1)).\n\nReads the full-residual export ZIP, not the untrusted source Lagrangian as Python.\nNo physical Wilson coefficients or counterterms are computed. All cancellations\nare conditional on registered native tensors satisfying the explicitly audited\nconditions, and on Bose symmetry of the source tensor projections.\n'
#!/usr/bin/env python3


import argparse
import re,collections, itertools, fractions, pathlib, hashlib, json, sys, zipfile

# Tiny parser of Matchete InputForm (read only) 
TOK = re.compile(r'\s*([A-Za-z$][A-Za-z0-9$]*|\d+|[\[\]\{\}\(\),+\-*/^])')
class ParseError(ValueError): pass
class Parser:
  def __init__(self,source):
    matches = list(TOK.finditer(source)); self.ts=[m.group(1) for m in matches]; self.i=0
    if ''.join(m.group(0) for m in matches).strip() != source.strip():
      at=sum(len(m.group(0)) for m in matches); raise ParseError('unknown text at '+repr(source[at:at+80]))
  def pop(self,p=None):
    if self.i>=len(self.ts):raise ParseError('end of input')
    x=self.ts[self.i]; self.i+=1
    if p is not None and x!=p:raise ParseError('expected '+p+', got '+x)
    return x
  def peek(self):return self.ts[self.i] if self.i<len(self.ts) else None
  def parse(self):
    node=self.sum()
    if self.peek() is not None:raise ParseError('trailing: '+repr(self.ts[self.i:self.i+10]))
    return node
  def sum(self):
    first=self.product(); seq=[first]
    while self.peek() in ('+','-'):
      op=self.pop(); n=self.product(); seq.append(n if op=='+' else ('neg',n))
    return first if len(seq)==1 else ('add',tuple(seq))
  def product(self):
    first=self.power(); seq=[first]
    while self.peek() in ('*','/'):
      op=self.pop(); n=self.power();seq.append(n if op=='*' else ('inv',n))
    return first if len(seq)==1 else ('mul',tuple(seq))
  def power(self):
    node=self.unary()
    if self.peek()=='^':self.pop();node=('pow',node,self.power())
    return node
  def unary(self):
    if self.peek()=='-':self.pop();return ('neg',self.unary())
    if self.peek()=='+':self.pop();return self.unary()
    return self.atom()
  def atom(self):
    t=self.pop()
    if t=='(':
      x=self.sum();self.pop(')');return x
    if t=='{':
      xs=[]
      if self.peek()!='}':
        xs.append(self.sum())
        while self.peek()==',':self.pop();xs.append(self.sum())
      self.pop('}');return ('list',tuple(xs))
    if t.isdigit():return ('num',int(t))
    if not re.fullmatch('[A-Za-z$][A-Za-z0-9$]*',t):raise ParseError('bad atom '+t)
    if self.peek()=='[':
      self.pop();xs=[]
      if self.peek()!=']':
        xs.append(self.sum())
        while self.peek()==',':self.pop();xs.append(self.sum())
      self.pop(']');return ('call',t,tuple(xs))
    return ('sym',t)

def iscall(x,name=None):return isinstance(x,tuple) and x[0]=='call' and (name is None or x[1]==name)
def sym(x):
  if x[0]=='sym':return x[1]
  raise ParseError('not sym '+repr(x))
def call(x,name):
  if not iscall(x,name):raise ParseError('not '+name+' '+repr(x))
  return x[2]
def lst(x):
  if x[0]!='list':raise ParseError('not list '+repr(x))
  return x[1]
def name_bar(x):
  if iscall(x,'Bar'):
    a=call(x,'Bar')
    if len(a)!=1:raise ParseError('Bar')
    return (sym(a[0]),True)
  return sym(x),False

def flatten_sum(x):
  if x[0]=='add':
    return sum((flatten_sum(y) for y in x[1]),[])
  if x[0]=='neg':return [('neg',y) for y in flatten_sum(x[1])]
  return [x]

def get_factors(x):
  sgn=fractions.Fraction(1); factors=[]
  def walk(node,modifier=1):
    nonlocal sgn
    k=node[0]
    if k=='neg':sgn*=-1;walk(node[1],modifier)
    elif k=='mul':
      for q in node[1]:walk(q,modifier)
    elif k=='inv':walk(node[1],-modifier)
    elif k=='num':sgn*=fractions.Fraction(node[1])**modifier
    elif k=='pow':
      b,e=node[1:]
      if e[0]!='num':raise ParseError('unexpected power')
      if b[0]=='num':sgn*=fractions.Fraction(b[1])**(modifier*e[1])
      else:
        for _ in range(e[1]):walk(b,modifier)
    else:
      if modifier==-1:raise ParseError('unexpected inverse '+repr(node))
      factors.append(node)
  walk(x)
  return sgn,factors

def index(x):
  if iscall(x,'Bar'):x=call(x,'Bar')[0]
  k,typ=call(x,'Index');return (sym(k),repr(typ))

def labels(factors):
  cgs=[];fields=[];couplings=[]
  for f in factors:
    barred=False
    if iscall(f,'Bar'):
      f=call(f,'Bar')[0];barred=True
    if iscall(f,'CG'):
      n,slots=call(f,'CG');cgname,barname=name_bar(n)
      if barred: raise ParseError('Bar CG outer?')
      cgs.append((cgname,barname,tuple((index(s),iscall(s,'Bar')) for s in lst(slots))))
    elif iscall(f,'Field'):
      n,kind,indices,extra=call(f,'Field');fields.append((sym(n),barred,index(lst(indices)[0])))
    elif iscall(f,'Coupling'):
      n,indices,order=call(f,'Coupling'); couplings.append((sym(n),barred))
    else:raise ParseError('unexpected factor '+repr(f)[:300])
  return cgs,fields,couplings

def eps(a,b):return (a==1 and b==2)-(a==2 and b==1)
def inv_tensor_value(slots,matching,values):
  score=1
  for i,j in matching:
    s,t=slots[i],slots[j]
    x,y=values[i],values[j]
    score *= eps(x,y) if s==t else (x==y)
  return score
MATCHINGS=(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))
# For identical bosons, invariant CG tensors must be symmetric in the indicated slots.
SYM={
  'T3Scalar1SelfCGInv1':((0,2),(1,3)),
  'T3MENativeS2SelfCGInv1':((0,2),(1,3)),
  'T3MENativeExtraQ000112I1CG':((2,3),),
  'T3MENativeExtraQ000202I1CG':((0,1),(2,3)),
  'T3MENativeExtraQ001201I1CG':((1,2),),
  'T3MENativeExtraQ020020I1CG':((0,1),(2,3)),
  'T3MENativeExtraQ020200I1CG':((0,1),(2,3)),
}

def project_components(v,swaps):
  if not swaps:return v
  accum={tuple(k):fractions.Fraction(x) for k,x in v.items()}
  for a,b in swaps:
    new={}
    for idx in itertools.product((1,2),repeat=4):
      idxswap=list(idx);idxswap[a],idxswap[b]=idxswap[b],idxswap[a]
      new[idx]=(accum[idx]+accum[tuple(idxswap)])/2
    accum=new
  return accum

def independent_basis(slots,name):
  import sympy as sp
  assert len(slots)==4
  candidates=[]
  for matching in MATCHINGS:
    raw={seq:inv_tensor_value(slots,matching,seq) for seq in itertools.product((1,2),repeat=4)}
    projected=project_components(raw,SYM.get(name,()))
    candidates.append(projected)
  basis=[];vectors=[]
  for c in candidates:
    vec=[c[k] for k in sorted(c)]
    if sp.Matrix(vectors+[vec]).rank()>len(vectors):
      basis.append(c);vectors.append(vec)
  return basis

# Evaluate symbolic polynomial for one candidate tensor per CG label. 
# Monomial = sorted coupling factors, sorted scalar (bar/label/component) factors; coefficient rational.
def polynomial(terms,tensor=None,mode='all'):
  res=collections.defaultdict(fractions.Fraction)
  for term in terms:
    coef,factors=get_factors(term)
    cg,fs,cs=labels(factors)
    if len(cg)>1:raise ValueError('multiple CGs')
    if mode=='base' and cg:continue
    if mode=='cg' and not cg:continue
    dummies=sorted(set(([v[0] for v in cg[0][2]] if cg else [])+[f[2] for f in fs]))
    for ass in itertools.product((1,2),repeat=len(dummies)):
      mapping=dict(zip(dummies,ass))
      cgval=1
      if cg:
        if tensor is None:raise ValueError('missing CG tensor')
        cgindices=tuple(mapping[q[0]] for q in cg[0][2])
        cgval=tensor[cgindices]
      if not cgval:continue
      fkey=tuple(sorted((field,barred,mapping[idx]) for field,barred,idx in fs))
      ckey=tuple(sorted(cs))
      res[(ckey,fkey)]+=coef*cgval
  return {k:v for k,v in res.items() if v}

class Evidence:
  def __init__(self, archive):
    self.archive=zipfile.ZipFile(archive)
    self.names=set(self.archive.namelist())
  def text(self, name):
    if name not in self.names:raise ValueError('Missing archive member: '+name)
    return self.archive.read(name).decode('utf-8')
  def sha(self,name):
    if name not in self.names:raise ValueError('Missing archive member: '+name)
    return hashlib.sha256(self.archive.read(name)).hexdigest()

def audit_model(evidence,model):
  pre=f'{model}_full_eft1_residual'
  manifest=json.loads(evidence.text(pre+'_full_residual_manifest.json'))
  summary=[]; groups_by_cg={}
  for group in manifest['coupling_groups']:
    text=evidence.text(group['file'])
    terms=flatten_sum(Parser(text).parse())
    if len(terms)!=group['additive_terms']:raise ValueError('Term mismatch '+str((len(terms),group)))
    cgs=[]
    for t in terms:
      cg,_,_=labels(get_factors(t)[1]);cgs+=cg
    labels_set=set(cg[0] for cg in cgs)
    if len(labels_set)!=1:raise ValueError('multiple CG labels '+str(labels_set))
    label=next(iter(labels_set))
    representative=next(x for x in cgs if not x[1])
    slots=tuple(x[1] for x in representative[2])
    basis=independent_basis(slots,label)
    # Construct a component tensor satisfying the independently solved
    # conditions.  This checks every ORIGINAL term, including the CG-free
    # delta contractions, against all tensor-bearing terms exactly.
    if label=='T3MENativeCrossCGInv1':coeffs=(1,-1)
    elif label=='T3MENativeCrossCGInv2':coeffs=(1,1)
    else:coeffs=(1,)
    if len(coeffs)!=len(basis):raise ValueError('Unexpected source CG rank')
    exact_tensor={key:sum(c*array[key] for c,array in zip(coeffs,basis))
      for key in basis[0]}
    if polynomial(terms,exact_tensor):
      raise ValueError('Exact conditional component cancellation failed: '+group['structural_sector'])
    base=polynomial(terms,mode='base')
    projection=[polynomial(terms,tensor,mode='cg') for tensor in basis]
    keys=set(base).union(*(set(q) for q in projection))
    rows=[([q.get(k,0) for q in projection],-base.get(k,0),k) for k in keys]
    summary.append(dict(sector=group['structural_sector'],raw_terms=len(terms),cg=label,rank=len(basis),n_equations=len(rows),n_base_monomials=len(base),n_cg_monomials_per_basis=[len(p) for p in projection]))
    if label not in groups_by_cg:groups_by_cg[label]=dict(rows=[],rank=len(basis),basis=basis)
    if groups_by_cg[label]['rank']!=len(basis):raise ValueError('basis rank changed')
    groups_by_cg[label]['rows']+=rows
  import sympy as sp
  results={}
  for label,data in groups_by_cg.items():
    rows=data['rows'];rank=data['rank'];A=sp.Matrix([[sp.Rational(x) for x in row[0]] for row in rows]);b=sp.Matrix([sp.Rational(row[1]) for row in rows]);
    rA=A.rank();rAb=A.row_join(b).rank()
    if rAb>rA:status='INCONSISTENT'; sol=None
    else:
      sol_set=sp.linsolve((A,b));sol=next(iter(sol_set));status='UNIQUE' if rA==rank else 'NONUNIQUE'
    failrows=[]
    if status=='INCONSISTENT':
      # Find minimal incremental set of inconsistent row constraints to illustrate contradiction
      sel=[]
      for ix,row in enumerate(rows):
        trial=sel+[ix];ta=sp.Matrix([[sp.Rational(z) for z in rows[i][0]] for i in trial]);tb=sp.Matrix([sp.Rational(rows[i][1]) for i in trial]);
        if ta.row_join(tb).rank()>ta.rank():failrows=trial;break
        if ta.rank()>len(sel):sel.append(ix)
      if failrows:
        failrows=[dict(coefficients=[str(k) for k in rows[i][0]],rhs=str(rows[i][1]),monomial=str(rows[i][2])[:700]) for i in failrows]
    results[label]=dict(status=status,n_equations=len(rows),rank=rank,matrix_rank=rA,augmented_rank=rAb,required_coefficients=[str(s) for s in sol] if sol is not None else None,contradiction=failrows)
  if sum(q['raw_terms'] for q in summary)!=137 or len(summary)!=25:
    raise ValueError('Expected exactly 137 additive terms across 25 sectors')
  return summary,results

def self_test():
  for s in ['-(1*2/4)+X[]^2','Foo[Bar[Index[d$$1,T3BSMd2]],{2}]']:
    try:Parser(s).parse()
    except Exception as e: raise AssertionError(('parser',s,str(e))) from e
  slots=(False,True,True,False)
  b=independent_basis(slots,'T3MENativeCrossCGInv1')
  assert len(b)==2
  assert eps(1,2)==1 and eps(2,1)==-1
  assert len(independent_basis((False,False,False,False),'T3MENativeExtraQ020020I1CG'))==1
  print('PASS: expression parser, SU(2) invariant basis rank and bosonic symmetry projection')

def check_native_files(path,model):
  if not path:return None
  p=pathlib.Path(path)
  matches=sorted(p.glob(f'{model}_*native_cross_cg_check.json'))
  if not matches:return {'available':False,'reason':'Native CG check JSON not found'}
  if len(matches)!=1:raise ValueError('Ambiguous native CG checks '+str(matches))
  record=json.loads(matches[0].read_text(encoding='utf-8'))
  if record.get('format')!='t3-bc-native-cross-cg-exact-component-check-v1':
    raise ValueError('Unexpected native CG check format '+str(matches[0]))
  expected={'B_m1':'B_-1','C_m1':'C_-1'}[model]
  if record.get('model')!=expected:raise ValueError('Incorrect model in native CG check')
  arrpath=matches[0].with_name(matches[0].name.replace('_native_cross_cg_check.json','_native_cross_cg_arrays.inputform.txt'))
  if not arrpath.is_file() or arrpath.stat().st_size<10:
    raise ValueError('Missing exact native CG tensor arrays: '+str(arrpath))
  # Independently crosscheck the solved basis coefficients rather than
  # accepting the Wolfram script's boolean alone.
  a1=record.get('CrossInv1_coeff_A_inputform')
  b1=record.get('CrossInv1_coeff_B_inputform')
  a2=record.get('CrossInv2_coeff_A_inputform')
  b2=record.get('CrossInv2_coeff_B_inputform')
  coefficients_consistent=(a1=='1' and b1=='-1' and isinstance(a2,str)
     and a2==b2 and a2 not in ('0','0.','0.0'))
  native_truth=(record.get('native_cross_conditions_met') is True and
     coefficients_consistent and record.get('CrossInv1_in_singlet_span') is True and
     record.get('CrossInv2_in_singlet_span') is True and
     record.get('CrossInv1_nonzero') is True and record.get('CrossInv2_nonzero') is True)
  return {'available':True,
          'file':str(matches[0]),
          'native_arrays_file':str(arrpath),
          'native_arrays_sha256':hashlib.sha256(arrpath.read_bytes()).hexdigest(),
          'independently_checked_coefficients_consistent':coefficients_consistent,
          'CrossInv1_exact_required_A_minus_B':record.get('CrossInv1_exact_required_A_minus_B') is True,
          'CrossInv2_required_equal_A_B_coefficients':record.get('CrossInv2_required_equal_A_B_coefficients') is True,
          'native_cross_conditions_met':native_truth,
          'native_coefficients':{k:v for k,v in record.items() if k.endswith('_inputform')}}

def t3bcsu2componentequivalence__run(args):
  ev=Evidence(args.archive)
  audit_summary=json.loads(ev.text('summary.json'))
  if audit_summary.get('format')!='t3-bc-complete-eft1-residual-audit-v1':
    raise ValueError('Invalid attached full residual summary format')
  if len(audit_summary.get('models',[]))!=2:raise ValueError('Expected B/C residual summary')
  out={'format':'t3-bc-su2-residual-component-constraints-v1',
       'source_zip':str(pathlib.Path(args.archive).resolve()),
       'status':'ConditionalComponentCancellationNativeTensorEvidencePending',
       'assumptions':['SU(2) doublet fundamental/anti-fundamental epsilon and delta conventions',
          'Four-boson tensors symmetrized on identical source-field legs',
          'Conjugate CG component tensors use the conjugate source values',
          'All four component-field variables and all spurion/coupling variables are symbolic and independent'],
       'physical_matching_certified':False,
       'renormalized_finite_C5_computed':False,
       'models':[]}
  for model in ('B_m1','C_m1'):
    observed=next((j for j in audit_summary['models'] if j['model']=={'B_m1':'B_-1','C_m1':'C_-1'}[model]),None)
    if observed is None:raise ValueError('Missing benchmark model in summary')
    fpre=model+'_full_eft1_residual_'
    for key,filename in [('saved_eomeft','saved_eomeft_full.inputform.txt'),
       ('reconstructed_candidate','reconstructed_candidate_full.inputform.txt'),
       ('symbolic_residual','full_symbolic_residual.inputform.txt')]:
      got=ev.sha(fpre+filename);want=observed['full_expression_sha256'][key]
      if got!=want:raise ValueError(f'{model} hash mismatch for {key}: {got} != {want}')
    sectors,solved=audit_model(ev,model)
    family_keys=set(solved)
    if family_keys != set(SYM)|{'T3MENativeCrossCGInv1','T3MENativeCrossCGInv2'}:
      raise ValueError('Unexpected native tensor family inventory: '+str(family_keys))
    # Exact source-independent solutions for the mixed-tensor families.
    inv1=solved['T3MENativeCrossCGInv1']
    inv2=solved['T3MENativeCrossCGInv2']
    if inv1['status']!='UNIQUE' or inv1['required_coefficients']!=['1','-1']:
      raise ValueError('CrossInv1 basis requirement changed: '+str(inv1))
    if inv2['status']!='NONUNIQUE' or inv2['matrix_rank']!=1 or not any('tau0' in str(x) for x in inv2['required_coefficients']):
      raise ValueError('CrossInv2 necessary subspace changed: '+str(inv2))
    # Seven families have zero component polynomial for EVERY invariant allowed
    # by the source Bose symmetries; their normalization is irrelevant.
    other={k:v for k,v in solved.items() if k not in ("T3MENativeCrossCGInv1","T3MENativeCrossCGInv2")}
    if any(v['matrix_rank']!=0 or v['augmented_rank']!=0 for v in other.values()):
      raise ValueError('Non-cross residual not identically zero')
    native=check_native_files(args.native_checks_directory,model)
    out['models'].append({'model':observed['model'],
      'residual_sha256':observed['full_expression_sha256']['symbolic_residual'],
      'raw_terms':sum(s['raw_terms'] for s in sectors),
      'sector_count':len(sectors),'tensor_family_count':len(solved),
      'constructive_all_25_sectors_zero_under_required_tensors':True,
      'noncross_bose_symmetric_families_cancelled':len(other),
      'exact_mixed_tensor_condition_1':'CrossInv1 = A - B',
      'exact_mixed_tensor_condition_2':'CrossInv2 = gamma*(A + B), gamma nonzero',
      'basis_A':'delta(i,j)*delta(k,l)',
      'basis_B':'delta(i,k)*delta(j,l)',
      'linear_constraints':solved,'sector_inventory':sectors,
      'native_tensor_test':native,
      'component_equivalence_proven':(native is not None and native.get('native_cross_conditions_met') is True),
      'matchete_lagrangian_check_original_passed':False,
      'physical_matching_certified':False})
  if out['models'][0]['residual_sha256']!=out['models'][1]['residual_sha256']:
    raise ValueError('The two benchmark residual expressions differ')
  if all(m['component_equivalence_proven'] for m in out['models']):
    out['status']='ExactComponentEquivalenceUnderNativeCGAndBoseSymmetries'
  elif args.native_checks_directory:
    out['status']='NativeCGEvidenceIncompleteOrConditionsFailed'
  pathlib.Path(args.output).parent.mkdir(parents=True,exist_ok=True)
  pathlib.Path(args.output).write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
  for item in out['models']:
    print(item['model']+': 137 terms/25 sectors; 7 Bose tensor families cancel; CrossInv1=A-B, CrossInv2=gamma(A+B); native='+('MET' if item['component_equivalence_proven'] else 'PENDING/FAILED'))
  print('PASS: hashes and conditional SU(2) component identities; report='+str(args.output))



def _v59_entry_T3BCSU2ComponentEquivalence():
  parser=argparse.ArgumentParser(description=t3bcsu2componentequivalence__doc)
  parser.add_argument('--archive',help='T3BC_FullEFT1Residual_Outputs.zip')
  parser.add_argument('--output',help='Path to JSON summary')
  parser.add_argument('--native-checks-directory',help='Optional new native CG check outputs')
  parser.add_argument('--self-test',action='store_true')
  args=parser.parse_args()
  try:
    if args.self_test:self_test()
    else:
      if not args.archive or not args.output:parser.error('--archive and --output are required')
      t3bcsu2componentequivalence__run(args)
  except (ValueError,ParseError,KeyError,AssertionError) as e:
    print('FAIL (not certified): '+str(e),file=sys.stderr);sys.exit(1)


if __name__ == "__main__":
    raise SystemExit(main())

