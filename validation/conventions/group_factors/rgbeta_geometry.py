"""Independent validation calculations: rgbeta geometry.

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
import re
import hashlib
from collections import defaultdict
from itertools import product
from pathlib import Path
from validation.conventions.group_factors.quartic_basis_algebra import exact
from validation.conventions.group_factors.quartic_basis_algebra import solve_basis
from validation.conventions.group_factors.quartic_basis_algebra import TensorCertificateError
from functools import lru_cache
from itertools import combinations
import sympy as sp

# RGBetaExplicitBasis reference
rg_beta_explicit_basis_SOURCE_ORDER = ('H', 'Hdag', 'S1', 'S1dag', 'S2', 'S2dag')
_FIELD_RE = re.compile(r'^(?:H|S1|S2|Bar\[(?:H|S1|S2)\])$')
_ATOM = re.compile(r'(del|eps)\[SU2L\[(fund|S2)\],\s*(t3i[1-4]),\s*(t3i[1-4])\]')
_BRIDGE = re.compile(r'delS2\[|T3RGBetaS2TripleInvariant\[')


def rg_beta_explicit_basis_parse_fields(form):
    if not isinstance(form, str) or not form.startswith('{') or not form.endswith('}'):
        raise ValueError(f'Not an explicit RGBeta field list: {form!r}')
    fields = [s.strip() for s in form[1:-1].split(',')]
    if len(fields) != 4 or any(_FIELD_RE.fullmatch(s) is None for s in fields):
        raise ValueError(f'Invalid RGBeta field list: {form!r}')
    return [f'{s[4:-1]}dag' if s.startswith('Bar[') else s for s in fields]


def safe_arith(expr):
    """Exact Mathematica scalar arithmetic after delta/epsilon replacement."""
    if '[' in expr or ']' in expr or '$' in expr:
        raise ValueError('Unreduced Wolfram tensor expression')
    return exact(expr)


def rg_beta_explicit_basis_eval_component(expression, index_tuple):
    """Restricted index expansion: no arbitrary Wolfram/Python evaluation."""
    if not isinstance(expression,str) or _BRIDGE.search(expression):
        raise ValueError('Requires triplet CG component basis')
    # Only 1, del, eps, Rational arithmetic in supported expressions.
    # Replace each exact named atom by Kronecker or 2D epsilon.
    def atom(match):
        typ, rep, a, b = match.groups()
        i, j = index_tuple[int(a[-1])-1], index_tuple[int(b[-1])-1]
        if typ == 'del': return '1' if i == j else '0'
        if rep != 'fund': raise ValueError('Nonfundamental epsilon')
        return '1' if (i,j)==(0,1) else '-1' if (i,j)==(1,0) else '0'
    replaced = _ATOM.sub(atom,expression)
    if re.search(r'\b(del|eps|t3i\d|SU2L)\b',replaced) or re.search(r'[A-Za-z_]',replaced):
        raise ValueError(f'Unsupported tensor primitive: {expression[:70]}')
    return safe_arith(replaced)


def rg_beta_explicit_basis_reconstructed_tensor(native, mat_reference):
    field_names = rg_beta_explicit_basis_parse_fields(native['native_fields_inputform'])
    if field_names != mat_reference['species']:
        raise ValueError(f'Field order mismatch: RGBeta {field_names}, Matchete {mat_reference["species"]}')
    dims = mat_reference['dimensions']
    expression = native['native_invariant_expression_inputform']
    # Explicitly not enough to identify triplet CG bases or triplet complex conjugation.
    if _BRIDGE.search(expression):
        raise ValueError('Unaligned RGBeta delS2 triplet CG convention')
    return {**{k: mat_reference[k] for k in ['counts','dimensions']},
            'symbol':native['symbol'],
            'species':field_names,
            'components':[str(rg_beta_explicit_basis_eval_component(expression, i)) for i in product(*(range(d) for d in dims))]}


def rg_beta_explicit_basis_verify_sources(mat_json, inv_json, declarations):
    if mat_json.get('quartic_slot_count') != 50 or mat_json.get('model_count') != 16:
        raise ValueError('Incorrect Matchete inventory')
    if inv_json.get('total_slots') != 50:
        raise ValueError('Incorrect RGBeta invariant inventory')
    if set(mat_json['models']) != set(inv_json['models']) or set(mat_json['models']) != set(declarations['models']):
        raise ValueError('Model inventories disagree')
    for model in mat_json['models']:
        mats = mat_json['models'][model]['tensors']
        invs = inv_json['models'][model]['invariants']
        decs = declarations['models'][model]['declarations']
        if len(mats) != len(invs) or len(invs) != len(decs):
            raise ValueError(f'{model}: inconsistent slot counts')
        dd = {x['symbol']:x for x in decs}
        if len(dd) != len(decs): raise ValueError(f'{model}: duplicate declarations')
        for inv in invs:
            symbol = inv['symbol']
            if symbol not in dd: raise ValueError(f'{model}: missing native declaration for {symbol}')
            d = dd[symbol]
            for a,b in [('fields_inputform','native_fields_inputform'),
                        ('invariant_inputform','native_invariant_function_inputform'),
                        ('coupling_factor_inputform','native_coupling_function_inputform'),
                        ('unique_arrangements_inputform','native_unique_arrangements_inputform')]:
                if d[a] != inv[b]:raise ValueError(f'{model}/{symbol}: incoherent {a}')
            if 'Missing[' in str(inv) or 'Missing[' in str(d):
                raise ValueError(f'{model}/{symbol}: native association key missing')
            if not re.fullmatch(r'6\*Matrix\['+re.escape(symbol)+r'\]\[##1\] &\s*',d['coupling_factor_inputform']):
                raise ValueError(f'{model}/{symbol}: unexpected RGBeta coupling normalization; inspect source')
    return True


def compare(mat_json, inv_json, declarations):
    rg_beta_explicit_basis_verify_sources(mat_json, inv_json, declarations)
    output={'format':'stage22-rgbeta-explicit-geometry-proposals-v1',
            'status':'GeometryCandidatesNotCertifiedCouplingMaps',
            'physical_normalisation_verified':False,
            'native_triplet_basis_verified':False,
            'rgbeta_lagrangian_prefactor_verified':False,
            'epsilon_orientation':'epsilon[0,1]=+1 (diagnostic convention)',
            'models':{},'totals':defaultdict(int)}
    for model in sorted(mat_json['models']):
        mb=defaultdict(list)
        for t in mat_json['models'][model]['tensors']:
            mb[tuple(t['counts'])].append(t)
        rb=defaultdict(list)
        for t in inv_json['models'][model]['invariants']:
            # Reused RGBeta vertices do NOT share Matchete symbols: match by the
            # explicitly ordered native field list, not by a guessed name.
            fields = rg_beta_explicit_basis_parse_fields(t['native_fields_inputform'])
            counts=tuple(fields.count(s) for s in rg_beta_explicit_basis_SOURCE_ORDER)
            rb[counts].append(t)
        if set(mb)!=set(rb):raise ValueError(f'{model}: quartic block counts disagree')
        outputs=[]
        for counts,mats in sorted(mb.items()):
            invs=rb[counts]; ref=mats[0]
            code=''.join(str(x) for x in counts)
            o={'block':code, 'matchete_symbols':[x['symbol'] for x in mats],
               'rgbeta_symbols':[x['symbol'] for x in invs],
               'status':'Uncertified'}
            try:
                if any(x['species']!=ref['species'] for x in mats):raise ValueError('Inconsistent Matchete species order')
                rgb=[rg_beta_explicit_basis_reconstructed_tensor(t,ref) for t in invs]
                answer=solve_basis(mats,rgb)
                o.update({'status':'ExactGeometryCandidate',
                          'basis_change_r_in_m':answer['r_in_m'],
                          'basis_change_m_in_r':answer['m_in_r'],
                          'rank':len(mats),'exact_component_residual':'0',
                          'physical_coupling_map_certified':False,
                          'warning':'Formal RGBeta contraction evaluated in chosen component labels; native component-basis and physical prefactors remain unverified.'})
            except (ValueError,TensorCertificateError) as exc:
                o['reason']=str(exc)
                # Explicitly differentiate mismatch and remaining unknown triplet basis.
                if 'Unaligned RGBeta delS2' in str(exc):o['status']='TripletBasisPending'
                else:o['status']='ExplicitGeometryMismatch'
            outputs.append(o)
            output['totals'][o['status']]+=len(mats)
            output['totals']['slots']+=len(mats)
            output['totals']['blocks']+=1
        output['models'][model]=outputs
    output['totals']=dict(output['totals'])
    if output['totals']['slots']!=50 or output['totals']['blocks']!=46:
        raise ValueError('Wrong structural totals')
    return output


def rg_beta_explicit_basis_main():
    pa=argparse.ArgumentParser(description='Diagnostic ONLY: evaluate exported RGBeta SU(2) invariants in explicit Cartesian\ncomponent labels and compare to Matchete. Never asserts physical normalisation.\n\nThis is intentionally separate from RunGeneralT3ScalarTensorCertification and does not write\nrgbeta_native_tensors.json, whose semantics require independently certified\ncomponent-basis identification and native potential normalisation.\n')
    pa.add_argument('--input-dir',type=Path,default=Path('output/general_t3_stage22'))
    pa.add_argument('--output',type=Path,default=None)
    ns=pa.parse_args()
    def load(name):return json.loads((ns.input_dir/name).read_text(encoding='utf-8-sig'))
    summary=compare(load('matchete_tensors.json'),load('rgbeta_native_invariants.json'),load('rgbeta_native_declarations.json'))
    summary['input_sha256']={name:hashlib.sha256((ns.input_dir/name).read_bytes()).hexdigest()
                             for name in ('matchete_tensors.json','rgbeta_native_invariants.json','rgbeta_native_declarations.json')}
    dest=ns.output or ns.input_dir/'stage22_explicit_geometry_candidates.json'
    dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
    print('Stage 22 explicit SU(2) geometry:',summary['totals']); print('Physical coupling mapping remains UNCERTIFIED'); print('Report:',dest)

# RGBetaAlignedGeometry reference
rg_beta_aligned_geometry_SOURCE_ORDER = rg_beta_explicit_basis_SOURCE_ORDER
rg_beta_aligned_geometry_eval_component = rg_beta_explicit_basis_eval_component
rg_beta_aligned_geometry_parse_fields = rg_beta_explicit_basis_parse_fields
rg_beta_aligned_geometry_reconstructed_tensor = rg_beta_explicit_basis_reconstructed_tensor
rg_beta_aligned_geometry_verify_sources = rg_beta_explicit_basis_verify_sources


CALIBRATION = 'A_+0/021010'
TWIST_BLOCKS = frozenset({'000112', '000202', '001201', '020200'})
TWIST_MODELS = frozenset({'B_-1', 'C_-1'})
BAD_BLOCK = '110101'
FUNDAMENTAL_REINDEX = ('S1', 'S1dag')
CG_SCALE = sp.sqrt(2) / 3**sp.Rational(1,4)
ROOT2 = sp.sqrt(2)

# Explicit unit-normalised symmetric doublet x doublet -> triplet tensors,
# calibrated from Matchete A_+0 and then used to predict five OTHER cases.
# C[a,i,j]; no claim this is RGBeta's native component coordinate choice.
CG = (
    sp.Matrix([[1, 0], [0, -1]]) / ROOT2,
    sp.Matrix([[0, -1], [-1, 0]]) / ROOT2,
    -sp.I * sp.eye(2) / ROOT2,
)
_EPS = sp.Matrix([[0, 1], [-1, 0]])


def _plain(x: sp.Expr) -> str:
    return str(sp.simplify(x))


def _fields_and_dims(native, mat):
    fields = rg_beta_aligned_geometry_parse_fields(native['native_fields_inputform'])
    if fields != mat['species']:
        raise ValueError('RGBeta/Matchete species ordering mismatch')
    return fields, mat['dimensions']


def triplet_orthonormality():
    return all(sp.simplify(sum(sp.conjugate(CG[a][i,j])*CG[b][i,j]
                                for i,j in product(range(2),repeat=2)) - (1 if a==b else 0)) == 0
               for a,b in product(range(3),repeat=2))


@lru_cache(maxsize=1)
def triple_cg():
    """Native T3RGBetaS2TripleInvariant contracted from symmetric C and epsilon."""
    out = {}
    for a,b,c in product(range(3), repeat=3):
        out[a,b,c] = sp.simplify(sum(
            CG[a][i,j]*CG[b][k,l]*CG[c][m,n] *
            _EPS[i,k]*_EPS[j,m]*_EPS[l,n]
            for i,j,k,l,m,n in product(range(2), repeat=6)
        ))
    return out


def _e_native_pattern():
    """Canonicalised exact InputForm for the native E-model triple contraction.

    The $digits names arise from Mathematica Module and differ between runs.
    Refuse any change of the actual index pairings or numerical prefactors.
    """
    return (
        '((del[SU2L[fund], i$G, t3i2]*del[SU2L[fund], j$G, t3i1])/2 + '
        '(del[SU2L[fund], i$G, t3i1]*del[SU2L[fund], j$G, t3i2])/2)*'
        'delS2[SU2L, t3i3, k$G, l$G]*delS2[SU2L, t3i4, m$G, n$G]*'
        'eps[SU2L[fund], i$G, k$G]*eps[SU2L[fund], j$G, m$G]*'
        'eps[SU2L[fund], l$G, n$G]'
    )


def triplet_tensor(native, mat):
    fields, dims = _fields_and_dims(native,mat)
    expr = native['native_invariant_expression_inputform']
    simple = re.fullmatch(r'delS2\[SU2L, t3i([34]), t3i1, t3i2\]', expr)
    mixed = re.sub(r'\$\d+', '$G', expr) == _e_native_pattern()
    if not simple and not mixed:
        raise ValueError('Unknown native triplet contraction structure; refuse to infer')
    if simple:
        t = int(simple.group(1))-1
        if dims[t] != 3 or dims[0:2] != [2,2]:
            raise ValueError('Invalid SU2 symmetric triplet axes')
        vals = [CG[idx[t]][idx[0],idx[1]] for idx in product(*(range(d) for d in dims))]
        construction = 'Unit-normalised symmetric-doublet CG; A_+0 calibrated'
    else:
        if tuple(dims) != (2,2,3,3):
            raise ValueError('Native triple-triplet field dimensions changed')
        g3 = triple_cg()
        vals = [sp.simplify(sum(CG[a][idx[0],idx[1]]*g3[a,idx[2],idx[3]]
                                for a in range(3)))
                for idx in product(*(range(d) for d in dims))]
        construction = 'Predicted with calibrated CG and source T3RGBetaS2TripleInvariant epsilon contractions'
    return {
        'symbol': native['symbol'], 'species': fields,
        'counts': mat['counts'], 'dimensions': dims,
        'components': [_plain(v) for v in vals]
    }, construction


def reindexed_doublet_tensor(native, mat, rotated=FUNDAMENTAL_REINDEX):
    fields, dims = _fields_and_dims(native,mat)
    if any(d != 2 for d in dims):
        raise ValueError('Pseudoreal reindexing requires four fundamental doublets')
    if any(f in rotated and d != 2 for f,d in zip(fields,dims)):
        raise ValueError('Attempting doublet reindexing on a non-doublet field')
    expr = native['native_invariant_expression_inputform']
    components = []
    for idx in product(*(range(d) for d in dims)):
        in_idx = tuple(1-i if fields[j] in rotated else i for j,i in enumerate(idx))
        sign = (-1)**sum(i for f,i in zip(fields,idx) if f in rotated)
        components.append(_plain(sign * rg_beta_aligned_geometry_eval_component(expr,in_idx)))
    return {
        'symbol':native['symbol'], 'species':fields,
        'counts':mat['counts'], 'dimensions':dims,
        'components':components,
    }


def _span_witness(mats,invs):
    """Enumerate ALL 2^4 choices of I/J on the active 110101 species."""
    species = mats[0]['species']
    unique = tuple(dict.fromkeys(species))
    if len(unique)!=4 or len(invs)!=2:
        raise ValueError('Obstruction witness expects four distinct doublets/two RGBeta slots')
    M=sp.Matrix.hstack(*(sp.Matrix([exact(x) for x in t['components']]) for t in mats))
    independent_per_native={t['symbol']:[] for t in invs}
    common=[]
    for cardinal in range(5):
        for group in combinations(unique,cardinal):
            cols=[];good=[]
            for t in invs:
                candidate = reindexed_doublet_tensor(t,mats[0],group)
                v=sp.Matrix([exact(x) for x in candidate['components']])
                fits = M.row_join(v).rank()==M.rank()
                if fits:
                    independent_per_native[t['symbol']].append(list(group))
                good.append(fits)
                cols.append(candidate)
            if all(good):
                try:
                    ans=solve_basis(mats,cols)
                    common.append({'rotation':list(group),'basis_change':ans['r_in_m']})
                except TensorCertificateError:
                    pass
    return {
        'rotation_choices_exhausted':2**len(unique),
        'native_coupling_rotation_witnesses':independent_per_native,
        'common_full_rank_rotations':common,
        'consistent_I_or_J_alignment_exists':bool(common),
    }


def _by_blocks(entries, is_mat):
    out=defaultdict(list)
    for e in entries:
        if is_mat:
            counts=tuple(e['counts'])
        else:
            fs=rg_beta_aligned_geometry_parse_fields(e['native_fields_inputform'])
            counts=tuple(fs.count(s) for s in rg_beta_aligned_geometry_SOURCE_ORDER)
        out[counts].append(e)
    return out


def analyze(mats, invariants, declarations):
    rg_beta_aligned_geometry_verify_sources(mats,invariants,declarations)
    if not triplet_orthonormality():
        raise ValueError('Chosen CG basis is not unit-normalised')
    report={
        'format':'stage22-aligned-geometry-diagnostics-v1',
        'status':'ExactConditionalGeometryNotPhysicalCouplingCertification',
        'native_rgbeta_component_basis_verified':False,
        'physical_prefactors_verified':False,
        'physical_coupling_map_certified':False,
        'matchete_source_calibration':CALIBRATION,
        'triplet_symmetric_cg_component_basis':[ [[_plain(CG[a][i,j]) for j in range(2)] for i in range(2)] for a in range(3)],
        'triplet_calibration_scale':_plain(CG_SCALE),
        'doublet_reindexing':'Historical B/C J candidate is not a verified global basis; Stage24 replacements must match directly',
        'models':{}, 'totals':defaultdict(int),
    }
    for model in sorted(mats['models']):
        mb=_by_blocks(mats['models'][model]['tensors'],True)
        rb=_by_blocks(invariants['models'][model]['invariants'],False)
        if mb.keys()!=rb.keys():raise ValueError(f'{model}: block contents disagree')
        blocks=[]
        for ct,mat_block in sorted(mb.items()):
            code=''.join(map(str,ct)); inv_block=rb[ct]
            if len(mat_block)!=len(inv_block): raise ValueError(f'{model}/{code}: basis multiplicity mismatch')
            base={'counts':list(ct),'block':code,
                  'matchete_symbols':[e['symbol'] for e in mat_block],
                  'rgbeta_symbols':[e['symbol'] for e in inv_block],
                  'physical_mapping_certified':False}
            try:
                if model in TWIST_MODELS and code==BAD_BLOCK:
                    if [t['symbol'] for t in inv_block] != ['lambdaT3GeneralQ110101I1', 'lambdaHHdagS1barS2barCross']:
                        raise ValueError('Unexpected 110101 native symbol order')
                    compact = [''.join(t['native_invariant_expression_inputform'].split()) for t in inv_block]
                    fixed_first = 'del[SU2L[fund],t3i1,t3i4]*eps[SU2L[fund],t3i2,t3i3]'
                    old_second = 'eps[SU2L[fund],t3i1,t3i3]*eps[SU2L[fund],t3i2,t3i4]'
                    fixed_second = 'del[SU2L[fund],t3i1,t3i3]*eps[SU2L[fund],t3i2,t3i4]'
                    if compact[0] != fixed_first or compact[1] not in (old_second,fixed_second):
                        raise ValueError('110101 source changed outside reviewed contraction; refuse inference')
                    if compact[1] == fixed_second:
                        expanded=[rg_beta_aligned_geometry_reconstructed_tensor(t,mat_block[0]) for t in inv_block]
                        ans=solve_basis(mat_block,expanded)
                        if ans['r_in_m'] != [['1/2','1'],['-sqrt(3)/2','0']]:
                            raise ValueError('Corrected 110101 tensor geometry changed')
                        base.update({'status':'CorrectedReusedInvariantCandidate',
                                     'geometric':ans})
                    else:
                        witness=_span_witness(mat_block,inv_block)
                        if witness['consistent_I_or_J_alignment_exists']:
                            raise ValueError('Historical 110101 unexpectedly has a common alignment')
                        base.update({'status':'IncompatibleNativePair',
                                     'reason':'Historical reused epsilon-epsilon invariant has no common I/J alignment.',
                                     'exhaustive_witness':witness})
                elif model in TWIST_MODELS and code in TWIST_BLOCKS:
                    # Historical source used delS2 x delS2, necessitating a
                    # provisional per-block J rotation.  Stage24 repairs the
                    # four registered GroupInvariants.  The corrected native
                    # tensors must now match Matchete directly, with no J.
                    if len(inv_block) != 1:
                        raise ValueError('Unexpected B/C reused quartet multiplicity')
                    expr = inv_block[0]['native_invariant_expression_inputform']
                    if 'delS2[' in expr:
                        expanded=[reindexed_doublet_tensor(t,mat_block[0]) for t in inv_block]
                        ans=solve_basis(mat_block,expanded)
                        base.update({'status':'PseudorealReindexCandidate',
                                     'component_rotation_applied':list(FUNDAMENTAL_REINDEX),
                                     'geometric':ans})
                    else:
                        expanded=[rg_beta_aligned_geometry_reconstructed_tensor(t,mat_block[0]) for t in inv_block]
                        ans=solve_basis(mat_block,expanded)
                        if ans['r_in_m'] != [['1']]:
                            raise ValueError('Stage24 B/C corrected native tensor must match Matchete exactly')
                        base.update({'status':'CorrectedBCReusedInvariantCandidate',
                                     'geometric':ans})
                elif any('delS2[' in t['native_invariant_expression_inputform'] for t in inv_block):
                    tensors, sources=zip(*(triplet_tensor(t,mat_block[0]) for t in inv_block))
                    ans=solve_basis(mat_block,tensors)
                    base.update({'status':'CalibratedTripletCGCandidate',
                                 'construction':list(sources), 'geometric':ans})
                else:
                    expanded=[rg_beta_aligned_geometry_reconstructed_tensor(t,mat_block[0]) for t in inv_block]
                    ans=solve_basis(mat_block,expanded)
                    base.update({'status':'DirectGeometryCandidate','geometric':ans})
            except (TensorCertificateError,ValueError) as exc:
                if 'status' in base and base['status']=='IncompatibleNativePair':raise
                raise ValueError(f'{model}/{code}: unexpected geometric failure: {exc}') from exc
            blocks.append(base)
            report['totals'][base['status']]+=len(mat_block)
            report['totals']['slots']+=len(mat_block)
            report['totals']['blocks']+=1
        report['models'][model]=blocks
    report['totals']=dict(report['totals'])
    core={'DirectGeometryCandidate':32,'PseudorealReindexCandidate':8,
          'CalibratedTripletCGCandidate':6,'slots':50,'blocks':46}
    expected_before={**core,'IncompatibleNativePair':4}
    expected_after={**core,'CorrectedReusedInvariantCandidate':4}
    expected_stage24={'DirectGeometryCandidate':32,
        'CorrectedBCReusedInvariantCandidate':8,
        'CalibratedTripletCGCandidate':6,
        'CorrectedReusedInvariantCandidate':4,
        'slots':50,'blocks':46}
    if report['totals'] not in (expected_before,expected_after,expected_stage24):
        raise ValueError(f'Unexpected totals {report["totals"]!r}; expected a reviewed whole-model source phase')
    return report


def rg_beta_aligned_geometry_main():
    parser=argparse.ArgumentParser(description='Stage 22 independent diagnostic: resolve triplet CG and selected pseudoreal\nindex identifications against actual Matchete and RGBeta invariant exports.\n\nThis is NOT a physical mapping or a native RGBeta component export. In particular,\nper-block doublet reindexings have not been justified as one global field basis.\nNo production files are changed and no certification status is promoted.\n')
    parser.add_argument('--input-dir',type=Path,default=Path('output/general_t3_stage22'))
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    names=('matchete_tensors.json','rgbeta_native_invariants.json','rgbeta_native_declarations.json')
    def load(name):return json.loads((args.input_dir/name).read_text(encoding='utf-8-sig'))
    report=analyze(*(load(n) for n in names))
    report['input_sha256']={n:hashlib.sha256((args.input_dir/n).read_bytes()).hexdigest() for n in names}
    dest=args.output or args.input_dir/'stage22_aligned_geometry_diagnostics.json'
    dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print('Stage 22 conditional aligned geometry:',report['totals'])
    print('Physical coupling normalisation: UNCERTIFIED')
    print('Report:',dest)


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('RGBetaExplicitBasis', 'RGBetaAlignedGeometry')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.conventions.group_factors.rgbeta_geometry <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'RGBetaExplicitBasis':
        rg_beta_explicit_basis_main()
    elif check == 'RGBetaAlignedGeometry':
        rg_beta_aligned_geometry_main()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
