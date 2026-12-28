"""Independent validation calculations: cg source dictionary.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

from dataclasses import dataclass
from itertools import product
from math import prod
import hashlib
import json
import re
import sympy as sp
from validation.conventions.couplings.named_hhss_projection import _bracketed
from validation.conventions.couplings.named_hhss_projection import _split_top_level
from validation.conventions.couplings.named_hhss_projection import SourceInvariantError
from pathlib import Path
from validation.conventions.couplings.named_hhss_projection import _dual_variants
from validation.conventions.couplings.named_hhss_projection import _symmetrize
from validation.conventions.couplings.named_hhss_projection import projection_report
from validation.conventions.couplings.extra_hhss_geometry import DIMS
from validation.conventions.couplings.extra_hhss_geometry import reference_invariants
from validation.conventions.couplings.extra_hhss_geometry import _check_counts

# source_cg_v5 reference
class source_cg_v5_MatcheteCGError(SourceInvariantError):
    pass


def _list(s: str):
    s=s.strip()
    if not (s.startswith('{') and s.endswith('}')):
        raise source_cg_v5_MatcheteCGError('Expected literal Wolfram list')
    if len(s)==2:return []
    chunks=_split_top_level(s[1:-1])
    return [_list(t) if t.strip().startswith('{') else t.strip() for t in chunks]


def _integer(s: str)->int:
    if not re.fullmatch(r'[-+]?\d+',s):
        raise source_cg_v5_MatcheteCGError('Expected integer coordinate')
    return int(s)


def _exact_number(s:str)->sp.Expr:
    """Restricted source-number grammar: rationals, I, Sqrt, powers, signs.

    Security: no arbitrary Wolfram symbols, names, functions or code allowed.
    """
    s=s.strip().replace(' ','')
    if not s:raise source_cg_v5_MatcheteCGError('Empty exact number')
    if not re.fullmatch(r'[\dIiSqrt+*/^().,\[\]-]+',s):
        raise source_cg_v5_MatcheteCGError(f'Unsupported exact numeric expression {s[:80]}')
    s=re.sub(r'\bSqrt\[', 'sqrt(',s)
    s=s.replace(']',' )').replace('^','**')
    if '[' in s or ']' in s:raise source_cg_v5_MatcheteCGError('Unsupported source-number brackets')
    try:
        num=sp.sympify(s,locals={'I':sp.I,'sqrt':sp.sqrt},evaluate=True)
    except Exception as exc:
        raise source_cg_v5_MatcheteCGError(f'Invalid exact number {s}') from exc
    if num.free_symbols or not num.is_number or num.has(sp.zoo,sp.nan,sp.oo,-sp.oo):
        raise source_cg_v5_MatcheteCGError(f'Nonfinite or symbolic coefficient {s}')
    return sp.simplify(num)


@dataclass(frozen=True)
class source_cg_v5_ExactCG:
    name: str
    reps: tuple[str,...]
    dims: tuple[int,...]
    entries: tuple[tuple[tuple[int,...],sp.Expr],...]
    source_sha256: str

    def component(self, coordinates:tuple[int,...])->sp.Expr:
        return dict(self.entries).get(coordinates,sp.S.Zero)

    def invariant_summary(self)->dict:
        return {'name':self.name,'reps':list(self.reps),
                'dims':list(self.dims),'nonzero_components':len(self.entries),
                'norm_squared_exact':sp.sstr(sp.simplify(sum((sp.conjugate(v)*v for _,v in self.entries),sp.S.Zero))),
                'contains_explicit_complex_phase':any(sp.simplify(sp.im(v))!=0 for _,v in self.entries),
                'tensor_source_sha256':self.source_sha256,
                'tensor_exact_nonzero_components':[{'coordinates_zero_based':list(k), 'value_exact':sp.sstr(v)}
                                                   for k,v in self.entries],
                'tensor_exact_component_digest_sha256':hashlib.sha256(json.dumps(
                  [(list(k),sp.sstr(v)) for k,v in self.entries],separators=(',',':')).encode()).hexdigest()}


def _rep_dimension(rep:str)->int:
    rep=rep.strip()
    if rep.startswith('Bar[') and rep.endswith(']'):
        rep=rep[4:-1].strip()
    if rep=='SU2L[fund]':return 2
    match=re.fullmatch(r'T3BSMd([123])',rep)
    if match:return int(match.group(1))
    raise source_cg_v5_MatcheteCGError(f'Unknown native CG representation {rep}')


def parse_exact_cg(item:dict)->source_cg_v5_ExactCG:
    required={'Name','RepsInputForm','TensorInputForm'}
    if not required.issubset(item):raise source_cg_v5_MatcheteCGError('Missing CG registry fields')
    name=item['Name'];source=item['TensorInputForm']
    if not isinstance(name,str) or not re.fullmatch(r'[A-Za-z]\w*',name):
        raise source_cg_v5_MatcheteCGError('Invalid CG name')
    reps=tuple(_split_top_level(item['RepsInputForm'].strip()[1:-1]))
    if not item['RepsInputForm'].startswith('{') or not item['RepsInputForm'].endswith('}'):
        raise source_cg_v5_MatcheteCGError('Invalid CG representation list')
    if not source.startswith('SparseArray['):raise source_cg_v5_MatcheteCGError(f'{name}: only explicit SparseArray supported')
    body,end=_bracketed(source,source.index('['))
    if end!=len(source):raise source_cg_v5_MatcheteCGError(f'{name}: trailing SparseArray text')
    fields=_split_top_level(body)
    if len(fields)!=4 or fields[0]!='Automatic':
        raise source_cg_v5_MatcheteCGError(f'{name}: unsupported SparseArray structure')
    dims=tuple(_integer(x) for x in _list(fields[1]))
    if not dims or any(d<1 or d>3 for d in dims):
        raise source_cg_v5_MatcheteCGError(f'{name}: invalid SU2 dimensions')
    if _exact_number(fields[2])!=0:raise source_cg_v5_MatcheteCGError(f'{name}: nonzero SparseArray default')
    metadata=_list(fields[3])
    if len(metadata)!=3 or _integer(metadata[0])!=1 or len(metadata[1])!=2:
        raise source_cg_v5_MatcheteCGError(f'{name}: unsupported CSR representation')
    offsets=[_integer(x) for x in metadata[1][0]]
    tails=metadata[1][1]
    values=[_exact_number(x) for x in metadata[2]]
    if len(reps)!=len(dims):raise source_cg_v5_MatcheteCGError(f'{name}: rep rank mismatch')
    if tuple(_rep_dimension(r) for r in reps)!=dims:
        raise source_cg_v5_MatcheteCGError(f'{name}: CG representation dimensions differ from SparseArray')
    if len(offsets)!=dims[0]+1 or offsets[0]!=0 or offsets[-1]!=len(values):
        raise source_cg_v5_MatcheteCGError(f'{name}: invalid CSR row offsets')
    if any(a>b for a,b in zip(offsets,offsets[1:])) or len(tails)!=len(values):
        raise source_cg_v5_MatcheteCGError(f'{name}: invalid CSR column data')
    decoded={}
    for row in range(dims[0]):
        for k in range(offsets[row],offsets[row+1]):
            tail=tails[k]
            if len(tail)!=len(dims)-1:raise source_cg_v5_MatcheteCGError(f'{name}: incomplete column tuple')
            coords=(row,)+tuple(_integer(x)-1 for x in tail)
            if any(i<0 or i>=d for i,d in zip(coords,dims)):
                raise source_cg_v5_MatcheteCGError(f'{name}: out of range CG coordinate')
            if coords in decoded:raise source_cg_v5_MatcheteCGError(f'{name}: duplicate CG coordinate')
            decoded[coords]=values[k]
    if not decoded or all(v==0 for v in decoded.values()):raise source_cg_v5_MatcheteCGError(f'{name}: zero CG')
    return source_cg_v5_ExactCG(name,reps,dims,tuple(sorted((k,v) for k,v in decoded.items() if v!=0)),
                   hashlib.sha256(source.encode()).hexdigest())


def parse_all_cgs(seed:dict)->dict[str,source_cg_v5_ExactCG]:
    if not isinstance(seed.get('CGRegistry'),list):raise source_cg_v5_MatcheteCGError('No native CG registry')
    cgs={}
    for entry in seed['CGRegistry']:
        cg=parse_exact_cg(entry)
        if cg.name in cgs:raise source_cg_v5_MatcheteCGError(f'Duplicate CG name {cg.name}')
        cgs[cg.name]=cg
    return cgs


_FIELD_RX=re.compile(r'(Bar\[)?Field\[(H|NewScalar1|NewScalar2)\s*,\s*Scalar\s*,')
_COUP_RX=re.compile(r'Coupling\[([^,\]\s]+)\s*,')
_CG_RX=re.compile(r'CG\[(?:Bar\[)?(T3\w+)')
_NAMEMAP={'H':(0,1),'NewScalar1':(2,3),'NewScalar2':(4,5)}


def inspect_quartic_term(term:dict,cgs:dict[str,source_cg_v5_ExactCG])->dict:
    source=term.get('TermInputForm')
    if not isinstance(source,str) or not source:raise source_cg_v5_MatcheteCGError('Missing quartic term input')
    hits=list(_FIELD_RX.finditer(source))
    counts=[0]*6
    for hit in hits:
        t=_NAMEMAP[hit.group(2)][1 if hit.group(1) else 0]
        counts[t]+=1
    if sum(counts)!=4:
        raise source_cg_v5_MatcheteCGError(f'Term {term.get("Index")}: expected exactly four complex scalar field factors; got {counts}')
    if tuple(sum(counts[k:k+2]) for k in (0,2,4))!=tuple(term.get(x) for x in
          ('HiggsFieldCount','Scalar1FieldCount','Scalar2FieldCount')):
        raise source_cg_v5_MatcheteCGError(f'Term {term.get("Index")}: declared field counts disagree with source')
    names=tuple(dict.fromkeys(_COUP_RX.findall(source)))
    cg_names=tuple(dict.fromkeys(_CG_RX.findall(source)))
    for name in cg_names:
        if name not in cgs:raise source_cg_v5_MatcheteCGError(f'Term {term.get("Index")}: undeclared CG {name}')
    listed=set(term.get('CGNames',[]))
    if listed!=set(cg_names):
        raise source_cg_v5_MatcheteCGError(f'Term {term.get("Index")}: CGNames differs from source {cg_names} vs {listed}')
    return {'term_index':term['Index'], 'counts':counts, 'native_coupling_symbols':list(names),
            'CGNames':list(cg_names),'term_source_sha256':hashlib.sha256(source.encode()).hexdigest(),
            'has_hermitian_conjugate_coupling':bool(re.search(r'Bar\[Coupling\[',source))}


def inspect_all_terms(seed:dict,cgs:dict[str,source_cg_v5_ExactCG])->list[dict]:
    rows=seed.get('ScalarQuarticTerms')
    if not isinstance(rows,list) or len(rows)!=seed.get('ScalarQuarticTermCount'):
        raise source_cg_v5_MatcheteCGError('Incorrect source quartic term count')
    indices=[r.get('Index') for r in rows]
    if len(indices)!=len(set(indices)):
        raise source_cg_v5_MatcheteCGError('Duplicate quartic term indices')
    return [inspect_quartic_term(r,cgs) for r in rows]


def source_cg_v5_candidate_raw_tensor(cg:source_cg_v5_ExactCG,source_types:tuple[int,...],dims_by_type:tuple[int,...]):
    """Enumerate unassigned raw CG axis placements consistent with source dimensions.

    This is a PRECONDITION DIAGNOSTIC, not a physical field-to-index map.
    Rep bars/dualities are intentionally not assigned by dimension matching.
    The caller must separately check actual Matchete Field/CG index linking.
    """
    import itertools
    dims=tuple(dims_by_type[t] for t in source_types)
    nonsinglet=[i for i,d in enumerate(dims) if d>1]
    if len(nonsinglet)!=len(cg.dims):return []
    routes=[]
    for assignment in itertools.permutations(nonsinglet):
        if tuple(dims[i] for i in assignment)!=cg.dims:continue
        raw=[]
        for coords in product(*(range(d) for d in dims)):
            raw.append(cg.component(tuple(coords[i] for i in assignment)))
        routes.append({'axis_to_external_slot':list(assignment), 'raw_tensor':sp.Matrix(raw)})
    return routes

# matchete_rgbeta_dictionary_v5 reference
matchete_rgbeta_dictionary_v5_ExactCG = source_cg_v5_ExactCG
matchete_rgbeta_dictionary_v5_MatcheteCGError = source_cg_v5_MatcheteCGError
matchete_rgbeta_dictionary_v5_candidate_raw_tensor = source_cg_v5_candidate_raw_tensor



FORMAT='t3-ws2-matchete-rgbeta-named-tensor-dictionary-v5'


def exact_basis_map(source_columns:list[sp.Matrix],target_columns:list[sp.Matrix])->dict:
    """Exact (not least-squares) map: T_target = T_source * M.

    No coupling conversion is certified unless the caller separately proves
    the source columns have exactly the declared *interaction normalization*.
    """
    if not source_columns or not target_columns:
        raise matchete_rgbeta_dictionary_v5_MatcheteCGError('Nonempty tensor column sets required')
    nr=source_columns[0].rows
    if any(x.cols!=1 or x.rows!=nr for x in source_columns+target_columns):
        raise matchete_rgbeta_dictionary_v5_MatcheteCGError('Incompatible flattened tensor shapes')
    A=sp.Matrix.hstack(*source_columns)
    B=sp.Matrix.hstack(*target_columns)
    rA=A.rank();rB=B.rank()
    if rA<len(source_columns):
        return {'status':'dependent_source_tensors', 'source_rank':rA, 'target_rank':rB,
                'coefficients':None,'full_residual_is_zero':False}
    columns=[]
    for j in range(B.cols):
        try:
            solution,parameters=A.gauss_jordan_solve(B[:,j])
            if parameters.rows:raise matchete_rgbeta_dictionary_v5_MatcheteCGError('Nonunique solution')
        except ValueError:
            return {'status':'target_outside_source_span','source_rank':rA,
                    'target_rank':rB,'coefficients':None,'full_residual_is_zero':False}
        if any(sp.simplify(x)!=0 for x in A*solution-B[:,j]):
            raise matchete_rgbeta_dictionary_v5_MatcheteCGError('Inconsistent exact projection residual')
        columns.append(solution)
    M=sp.Matrix.hstack(*columns)
    return {'status':'exact_full_component_identity', 'source_rank':rA, 'target_rank':rB,
            'coefficients':[[sp.sstr(sp.simplify(M[i,j])) for j in range(M.cols)]
                            for i in range(M.rows)],
            'full_residual_is_zero':True,'reversible':M.rows==M.cols and M.det()!=0 if M.rows==M.cols else False}


def candidate_cg_reference_maps(model:str,counts:tuple[int,...],cg:matchete_rgbeta_dictionary_v5_ExactCG,
                                *,limit:int=48)->list[dict]:
    """Find exact **candidate** CG axis/dual maps in the canonical SU2 span.

    Axis assignments based only on dimensions are not a certification of the
    `CG[...]` slot references in Matchete's original `TermInputForm`.
    """
    counts=_check_counts(counts)
    types,dims,base=reference_invariants(*DIMS[model[0]],counts)
    ref=sp.Matrix.hstack(*base)
    dim_by_type=(2,2,DIMS[model[0]][0],DIMS[model[0]][0],
                 DIMS[model[0]][1],DIMS[model[0]][1])
    placements=matchete_rgbeta_dictionary_v5_candidate_raw_tensor(cg,types,dim_by_type)
    rows=[]
    seen=set()
    for placement in placements:
        vec=_symmetrize(placement['raw_tensor'],types,dims)
        for dual_tags,w in _dual_variants(vec,types,dims):
            if len(rows)>=limit:raise matchete_rgbeta_dictionary_v5_MatcheteCGError('Too many CG orientation candidates')
            try:
                sol,pars=ref.gauss_jordan_solve(w)
                matched=pars.rows==0 and all(sp.simplify(x)==0 for x in ref*sol-w)
            except ValueError:
                matched=False
                sol=None
            if not matched:continue
            norm=[sp.sstr(sp.simplify(v)) for v in sol]
            label=(tuple(placement['axis_to_external_slot']),tuple(dual_tags),tuple(norm))
            if label in seen:continue
            seen.add(label)
            rows.append({'CG_axis_to_canonical_field_slots':placement['axis_to_external_slot'],
                         'unverified_dual_map_field_types':[
                            ('H','BarH','S1','BarS1','S2','BarS2')[k] for k in dual_tags],
                         'exact_reference_coefficients':norm,
                         'component_residual_zero':True})
    return rows


def native_seed_sector_matches(native_terms:list[dict],counts:tuple[int,...],
                               expected_symbol:str|None=None)->list[dict]:
    matches=[]
    for row in native_terms:
        if tuple(row['counts'])!=tuple(counts):continue
        names=row['native_coupling_symbols']
        matches.append({'term_index':row['term_index'],
                        'native_coupling_symbols':names,'CGNames':row['CGNames'],
                        'term_source_sha256':row['term_source_sha256'],
                        'is_exact_named_coupling_match':expected_symbol in names if expected_symbol else False,
                        'term_may_be_different_operator':expected_symbol not in names if expected_symbol else True})
    return matches


def per_named_HHSS_evidence(model:str,source_entry:dict,native_terms:list[dict],
                            cgs:dict[str,matchete_rgbeta_dictionary_v5_ExactCG],prior_v4:dict)->dict:
    """Compare source sector and CGs with prior V4 exact RGBeta projections.

    The Matchete source needs a *matching named operator* or an independently
    established operator-basis change. Same field counts do not suffice.
    """
    symbol=source_entry['declaration']['symbol']
    counts=tuple(source_entry['counts'])
    v4=next((x for x in prior_v4['entries'] if x['rgbeta_symbol']==symbol),None)
    if v4 is None or tuple(v4['counts'])!=counts:
        raise matchete_rgbeta_dictionary_v5_MatcheteCGError(f'{model}/{symbol}: V4 source sector mismatch')
    # `new` registry names are explicit candidate Matchete extra couplings.
    match_re=re.match(r'lambdaT3GeneralQ(\d{6})I(\d+)$',symbol)
    expected=(f'lambdaT3ExtraQ{match_re.group(1)}I{match_re.group(2)}'
              if match_re else symbol)
    matches=native_seed_sector_matches(native_terms,counts,expected)
    named=[m for m in matches if m['is_exact_named_coupling_match']]
    candidates=[]
    for row in named:
        for name in row['CGNames']:
            cg=cgs[name]
            projections=candidate_cg_reference_maps(model,counts,cg)
            candidates.append({'term_index':row['term_index'],'CG':name,
                               'candidate_CG_coordinate_maps':projections,
                               'all_candidate_coordinate_maps_unverified':True})
    # A native singlet with no CG still requires explicitly matching term
    # sign, 1/2/HC and Matchete scalar/phase map before physical use.
    statuses=[]
    if not named:statuses.append('matching_named_Matchete_extra_quartic_absent_in_native_EFT1_seed')
    if named and any(not t['CGNames'] for t in named):statuses.append('unnamed_unit_CG_or_singlet_index_requires_source_term_normalization')
    if named and any(not x['candidate_CG_coordinate_maps'] for x in candidates):
        statuses.append('no_candidate_Matchete_CG_orientation_in_reference_span')
    if not v4.get('candidate_orientation_projection_maps'):
        statuses.append('RGBeta_tensor_missing_canonical_Ward_valid_orientation')
    statuses.extend(('RGBeta_AddQuartic_internal_normalization_not_certified',
                     'Wolfram_Matchete_CG_index_and_phase_coordinate_map_not_certified',
                     'complex_coupling_signed_HC_and_two_threshold_running_not_certified'))
    return {'rgbeta_symbol':symbol,'counts_H_BarH_S1_BarS1_S2_BarS2':list(counts),
            'source_category':source_entry['category'],
            'expected_native_symbol_for_direct_name_match':expected,
            'same_field_sector_native_terms':matches,
            'matching_named_native_terms':len(named),
            'candidate_native_CG_orientations':candidates,
            'prior_RGBeta_valid_Ward_orientation_count':v4['valid_canonical_invariant_orientation_count'],
            'source_based_candidate_tensor_reconstruction':bool(candidates),
            'certified_Matchete_RGBeta_coupling_matrix':None,
            'physical_map_certified':False,'physical_numerical_coupling_at_muF':None,
            'physical_numerical_coupling_at_muS':None,
            'blocking_dependencies':statuses}


def summarize_all_extra_registry(model:str,registry:dict,terms:list[dict])->dict:
    """Complete 50-invariant inventory, not just HHSS.

    Structural count deliberately does not imply independent physical CG maps.
    """
    rows=[]
    for category,namekey in (('new','name'),('preexisting','existing_name')):
        for item in registry.get(category+'_rgbeta_symbols',[]):
            counts=tuple(item['counts']);name=item[namekey]
            if sum(counts)!=4:raise matchete_rgbeta_dictionary_v5_MatcheteCGError(f'{model}/{name}: invalid quartic counts')
            refs=native_seed_sector_matches(terms,counts)
            rows.append({'rgbeta_symbol':name,'category':category,
                         'counts_H_BarH_S1_BarS1_S2_BarS2':list(counts),
                         'sector_is_HHSS':sum(counts[:2])==2 and sum(counts[2:])==2,
                         'native_term_same_sector_count':len(refs),
                         'has_explicit_source_normalization':False})
    return {'model':model,'additional_quartic_registry_entries':len(rows),
            'HHSS_entries':sum(x['sector_is_HHSS'] for x in rows),'entries':rows,
            'physical_conversion_status':'source_sector_inventory_only'}
