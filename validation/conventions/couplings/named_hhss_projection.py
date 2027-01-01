"""V4: exact audit of named RGBeta HHSS GroupInvariant expressions.

This code DOES NOT identify an RGBeta coupling with a Matchete coefficient:
RGBeta's index duality, AddQuartic internal normalization and the original
Matchete CG convention need independent validation. Uncertified projections
are diagnostic only; no physical EFT1 tensor is exported here.

Uses fixed, source-identified WL primitive vocabulary; unsupported expressions
fail closed, rather than using Mathematica evaluation or guessed CG factors.
"""
from __future__ import annotations
import sys as _v59_sys

from RGE.running.rgbeta.GenerateQuarticRegistry import quartic_declaration_source

from functools import lru_cache
from itertools import product
from pathlib import Path
import hashlib
import re
import sympy as sp

from validation.conventions.couplings.portal_normalisation import DIMS, reference_invariants, _check_counts

FORMAT='t3-ws2-source-named-rgbeta-HHSS-projection-v4'
_TYPES={'H':0,'Bar @ H':1,'S1':2,'Bar @ S1':3,'S2':4,'Bar @ S2':5}
_DIMENSIONS={'H':2,'S1':None,'S2':None}


class SourceInvariantError(ValueError):
    pass


def _bracketed(s: str, start: int, opener: str='[', closer: str=']') -> tuple[str,int]:
    if start>=len(s) or s[start]!=opener:
        raise SourceInvariantError('Expected opening bracket')
    depth=0
    for j in range(start,len(s)):
        if s[j]==opener: depth+=1
        elif s[j]==closer:
            depth-=1
            if depth==0:return s[start+1:j],j+1
    raise SourceInvariantError('Unbalanced Wolfram source expression')


def _split_top_level(s:str)->list[str]:
    starts={'[':']','{':'}','(':')'}
    stack=[];rows=[];last=0
    for i,c in enumerate(s):
        if c in starts:stack.append(starts[c])
        elif stack and c==stack[-1]:stack.pop()
        elif c==',' and not stack:
            rows.append(s[last:i].strip());last=i+1
    if stack:raise SourceInvariantError('Unbalanced Wolfram function parameters')
    rows.append(s[last:].strip())
    return rows


def generated_declaration(source:str,name:str)->dict:
    """Extract literal AddQuartic and its GroupInvariant from local .wl.

    Compares registry invariant separately, so drift in the generated Wolfram
    source is not accepted on the strength of the JSON registry alone.
    """
    match=list(re.finditer(r'\bAddQuartic\[\s*'+re.escape(name)+r'\s*,',source))
    if len(match)!=1:raise SourceInvariantError(f'{name}: expected one AddQuartic declaration, found {len(match)}')
    op=source.index('[',match[0].start())
    body,_=_bracketed(source,op)
    parts=_split_top_level(body)
    if parts[0].strip()!=name:raise SourceInvariantError(f'{name}: declaration mismatch')
    fields=parts[1].strip()
    if not(fields.startswith('{') and fields.endswith('}')):raise SourceInvariantError('Unrecognized fields list')
    fields=_split_top_level(fields[1:-1]);fields=[re.sub(r'\s+',' ',x).strip() for x in fields]
    if any(f not in _TYPES for f in fields):raise SourceInvariantError(f'{name}: unknown field type {fields}')
    groups=[p.split('->',1)[1].strip() for p in parts[2:] if p.strip().startswith('GroupInvariant')]
    if len(groups)!=1:raise SourceInvariantError(f'{name}: expected exactly one GroupInvariant')
    expr=groups[0]
    if '&' not in expr:raise SourceInvariantError(f'{name}: GroupInvariant not a slot function')
    expr=expr.replace('&','').strip()
    expr=_strip_parens(expr)
    conj=[p for p in parts[2:] if p.strip().startswith('SelfConjugate')]
    return {'symbol':name,'fields':fields,'group_invariant_expression':expr,
            'self_conjugate_option':conj[0].split('->',1)[1].strip() if conj else 'default'}


def _strip_parens(expr:str)->str:
    s=expr.strip()
    while s.startswith('('):
        inner,end=_bracketed(s,0,'(',')')
        if end!=len(s):break
        s=inner.strip()
    return s


@lru_cache(maxsize=None)
def _literal_wl(expr:str)->str:
    """Finite whitelist translator. No evaluation of arbitrary WL/Python code."""
    expr=expr.strip()
    allowed=('delS2','del','eps','T3RGBetaS2TripleInvariant')
    rx=re.compile(r'\b('+'|'.join(allowed)+r')\s*\[')
    # Replace Wolfram contractions in non-nested arguments from right to left.
    while True:
        matches=list(rx.finditer(expr))
        if not matches:break
        m=matches[-1]
        args,end=_bracketed(expr,m.end()-1)
        parts=_split_top_level(args)
        name=m.group(1)
        if name=='del':
            if len(parts)!=3 or parts[0] not in ('SU2L @ fund','SU2L @ S2'):
                raise SourceInvariantError(f'Unsupported del structure: {args}')
            fn='D2' if parts[0]=='SU2L @ fund' else 'D3'
            out=f'{fn}({parts[1]},{parts[2]})'
        elif name=='eps':
            if len(parts)!=3 or parts[0]!='SU2L @ fund':
                raise SourceInvariantError(f'Unsupported eps structure: {args}')
            out=f'E2({parts[1]},{parts[2]})'
        elif name=='delS2':
            if len(parts)!=4 or parts[0]!='SU2L':
                raise SourceInvariantError(f'Unsupported delS2 structure: {args}')
            out=f'CG3({parts[1]},{parts[2]},{parts[3]})'
        else:
            if len(parts)!=3:raise SourceInvariantError(f'Unsupported triple invariant: {args}')
            out=f'TRI({parts[0]},{parts[1]},{parts[2]})'
        expr=expr[:m.start()]+out+expr[end:]
    expr=re.sub(r'#([1-4])\b',r'i\1',expr)
    if '[' in expr or ']' in expr or '#' in expr or '@' in expr:
        raise SourceInvariantError(f'Unsupported Wolfram source: {expr}')
    if not re.fullmatch(r'[\s\d+\-*/().,iaDGECTR234I]+',expr):
        raise SourceInvariantError(f'Unexpected characters in invariant: {expr}')
    return expr


@lru_cache(maxsize=None)
def _tri(a:int,b:int,c:int):
    """Literal T3RGBetaS2TripleInvariant definition in T3RGBetaModel.wl.

    The last eight SU(2) doublet index contractions use the six epsilons
    shown in that source; no unverified normalizing constant is inserted.
    """
    cg=_cg3;eps=_eps2
    val=sp.S.Zero
    for i,j,k,l,m,n in product(range(2),repeat=6):
        val+=cg(a,i,j)*cg(b,k,l)*cg(c,m,n)*eps(i,k)*eps(j,m)*eps(l,n)
    return sp.simplify(val)


def _eps2(i,j):return sp.Integer(1 if (i,j)==(0,1) else -1 if (i,j)==(1,0) else 0)


def _cg3(a,i,j):
    if a==0 and i==j==0:return sp.S.One
    if a==2 and i==j==1:return sp.S.One
    if a==1 and {i,j}=={0,1}:return 1/sp.sqrt(2)
    return sp.S.Zero


@lru_cache(maxsize=None)
def _evaluate_raw(expr:str, indices:tuple[int,...]):
    parsed=_literal_wl(expr)
    def evaluate(a):
        loc={'D2':lambda i,j:sp.Integer(i==j),
             'D3':lambda i,j:sp.Integer(i==j),
             'E2':_eps2,'CG3':_cg3,'TRI':_tri,
             **{f'i{k+1}':v for k,v in enumerate(indices)},'a':a}
        # SymPy's parser receives only a restricted expression and named
        # numeric index functions; no arbitrary builtins or eval permitted.
        return sp.sympify(parsed,locals=loc,evaluate=True)
    return sp.simplify(sum((evaluate(a) for a in range(3)),sp.S.Zero) if re.search(r'\ba\b',parsed) else evaluate(0))


def _symmetrize(raw:sp.Matrix,types:tuple[int,...],dims:tuple[int,...])->sp.Matrix:
    out=raw
    from validation.conventions.couplings.portal_normalisation import _permute_tensor
    for typ in sorted(set(types)):
        positions=[i for i,t in enumerate(types) if t==typ]
        if len(positions)==2:out=(out+_permute_tensor(out,dims,*positions))/2
    return sp.simplify(out)


def _source_vector(decl:dict,model:str,types:tuple[int,...],dims:tuple[int,...])->sp.Matrix:
    fields=decl['fields']
    sdims=(2,2,*DIMS[model[0]])
    def fielddim(t:int):return (2,2,sdims[2],sdims[2],sdims[3],sdims[3])[t]
    ftypes=[_TYPES[f] for f in fields]
    if sorted(ftypes)!=sorted(types):
        raise SourceInvariantError(f'{decl["symbol"]}: field content differs from registry')
    # Ordered fields in the generated AddQuartic are in a different order
    # from the deterministic order of reference_invariants.
    source_positions={}
    for i,t in enumerate(ftypes):source_positions.setdefault(t,[]).append(i)
    original_positions={t:0 for t in ftypes}
    inverse=[]
    for t in types:
        index=original_positions[t];inverse.append(source_positions[t][index]);original_positions[t]+=1
    result=[]
    for coord in product(*(range(d) for d in dims)):
        srcidx=[0]*4
        for reference_idx,srcpos in enumerate(inverse):srcidx[srcpos]=coord[reference_idx]
        result.append(_evaluate_raw(decl['group_invariant_expression'],tuple(srcidx)))
    return _symmetrize(sp.Matrix(result),types,dims)


def _dual_matrix(d:int)->sp.Matrix:
    if d==1:return sp.eye(1)
    if d==2:return sp.Matrix([[0,1],[-1,0]])
    if d==3:return sp.Matrix([[0,0,1],[0,-1,0],[1,0,0]])
    raise SourceInvariantError('Unsupported SU2 dimension')


def _dual_variants(raw:sp.Matrix, types:tuple[int,...],dims:tuple[int,...]):
    """Search exact pseudoreality maps, but label them UNVERIFIED choices.

    A raw RGBeta tensor that is not a canonical-invariant coefficient may
    become one after a dual map. Such a map is not certified by a Ward test.
    """
    unique=[t for t in sorted(set(types)) if dims[types.index(t)]>1]
    # Shared type gets shared map, so exchange symmetry is preserved.
    for switches in product((False,True),repeat=len(unique)):
        tags=dict(zip(unique,switches))
        mats=[_dual_matrix(d) if tags.get(t,False) else sp.eye(d) for t,d in zip(types,dims)]
        tensor=sp.kronecker_product(*mats)
        yield tuple(t for t in unique if tags[t]),_symmetrize(tensor*raw,types,dims)


def projection_report(model:str,counts:tuple[int,...],decl:dict,*,max_variants:int=16)->dict:
    counts=_check_counts(counts)
    types,dims,basis=reference_invariants(*DIMS[model[0]],counts)
    if len(decl['fields'])!=4:raise SourceInvariantError('Expected four external scalar fields')
    raw=_source_vector(decl,model,types,dims)
    B=sp.Matrix.hstack(*basis)
    raw_nonzero=any(sp.simplify(x)!=0 for x in raw)
    if not raw_nonzero:
        raise SourceInvariantError('Generated GroupInvariant source is identically zero')
    variants=[]
    for tags,vector in _dual_variants(raw,types,dims):
        if len(variants)>=max_variants:raise SourceInvariantError('Too many orientation possibilities')
        try:
            solved=B.gauss_jordan_solve(vector)[0]
            if any(sp.simplify(x)!=0 for x in B*solved-vector):raise ValueError('nonzero residual')
            coefficients=[sp.sstr(sp.simplify(x)) for x in solved]
            in_span=True
        except (ValueError,sp.polys.polyerrors.PolificationFailed):
            coefficients=None;in_span=False
        variants.append({'dual_map_field_types':[
            ('H','BarH','S1','BarS1','S2','BarS2')[t] for t in tags],
            'in_exact_canonical_SU2_reference_span':in_span,
            'source_to_reference_polynomial_coefficients':coefficients})
    matches=[v for v in variants if v['in_exact_canonical_SU2_reference_span']]
    return {'rgbeta_symbol':decl['symbol'],'counts':list(counts),
            'source_fields':decl['fields'],
            'group_invariant_expression':decl['group_invariant_expression'],
            'self_conjugate_option':decl['self_conjugate_option'],
            'raw_component_tensor_nonzero':raw_nonzero,
            'reference_dimension':len(basis),
            'tested_orientation_candidates':len(variants),
            'valid_canonical_invariant_orientation_count':len(matches),
            'candidate_orientation_projection_maps':matches,
            'physical_Matchete_RGBeta_coupling_dictionary':None,
            'status':('conditional_exact_RGBeta_index_projection_orientation_ambiguous'
                      if matches else 'blocked_source_tensor_not_in_canonical_invariant_span'),
            'reason_not_certified':'SU2 Ward identity alone does not verify RGBeta/Machete CG coordinate and phase orientation, AddQuartic internal factors or coefficient RG evolution',
            'safe_physical_input':False}


def named_hhss_sources(root:Path,model:str,registry:dict)->dict:
    """Fail-closed cross-check against local Wolfram declaration and registry."""
    family=model[0]
    extra_path,text,source_hashes=quartic_declaration_source(root,model,allow_legacy_archive=True)
    common_path=root/'RGE/running/rgbeta/T3RGBetaModel.wl'
    sources={'new':text,
             'preexisting':common_path.read_text(encoding='utf-8')}
    sectors=[]
    for category,entries in (('new',registry.get('new_rgbeta_symbols',[])),
                             ('preexisting',registry.get('preexisting_rgbeta_symbols',[]))):
        for item in entries:
            counts=tuple(item['counts'])
            if sum(counts[:2])!=2 or sum(counts[2:])!=2:continue
            name=item['name'] if category=='new' else item['existing_name']
            decl=generated_declaration(sources[category],name)
            if [decl['fields'].count(t) for t in ('H','Bar @ H','S1','Bar @ S1','S2','Bar @ S2')]!=list(counts):
                raise SourceInvariantError(f'{model}/{name}: generated WL fields disagree with registry counts')
            if category=='new':
                literal=re.sub(r'\s+','',_strip_parens(decl['group_invariant_expression']))
                declared=re.sub(r'\s+','',_strip_parens(item['invariant']))
                if literal!=declared:
                    raise SourceInvariantError(f'{model}/{name}: generated WL invariant differs from registry')
            sectors.append({'category':category,'counts':counts,'declaration':decl})
    return {'model':model,'source_sha256':{
              'generated_extra_wl':hashlib.sha256(extra_path.read_bytes()).hexdigest(),
              **({k:v for k,v in source_hashes.items()} if extra_path.suffix=='.json' else {}),
              'core_rgbeta_wl':hashlib.sha256(sources['preexisting'].encode()).hexdigest()},
            'sectors':sectors}

# Exact named invariant projection and native CG source dictionary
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
from pathlib import Path
from validation.conventions.couplings.portal_normalisation import DIMS
from validation.conventions.couplings.portal_normalisation import reference_invariants
from validation.conventions.couplings.portal_normalisation import _check_counts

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



CG_DICTIONARY_FORMAT='t3-ws2-matchete-rgbeta-named-tensor-dictionary-v5'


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



# extra_quartic_source_v6 independent reference
extraquarticsourcev6__doc = 'V6: fail-closed provenance and conditional *live Matchete* extra-quartic source audit.\n\nDo not mistake UV builder `PlusHc` operators for an EFT1 matching seed, or an\nRGBeta `AddQuartic` declaration for a physical running coefficient. The latter\nrequires a separate threshold, beta-function and phase/normalisation proof.\n'

from hashlib import sha256
from pathlib import Path
import json
import re
import subprocess
from typing import Any

import sympy as sp

ExactCG = source_cg_v5_ExactCG
MatcheteCGError = source_cg_v5_MatcheteCGError


extraquarticsourcev6__FORMAT = 't3-ws2-live-extra-quartic-source-audit-v6'
OUTPUT_OWNER = Path('output/general_observable/lo_certification_couplings')
MODEL_FAMILIES = {'A':(1,3,2),'B':(2,2,1),'C':(2,2,3),
                  'D':(3,1,2),'E':(3,3,2)}
ALL_MODELS = ('A_-4','A_-2','A_+0','B_-3','B_-1','B_+1','C_-3','C_-1','C_+1',
              'D_-2','D_+0','D_+2','E_-4','E_-2','E_+0','E_+2')
CANONICAL_TYPES = ('H','Bar @ H','S1','Bar @ S1','S2','Bar @ S2')


class V6SourceError(ValueError):
    pass


def file_sha256(path:Path)->str:
    return sha256(path.read_bytes()).hexdigest()


def slug(model:str)->str:
    if model not in ALL_MODELS:raise V6SourceError('Unrecognised ordinary T3 model')
    return model.replace('_-','_m').replace('_+','_p')


def alpha_tag(model:str)->str:
    return slug(model).split('_',1)[1]


def canonical_counts(counts:tuple[int,...])->tuple[int,...]:
    if len(counts)!=6 or any(type(x) is not int or x<0 for x in counts) or sum(counts)!=4:
        raise V6SourceError('Invalid quartic field multiset')
    conjugate=tuple(counts[i] for i in (1,0,3,2,5,4))
    return min(counts,conjugate)


def extra_name(counts:tuple[int,...],index:int,*,cg:bool=False)->str:
    c=canonical_counts(counts)
    if not 1<=index<=10:raise V6SourceError('Invalid invariant index')
    prefix='T3ExtraCGQ' if cg else 'lambdaT3ExtraQ'
    return prefix+''.join(map(str,c))+'I'+str(index)


def model_registry_quartics(model:str,registry:dict)->list[dict]:
    """The 50 generated RGBeta entries are an *inventory*, not a physical map."""
    row=registry['models'][model]
    entries=[]
    by_sector={}
    for group,field in (('new_rgbeta_symbols','name'),('preexisting_rgbeta_symbols','existing_name')):
        for entry in row[group]:
            counts=tuple(entry['counts']); cc=canonical_counts(counts)
            by_sector.setdefault(cc,[]).append((group,entry[field],counts))
    for cc,rows in sorted(by_sector.items()):
        # The Matchete generator enumerates independent invariants per
        # monomial. A registry count of 2 in one sector has 2 native indices,
        # but their orientations/indices must not be identified by name alone.
        for i,(group,name,counts) in enumerate(rows,1):
            entries.append({'rgbeta_symbol':name, 'registry_category':group,
                'RGBeta_field_counts':list(counts),'canonical_field_counts':list(cc),
                'Matchete_generator_candidate_symbol':extra_name(cc,i),
                'Matchete_generator_candidate_CG':extra_name(cc,i,cg=True),
                'Matchete_candidate_index_unverified':True,
                'sector_HHSS':sum(counts[:2])==2,
                'has_physical_conversion':False})
    if len(entries)!=row['total_additional_quartics']:
        raise V6SourceError(f'{model}: registry total differs from candidate count')
    return entries


def generator_contract(root:Path)->dict:
    """Inspect the literal *local* Matchete operator generator, not a guess."""
    p=root/'Lagrangian/interactions/ScalarPotential.wl'
    q=root/'tests/fixtures/GeneralScalarVerifiedQuartics.wl'
    b=root/'Lagrangian/model/LagrangianBuilder.wl'
    t=root/'Lagrangian/interactions/T3Topology.wl'
    for path in (p,q,b,t):
        if not path.is_file():raise V6SourceError(f'Missing local Matchete generator: {path}')
    src=p.read_text(encoding='utf8');builder=b.read_text(encoding='utf8')
    topology=t.read_text(encoding='utf8')
    requirements={
        'defines_extra_complex_couplings':r'DefineCoupling\[coupling,\s*SelfConjugate\s*->\s*False\]',
        'includes_hermitian_conjugate':r'contribution\s*=\s*coupling\[\]\s*product\s*If\[',
        'plus_HC':r'"Expression"\s*->\s*PlusHc\[contribution\]',
        'full_bosonic_symmetrisation':r'T3ExtendedSymmetrizeGroup\[tensor_,\s*positions_List\]',
        'uses_verified_structure_counts':r'T3ExtendedVerifiedStructureCount\[model\]',
        'names_native_extra_CG':r'T3ExtraCG',
        'names_native_extra_couplings':r'lambdaT3Extra',
    }
    missing=[key for key,rx in requirements.items() if not re.search(rx,src)]
    if ('T3ExtendedBuildExtraQuarticCandidates[model]' not in topology or
            'BuildT3InteractionCandidates[model]' not in builder):
        missing.append('generator_used_by_actual_builder')
    if missing:raise V6SourceError('Unreviewed Matchete generator change: '+', '.join(missing))
    return {'type':'experimental_UV_Lagrangian_builder_not_an_EFT1_seed',
        'Matchete_plus_HC_source_pattern_verified':True,
        'complex_coupling_not_a_real_assumption':True,
        'extra_quartics_opt_in':'T3_EXPERIMENTAL_GENERAL_QUARTICS=1',
        'live_native_CG_requires_Matchete_GetCGTensor':True,
        'source_sha256':{str(path.relative_to(root)):file_sha256(path) for path in (p,q,b,t)}}


def _model_tags(model:str)->set[str]:
    s=slug(model)
    return {s,'T3_'+model[0]+'_alpha_'+alpha_tag(model)}


def seed_belongs_to_model(path:Path,model:str)->bool:
    """Accept paths with an explicit model directory, not a substring guess."""
    return bool(_model_tags(model).intersection(path.parts))


def find_seed_files(root:Path,model:str,paths:list[Path])->list[Path]:
    return sorted(p for p in paths if seed_belongs_to_model(p,model))


def indexed_seed_evidence(path:Path,model:str,expected:list[dict])->dict:
    """Read actual EFT1 seeds; exact matching needs matching source terms.

    Name and field sector are checked *independently*. Matching a field sector
    cannot certify a coupling normalisation or CG phase.
    """
    source=json.loads(path.read_text(encoding='utf8'))
    if source.get('IntegratedFields')!=['F'] or source.get('ActiveHeavyFields')!=['S1','S2']:
        raise V6SourceError('Seed does not describe the required EFT1 threshold')
    cgs=parse_all_cgs(source)
    terms=inspect_all_terms(source,cgs)
    by_canonical={}
    for t in terms:
        key=canonical_counts(tuple(t['counts']))
        by_canonical.setdefault(key,[]).append(t)
    rows=[]
    for e in expected:
        cc=tuple(e['canonical_field_counts'])
        sector=by_canonical.get(cc,[])
        exact_name=e['Matchete_generator_candidate_symbol']
        named=[t for t in sector if exact_name in t['native_coupling_symbols']]
        rows.append({'rgbeta_symbol':e['rgbeta_symbol'],
            'matching_field_sector_term_indices':[t['term_index'] for t in sector],
            'matching_named_extra_term_indices':[t['term_index'] for t in named],
            'identifies_physical_RGBeta_map':False})
    return {'path':str(path),'sha256':file_sha256(path),'native_CG_count':len(cgs),
            'native_quartic_term_count':len(terms),'entries':rows,
            'named_extra_HHSS_matches':sum(bool(r['matching_named_extra_term_indices']) for r in rows if next(e for e in expected if e['rgbeta_symbol']==r['rgbeta_symbol'])['sector_HHSS']),
            'matching_operator_does_not_certify_RGBeta_normalization':True}


def _strict_positive_int(x:Any)->int:
    if type(x)!=int or not 1<=x<=3:raise V6SourceError('Invalid CG tensor dimension')
    return x


def parse_live_cg(entry:dict,*,model:str)->ExactCG|None:
    """Exact Matchete live export tensor: no float, roundoff or inferred I."""
    counts=tuple(entry['canonical_field_counts'])
    idx=entry['invariant_index']
    if entry.get('coupling_symbol')!=extra_name(counts,idx):
        raise V6SourceError('Live extra-coupling naming disagrees with generator')
    symbol=extra_name(counts,idx,cg=True)
    if entry.get('CG_symbol')!=symbol:raise V6SourceError('Live CG naming disagrees with generator')
    if not entry.get('present_in_validated_Lagrangian'):
        raise V6SourceError('Extra operator not present in validated Lagrangian')
    if entry.get('implicit_singlet_CG') is True:
        if entry.get('CG_dimensions')!=[] or entry.get('CG_components_inputform')!=['1']:
            raise V6SourceError('Invalid implicit singlet tensor')
        return None
    dims=tuple(_strict_positive_int(x) for x in entry['CG_dimensions'])
    if not dims:raise V6SourceError('Non-singlet CG dimensions missing')
    # No shape guess. Matchete's native GetCGTensor gives the rank and values.
    values=entry['CG_components_inputform']
    from math import prod
    if not isinstance(values,list) or len(values)!=prod(dims):
        raise V6SourceError('Live native CG length does not match shape')
    exact=[_exact_number(v) for v in values]
    if any(v.has(sp.Float) for v in exact):
        raise V6SourceError('Live Matchete CG must contain exact numbers, not machine precision')
    if not any(v!=0 for v in exact):raise V6SourceError('Live native CG is zero')
    from itertools import product
    entries=tuple((k,v) for k,v in zip(product(*(range(d) for d in dims)),exact) if v!=0)
    # Only dimensions are verified here, not the physical bar/dual convention.
    expected_dims=[]
    d1,d2,_=MODEL_FAMILIES[model[0]]
    for i,c in enumerate(counts):expected_dims.extend(([2,2,d1,d1,d2,d2][i],)*c)
    expected_dims=sorted(x for x in expected_dims if x>1)
    if sorted(dims)!=expected_dims:
        raise V6SourceError('Live CG rank/dimensions inconsistent with scalar field multiset')
    digest=sha256(json.dumps({'dims':dims,'exact':[sp.sstr(x) for x in exact]},sort_keys=True).encode()).hexdigest()
    return ExactCG(symbol,tuple(f'dimension-{d}' for d in dims),dims,entries,digest)


def parse_live_operator_export(doc:dict,model:str,expected:list[dict])->dict:
    """Enforce exact operator multiplicities and actual validated Matchete source."""
    if doc.get('format')!='t3-ws2-live-Matchete-extra-quartic-CGs-v6':
        raise V6SourceError('Wrong live Wolfram export format')
    if doc.get('model')!=model or doc.get('status')!='LiveExtraQuarticCGExportVerified':
        raise V6SourceError('Live Matchete model/status mismatch')
    if not doc.get('full_matchete_lagrangian_validation_passed'):
        raise V6SourceError('Matchete did not validate full Lagrangian')
    observed=doc.get('operators')
    if not isinstance(observed,list) or len(observed)!=len(expected):
        raise V6SourceError('Matchete exported incomplete operator inventory')
    expected_by_key={}
    for row in expected:
        k=tuple(row['canonical_field_counts'])
        expected_by_key[k]=expected_by_key.get(k,0)+1
    observed_by_key={}; CGs={}
    for row in observed:
        cc=canonical_counts(tuple(row['canonical_field_counts']))
        idx=row.get('invariant_index')
        if type(idx)!=int or idx<=0:raise V6SourceError('Invalid invariant index')
        observed_by_key.setdefault(cc,set())
        if idx in observed_by_key[cc]:raise V6SourceError('Duplicate exported invariant')
        observed_by_key[cc].add(idx)
        cg=parse_live_cg(row,model=model)
        CGs[(cc,idx)]=cg
    for cc,count in expected_by_key.items():
        if observed_by_key.get(cc)!=set(range(1,count+1)):
            raise V6SourceError(f'Incomplete live Matchete invariant list for {cc}')
    if set(observed_by_key)!=set(expected_by_key):
        raise V6SourceError('Unexpected extra operator sector')
    return {'live_source_verified':True,'live_CG_count':sum(v is not None for v in CGs.values()),
            'live_operator_count':len(observed),'live_operators':[
                {'coupling_symbol':row['coupling_symbol'],
                 'canonical_field_counts':row['canonical_field_counts'],
                 'invariant_index':row['invariant_index'],
                 'CG_symbol':row['CG_symbol'],
                 'CG_dimensions':row['CG_dimensions'],
                 'CG_nonzero_components':(CGs[(tuple(row['canonical_field_counts']),row['invariant_index'])].invariant_summary() if CGs[(tuple(row['canonical_field_counts']),row['invariant_index'])] else None),
                 'physical_RGBeta_conversion_certified':False} for row in observed],
            '_CG_objects':CGs}


def _reference_exact_number(text:str)->sp.Expr:
    """Parse only SymPy's exact rational/sqrt/I numeric printing grammar."""
    if not isinstance(text,str) or not re.fullmatch(r'[0-9\s()+*/.,\-Isqrt]+',text):
        raise V6SourceError('Unsupported reference coefficient grammar')
    names=re.findall(r'[A-Za-z_]+',text)
    if any(n not in ('sqrt','I') for n in names):
        raise V6SourceError('Unknown reference coefficient identifier')
    x=sp.sympify(text,locals={'sqrt':sp.sqrt,'I':sp.I},evaluate=True)
    if x.free_symbols or not x.is_number or x.has(sp.nan,sp.zoo,sp.oo,-sp.oo):
        raise V6SourceError('Invalid reference coefficient')
    return sp.simplify(x)


def proportional_candidate(a:list[str],b:list[str])->str|None:
    if len(a)!=len(b) or not a or not b:raise V6SourceError('Incompatible exact basis vectors')
    av=sp.Matrix([_reference_exact_number(x) for x in a]);bv=sp.Matrix([_reference_exact_number(x) for x in b])
    if not any(x!=0 for x in av) or not any(x!=0 for x in bv):return None
    pos=next(i for i,x in enumerate(bv) if x!=0)
    factor=sp.simplify(av[pos]/bv[pos])
    if all(sp.simplify(x-factor*y)==0 for x,y in zip(av,bv)):
        return sp.sstr(factor)
    return None


def orientation_candidate_ratios(model:str,registry_entries:list[dict],live:dict,v4:dict,*,cap:int=128)->list[dict]:
    """Prove candidate *tensor proportionality*, never physical coupling factors."""
    by_symbol={x['rgbeta_symbol']:x for x in v4['entries']}
    out=[]
    for entry in registry_entries:
        if not entry['sector_HHSS']:continue
        target=by_symbol.get(entry['rgbeta_symbol'])
        if target is None:raise V6SourceError('V4 source projection missing symbol')
        cc=tuple(entry['canonical_field_counts'])
        if tuple(entry['RGBeta_field_counts'])!=cc:
            out.append({'rgbeta_symbol':entry['rgbeta_symbol'],
                'candidate_ratios':[],'candidate_count':0,'physical_map_certified':False,
                'reason':'Conjugated field multiset needs an independently certified dual mapping'})
            continue
        cg_choices=[(k,cg) for k,cg in live['_CG_objects'].items() if k[0]==cc]
        comparisons=[]
        for (key,index),cg in cg_choices:
            if cg is None:continue
            maps=candidate_cg_reference_maps(model,tuple(entry['RGBeta_field_counts']),cg)
            for m in maps:
                for rgb in target['candidate_orientation_projection_maps']:
                    ratio=proportional_candidate(m['exact_reference_coefficients'],
                                                rgb['source_to_reference_polynomial_coefficients'])
                    if ratio is not None:
                        comparisons.append({'Matchete_candidate_invariant_index':index,
                            'Matchete_index_placement':m['CG_axis_to_canonical_field_slots'],
                            'Matchete_dual_map_unverified':m['unverified_dual_map_field_types'],
                            'RGBeta_dual_map_unverified':rgb['dual_map_field_types'],
                            'exact_CG_polynomial_proportionality_ratio_not_a_coupling_factor':ratio})
            if len(comparisons)>cap:raise V6SourceError('Too many orientation candidates')
        out.append({'rgbeta_symbol':entry['rgbeta_symbol'],'candidate_ratios':comparisons,
                    'candidate_count':len(comparisons),'physical_map_certified':False,
                    'RGBeta_AddQuartic_coefficient_and_HC_still_unverified':True})
    return out


def experimental_inputform_evidence(path:Path,model:str,expected:list[dict])->dict:
    """Existing UVBuildDiagnostics.wl build-mode UV artifacts are *not* EFT1 seeds.

    Recognises a validated general-scalar UV output and reports whether its
    named extra complex couplings occur. Never manufactures the missing CGs.
    """
    if not path.name.endswith('.interaction.inputform.txt') or not seed_belongs_to_model(path,model):
        raise V6SourceError('Wrong Matchete experimental interaction file/model')
    if path.stat().st_size>20_000_000:
        raise V6SourceError('Experimental input-form export unexpectedly large')
    text=path.read_text(encoding='utf8')
    found=set(re.findall(r'\blambdaT3ExtraQ\d{6}I\d+\b',text))
    names={row['Matchete_generator_candidate_symbol'] for row in expected}
    meta_path=Path(str(path)[:-len('.interaction.inputform.txt')])
    metadata=None
    if meta_path.is_file():
        metadata=json.loads(meta_path.read_text(encoding='utf8'))
    valid=(metadata is not None and metadata.get('full_matchete_check_passed') is True
           and metadata.get('quartic_included')==len(expected)
           and metadata.get('quartic_expected')==len(expected))
    return {'path':str(path),'sha256':file_sha256(path),
            'source_level':'experimental_UV_Lagrangian_not_EFT1_matching_seed',
            'experimental_full_Lagrangian_validation_recorded':valid,
            'metadata_sha256':file_sha256(meta_path) if metadata is not None else None,
            'extra_named_couplings_observed':sorted(found & names),
            'expected_named_extra_coupling_count':len(names),
            'all_expected_extra_names_present':found.issuperset(names),
            'cannot_certify_source_CG_or_EFT1_boundary_from_inputform_alone':True}
