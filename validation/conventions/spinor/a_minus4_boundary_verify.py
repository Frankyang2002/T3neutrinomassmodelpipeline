"""Independent A(-4) F-only LLSS reconstruction and *blocked* Wilson contract.

READS Matchete raw seed, full tree EFT, source Yukawa/mass boundary, and the
ordered/polynomial exports. Does not identify Matchete GammaCC with the master
Weyl epsilon. Never produces a physically certified Wilson boundary.

Run from repository root:
 python -X utf8 -m validation.conventions.spinor.a_minus4_boundary_verify

The extended 45-Weyl-fermion ordering is an explicitly PROPOSED three-family
extension of the existing one-family SM ordering, not a currently verified
RGE production-basis constructor.
"""
from __future__ import annotations
import sys as _v59_sys

import argparse
import ast
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path
import re
import subprocess
from typing import Mapping

import numpy as np

MODEL = 'A_-4'
FORMAT = 't3-a-minus4-fermion-first-conditional-wilson-contract-v1'
RAW = Path('output/general_observable/fermion_first_all16_v1/A_m4/data')
SOURCE = Path('output/general_observable/general_wilson_boundary_v1/A_m4/wilson_boundary.json')
ORDERED = Path('output/general_observable/ordered_wilson_tensor_v4/A_m4/ordered_tensor.json')
POLY = Path('output/general_observable/general_wilson_polynomial_batch_v2/A_m4/polynomial_bridge.json')
RUNNING = Path('output/general_observable/all16_v1/A_m4/running.json')
OUTPUT = Path('output/general_observable/a_minus4_boundary_batch1/conditional_boundary.json')


class BoundaryBlocked(ValueError):
    pass


def demand(ok: bool, reason: str) -> None:
    if not ok:
        raise BoundaryBlocked(reason)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path: Path) -> dict:
    demand(path.is_file(), f'Missing actual source file: {path}')
    obj = json.loads(path.read_text(encoding='utf-8-sig'))
    demand(isinstance(obj, dict), f'Malformed JSON object: {path}')
    return obj


def compact(txt: str) -> str:
    return re.sub(r'\s+', '', txt)


def signed_real_expr(source: str) -> complex:
    """Parse only arithmetic from exact Matchete native sparse CG values."""
    demand(bool(re.fullmatch(r'[\d\sI\+\-\*/\^().]+', source)),
           'Unexpected native CG arithmetic syntax')
    node = ast.parse(source.replace('^', '**'), mode='eval')
    def walk(x):
        if isinstance(x, ast.Expression):
            return walk(x.body)
        if isinstance(x, ast.Constant) and type(x.value) in (int, float):
            return complex(x.value)
        if isinstance(x, ast.Name) and x.id == 'I':
            return 1j
        if isinstance(x, ast.UnaryOp) and isinstance(x.op, (ast.UAdd, ast.USub)):
            return walk(x.operand) * (-1 if isinstance(x.op, ast.USub) else 1)
        if isinstance(x, ast.BinOp):
            a, b = walk(x.left), walk(x.right)
            if isinstance(x.op, ast.Add): return a+b
            if isinstance(x.op, ast.Sub): return a-b
            if isinstance(x.op, ast.Mult): return a*b
            if isinstance(x.op, ast.Div): return a/b
            if isinstance(x.op, ast.Pow): return a**b
        raise BoundaryBlocked(f'Unsupported native CG arithmetic: {source}')
    value = walk(node)
    demand(math.isfinite(value.real) and math.isfinite(value.imag),
           'Nonfinite native CG value')
    return value


def parse_native_cg(registry: list[dict]) -> tuple[np.ndarray, dict]:
    demand(len(registry) == 1 and registry[0].get('Name') == 'T3MixCG',
           'A(-4) CG registry changed or incomplete')
    item = registry[0]
    demand(compact(item.get('RepsInputForm', '')) ==
           compact('{Bar[SU2L[fund]],Bar[SU2L[fund]],T3BSMd3}'),
           'Native CG representation ordering changed')
    raw = item.get('TensorInputForm', '')
    # This is a deliberately narrow parser for the observed Matchete SparseArray
    # storage format (outer row pointers, inner (j,c) positions, values).
    match = re.fullmatch(
        r'\s*SparseArray\[Automatic,\s*\{2,\s*2,\s*3\},\s*0,\s*'
        r'\{1,\s*\{\{0,\s*3,\s*6\},\s*\{(?P<pairs>(?:\{\s*[12]\s*,\s*[123]\s*\}\s*,?\s*)+)\}\},\s*'
        r'\{(?P<values>[^{}]+)\}\}\]\s*', raw)
    demand(match is not None, 'Native CG SparseArray encoding changed')
    pairs = [(int(a), int(b)) for a, b in
             re.findall(r'\{\s*([12])\s*,\s*([123])\s*\}', match.group('pairs'))]
    vals = [signed_real_expr(s.strip()) for s in match.group('values').split(',')]
    demand(len(pairs) == len(vals) == 6 and len(set(pairs[:3])) == 3 and
           len(set(pairs[3:])) == 3, 'Malformed native six-entry CG')
    out = np.zeros((2, 2, 3), dtype=complex)
    for n, ((b, c), value) in enumerate(zip(pairs, vals)):
        a = n // 3
        demand(out[a, b-1, c-1] == 0, 'Duplicate native CG coordinate')
        out[a, b-1, c-1] = value
    # Independent SU(2) representation diagnostics: Sym^2(2) contains 3,
    # and these three symmetric pair-tensors must be orthogonal and nonzero.
    residual = float(np.linalg.norm(out - np.swapaxes(out, 0, 1)))
    gram = np.einsum('ijc,ijd->cd', out.conj(), out)
    expected = 2/math.sqrt(3)*np.eye(3)
    gram_error = float(np.linalg.norm(gram - expected))
    demand(residual < 1e-13 and gram_error < 1e-13 and
           np.linalg.matrix_rank(out.reshape(4,3), tol=1e-12) == 3,
           'Native CG fails 2x2 symmetric-triplet orthogonality')
    return out, {'cg_symmetric_pair_residual': residual,
                 'cg_gram_residual': gram_error,
                 'native_triplet_rank': 3,
                 'native_triplet_axes_equated_to_RGE_generators': False}


def inspect_native_seed(seed: dict, tree_text: str) -> dict:
    demand(seed.get('IntegratedFields') == ['F'] and
           seed.get('ActiveHeavyFields') == ['S1', 'S2'] and
           seed.get('Level') == 1, 'Not an F-only source')
    terms = seed.get('TreeWilsonTerms')
    demand(isinstance(terms, list) and len(terms) == 2 and
           seed.get('TreeWilsonTermCount') == 2,
           'Unexpected tree-level LLSS operator inventory')
    demand(tree_text.count('GammaCC') == 2,
           'Full matching-generated tree EFT differs from two-term LLSS inventory')
    by_chirality = {t.get('Chirality'): t.get('TermInputForm', '') for t in terms}
    demand(set(by_chirality) == {'PL', 'PR'}, 'Missing conjugate chiral sector')
    pl = compact(by_chirality['PL'])
    pr = compact(by_chirality['PR'])
    for token in ('Bar[Coupling[y1,', 'Bar[Coupling[y2,',
                  'Bar[Field[NewScalar1,Scalar,{},{}]]',
                  'Field[NewScalar2,Scalar,{Index[d$$1,T3BSMd3]},{}]',
                  'CG[T3MixCG,', 'DiracProduct[GammaCC,Proj[-1]]',
                  'NCM[Transp[Field[l,Fermion,{Index[d$$2,SU2L[fund]],Index[d$$2,Flavor]},{}]]',
                  'Field[l,Fermion,{Index[d$$1,SU2L[fund]],Index[d$$1,Flavor]},{}]',
                  'Coupling[MF,{Index[d$$1,NFlavor]},0]'):
        demand(token in pl, f'PL source conjugation/ordering changed: {token}')
    for token in ('Coupling[y1,', 'Coupling[y2,',
                  'Field[NewScalar1,Scalar,{},{}]',
                  'Bar[Field[NewScalar2,Scalar,{Index[d$$1,T3BSMd3]},{}]]',
                  'CG[Bar[T3MixCG],', 'DiracProduct[GammaCC,Proj[1]]',
                  'NCM[Bar[Field[l,Fermion,{Index[d$$1,SU2L[fund]],Index[d$$1,Flavor]},{}]]',
                  'Transp[Bar[Field[l,Fermion,{Index[d$$2,SU2L[fund]],Index[d$$2,Flavor]},{}]]]',
                  'Coupling[MF,{Index[d$$1,NFlavor]},0]'):
        demand(token in pr, f'PR source conjugation/ordering changed: {token}')
    demand('Bar[Coupling[y1,' not in pr and
           'Bar[Coupling[y2,' not in pr and
           'Bar[Field[NewScalar1,Scalar,{},{}]]' not in pr,
           'PR source is not conjugate to PL')
    for t in terms:
        demand(t.get('Scalar1Count') == 1 and t.get('Scalar2Count') == 1 and
               t.get('CGNames') == ['T3MixCG'], 'Unexpected matching field inventory')
        # Full tree is authoritative, not seed counts alone. Matchete sometimes
        # prints parentheses differently when embedding an expanded term.
        fragment = compact(t['TermInputForm']).strip('()')
        demand(fragment in compact(tree_text),
               'Wilson seed term not found verbatim in matching-generated full tree EFT')
    return {'native_full_tree_GammaCC_term_count': 2,
            'PL_term_index': next(t['Index'] for t in terms if t['Chirality']=='PL'),
            'PR_term_index': next(t['Index'] for t in terms if t['Chirality']=='PR'),
            'holomorphic_source': 'PL: conj(y1[p,r])*conj(y2[q,r])/M[r]',
            'conjugate_source': 'PR: y1[p,r]*y2[q,r]/M[r]',
            'source_lepton_order': 'PL left l[q] transposed; right l[p]',
            'source_scalar_order': 'PL S1_bar * S2; PR S2_bar * S1',
            'full_tree_inventory_checked': True}


def dense_flavour(y1: np.ndarray, y2: np.ndarray, masses: np.ndarray) -> np.ndarray:
    a, b = np.asarray(y1, complex), np.asarray(y2, complex)
    m = np.asarray(masses, float)
    demand(a.shape == b.shape == (3,3) and m.shape == (3,) and
           bool(np.all(np.isfinite(a))) and bool(np.all(np.isfinite(b))) and
           bool(np.all(np.isfinite(m))) and bool(np.all(m>0)),
           'Expected 3x3 complex Yukawas and three positive heavy eigenmasses')
    return (a.conj() / m[None,:]) @ b.conj().T


def decode_matrix(item: dict) -> np.ndarray:
    demand(isinstance(item, dict) and set(('real','imag')) <= set(item),
           'Malformed complex 3x3 source matrix')
    mat = np.asarray(item['real'], dtype=float)+1j*np.asarray(item['imag'], dtype=float)
    demand(mat.shape == (3,3) and bool(np.all(np.isfinite(mat))),
           'Expected finite 3x3 matrix')
    return mat


def raw_components(w: np.ndarray, cg: np.ndarray) -> dict[tuple[int, ...], complex]:
    """Independent contraction of PL native SU2/complex scalar source.

    Coordinates: (SU2-of-first-lepton, flavour-first, SU2-second,
                  flavour-second, REAL S1 component, REAL S2 component).
    PL lepton ordering is q,p, but W matrix axes are p,q.
    """
    demand(w.shape == (3,3) and cg.shape == (2,2,3), 'Wrong source matrix dimensions')
    out: dict[tuple[int, ...], complex] = defaultdict(complex)
    for a in range(2):    # Matchete lepton p (right in bilinear)
        for b in range(2): # Matchete lepton q (transposed on left)
            for c in range(3):
                if abs(cg[a,b,c]) < 1e-14:
                    continue
                # S1* = (phi5 - i phi6)/sqrt(2)
                # S2_c = (phi[7+2c] + i phi[8+2c])/sqrt(2)
                for sc1, fac1 in ((5, 1/math.sqrt(2)), (6, -1j/math.sqrt(2))):
                    for sc2, fac2 in ((7+2*c, 1/math.sqrt(2)),
                                      (8+2*c, 1j/math.sqrt(2))):
                        factor = cg[a,b,c]*fac1*fac2
                        for p in range(3):
                            for q in range(3):
                                z = w[p,q]*factor
                                if z != 0:
                                    out[b+1,q+1,a+1,p+1,sc1,sc2] += z
    return dict(out)



def check_pr_formal_hc(w: np.ndarray, cg: np.ndarray) -> dict:
    """PR complex scalar/CG/flavour coefficients vs PL conjugates only.

    This does not test a four-component GammaCC bilinear HC identity.
    """
    maxerr=0.0
    count=0
    for a in range(2):
        for b in range(2):
            for c in range(3):
                if cg[a,b,c] == 0: continue
                for s1,pl1,pr1 in ((5,1/math.sqrt(2),1/math.sqrt(2)),
                                    (6,-1j/math.sqrt(2),1j/math.sqrt(2))):
                    for s2,pl2,pr2 in ((7+2*c,1/math.sqrt(2),1/math.sqrt(2)),
                                        (8+2*c,1j/math.sqrt(2),-1j/math.sqrt(2))):
                        for p in range(3):
                            for q in range(3):
                                pl=w[p,q]*cg[a,b,c]*pl1*pl2
                                # PR source has CG[Bar[T3MixCG]], S2bar*S1,
                                # and unbarred Yukawa products. Scalars commute.
                                pr=w[p,q].conjugate()*cg[a,b,c].conjugate()*pr2*pr1
                                maxerr=max(maxerr,abs(pr-pl.conjugate()))
                                count+=1
    demand(maxerr<=1e-13*max(float(np.max(np.abs(w))),1e-100)+1e-25,
           'PR formal scalar/flavour conjugate differs from PL')
    return {'PL_PR_scalar_CG_flavour_conjugate_components_checked':count,
            'PR_formal_hc_max_abs_residual_gev_inv':maxerr,
            'PR_native_spinor_HC_phase_certified':False}


def global_lepton(su2: int, flavour: int) -> int:
    return 2*(flavour-1) + su2


def orbit(i: int, j: int, a: int, b: int) -> tuple[tuple[int,int,int,int],...]:
    return tuple(sorted({(i,j,a,b),(j,i,a,b),(i,j,b,a),(j,i,b,a)}))


def symmetrise(native: Mapping[tuple[int, ...], complex]) -> tuple[dict, dict]:
    total = defaultdict(complex)
    for (i,p,j,q,a,b), v in native.items():
        fi, fj = global_lepton(i,p), global_lepton(j,q)
        key = (min(fi,fj),max(fi,fj),min(a,b),max(a,b))
        total[key] += v
    independent = {k:v/len(orbit(*k)) for k,v in total.items() if v != 0}
    return independent, dict(total)


def reconstruct(independent: Mapping[tuple[int,int,int,int],complex]) -> dict:
    out = defaultdict(complex)
    for k, v in independent.items():
        for i,j,a,b in orbit(*k):
            out[min(i,j),max(i,j),min(a,b),max(a,b)] += v
    return dict(out)


def max_residual(a: Mapping, b: Mapping) -> tuple[float,float]:
    keys=set(a)|set(b)
    maxerr=max((abs(complex(a.get(k,0))-complex(b.get(k,0))) for k in keys),default=0.)
    scale=max((abs(complex(v)) for v in a.values()),default=0.)
    return maxerr, maxerr/max(scale,1e-300)


def check_existing_ordered(ordered: dict, w: np.ndarray, source: dict) -> dict:
    demand(ordered.get('model') == MODEL and len(ordered.get('operators',[])) == 1,
           'Wrong ordered tensor A(-4) payload')
    op = ordered['operators'][0]
    demand(op['source_index'] == source['operator_terms'][0]['source_index'] and
           op.get('flavour_matrix_axes_external_indices') == ['d$$1','d$$2'],
           'Matchete ordered source index/flavour axes changed')
    x = {}
    for row in op.get('components',[]):
        ii,jj = row['lepton_su2']; a,b=row['scalar_real']
        key= (ii,jj,a,b)
        demand(key not in x,'Duplicate source ordered component')
        x[key]=decode_matrix(row['ordered_flavour_coefficient_gev_inv'])
    demand(len(x)==24, 'Expected 24 real components from the six native CG entries')
    cg, _ = parse_native_cg(source['source_CG_registry'])
    native=raw_components(w,cg)
    projected = defaultdict(lambda:np.zeros((3,3),complex))
    for (i,q,j,p,a,b),z in native.items():
        projected[(i,j,a,b)][p-1,q-1] += z
    keys=set(x)|set(projected)
    residual = max(float(np.max(np.abs(x.get(k,np.zeros((3,3)))-
                                        projected.get(k,np.zeros((3,3)))))) for k in keys)
    scale=max(float(np.max(np.abs(v))) for v in projected.values())
    demand(residual <= 1e-10*scale+1e-25,
           f'Independent native CG projection != existing ordered tensor: {residual}')
    return {'native_ordered_component_count':len(x),
            'native_ordered_matrix_max_abs_residual_gev_inv':residual}


def check_existing_poly(poly: dict, independent: dict) -> dict:
    demand(poly.get('model') == MODEL, 'Polynomial reference model mismatch')
    x = {}
    for row in poly['independent_symmetric_coordinates']:
        a,b,c,d,e,f=row['coordinate']
        fi,fj=global_lepton(a,b),global_lepton(c,d)
        key=(min(fi,fj),max(fi,fj),min(e,f),max(e,f))
        demand(key not in x, 'Duplicate canonical polynomial coordinate')
        x[key]=complex(row['coefficient_real'],row['coefficient_imag'])
        demand(row['orbit_size']==len(orbit(*key)), 'Wrong saved polynomial orbit multiplicity')
    maxerr, rel = max_residual(independent,x)
    demand(maxerr <= max(1e-25,1e-10*max((abs(v) for v in independent.values()),default=0)),
           f'Independent native polynomial != existing polynomial tensor: {maxerr}')
    return {'native_independent_coordinate_count':len(independent),
            'polynomial_max_abs_residual_gev_inv':maxerr,
            'polynomial_max_relative_residual':rel}


def proposed_fermions() -> list[dict]:
    """Proposed three-family 45-Weyl extension of build_sm_eft() block order."""
    blocks = [('L',2,-.5),('eC',1,1.)]
    for colour in range(1,4):
        blocks.extend([(f'Q{colour}',2,1/6),
                       (f'uC{colour}',1,-2/3),(f'dC{colour}',1,1/3)])
    out=[]
    for field, count, hyper in blocks:
        for f in range(1,4):
            for s in range(1,count+1):
                out.append({'index':len(out)+1,'field':field,
                            'generation':f,'component':s,'hypercharge':hyper})
    demand(len(out)==45 and [x['index'] for x in out[:6]]==list(range(1,7)),
           'Three-family extended SM EFT basis bad')
    return out


def scalars() -> list[dict]:
    result=[]
    for f, components, y in [('H',2,.5),('S1',1,-2.),('S2',3,-1.)]:
        for c in range(1,components+1):
            for parity in ('Re','Im'):
                result.append({'index':len(result)+1, 'field':f,
                               'component':c, 'part':parity, 'hypercharge':y})
    return result


def model_basis_report() -> dict:
    return {'fermions':proposed_fermions(), 'real_scalars':scalars(),
            'fermion_dimension':45,'scalar_dimension':12,
            'full_tensor_shape':[45,45,12,12],
            'fermion_order_status':'PROPOSED three-generation extension of source build_sm_eft one-generation species order; not production RGE basis verified',
            'scalar_order_status':'VERIFIED from GeneralT3OrderedTensor.scalar_basis and ScalarBasis.t3',
            'zero_boundary_outside':'i,j in L components 1..6, (a in 5..6 and b in 7..12) or scalar-swapped; all other entries zero',
            'nonzero_entries_format':'independent i<=j,a<=b; reconstruct each distinct fermion/scalar orbit with equal coefficient'}


def verify_from_sources(root: Path, *, check_running: bool=True) -> dict:
    paths = {'native_seed':root/RAW/'eft1_after_F_wilson_seed.json',
             'native_full_tree':root/RAW/'eft1_after_F_tree_inputform.txt',
             'source_flavour':root/SOURCE, 'ordered_tensor':root/ORDERED,
             'polynomial':root/POLY}
    if check_running:
        paths['running']=root/RUNNING
    hashes={key:{'relative_path':str(p.relative_to(root)), 'sha256':sha(p)}
            for key,p in paths.items() if p.is_file()}
    demand(len(hashes)==len(paths), 'Missing required original Matchete or numerical source')
    seed=read(paths['native_seed'])
    source=read(paths['source_flavour'])
    ordered=read(paths['ordered_tensor'])
    poly=read(paths['polynomial'])
    inventory=inspect_native_seed(seed,paths['native_full_tree'].read_text(encoding='utf-8-sig'))
    cg,cg_proof=parse_native_cg(seed['CGRegistry'])
    demand(source.get('model')==MODEL and len(source.get('operator_terms',[]))==1,
           'Expected A(-4) one holomorphic PL source')
    row=source['operator_terms'][0]
    demand(row.get('source_index')==inventory['PL_term_index'] and
           row.get('flavour_matrix_axes_external_indices')==['d$$1','d$$2'] and
           [(f['name'],f['conjugated'],f['external_index'])
            for f in row.get('factors',[])]==[('y1',True,'d$$1'),('y2',True,'d$$2')],
           'Wrong original Yukawa source/conjugations/flavour axes')
    demand(compact(row['source_term_inputform']) ==
           compact(next(t['TermInputForm'] for t in seed['TreeWilsonTerms']
                        if t['Chirality']=='PL')),
           'Source flavour is not raw matching-generated PL operator')
    demand(source.get('source_CG_registry') == seed['CGRegistry'],
           'Source CG differs from native Matchete registry')
    original_w=decode_matrix(row['ordered_flavour_matrix_gev_inv'])
    running_checks={'UV_evolved_3x3_flavour_recomputed':False}
    if check_running:
        from validation.rge.wilson.RunT3GeneralWilsonBoundary import _running_basis
        running,masses,yukawas,basis = _running_basis(MODEL,paths['running'],{'y1','y2'})
        demand(abs(float(source['mu_F_gev'])-float(running['scales_gev']['F']))<=1e-9,
               'F threshold scale mismatch')
        demand(np.allclose(masses,source['heavy_masses_at_F_gev'],rtol=1e-11,atol=1e-7),
               'Three heavy eigenmasses changed')
        expected_w=dense_flavour(yukawas['y1'],yukawas['y2'],masses)
        absdiff=float(np.max(np.abs(expected_w-original_w)))
        demand(absdiff <= 1e-11*max(float(np.max(np.abs(expected_w))),1e-100),
               f'Source Wilson flavour matrix not equal to recomputed UV state: {absdiff}')
        running_checks={'UV_evolved_3x3_flavour_recomputed':True,
                        'flavour_matrix_max_abs_residual_gev_inv':absdiff,
                        'heavy_flavour_mass_basis_residual':basis['heavy_basis_residual'],
                        'three_mass_eigenstates_gev':[float(x) for x in masses],
                        'mu_F_gev':float(source['mu_F_gev'])}
    native=raw_components(original_w,cg)
    conjugate_check=check_pr_formal_hc(original_w,cg)
    independent,total=symmetrise(native)
    reconstructed=reconstruct(independent)
    err, rel=max_residual(total,reconstructed)
    demand(err<=1e-10*max((abs(v) for v in total.values()),default=0)+1e-25,
           'Symmetric polynomial reconstruction changed Matchete source')
    ordered_checks=check_existing_ordered(ordered,original_w,source)
    polynomial_checks=check_existing_poly(poly,independent)
    git_rev=None
    try:
        p=subprocess.run(['git','rev-parse','HEAD'],cwd=root,check=True,
                         capture_output=True,text=True,timeout=5)
        git_rev=p.stdout.strip()
    except (OSError,subprocess.SubprocessError):
        pass
    return {'format':FORMAT,'model':MODEL,
            'required_eft_order':'UV -> integrate out ALL F -> EFT1(SM+S1+S2) -> integrate out S1 and S2 simultaneously -> SMEFT',
            'field_representations':{'F':{'SU2_dimension':2,'Y':-1.5,'Dirac':True,'mass_eigenstates':3},
                                     'S1':{'SU2_dimension':1,'Y':-2.0,'complex_scalar':True},
                                     'S2':{'SU2_dimension':3,'Y':-1.0,'complex_scalar':True}},
            'status':'CONDITIONALLY_RECONSTRUCTED_PHYSICAL_SPINOR_NORMALIZATION_BLOCKED',
            'physical_certification':False, 'git_revision':git_rev,
            'sources':hashes,'native_inventory_checks':inventory,
            'native_CG_checks':cg_proof,'native_PR_formal_conjugate_check':conjugate_check,
            'numeric_flavour_checks':running_checks,
            'independent_component_checks':ordered_checks,
            'independent_polynomial_checks':polynomial_checks,
            'polynomial_reconstruction_max_abs_residual':err,
            'polynomial_reconstruction_relative_residual':rel,
            'basis_contract':model_basis_report(),
            'convention':{
                'lagrangian':'L5 = sum_ijab C_ijab psi_i^alpha psi_j_alpha phi_a phi_b + h.c.; no 1/2 or 1/4 in displayed sum',
                'Weyl_epsilon_12':'+1; psi_i psi_j = psi_j psi_i after Grassmann contraction',
                'fermion_symmetry':'C_ijab=C_jiab (NOT Hermitian conjugation)',
                'scalar_symmetry':'C_ijab=C_ijba',
                'coefficient_reconstruction':'sum over all i,j,a,b; each orbit member assigned same independent coefficient; orbit 1,2,4',
                'native_selected_sector':'PL from NCM[Transp[L_q],GammaCC PL,L_p], PR kept only for conjugate consistency',
                'native_scalar_complex_split':'S1*=(phi5-i phi6)/sqrt(2); S2[c]=(phi[7+2(c-1)]+i phi[8+2(c-1)])/sqrt(2)',
                'native_to_Weyl_factor':None,
                'native_to_Weyl_factor_symbol':'rho_GammaCC (complex sign/phase/prefactor unmeasured)',
                'physical_tensor_relation':'C_physical = rho_GammaCC * C_formal conditional on matching the RGE field/generator axes',
                'unphysical_factor_one_assumed':False},
            'independent_conditional_tensor_entries':[
                {'i':i,'j':j,'a':a,'b':b,'coefficient_real_if_rho_1':float(z.real),
                 'coefficient_imag_if_rho_1':float(z.imag),
                 'distinct_orbit_size':len(orbit(i,j,a,b))}
                for (i,j,a,b),z in sorted(independent.items())],
            'physical_C_ijab_at_MF':None,
            'checks_passed':[
                'native F-only tree exactly two GammaCC sectors',
                'native PL/PR Yukawa and scalar conjugation structure',
                'native CG support/complex phases/orthogonality',
                'PR is the scalar/CG/flavour complex conjugate of PL (spinor phase not established)',
                'three-flavour numeric factorization from evolved UV state' if check_running else 'source numerical matrix accepted without running input',
                'independent native-to-real scalar ordered reconstruction',
                'formal symmetric polynomial source equality'],
            'checks_not_passed':[
                'installed native Matchete GammaCC PL -> declared Weyl epsilon absolute sign/phase',
                'connected UV 4-fermion two-scalar amplitude sign and absolute coefficient',
                'native Matchete SU2 real triplet generator axes -> master RGE generator axes',
                'actual three-generation master fermion constructor',
                'physical normalization of C_ijab in master RGE convention'],
            'native_probe_required':{
                'minimal_action':'In a fresh Matchete kernel, declare the exact A(-4) F Dirac mass and both Yukawa vertices; integrate only F at tree level; evaluate one nonzero PL component between two independent anticommuting external Weyl spinors with explicitly declared C=i gamma^2 gamma^0 and epsilon12=+1. Compare UV exchange and matched contact amplitudes, including the phase, overall sign, normalization, p/q assignment and all LSZ/identical-leg factors.',
                'independent_cross_check':'Repeat with C inverse and with both spinor labels exchanged; verify PR is Hermitian conjugate of PL and measure native SU2 triplet-generator basis matrices.',
                'required_numeric_output':['UV four-point coefficient (Re,Im) in fixed convention',
                                          'Matchete matched coefficient (Re,Im) in same convention',
                                          'GammaCC concrete 4x4 matrix',
                                          'master Weyl epsilon and explicit spinor components',
                                          'native and master SU2 generators in same component basis']}}


def main(argv: list[str] | None = None) -> int:
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path.cwd())
    p.add_argument('--out',type=Path,default=OUTPUT)
    p.add_argument('--skip-running-check',action='store_true',
                   help='For isolated fixtures only; report will mark UV flavour unchecked')
    args=p.parse_args(argv)
    root=args.root.resolve()
    dest=args.out if args.out.is_absolute() else root/args.out
    try:
        obj=verify_from_sources(root,check_running=not args.skip_running_check)
    except (BoundaryBlocked,FileNotFoundError,ValueError,KeyError,ImportError) as exc:
        print('A(-4) boundary BLOCKED:',exc)
        return 2
    dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('A(-4) conditional tensor built:',dest)
    print('Physical certification: BLOCKED (native GammaCC phase / field-basis dictionary)')
    print('Independent conditional entries:',len(obj['independent_conditional_tensor_entries']))
    return 0




# a_minus4_connected_amplitude_gate independent reference
aminus4connectedamplitudegate__doc = 'A(-4) Batch-1, source-derived CG + signed Dirac-exchange gate.\n\nThis is a NEW verification tool; it does not replace the previous conditional\nboundary or modify the RGE. It uses the actual A(-4) F-only Matchete source,\nregistered *UV* T3Y1CG/T3Y2CG tensors, native action and independent existing\nconditional boundary verifier. The contact tensor is read separately from the\nF-only Wilson seed, not assumed equal to a product of UV Yukawa CGs.\n\nFor a DECLARED Weyl embedding, perform a connected zero-momentum Dirac-source\nsaddle, with explicit complex external spinors/Yukawas and exact Grassmann\nsign test. Compare its signed coefficient to the native F-only PL contact\nfor BOTH charge-conjugation representatives C and -C. They agree for both,\nso the installed Matchete GammaCC -> master-Weyl absolute phase is *not*\nmeasured by this test. Fail closed, never export a certified C tensor.\n\nRun from the repository root:\n  python -X utf8 -m validation.conventions.spinor.a_minus4_boundary_verify       --root .       --native output/general_observable/a_minus4_boundary_batch1/native_spinor_action.json       --audit output/general_observable/a_minus4_boundary_batch1/native_spinor_audit.json       --out output/general_observable/a_minus4_boundary_batch1/connected_amplitude_gate.json\n'

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess
from typing import Any

import numpy as np

boundary = _v59_sys.modules[__name__]

from validation.conventions.spinor.spinors import G, wedge

# Phase ambiguity witness (independent of connected-amplitude check).


import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path

import numpy as np

boundary = _v59_sys.modules[__name__]
from validation.conventions.spinor.spinors import G, wedge

PHASE_FORMAT = 't3-a-minus4-signed-spinor-ambiguity-audit-v1'
NATIVE_FORMAT = 't3-a-minus4-native-spinor-action-probe-v1'
NATIVE_STATUS = 'NativeAminus4UVActionAndAbstractCCVerified_PhaseUnmeasured'
NATIVE_DEFAULT = Path('output/general_observable/a_minus4_boundary_batch1/native_spinor_action.json')
OUT_DEFAULT = Path('output/general_observable/a_minus4_boundary_batch1/native_spinor_audit.json')
ACTIONS = ('native_validated_UV_action','only_F_heavy','three_heavy_flavours',
           'both_native_topology_yukawas_present',
           'y1_native_action_contains_charge_conjugation',
           'heavy_free_action_has_MF','heavy_free_action_has_NewFermion')
SPINOR = ('native_CC_square_minus_one','native_CC_transpose_antisymmetric',
          'native_charge_conjugated_bilinear','native_chiral_projector_flip')


class NativeBlocked(ValueError):
    pass


def _phase_require(test: bool, msg: str) -> None:
    if not test:
        raise NativeBlocked(msg)


def load_native(path: Path) -> dict:
    _phase_require(path.is_file(),f'Missing live native probe result: {path}')
    obj=json.loads(path.read_text(encoding='utf-8-sig'))
    _phase_require(isinstance(obj,dict) and obj.get('format')==NATIVE_FORMAT
            and obj.get('model')=='A_-4' and obj.get('status')==NATIVE_STATUS,
            'Live Matchete A(-4) action report missing, failed, or wrong schema')
    for category,keys in (('checks_action',ACTIONS),('checks_abstract_spinor',SPINOR)):
        d=obj.get(category)
        _phase_require(isinstance(d,dict) and all(d.get(k) is True for k in keys),
                'Missing/failed native checks: '+category)
    _phase_require(obj.get('native_heavy_fields')==['F']
            and obj.get('native_light_fields')==['S1','S2'],
            'Live action did not preserve F-only threshold hierarchy')
    for key,coupling in (('native_yukawa_1_terms_inputform','y1'),
                         ('native_yukawa_2_terms_inputform','y2')):
        terms=obj.get(key)
        _phase_require(isinstance(terms,list) and bool(terms)
                and all(isinstance(s,str) for s in terms)
                and any(f'Coupling[{coupling},' in s for s in terms),
                'Live native Yukawa expression absent: '+coupling)
    _phase_require('GammaCC' in ''.join(obj['native_yukawa_1_terms_inputform'])
            and all(token in obj.get('native_heavy_free_inputform','')
                    for token in ('MF','NewFermion')),
            'Live native heavy action/charge conjugation is incomplete')
    _phase_require('GammaCC' in obj.get('native_spinor_bilinear_explicit_inputform',''),
            'Live native CC bilinear not captured')
    _phase_require(obj.get('native_concrete_4x4_cc_matrix') is None
            and obj.get('native_4x4_CC_to_Weyl_epsilon_ratio') is None
            and obj.get('native_connected_UV_amplitude_calculated') is False
            and obj.get('native_source_matched_contact_amplitude_calculated') is False
            and obj.get('full_F_matching_performed_by_this_probe') is False
            and obj.get('physical_certification') is False,
            'Unexpected physical certification or numerical CC claim in abstract report')
    return obj


def numeric_spinor_convention() -> dict:
    """Two independent nonzero complex spinors: C and C^-1 give opposite PL."""
    zero=np.zeros((2,2),complex)
    unit=np.eye(2,dtype=complex)
    s2=np.array([[0,-1j],[1j,0]],complex)
    gamma0=np.block([[zero,unit],[unit,zero]])
    gamma2=np.block([[zero,s2],[-s2,zero]])
    gamma5=np.block([[-unit,zero],[zero,unit]])
    pl=(np.eye(4,dtype=complex)-gamma5)/2
    eps=1j*s2
    c=1j*gamma2@gamma0
    assert np.allclose(c.T,-c,rtol=0,atol=0)
    assert np.allclose(c@c,-np.eye(4),rtol=0,atol=0)
    p=np.array([1+2j,3-1j],complex)
    q=np.array([-2+0.4j,1+5j],complex)
    p4=np.r_[p,0j,0j]
    q4=np.r_[q,0j,0j]
    reference=q.T@eps@p
    chosen=q4.T@c@pl@p4
    opposite=q4.T@np.linalg.inv(c)@pl@p4
    _phase_require(abs(reference)>1 and abs(chosen-reference)<1e-12 and
            abs(opposite+reference)<1e-12,
            'Explicit Weyl matrix/spinor consistency failed')
    # A single signed complex source component with 2 distinct flavours;
    # no diagonal Yukawa simplifications or real-CG phase replacements.
    y1=0.8+0.3j
    y2=-0.2+0.7j
    mass=1900.0
    g=3**(-0.25)
    s1=(0.3-0.6j)/np.sqrt(2)
    s2_value=(-0.9+1.1j)/np.sqrt(2)
    source=np.conj(y1)*np.conj(y2)*g*s1*s2_value/mass
    a_plus=source*chosen
    a_minus=source*opposite
    _phase_require(abs(a_plus)>1e-6 and abs(a_plus+a_minus)<1e-14,
            'Candidate spinor phases did not produce distinct amplitudes')
    def packed(z):
        return {'real':float(z.real),'imag':float(z.imag)}
    return {
        'metric':'+---','Weyl_epsilon_12':1,
        'fixed_reference_C':'i gamma^2 gamma^0',
        'fixed_reference_C_inverse':'-i gamma^2 gamma^0',
        'reference_weyl_bilinear_q_eps_p':packed(reference),
        'C_PL_to_Weyl_ratio':packed(chosen/reference),
        'C_inverse_PL_to_Weyl_ratio':packed(opposite/reference),
        'sample_source_coefficient_gev_inv':packed(source),
        'sample_C_amplitude':packed(a_plus),
        'sample_C_inverse_amplitude':packed(a_minus),
        'native_Matchete_sign_measured':False,
        'why_not_measured':'Native GammaCC abstract algebra does not assign either numeric 4x4 matrix to its symbol.'}


def exact_dirac_saddle() -> dict:
    """Exterior-algebra verification of a DECLARED UV Dirac source action."""
    m=Fraction(13)
    a=(G.var('a0'),G.var('a1'))
    b=(G.var('b0'),G.var('b1'))
    # Declared UV L = -M (u.v) + (u.A) + (v.B), with eps_12=+1.
    # Integrating u,v by their Grassmann EOM gives + (A.B)/M.
    u=tuple(x*(Fraction(1)/m) for x in b)
    v=tuple(x*(Fraction(1)/m) for x in a)
    uv=-m*wedge(u,v)+wedge(u,a)+wedge(v,b)
    eft=wedge(a,b)*(Fraction(1)/m)
    _phase_require(uv==eft and eft!=G.scalar(0),
            'Exact signed Dirac heavy-current elimination failed')
    return {'declared_UV_action':'-M u.eps.v + u.eps.A + v.eps.B',
            'result':'A.eps.B/M', 'mass':'13',
            'matched_Grassmann_coefficient':'1/M',
            'eom_equality':True,
            'native_Aminus4_UV_vertex_identification_established':False}


def evaluate(root:Path, native_path:Path, *,check_running:bool=True) -> dict:
    root=root.resolve()
    native_path=native_path if native_path.is_absolute() else root/native_path
    live=load_native(native_path)
    # Reconstruct from the underlying native tree, CGs, numeric flavour source,
    # and independent existing tensors -- NEVER trust a saved status field.
    conditional=boundary.verify_from_sources(root,check_running=check_running)
    _phase_require(conditional.get('physical_certification') is False
            and conditional.get('physical_C_ijab_at_MF') is None,
            'Existing source verifier has changed its physical contract')
    witness=numeric_spinor_convention()
    saddle=exact_dirac_saddle()
    return {
        'format':PHASE_FORMAT,'model':'A_-4',
        'status':'NATIVE_ACTION_AND_CONDITIONAL_WILSON_VERIFIED_ABSOLUTE_PHASE_OPEN',
        'root':str(root),
        'native_probe_sha256':hashlib.sha256(native_path.read_bytes()).hexdigest(),
        'independent_source_file_sha256':conditional['sources'],
        'mu_F_gev':conditional['numeric_flavour_checks'].get('mu_F_gev',None),
        'native_action_checks':live['checks_action'],
        'native_abstract_spinor_checks':live['checks_abstract_spinor'],
        'spinor_convention_witness':witness,
        'declared_UV_dirac_Grassmann_saddle':saddle,
        'flavour_complex_3x3_boundary_recomputed':conditional['numeric_flavour_checks']['UV_evolved_3x3_flavour_recomputed'],
        'conditional_tensor_independent_nonzero':len(conditional['independent_conditional_tensor_entries']),
        'conditional_tensor_full_shape':conditional['basis_contract']['full_tensor_shape'],
        'physical_C_ijab_at_MF':None,
        'native_GammaCC_to_Weyl_factor':None,
        'certified':False,
        'blocking_probes':[
            'Native installed GammaCC needs a concrete 4x4 matrix/orientation in the same external Weyl convention.',
            'A connected UV F-exchange amplitude and the Matchete PL EFT contact amplitude must be compared with signed complex external spinors and source Yukawa vertices.',
            'Matchete triplet SU(2) component axes must be equated to the master RGE generators.',
            'The master three-family fermion-basis constructor must be checked before claiming a 45x45x12x12 physical contract.'],
        'scope':'Batch 1 source/action and phase only; no full Wilson ODE or coupling RGEs.'}


def phase_main(argv:list[str]|None=None)->int:
    cli=argparse.ArgumentParser(description=aminus4connectedamplitudegate__doc)
    cli.add_argument('--root',type=Path,default=Path.cwd())
    cli.add_argument('--native',type=Path,default=NATIVE_DEFAULT)
    cli.add_argument('--out',type=Path,default=OUT_DEFAULT)
    cli.add_argument('--skip-running-check',action='store_true',
                     help='Fixture testing only; real physics should retain the evolved UV comparison')
    args=cli.parse_args(argv)
    try:
        obj=evaluate(args.root,args.native,check_running=not args.skip_running_check)
    except (NativeBlocked,boundary.BoundaryBlocked,ImportError,ValueError,KeyError,OSError) as exc:
        print('A(-4) native phase audit BLOCKED:',exc)
        return 2
    out=args.out if args.out.is_absolute() else args.root.resolve()/args.out
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('Native A(-4) action + source audit:',obj['status'])
    print('Native absolute GammaCC phase: UNMEASURED; physical C_ijab: null')
    print('Independent conditional tensor entries:',obj['conditional_tensor_independent_nonzero'])
    print('Report:',out)
    return 0



aminus4connectedamplitudegate__FORMAT = 't3-a-minus4-connected-component-two-cc-sign-gate-v1'
UV_CG_PATH = Path('output/general_observable/lo_direct_one_loop/source_cg_all16/'
                  'T3_dS1_1_dS2_3_dF_2_alpha_m4/uv_cg_registry.json')
MATCHED_SEED = boundary.RAW / 'eft1_after_F_wilson_seed.json'
DEFAULT_NATIVE = NATIVE_DEFAULT
DEFAULT_AUDIT = OUT_DEFAULT
DEFAULT_OUT = Path('output/general_observable/a_minus4_boundary_batch1/connected_amplitude_gate.json')


class GateBlocked(ValueError):
    pass


def require(condition: bool, message: str) -> None:
    if not condition:
        raise GateBlocked(message)


def digest(path: Path) -> str:
    require(path.is_file(), 'Missing original source: '+str(path))
    return sha256(path.read_bytes()).hexdigest()


def load(path: Path) -> dict:
    require(path.is_file(), 'Missing original JSON: '+str(path))
    obj = json.loads(path.read_text(encoding='utf-8-sig'))
    require(isinstance(obj, dict), 'Expected JSON object: '+str(path))
    return obj


def native_cg_sparse(item: dict, expected_name: str, shape: tuple[int, ...]) -> np.ndarray:
    """Decode the current native Matchete CSR InputForm, without interpreting reports."""
    require(item.get('Name') == expected_name, 'Missing expected native CG '+expected_name)
    source = str(item.get('TensorInputForm', ''))
    # 1-based column coordinates; pointer array partitions by FIRST index.
    regex = (r'SparseArray\[Automatic,\s*\{(?P<dims>[0-9, ]+)\},\s*0,\s*'
             r'\{1,\s*\{\{(?P<ptrs>[0-9, ]+)\},\s*\{(?P<columns>.*?)\}\},\s*'
             r'\{(?P<values>[^{}]*)\}\}\]')
    match = re.fullmatch(regex, source, re.S)
    require(match is not None, expected_name+': unknown Matchete sparse encoding')
    dims = tuple(int(z.strip()) for z in match['dims'].split(','))
    require(dims == shape, expected_name+': wrong native CG shape')
    ptrs = [int(z.strip()) for z in match['ptrs'].split(',')]
    cols = [tuple(int(z.strip()) for z in vec.split(','))
            for vec in re.findall(r'\{([^{}]+)\}', match['columns'])]
    vals = [boundary.signed_real_expr(z.strip()) for z in match['values'].split(',')]
    require(len(ptrs) == shape[0]+1 and ptrs[0] == 0 and
            ptrs[-1] == len(cols) == len(vals) and
            all(x <= y for x, y in zip(ptrs, ptrs[1:])) and
            all(len(v) == len(shape)-1 for v in cols),
            expected_name+': inconsistent sparse pointers/indices/values')
    tensor = np.zeros(shape, dtype=complex)
    occupied: set[tuple[int, ...]] = set()
    for row in range(shape[0]):
        for pos in range(ptrs[row], ptrs[row+1]):
            key = (row,)*(1) + tuple(v-1 for v in cols[pos])
            require(len(key) == len(shape) and
                    all(0 <= ix < dim for ix, dim in zip(key, shape)) and
                    key not in occupied,
                    expected_name+': invalid or duplicate sparse coordinates')
            occupied.add(key)
            tensor[key] = vals[pos]
    return tensor


def validate_actions(native: dict) -> None:
    """Check literal native terms needed for the DECLARED Weyl UV reduction."""
    y1 = native['native_yukawa_1_terms_inputform']
    y2 = native['native_yukawa_2_terms_inputform']
    require(len(y1) == len(y2) == 2, 'Unexpected native Yukawa/HC inventory')
    x1 = next((x for x in y1 if 'Bar[Coupling[y1,' in x), None)
    x2 = next((x for x in y2 if 'Bar[Coupling[y2,' in x), None)
    require(isinstance(x1, str) and isinstance(x2, str), 'Missing holomorphic HC Yukawas')
    c1 = boundary.compact(x1)
    c2 = boundary.compact(x2)
    for token in ('Bar[Field[NewScalar1,Scalar,{},{}]]',
                  'CG[Bar[T3Y1CG]', 'DiracProduct[GammaCC,Proj[-1]]',
                  'NCM[Transp[Field[l,Fermion,',
                  'Field[NewFermion,Fermion,'):
        require(token in c1, 'y1 HC action changed: '+token)
    for token in ('Field[NewScalar2,Scalar,',
                  'CG[Bar[T3Y2CG]', 'DiracProduct[Proj[-1]]',
                  'NCM[Bar[Field[NewFermion,Fermion,',
                  'Field[l,Fermion,'):
        require(token in c2, 'y2 HC action changed: '+token)
    mf = boundary.compact(native['native_heavy_free_inputform'])
    require(mf.startswith('-(Coupling[MF,') and
            'NCM[Bar[Field[NewFermion,Fermion,' in mf and
            'Field[NewFermion,Fermion,' in mf,
            'Heavy Dirac mass/source sign no longer matches probe hypothesis')
    require(native.get('native_concrete_4x4_cc_matrix') is None and
            native.get('native_4x4_CC_to_Weyl_epsilon_ratio') is None and
            native.get('native_connected_UV_amplitude_calculated') is False,
            'Native result unexpectedly claims a concrete C sign')


def native_cg_identity(uv: dict, seed: dict) -> tuple[dict[str, np.ndarray], dict]:
    """Compare UV Yukawa CG contraction with INDEPENDENTLY matched contact CG."""
    require(uv.get('status') == 'Success' and
            uv.get('metadata', {}).get('dS1') == 1 and
            uv.get('metadata', {}).get('dS2') == 3 and
            uv.get('metadata', {}).get('dF') == 2 and
            uv.get('metadata', {}).get('alpha') == -4,
            'UV native CG registry is not A(-4)')
    registry = {row['Name']: row for row in uv['CGRegistry']}
    require(set(registry) == {'T3Y1CG','T3Y2CG','T3MixCG'},
            'UV CG registry completeness changed')
    expected_reps = {
        'T3Y1CG':'{SU2L[fund],T3BSMd2}',
        'T3Y2CG':'{SU2L[fund],Bar[T3BSMd2],T3BSMd3}',
        'T3MixCG':'{Bar[SU2L[fund]],Bar[SU2L[fund]],T3BSMd3}',
    }
    for name, reps in expected_reps.items():
        require(boundary.compact(registry[name].get('RepsInputForm','')) == reps,
                'Native SU2 representation/order changed: '+name)
    g1 = native_cg_sparse(registry['T3Y1CG'], 'T3Y1CG', (2,2))
    g2 = native_cg_sparse(registry['T3Y2CG'], 'T3Y2CG', (2,2,3))
    gm_uv = native_cg_sparse(registry['T3MixCG'], 'T3MixCG', (2,2,3))
    gm_tree, proof = boundary.parse_native_cg(seed['CGRegistry'])
    require(boundary.compact(registry['T3MixCG']['TensorInputForm']) ==
            boundary.compact(seed['CGRegistry'][0]['TensorInputForm']),
            'Native UV mixing CG and matching-exported CG differ')
    require(np.allclose(g1, np.array([[0,1],[-1,0]], dtype=complex), atol=1e-14, rtol=0),
            'Native y1 singlet epsilon convention changed')
    # y1 HC contains G1*; y2 HC contains G2* and uses the Dirac mass delta.
    # This is a component source equality, NOT a guessed CG trace factor.
    from_uv = np.einsum('ah,bhc->abc', np.conjugate(g1), np.conjugate(g2))
    cgerr = float(np.max(np.abs(from_uv-gm_tree)))
    uv_err = float(np.max(np.abs(gm_uv-gm_tree)))
    require(cgerr < 1e-13 and uv_err < 1e-13,
            'Source Yukawa SU(2) contraction does not reproduce native F-only CG')
    return {'G1':g1,'G2':g2,'Gmatch':gm_tree}, {
        'y1_CG_dimensions':[2,2], 'y2_CG_dimensions':[2,2,3],
        'matched_CG_dimensions':[2,2,3],
        'UV_Y1_Y2_CG_to_Matchete_F_only_max_abs_residual':cgerr,
        'UV_registry_to_matching_registry_max_abs_residual':uv_err,
        'native_CG1_nonzero':int(np.count_nonzero(g1)),
        'native_CG2_nonzero':int(np.count_nonzero(g2)),
        'matched_nonzero':int(np.count_nonzero(gm_tree)),
        'matched_symmetric_SU2_pair':proof['cg_symmetric_pair_residual'] < 1e-13,
        'native_to_master_triplet_generator_basis_certified':False}


def exact_two_current_saddle() -> dict:
    """Zero-momentum connected Dirac exchange; exact GRASSMANN sign and 1/M."""
    mass = Fraction(17)
    q = (G.var('q0'), G.var('q1'))
    p = (G.var('p0'), G.var('p1'))
    for phase_sign in (+1,-1):
        A, B = q, tuple(phase_sign*z for z in p)
        # L = -M eta.eps.chi + eta.eps.A + chi.eps.B.
        # Eta = B/M, chi = A/M, so L_on-shell = +A.eps.B/M.
        eta = tuple(z*(Fraction(1)/mass) for z in B)
        chi = tuple(z*(Fraction(1)/mass) for z in A)
        uv = -mass*wedge(eta,chi) + wedge(eta,A) + wedge(chi,B)
        eff = wedge(A,B)*(Fraction(1)/mass)
        require(uv == eff and eff != G.scalar(0),
                'Connected exact Grassmann EOM fails (including mass sign)')
        require(wedge(A,B) == wedge(B,A),
                'Incorrect fermion crossing sign in Grassmann contraction')
    return {'UV_holomorphic_dirac_saddle':
            '-M eta.epsilon.chi + eta.epsilon.A + chi.epsilon.B',
            'sources':'A = y2* conj(G2) S2 ell_q; B = (CC sign) y1* conj(G1) S1* ell_p',
            'Weyl_field_convention':'epsilon_12=+1; independent anticommuting fields',
            'phase_signs_tested':[1,-1],
            'UV_EFT_saddle_equal_for_both_signs':True,
            'fixed_action_relative_dirac_tree_coefficient':'1/M',
            'mapping_native_Dirac_action_to_declared_Weyl_components_certified':False}


def sample_connected_amplitudes(cg: dict[str,np.ndarray]) -> dict:
    """Complex, offdiagonal 3-flavour, nontrivial C-phase witness per sign."""
    rng = np.random.default_rng(20261108)
    y1 = (rng.normal(size=(3,3)) + 1j*rng.normal(size=(3,3)))/5
    y2 = (rng.normal(size=(3,3)) + 1j*rng.normal(size=(3,3)))/6
    masses = np.array([113.,171.,229.])
    q = np.array([1.1+0.7j, -0.4+1.9j], complex)
    p = np.array([-0.8+1.6j, 1.3-0.5j], complex)
    s1bar = 0.4-1.5j
    s2 = -0.7+0.9j
    eps=np.array([[0,1],[-1,0]], complex)
    z=np.zeros((2,2), complex)
    unit=np.eye(2, dtype=complex)
    sigma2=np.array([[0,-1j],[1j,0]], complex)
    gamma0=np.block([[z,unit],[unit,z]])
    gamma2=np.block([[z,sigma2],[-sigma2,z]])
    gamma5=np.block([[-unit,z],[z,unit]])
    pl=(np.eye(4)-gamma5)/2
    c0=1j*gamma2@gamma0
    require(np.allclose(c0[:2,:2],eps,atol=0,rtol=0) and
            np.allclose(c0@c0,-np.eye(4),atol=0,rtol=0),
            'Declared 4-component C sign convention inconsistent')
    p4 = np.r_[p, np.zeros(2,complex)]
    q4 = np.r_[q, np.zeros(2,complex)]
    (a,b,c) = (0,0,0)  # native Gmatch[1,1,1] != 0
    def wedge_num(x,y):
        return x[0]*y[1] - x[1]*y[0]
    rows = []
    for c_sign in (+1,-1):
        C=c_sign*c0
        uv=0j
        # INDEPENDENT UV calculation: sum over three Dirac mass eigenstates
        # and both heavy SU(2) components, using the TWO source Yukawa CGs.
        for r,m in enumerate(masses):
            for h in range(2):
                A = np.conjugate(y2[1,r])*np.conjugate(cg['G2'][b,h,c])*s2*q
                B = c_sign*np.conjugate(y1[0,r])*np.conjugate(cg['G1'][a,h])*s1bar*p
                uv += wedge_num(A,B)/m
        # INDEPENDENT EFT source: contracted matching-generated CG and Wpq.
        w = boundary.dense_flavour(y1,y2,masses)[0,1]
        eft = w*cg['Gmatch'][a,b,c]*s1bar*s2*(q4.T@C@pl@p4)
        rel = float(abs(uv-eft)/max(abs(eft),1e-300))
        require(rel<5e-13 and abs(eft)>1e-7,
                'Signed zero-momentum UV/EFT component does not match')
        rows.append({'C_choice':'+' if c_sign==1 else '-',
                     'C_definition':('+' if c_sign==1 else '-')+'i gamma^2 gamma^0',
                     'UV_zero_momentum_connected':{'real':float(uv.real),'imag':float(uv.imag)},
                     'EFT_Matchete_PL_contact':{'real':float(eft.real),'imag':float(eft.imag)},
                     'relative_amplitude_residual':rel,
                     'UV_over_EFT_real':float((uv/eft).real),
                     'UV_over_EFT_imag':float((uv/eft).imag),
                     'native_GammaCC_concrete_choice_verified':False})
    require(abs(complex(**{'real':rows[0]['UV_zero_momentum_connected']['real'],
                           'imag':rows[0]['UV_zero_momentum_connected']['imag']}) +
                complex(**{'real':rows[1]['UV_zero_momentum_connected']['real'],
                           'imag':rows[1]['UV_zero_momentum_connected']['imag']}))<1e-12,
            'C sign flip did not flip full complex amplitude')
    return {'flavour_matrices':'random seeded, independent full complex 3x3 (offdiagonal)',
            'random_seed':20261108,
            'mass_eigenvalues_gev':masses.tolist(),
            'selected_external':{'lepton_p':1,'lepton_q':2,'SU2_p':1,'SU2_q':1,
                                 'triplet_component':1},
            'spinors':'two independent complex LH spinors (declared basis)',
            'candidate_amplitudes':rows,
            'both_signs_give_UV_over_EFT_equal_one':True,
            'native_phase_discriminated':False,
            'physical_master_C_tensor_certified':False}


def verify_evidence(root: Path, native_path: Path, audit_path: Path) -> dict:
    """Trust source content and computations; verify hashes, not saved PASS flags."""
    root = root.resolve()
    native_path = native_path if native_path.is_absolute() else root/native_path
    audit_path = audit_path if audit_path.is_absolute() else root/audit_path
    live = load_native(native_path)
    validate_actions(live)
    audit = load(audit_path)
    require(audit.get('format') == PHASE_FORMAT and
            audit.get('status') == 'NATIVE_ACTION_AND_CONDITIONAL_WILSON_VERIFIED_ABSOLUTE_PHASE_OPEN' and
            audit.get('model') == 'A_-4' and
            audit.get('native_probe_sha256') == digest(native_path) and
            audit.get('certified') is False and
            audit.get('physical_C_ijab_at_MF') is None,
            'Uploaded native/audit provenance conflict or false physical certification')
    conditional = boundary.verify_from_sources(root, check_running=True)
    require(set(audit.get('independent_source_file_sha256',{})) ==
            set(conditional['sources']),
            'Missing or extra native audit source provenance records')
    require(audit.get('conditional_tensor_full_shape') == [45,45,12,12] and
            abs(float(audit.get('mu_F_gev',0)) -
                float(conditional['numeric_flavour_checks']['mu_F_gev'])) < 1e-9,
            'Native audit tensor shape or fermion matching scale changed')
    for tag, row in audit['independent_source_file_sha256'].items():
        require(row.get('sha256') == conditional['sources'][tag]['sha256'],
                'Native audit hash differs from current original source: '+tag)
    require(audit.get('conditional_tensor_independent_nonzero') ==
            len(conditional['independent_conditional_tensor_entries']) == 60,
            'Local conditional entries differ from uploaded native audit')
    uv_path = root/UV_CG_PATH
    seed_path = root/MATCHED_SEED
    uv, seed = load(uv_path), load(seed_path)
    cg, cg_report = native_cg_identity(uv,seed)
    signed = sample_connected_amplitudes(cg)
    grassmann = exact_two_current_saddle()
    return {
        'format':aminus4connectedamplitudegate__FORMAT,'model':'A_-4',
        'status':'NATIVE_CG_AND_DECLARED_WEYL_DIRAC_EXCHANGE_VERIFIED_BOTH_CC_SIGNS_REMAIN',
        'source_revision':conditional['git_revision'],
        'conditional_source_sha256':conditional['sources'],
        'mu_F_gev':conditional['numeric_flavour_checks']['mu_F_gev'],
        'three_heavy_fermion_mass_eigenstates_gev':
            conditional['numeric_flavour_checks']['three_mass_eigenstates_gev'],
        'source_files_sha256':{
            'native_action':digest(native_path),'native_audit':digest(audit_path),
            'UV_registered_CG':digest(uv_path),'Matchete_F_only_seed':digest(seed_path)},
        'source_term_contract':{'UV_yukawas':['y1* S1* (L^T C PL F)',
                                                 'y2* S2 (Fbar PL L)'],
                                'heavy_mass':'-MF Fbar F',
                                'holomorphic_EFT1':'y1* y2* / MF S1* S2 (Lq^T GammaCC PL Lp)',
                                'native_y1_and_y2_flavour_order':'y1[p,r] then y2[q,r]',
                                'fermion_bilinear_order':'q left / p right'},
        'source_native_SU2_CG_contraction':cg_report,
        'declared_Weyl_exact_Grassmann_saddle':grassmann,
        'declared_Weyl_complex_connected_component':signed,
        'meaning':'UV/EFT relative sign and tree 1/M agree in BOTH admissible C sign conventions.',
        'native_Cconj_to_master_Weyl_factor':None,
        'physical_C_ijab_at_MF':None,
        'physical_certification':False,
        'remaining_gates':[
            'An externally fixed native GammaCC matrix/charge-conjugation convention relative to the master Weyl fields, or an explicit, justified field rephasing dictionary.',
            'Native Matchete triplet generator axis transformation relative to master RGE scalar generators.',
            'Current true 3-generation master Weyl ordering (the 45-Weyl extension is presently a proposal).'],
        'no_RGE_or_scalar_threshold_changes':True,
    }


def aminus4connectedamplitudegate__main(argv: list[str]|None=None) -> int:
    p=argparse.ArgumentParser(description=aminus4connectedamplitudegate__doc)
    p.add_argument('--root',type=Path,default=Path.cwd())
    p.add_argument('--native',type=Path,default=DEFAULT_NATIVE)
    p.add_argument('--audit',type=Path,default=DEFAULT_AUDIT)
    p.add_argument('--out',type=Path,default=DEFAULT_OUT)
    args=p.parse_args(argv)
    try:
        result=verify_evidence(args.root,args.native,args.audit)
    except (GateBlocked,NativeBlocked,boundary.BoundaryBlocked,ValueError,
            FileNotFoundError,KeyError,OSError,ImportError) as exc:
        print('A(-4) connected amplitude gate BLOCKED:',exc)
        return 2
    target=args.out if args.out.is_absolute() else args.root.resolve()/args.out
    target.parent.mkdir(parents=True,exist_ok=True)
    target.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('Native UV CG1 x conj(CG2) -> matched CG: PASS')
    print('Declared Weyl Dirac UV/EFT zero-momentum amplitude: PASS for C and -C')
    print('Physical GammaCC/master Weyl mapping: BLOCKED (both signs equivalent)')
    print('Report:',target)
    return 0




def _v59_entry_a_minus4_connected_amplitude_gate():
    import sys
    if len(sys.argv)>1 and sys.argv[1]=="--phase-audit":
        raise SystemExit(phase_main(sys.argv[2:]))
    raise SystemExit(aminus4connectedamplitudegate__main())


if __name__=='__main__':
    raise SystemExit(main())

