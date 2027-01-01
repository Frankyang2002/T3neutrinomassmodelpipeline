"""Independent validation calculations: charge basis.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import json
from pathlib import Path
import sympy as sp
import itertools
from fractions import Fraction
from typing import Any
from RGE.running.intermediate.MatcheteParsing import load_cg_registry

# AnalyseMatcheteGenerators reference
DEFAULT_INPUT = Path('Reports/output/full/multiplicity/matchete_generator_probe.json')
DEFAULT_OUTPUT = Path('Reports/output/full/multiplicity/matchete_generator_analysis.json')


def _matrix(rows):
    return sp.Matrix([[sp.sympify(entry, locals={'I': sp.I}) for entry in row] for row in rows])


def _string_matrix(matrix):
    return [[str(sp.simplify(value)) for value in matrix.row(i)] for i in range(matrix.rows)]


def analyse_representation(record):
    """Use the directly observed Matchete ordering (G1,G3,G2)."""
    dimension = record['dimension']
    raw = [_matrix(m) for m in record['generators_input_form']]
    if len(raw) != 3 or any(m.shape != (dimension, dimension) for m in raw):
        raise ValueError(f'Invalid generator dimensions for d={dimension}')
    t1, t2, t3 = raw[0], raw[2], raw[1]
    commutators = [
        sp.simplify(t1*t2 - t2*t1 - sp.I*t3),
        sp.simplify(t2*t3 - t3*t2 - sp.I*t1),
        sp.simplify(t3*t1 - t1*t3 - sp.I*t2),
    ]
    algebra_ok = all(c == sp.zeros(dimension) for c in commutators)
    hermitian_ok = all(sp.simplify(t-t.conjugate().T) == sp.zeros(dimension) for t in (t1,t2,t3))
    casimir = sp.simplify(t1*t1+t2*t2+t3*t3)
    j = sp.Rational(dimension-1,2)
    casimir_ok = casimir == j*(j+1)*sp.eye(dimension)
    # Eigenvectors of a Hermitian Cartan matrix form the physical weight basis.
    eigenvectors = []
    for eigenvalue, multiplicity, vectors in t3.eigenvects():
        if multiplicity != len(vectors):
            raise ValueError('Incomplete Cartan eigensystem')
        for v in vectors:
            eigenvectors.append((sp.simplify(eigenvalue), sp.simplify(v/sp.sqrt((v.conjugate().T*v)[0]))))
    eigenvectors.sort(key=lambda pair: float(sp.re(pair[0])), reverse=True)
    u = sp.Matrix.hstack(*(vector for _, vector in eigenvectors))
    diagonal = sp.simplify(u.conjugate().T*t3*u)
    unitary_ok = sp.simplify(u.conjugate().T*u-sp.eye(dimension)) == sp.zeros(dimension)
    spectrum = [str(value) for value, _ in eigenvectors]
    expected = [str(j-i) for i in range(dimension)]
    verified = algebra_ok and hermitian_ok and casimir_ok and unitary_ok and spectrum == expected
    return {
        'dimension': dimension,
        'status': 'generator_algebra_verified' if verified else 'validation_failed',
        'matchete_to_standard_order_zero_based': [0,2,1],
        'hermitian': hermitian_ok,
        'positive_su2_commutators': algebra_ok,
        'casimir': casimir_ok,
        'diagonalizer_unitary': unitary_ok,
        'cartan_spectrum_descending': spectrum,
        'T3_in_original_matchete_basis': _string_matrix(t3),
        'U_columns_are_weight_eigenvectors': _string_matrix(u),
        'Udag_T3_U': _string_matrix(diagonal),
        'U_phase_is_not_fixed_by_diagonalization': True,
        'CG_tensor_covariance_verified': False,
    }


def analyse(payload):
    entries = [analyse_representation(rec) for rec in payload['representations']]
    return {
        'status': 'generator_algebra_verified_CG_basis_unverified' if all(e['status']=='generator_algebra_verified' for e in entries) else 'validation_failed',
        'representations': entries,
        'warning': 'The generator matrices have not been checked against Matchete CG tensor invariance. Eigenvector phases are arbitrary. Do not assign physical loop-channel weights or coupling compensation yet.',
    }


def analyse_matchete_generators_main():
    parser = argparse.ArgumentParser(description="Diagnose Matchete's SU(2) generator ordering and diagonalize Cartan matrices.\n\nRun: python -m validation.direct_uv.charge_basis AnalyseMatcheteGenerators\n\nThis does not certify that the generator basis equals the exported CG tensor basis.\n")
    parser.add_argument('--input', type=Path, default=DEFAULT_INPUT)
    parser.add_argument('--output', type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    payload = json.loads(args.input.read_text(encoding='utf-8'))
    result = analyse(payload)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    print('Status:',result['status'])
    for rec in result['representations']:
        print('dimension=',rec['dimension'],'T3 spectrum=',rec['cartan_spectrum_descending'],'algebra=',rec['status'])
    print('Output:',args.output)
    if result['status'] == 'validation_failed':
        raise SystemExit(1)

# VerifyT3CGCovariance reference
verifyt3cg_covariance_ROOT = Path(__file__).resolve().parents[2]
OUT = verifyt3cg_covariance_ROOT / 'Reports/output/full/multiplicity'
FLAGS = {
    'T3Y1CG': (True, True, False),  # Bar[L] F^c S1
    'T3Y2CG': (True, False, True),  # Bar[L] F Bar[S2]
    'T3MixCG': (False, False, False, True),  # H H S1 Bar[S2]
}

def generators(probe: dict) -> dict[int, list[sp.Matrix]]:
    out = {1: [sp.zeros(1) for _ in range(3)]}
    for rep in probe['representations']:
        d = int(rep['dimension'])
        raw = [sp.Matrix([[sp.sympify(entry) for entry in row] for row in matrix])
               for matrix in rep['generators_input_form']]
        if len(raw) != 3 or any(m.shape != (d, d) for m in raw):
            raise ValueError(f'Invalid generator matrices for dimension {d}')
        # Matchete original order: G1, G2(Cartan), G3. Positive orientation: G1,G3,G2.
        gs = [raw[i] for i in (0, 2, 1)]
        for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            if sp.simplify(gs[a]*gs[b] - gs[b]*gs[a] - sp.I*gs[c]) != sp.zeros(d):
                raise ValueError(f'SU(2) algebra failed for dimension {d}')
        out[d] = gs
    for d in (2, 3):
        if d not in out:
            raise ValueError(f'Missing SU(2) dimension {d}')
    return out

def tensor_residual(vertex: dict, flags: tuple[bool, ...], gs: dict[int, list[sp.Matrix]]) -> list[dict]:
    dimensions = vertex['dimensions']
    if len(flags) != len(dimensions):
        raise ValueError('Mismatched tensor dimensions and flags')
    values = {tuple(i-1 for i in component['indices']): sp.sympify(component['cg'])
              for component in vertex['components']}
    failures = []
    for a in range(3):
        for idx in itertools.product(*(range(d) for d in dimensions)):
            residual = sp.S.Zero
            for axis, d in enumerate(dimensions):
                T = gs[d][a]
                # For a field in the conjugate representation: Tbar = -conjugate(T).
                if flags[axis]:
                    T = -T.conjugate()
                for j in range(d):
                    other = idx[:axis] + (j,) + idx[axis+1:]
                    residual += T[j, idx[axis]] * values.get(other, sp.S.Zero)
            residual = sp.simplify(residual)
            if residual != 0:
                failures.append({'generator': a+1, 'component_1_based': [i+1 for i in idx],
                                 'residual': str(residual)})
    return failures

def audit(components: dict, probe: dict) -> dict:
    gs = generators(probe)
    cases = []
    for case in components['cases']:
        vertices = {}
        for name, tensor in case['vertices'].items():
            failures = tensor_residual(tensor, FLAGS[name], gs)
            vertices[name] = {'covariant': not failures, 'nonzero_residual_count': len(failures),
                              'residual_examples': failures[:5]}
        cases.append({'model': case['model'], 'vertices': vertices,
                      'all_covariant': all(item['covariant'] for item in vertices.values()),
                      'verified_loop_multiplicity': None,
                      'compensation_factor': None})
    return {'status': 'cg_generator_covariance_verified' if all(x['all_covariant'] for x in cases)
            else 'cg_generator_covariance_failed', 'count': len(cases), 'models': cases,
            'convention': 'For each vertex: sum_axis (T_axis)^T C=0; conjugated fields use -conjugate(T).',
            'warning': 'CG covariance does not determine the full propagator contraction or physical loop multiplicity.'}

def verifyt3cg_covariance_main() -> None:
    components = json.loads((OUT/'component_support_audit.json').read_text(encoding='utf-8'))
    probe = json.loads((OUT/'matchete_generator_probe.json').read_text(encoding='utf-8'))
    result = audit(components, probe)
    destination = OUT/'cg_covariance_audit.json'
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    print(f"Models checked: {result['count']}; covariant: {sum(x['all_covariant'] for x in result['models'])}")
    print(f'Output: {destination}')
    if result['status'] != 'cg_generator_covariance_verified':
        raise SystemExit(1)

# ResolveT3ChargeWeights reference
resolvet3_charge_weights_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = resolvet3_charge_weights_ROOT / 'Reports/output/full/multiplicity'
FLAGS = {'T3Y1CG': (True, True, False),
         'T3Y2CG': (True, False, True),
         'T3MixCG': (False, False, False, True)}
CLASSES = {(1,3,2):'A',(2,2,1):'B',(2,2,3):'C',(3,1,2):'D',(3,3,2):'E'}

def exact(value):
    return sp.sympify(value, locals={'I':sp.I})

def clean(value):
    return sp.simplify(sp.expand(value))

def matrix(data):
    return sp.Matrix([[exact(x) for x in row] for row in data])

def rotations(analysis):
    us = {1:sp.eye(1)}
    for entry in analysis['representations']:
        if entry['status'] != 'generator_algebra_verified':
            raise ValueError('Generator verification failed')
        d = entry['dimension']; u = matrix(entry['U_columns_are_weight_eigenvectors'])
        if clean(u.H*u-sp.eye(d)) != sp.zeros(d):
            raise ValueError(f'Nonunitary transformation for dimension {d}')
        us[d] = u
    if set(us) != {1,2,3}:
        raise ValueError('Required 1,2,3 representations missing')
    return us

def transformed(vertex, flags, us):
    dims = vertex['dimensions']
    assert len(dims) == len(flags)
    # field_old[i] = sum_a U[i,a] field_new[a] (U* for conjugate field).
    transforms = [us[d].conjugate() if conj else us[d] for d,conj in zip(dims,flags)]
    result = {}
    for component in vertex['components']:
        old = [x-1 for x in component['indices']]
        value = exact(component['cg'])
        for new in itertools.product(*(range(d) for d in dims)):
            coefficient = value
            for axis in range(len(dims)):
                coefficient *= transforms[axis][old[axis],new[axis]]
            if coefficient != 0:
                result[new] = result.get(new,sp.S.Zero)+coefficient
    return {idx:clean(val) for idx,val in result.items() if clean(val) != 0}

def charge_of(d,y,k):
    return clean(sp.Rational(d-1,2)-k+y)

def evaluate(case, us, expected_charges):
    model=case['model']; ds1=model['dS1'];ds2=model['dS2'];df=model['dF'];alpha=model['alpha']
    hyper={'F':sp.Rational(alpha+1,2), 'S1':sp.Rational(alpha,2),
           'S2':sp.Rational(alpha+2,2)}
    cg={name:transformed(case['vertices'][name],FLAGS[name],us) for name in FLAGS}
    # external neutral L^0 is weight +1/2 (index 0); neutral H^0 is -1/2 (index 1).
    channels=[]
    for f in range(df):
        q=charge_of(df,hyper['F'],f)
        for s1 in range(ds1):
            if charge_of(ds1,hyper['S1'],s1)!=q: continue
            for s2 in range(ds2):
                if charge_of(ds2,hyper['S2'],s2)!=q: continue
                y1=cg['T3Y1CG'].get((0,f,s1),sp.S.Zero)
                y2=cg['T3Y2CG'].get((0,f,s2),sp.S.Zero)
                mixing=cg['T3MixCG'].get((1,1,s1,s2),sp.S.Zero)
                # The quartic's Hermitian conjugate is required for scalar propagators.
                weight=clean(y1*y2*sp.conjugate(mixing))
                channels.append({'charge':str(q),'indices_weight_basis_one_based':{'F':f+1,'S1':s1+1,'S2':s2+1},
                                 'y1':str(y1),'y2':str(y2),'mixing':str(mixing),
                                 'complex_weight':str(weight),'nonzero':weight!=0})
    got={x['charge'] for x in channels}
    if got!=set(expected_charges):
        raise ValueError(f'Charge enumeration mismatch for {model}: {got} vs {expected_charges}')
    active=[ch for ch in channels if ch['nonzero']]
    weights=[exact(ch['complex_weight']) for ch in active]
    equal=bool(weights) and all(clean(w-weights[0])==0 for w in weights)
    return {'model':model,'class':CLASSES[(ds1,ds2,df)],'charge_allowed_count':len(channels),
            'nonzero_weight_count':len(active),'channels':channels,
            'total_group_coefficient':str(clean(sum(weights,sp.S.Zero))),
            'equal_nonzero_weights':equal,
            'multiplicity_if_degenerate_and_common_loop_integral':len(active) if equal else None,
            'verified_physical_loop_multiplicity':None,'compensation_factor':None}

def run(components,analysis,covariance,charges):
    if covariance.get('status')!='cg_generator_covariance_verified' or not all(x['all_covariant'] for x in covariance['models']):
        raise ValueError('CG covariance precondition not verified')
    if components['errors'] or components['cases'] is None:
        raise ValueError('Component support input invalid')
    us=rotations(analysis)
    lookup={(m['model']['dS1'],m['model']['dS2'],m['model']['dF'],m['model']['alpha']):m for m in charges['models']}
    results=[]
    for case in components['cases']:
        md=case['model'];key=tuple(md[k] for k in ('dS1','dS2','dF','alpha'))
        results.append(evaluate(case,us,lookup[key]['internal_charge_channels']))
    return {'status':'charge_resolved_group_coefficients', 'count':len(results), 'models':results,
            'contraction':'Y1 * Y2 * conjugate(T3MixCG) using same physical internal weight indices',
            'assumptions':['Scalar propagators connect fields to their Hermitian conjugates',
                           'F^c and F are paired by the same F weight index',
                           'Mass eigenstates do not mix different electric charges'],
            'warning':'Equal CG weights alone do not establish identical loop functions, spinor factors or physical multiplicity. Do not rescale lambdaT3 from this report without that check.'}

def resolvet3_charge_weights_main():
    parser=argparse.ArgumentParser(description='Resolve T3 charge-eigenstate channel coefficients from verified Matchete CGs.\n\nInputs: component_support_audit.json, matchete_generator_analysis.json,\n        cg_covariance_audit.json, charge_channels.json in Reports/output/full/multiplicity.\nOutput: charge_resolved_loop_weights.json in the same directory.\n\nComputes the SU(2) coefficient of Y1 * Y2 * conjugate(Mixing), where\nY1 = Bar[L] F^c S1, Y2 = Bar[L] F Bar[S2], Mixing = H H S1 Bar[S2].\nThe conjugate Mixing vertex connects scalar propagators. Fermion F^c and F\ncarry opposing electric charges, with equal underlying F weight index.\n\nDoes NOT fix overall sign, identical-Higgs factors, Majorana/Dirac masses,\nloop-function differences, or normalization conventions for physical Yukawas.\n')
    parser.add_argument('--directory',type=Path,default=DEFAULT_OUT)
    args=parser.parse_args(); base=args.directory
    load=lambda filename:json.loads((base/filename).read_text(encoding='utf-8'))
    result=run(load('component_support_audit.json'),load('matchete_generator_analysis.json'),
               load('cg_covariance_audit.json'),load('charge_channels.json'))
    path=base/'charge_resolved_loop_weights.json'
    path.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print('Models:',result['count'])
    for rec in result['models']:
        print(rec['class'],rec['model']['alpha'], 'weights:',[(c['charge'],c['complex_weight']) for c in rec['channels']], 'total:',rec['total_group_coefficient'])
    print('Report:',path)

# AuditT3ComponentMultiplicity reference
NAMES = ("T3Y1CG", "T3Y2CG", "T3MixCG")


def expand_tensor(tensor: sp.MutableDenseNDimArray, dimensions: tuple[int, ...]):
    """Restore singleton axes omitted from Matchete's sparse CG representation."""
    kept = tuple(i for i, d in enumerate(dimensions) if d > 1)
    shape = tuple(int(v) for v in tensor.shape)
    expected = tuple(dimensions[i] for i in kept)
    if shape != expected:
        raise ValueError(f"CG axes {shape} do not agree with expected {expected}")
    for indices in itertools.product(*(range(1, d + 1) for d in dimensions)):
        active = tuple(indices[i] - 1 for i in kept)
        weight = sp.simplify(tensor[active])
        if weight != 0:
            yield indices, weight


def audit_registry(path: Path) -> dict:
    payload = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    if payload.get("status") != "Success":
        raise ValueError(f"Incomplete CG export: {path}")
    meta = payload["metadata"]
    d1, d2, df = (int(meta[k]) for k in ("dS1", "dS2", "dF"))
    dimensions = {
        "T3Y1CG": (2, df, d1),
        "T3Y2CG": (2, df, d2),
        "T3MixCG": (2, 2, d1, d2),
    }
    registry = load_cg_registry(payload)
    if any(k not in registry for k in NAMES):
        raise ValueError(f"Missing CG tensors: {sorted(set(NAMES) - set(registry))}")
    vertices = {}
    for name in NAMES:
        dims = dimensions[name]
        rows = [
            {"indices": list(indices), "cg": str(weight),
             "cg_abs_squared": str(sp.simplify(weight * sp.conjugate(weight)))}
            for indices, weight in expand_tensor(registry[name].tensor, dims)
        ]
        vertices[name] = {
            "dimensions": list(dims),
            "nonzero_component_count": len(rows),
            "sum_cg_abs_squared": str(sp.simplify(sum(
                (sp.sympify(row["cg_abs_squared"]) for row in rows), sp.S.Zero
            ))),
            "components": rows,
        }
    return {
        "source": str(path),
        "model": {k: meta[k] for k in ("dS1", "dS2", "dF", "alpha")},
        "vertices": vertices,
        "loop_multiplicity": None,
        "compensation_factor": None,
        "status": "component_support_only",
        "warning": ("Nonzero CG entries include charged states, different weights, "
                    "and field conjugation. Their count is NOT the count of "
                    "equivalent neutrino-mass loop contributions. The full "
                    "charge-selected topology contraction is still required."),
    }


def auditt3_component_multiplicity_main() -> int:
    parser = argparse.ArgumentParser(description='Audit exact UV T3 CG component support; do not infer loop multiplicity.\n\nUses Matchete-exported T3Y1CG, T3Y2CG, T3MixCG. This is a prerequisite\nfor computing charge-compatible loop contractions, not itself an integer\nmultiplicity or a prescription for rescaling lambdaT3.\n')
    parser.add_argument("--root", type=Path, default=Path("output/full/hypercharge"))
    parser.add_argument("--output", type=Path, default=Path("Reports/output/full/multiplicity/component_support_audit.json"))
    args = parser.parse_args()
    paths = sorted(args.root.rglob("uv_cg_registry.json"))
    if not paths:
        print("No uv_cg_registry.json found. Export the UV CG tensors first; no counts were invented.")
        return 2
    cases, errors = [], []
    for path in paths:
        try:
            cases.append(audit_registry(path))
        except (ValueError, KeyError, TypeError, IndexError) as exc:
            errors.append({"path": str(path), "error": str(exc)})
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({"cases": cases, "errors": errors}, indent=2), encoding="utf-8")
    print(f"Component CG audits: {len(cases)}; failures: {len(errors)}")
    print(f"Report: {args.output}")
    print("No multiplicity correction has been assigned or applied.")
    return 1 if errors else 0

# AuditT3ChargeSpectrum reference
SPECTRUM_INPUT = Path('Reports/output/full/multiplicity/component_support_audit.json')
SPECTRUM_OUTPUT = Path('Reports/output/full/multiplicity/charge_spectrum_audit.json')


def _fmt(x: Fraction) -> str:
    return str(x.numerator) if x.denominator == 1 else f'{x.numerator}/{x.denominator}'


def charge_spectrum(dimension: int, hypercharge: Fraction) -> list[dict]:
    """List abstract isospin weights m=j,...,-j and Q=m+Y."""
    if not isinstance(dimension, int) or dimension < 1:
        raise ValueError('SU(2) dimension must be a positive integer')
    j = Fraction(dimension - 1, 2)
    return [{'m': _fmt(j - k), 'Q': _fmt(j - k + hypercharge)}
            for k in range(dimension)]


def audit_case(case: dict) -> dict:
    m = case['model']
    d1, d2, df, alpha = (int(m[k]) for k in ('dS1', 'dS2', 'dF', 'alpha'))
    y = {'S1': Fraction(alpha, 2), 'S2': Fraction(alpha + 2, 2),
         'F': Fraction(alpha + 1, 2), 'L': Fraction(-1, 2), 'H': Fraction(1, 2)}
    dimensions = {'S1': d1, 'S2': d2, 'F': df, 'L': 2, 'H': 2}
    fields = {
        name: {'dimension': dimensions[name], 'hypercharge': _fmt(y[name]),
               'weights_and_charges': charge_spectrum(dimensions[name], y[name]),
               'conjugate_charges': [_fmt(-Fraction(x['Q']))
                                     for x in charge_spectrum(dimensions[name], y[name])]}
        for name in ('L', 'H', 'F', 'S1', 'S2')
    }
    return {'model': m, 'fields': fields,
            'neutral_components': {name: [v['m'] for v in item['weights_and_charges'] if v['Q'] == '0']
                                   for name, item in fields.items()},
            'input_tensor_nonzero_entries': {name: int(v['nonzero_component_count'])
                                            for name, v in case['vertices'].items()},
            'physical_charge_basis_contraction': 'not_computed',
            'verified_loop_multiplicity': None,
            'compensation_factor': None}


def auditt3_charge_spectrum_audit(payload: dict) -> dict:
    cases = payload.get('cases')
    if not isinstance(cases, list) or not cases:
        raise ValueError('Input must contain nonempty cases array')
    models = [audit_case(case) for case in cases]
    keys = [(p['model']['dS1'], p['model']['dS2'], p['model']['dF'], p['model']['alpha'])
            for p in models]
    if len(set(keys)) != len(keys):
        raise ValueError('Duplicated T3 model in input')
    return {'status': 'charge_spectra_verified_component_basis_unresolved',
            'count': len(models), 'models': models,
            'convention': 'Q = T3 + Y; SU(2) abstract weights j,j-1,...,-j; conjugates have opposite charges',
            'warning': ('These are spectra, not CG-array component labels. Matchete triplet indices may be '
                        'in a real Cartesian basis. Without the exact generator and basis rotation, '
                        'the neutrino loop cannot be charge-selected from CG array positions; '
                        'no multiplicity factor is assigned.')}


def auditt3_charge_spectrum_main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description='Exact electric-charge spectra for T3 models; no unverified CG basis mapping.\n\nInput: component_support_audit.json from AuditT3ComponentMultiplicity.\nOutput: per-model SU(2) weight/charge spectra and a basis-mapping warning.\n\nThe Matchete d=3 CG array index is *not* asserted to equal ordered T3.\nThe spectra do NOT assign physical neutrino-mass multiplicities.\n')
    p.add_argument('--input', type=Path, default=SPECTRUM_INPUT)
    p.add_argument('--output', type=Path, default=SPECTRUM_OUTPUT)
    args = p.parse_args(argv)
    if not args.input.is_file():
        p.error(f'Input not found: {args.input} (use --input to specify location)')
    result = auditt3_charge_spectrum_audit(json.loads(args.input.read_text(encoding='utf-8-sig')))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    print(f'Charge spectra: {result["count"]} models; multiplicities assigned: 0')
    print('Triplet CG basis mapping: unresolved; no scalar coupling changed')
    print(f'JSON: {args.output.resolve()}')
    return 0

# AuditT3ChargeChannels reference
def _parse_charge(value: str) -> Fraction:
    return Fraction(str(value))


def charge_channels(case: dict[str, Any]) -> dict[str, Any]:
    fields = case["fields"]
    charges = {
        name: {_parse_charge(x["Q"]) for x in fields[name]["weights_and_charges"]}
        for name in ("F", "S1", "S2")
    }
    common = sorted(charges["F"] & charges["S1"] & charges["S2"])
    return {
        "model": case["model"],
        "internal_charge_channels": [str(c) for c in common],
        "charge_allowed_channel_count": len(common),
        "cg_contraction_verified": False,
        "equal_channel_weights_verified": False,
        "verified_loop_multiplicity": None,
        "compensation_factor": None,
    }


def auditt3_charge_channels_audit(payload: dict[str, Any]) -> dict[str, Any]:
    cases = payload.get("models", [])
    if not cases:
        raise ValueError("Charge-spectrum input contains no models")
    rows = [charge_channels(case) for case in cases]
    return {
        "status": "charge_allowed_channels_only",
        "count": len(rows),
        "selection_rule": "Q(F)=Q(S1)=Q(S2) for external neutrinos and neutral Higgs",
        "models": rows,
        "warning": "Charge matching is necessary, not sufficient. Do not set lambdaT3 compensation factors until transformed CG weights and propagator contractions are verified.",
    }


def auditt3_charge_channels_main() -> None:
    parser = argparse.ArgumentParser(description='Charge-conservation-only audit of T3 neutrino-mass internal channels.\n\nThe UV interactions are bar(L) F^c S1, bar(L) F S2^dagger,\nand H H S1 S2^dagger. For neutral external legs all three\ninternal particle charges must agree: QF=QS1=QS2.\n\nThese charge intersections are NECESSARY conditions, not a verification\nof nonzero CG coefficients, equal loop weights, or multiplicity factors.\n')
    parser.add_argument("--input", type=Path,
                        default=Path("Reports/output/full/multiplicity/charge_spectrum_audit.json"))
    parser.add_argument("--output", type=Path,
                        default=Path("Reports/output/full/multiplicity/charge_channels.json"))
    args = parser.parse_args()
    result = auditt3_charge_channels_audit(json.loads(args.input.read_text(encoding="utf-8-sig")))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"Models: {result['count']}")
    for row in result["models"]:
        m = row["model"]
        print(f"  ({m['dS1']},{m['dS2']},{m['dF']}), alpha={m['alpha']}: "
              f"charges={row['internal_charge_channels']}; "
              f"charge-allowed channels={row['charge_allowed_channel_count']}")
    print(f"JSON: {args.output}")
    print("Physical loop multiplicity: not yet verified")

def main():
    """Dispatch independent charge-inventory, basis and covariance checks."""
    import sys
    checks = {
        'AnalyseMatcheteGenerators': analyse_matchete_generators_main,
        'VerifyT3CGCovariance': verifyt3cg_covariance_main,
        'ResolveT3ChargeWeights': resolvet3_charge_weights_main,
        'AuditT3ComponentMultiplicity': auditt3_component_multiplicity_main,
        'AuditT3ChargeSpectrum': auditt3_charge_spectrum_main,
        'AuditT3ChargeChannels': auditt3_charge_channels_main,
    }
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.direct_uv.charge_basis <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    return checks[check]()


if __name__ == "__main__":
    raise SystemExit(main())
