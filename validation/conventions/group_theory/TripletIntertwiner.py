"""Stage 27: exact six-case Matchete triplet CG / SU(2) generator witness.

This is a *global triplet reference-basis candidate*, not a measured native
RGBeta Cartesian component map. Native RGBeta delS2 is an abstract invariant;
Stage 25 did not export a component-valued S2 generator. Consequently this
stage cannot certify the physical Matchete--RGBeta coupling map.

Run (after Stage 26): python -m validation.conventions.group_theory.TripletIntertwiner
"""
from __future__ import annotations

if __name__ == "__main__" and not __package__:
    import sys as _t3_cli_sys
    from pathlib import Path as _t3_cli_path
    _t3_cli_sys.path.insert(0, str(_t3_cli_path(__file__).resolve().parents[3]))
    _t3_cli_sys.dont_write_bytecode = True


import argparse
import hashlib
from itertools import product
import json
import re
from pathlib import Path

import sympy as sp

from validation.conventions.group_theory.rgbeta_geometry import rg_beta_explicit_basis_parse_fields as parse_fields
from validation.conventions.group_theory.rgbeta_geometry import _e_native_pattern
from validation.conventions.group_theory.quartic_basis_algebra import exact
from validation.conventions.group_theory.QuarticActionIdentity import run as stage26_run

DATA = Path('output/general_t3_stage22')
SIMPLE = ('A_+0', 'A_-2', 'D_+0', 'D_-2')
DOUBLE = ('E_+0', 'E_-2')
ALL = SIMPLE + DOUBLE
EPS = sp.Matrix([[0, 1], [-1, 0]])
REFERENCE = (
    sp.Matrix([[1, 0], [0, 0]]),
    sp.Matrix([[0, 1], [1, 0]]) / sp.sqrt(2),
    sp.Matrix([[0, 0], [0, 1]]),
)
PAULI = (
    sp.Matrix([[0, 1], [1, 0]]) / 2,
    sp.Matrix([[0, -sp.I], [sp.I, 0]]) / 2,
    sp.Matrix([[1, 0], [0, -1]]) / 2,
)
# SU(2) generator order is (sigma1, sigma2, sigma3)/2.


def fail(message):
    raise ValueError('Stage27 fail-closed: ' + message)


def zero(expr):
    if isinstance(expr, sp.MatrixBase):
        return all(sp.simplify(z) == 0 for z in expr)
    return sp.simplify(expr) == 0


def ser(expr):
    return str(sp.simplify(expr))


def tensor_for(model, matchete, invariants):
    if model not in matchete.get('models', {}) or model not in invariants.get('models', {}):
        fail('Absent triplet model ' + model)
    mat = matchete['models'][model]['tensors']
    rgb = invariants['models'][model]['invariants']
    candidates = [x for x in rgb if 'delS2[' in x['native_invariant_expression_inputform']]
    if len(candidates) != 1:
        fail('Expected precisely one native triplet CG quartic for ' + model)
    invariant = candidates[0]
    expression = invariant['native_invariant_expression_inputform']
    if model in SIMPLE:
        if not re.fullmatch(r'delS2\[SU2L, t3i[34], t3i1, t3i2\]', expression):
            fail('Unrecognised simple native triplet expression: ' + model)
    elif re.sub(r'\$\d+', '$G', expression) != _e_native_pattern():
        fail('Unrecognised source E-series triple-triplet expression: ' + model)
    species = parse_fields(invariant['native_fields_inputform'])
    matching = [x for x in mat if x['species'] == species]
    if len(matching) != 1:
        fail('Expected precisely one Matchete triplet CG quartic for ' + model)
    record = matching[0]
    dims = record['dimensions']
    if len(dims) != 4 or dims[:2] != [2, 2] or (dims[2:] not in ([3, 1], [1, 3], [3, 3])):
        fail('Unrecognised triplet quartic dimensions for ' + model)
    expected = sp.prod(dims)
    if len(record['components']) != expected:
        fail('Malformed Matchete triplet vector ' + model)
    return invariant, record


def entry(record, index):
    offset = 0
    for k, d in zip(index, record['dimensions']):
        offset = offset * d + k
    return exact(record['components'][offset])


def simple_cg(record):
    dims = record['dimensions']
    if dims[:2] != [2, 2] or sorted(dims[2:]) != [1, 3]:
        fail('Not a one-triplet calibration tensor')
    trip_axis = 2 if dims[2] == 3 else 3
    out = []
    for a in range(3):
        c = sp.Matrix(2, 2, lambda i, j:
            entry(record, (i, j, a, 0) if trip_axis == 2 else (i, j, 0, a)))
        if not zero(c - c.T):
            fail('Native Matchete triplet CG is not symmetric')
        out.append(c)
    norms = [sp.simplify(sum(sp.conjugate(c[i, j]) * c[i, j]
                             for i, j in product(range(2), repeat=2))) for c in out]
    if any(not zero(n - norms[0]) for n in norms) or zero(norms[0]):
        fail('Native Matchete triplet CG norms disagree or vanish')
    # Norm is >0 for this source: fixed exact positive root, no arbitrary phases.
    magnitude = sp.sqrt(norms[0]); normalized = tuple(sp.simplify(c / magnitude) for c in out)
    gram = sp.Matrix([[sp.simplify(sum(sp.conjugate(normalized[a][i,j]) * normalized[b][i,j]
                                   for i,j in product(range(2),repeat=2)))
                       for b in range(3)] for a in range(3)])
    if not zero(gram - sp.eye(3)):
        fail('Native Matchete calibration CG is not orthonormal')
    return normalized, magnitude


def triple_contraction(cg):
    """RGBeta's sourced T3RGBetaS2TripleInvariant epsilon contractions.

    The result uses the *inferred symmetric-fundamental reference basis* cg,
    NOT native RGBeta generator-component measurements.
    """
    return {(a,b,c): sp.simplify(sum(
        cg[a][i,j]*cg[b][k,l]*cg[c][m,n]
        * EPS[i,k]*EPS[j,m]*EPS[l,n]
        for i,j,k,l,m,n in product(range(2), repeat=6)))
        for a,b,c in product(range(3),repeat=3)}


def predicted_components(record, cg, simple_case):
    dims = record['dimensions']; t = []
    g3 = triple_contraction(cg) if not simple_case else None
    for idx in product(*(range(d) for d in dims)):
        if simple_case:
            t.append(cg[idx[2] if dims[2]==3 else idx[3]][idx[0],idx[1]])
        else:
            if dims != [2, 2, 3, 3]:
                fail('E-series triplet quartic dimensions changed')
            t.append(sp.simplify(sum(cg[a][idx[0],idx[1]] * g3[a,idx[2],idx[3]]
                                     for a in range(3))))
    return t


def fit_source_scale(record, predicted):
    physical = [exact(x) for x in record['components']]
    if len(physical) != len(predicted):
        fail('Incorrect triplet predictor dimensions')
    indices = [i for i, p in enumerate(predicted) if not zero(p)]
    if not indices or zero(physical[indices[0]]):
        fail('Zero or missing native Matchete CG component')
    # P = k*M: k is a source component-tensor ratio, not a physical coupling map.
    scale = sp.simplify(predicted[indices[0]] / physical[indices[0]])
    if any(not zero(v-scale*m) for v,m in zip(predicted, physical)):
        fail('A source Matchete triplet tensor disagrees with one common CG')
    return scale


def generators(cg):
    """Sym^2 representation of the standard Pauli generators.

    Two barred external doublets transform with -conjugate(t). The complex
    conjugate field orientation is kept explicit: this does NOT assert native
    RGBeta S2 generator components.
    """
    U = sp.Matrix([[sp.simplify(sum(cg[a][i,j]*sp.conjugate(REFERENCE[b][i,j])
                  for i,j in product(range(2),repeat=2))) for b in range(3)] for a in range(3)])
    if not zero(U*U.H-sp.eye(3)):
        fail('Derived triplet change of orthonormal reference basis not unitary')
    if zero(sp.det(U)):
        fail('Derived triplet basis is singular')
    ref_generators=[]
    for t in PAULI:
        tbar = -sp.conjugate(t)
        gram=sp.Matrix(3,3,lambda a,b:sp.simplify(sum(
            sp.conjugate(REFERENCE[a][i,j])
            *(tbar*REFERENCE[b]+REFERENCE[b]*tbar.T)[i,j]
            for i,j in product(range(2),repeat=2))))
        ref_generators.append(gram)
    mat_generators=[sp.simplify(U*g*U.H) for g in ref_generators]
    for gens in (ref_generators, mat_generators):
        if any(not zero(g-g.H) for g in gens):
            fail('Spin-one generator fails Hermiticity')
        if not zero(sum((g*g for g in gens), sp.zeros(3))-2*sp.eye(3)):
            fail('Spin-one Casimir is not 2')
        if any(not zero(gens[i]*gens[j]-gens[j]*gens[i]-sp.I*gens[k])
               for i,j,k in ((0,1,2),(1,2,0),(2,0,1))):
            fail('SU(2) generator commutator is nonzero')
    if any(not zero(mat_generators[i]*U-U*ref_generators[i]) for i in range(3)):
        fail('Global triplet intertwiner residual nonzero')
    return U, ref_generators, mat_generators


def audit(mat, native):
    if mat.get('model_count') != 16 or mat.get('quartic_slot_count') != 50 or native.get('total_slots') != 50:
        fail('Incomplete Matchete/RGBeta source tensor inventory')
    if len(mat.get('models', {})) != 16 or set(mat['models']) != set(native.get('models', {})):
        fail('Incoherent 16-model triplet evidence')
    records = {name:tensor_for(name, mat, native) for name in ALL}
    c0, magnitude = simple_cg(records[SIMPLE[0]][1])
    expected_source_norm = sp.sqrt(2 / sp.sqrt(3))
    if not zero(magnitude-expected_source_norm):
        fail('Matchete native CG calibration normalisation changed')
    for label in SIMPLE[1:]:
        c, mag = simple_cg(records[label][1])
        if not zero(mag-magnitude) or any(not zero(c[i]-c0[i]) for i in range(3)):
            fail('No common Matchete triplet CG across the A/D branches')
    # Check every source record without selecting a new CG for E. A *single*
    # extracted Matchete CG must predict all six contractions and H.c. cases.
    witnesses=[]
    for label in ALL:
        native_record, mat_record = records[label]
        pred = predicted_components(mat_record,c0,label in SIMPLE)
        scale = fit_source_scale(mat_record,pred)
        expected = sp.root(3, 4)/sp.sqrt(2) if label in SIMPLE else 1/sp.sqrt(2)
        if not zero(scale-expected):
            fail('Native Matchete tensor calibration ratio changed: ' + label)
        witnesses.append({'model':label,'matchete_symbol':mat_record['symbol'],
                          'rgbeta_symbol':native_record['symbol'],
                          'dimensions':mat_record['dimensions'],
                          'reference_cg_to_matchete_component_tensor_ratio':ser(scale),
                          'all_components_exact':True,
                          'same_triplet_cg_no_model_specific_rephasing':True})
    U, tref, tmat = generators(c0)
    # U U^T is a basis-conjugation diagnostic, *not* the physical barred-field rule.
    K = sp.simplify(U*U.T)
    return {
       'format':'stage27-triplet-generator-intertwiner-candidate-v1',
       'status':'ExactSingleMatcheteCGSixTripletsGlobalRGBetaBasisUncertified',
       'source_native_matchete_tensor_count':6,
       'models_triplet_checked':list(ALL),
       'matchete_reference_cg_normalization':ser(magnitude),
       'one_global_triplet_intertwiner_candidate':True,
       'triplet_cg_component_basis':[[[ser(c0[a][i,j]) for j in range(2)] for i in range(2)] for a in range(3)],
       'reference_weight_to_matchete_unitary_U':[[ser(U[i,j]) for j in range(3)] for i in range(3)],
       'bar_doublet_reference_generator_basis':'-conjugate(sigma_a/2)',
       'reference_weight_generators':[[[ser(g[i,j]) for j in range(3)] for i in range(3)] for g in tref],
       'matchete_triplet_candidate_generators':[[[ser(g[i,j]) for j in range(3)] for i in range(3)] for g in tmat],
       'su2_commutators_casimir_hermiticity_intertwiner_exact':True,
       'triplet_basis_complex_conjugation_diagnostic_U_UT':[[ser(K[i,j]) for j in range(3)] for i in range(3)],
       'native_rgbeta_s2_generator_components_exported':False,
       'native_matchete_generator_components_independently_exported':False,
       'global_matchete_rgbeta_cartesian_basis_certified':False,
       'physical_coupling_mapping_certified':False,
       'production_modified':False,
       'blocking_issue':'Need independent native Matchete/RGBeta triplet generator/component coordinates (including barred-field conjugation); this is an exact reference-basis candidate, not a physical map.',
       'six_triplet_checks':witnesses,
    }


def run(folder=DATA, output=None, check_stage26=True):
    mpath=folder/'matchete_tensors.json'; rpath=folder/'rgbeta_native_invariants.json'
    for path in (mpath,rpath):
        if not path.is_file(): fail('Missing ' + str(path))
    if check_stage26:
        previous=folder/'stage26_conditional_quartic_action.json'
        if not previous.is_file(): fail('Missing Stage26 output; rerun Stage26 first')
        saved=json.loads(previous.read_text(encoding='utf-8-sig'))
        fresh=stage26_run(folder,None)
        if saved!=fresh or fresh.get('physical_coupling_mapping_certified') is not False or \
           fresh.get('slots_checked')!=50 or fresh.get('blocks_checked')!=46:
            fail('Stage26 evidence missing, modified, stale, or unexpectedly certified')
    mat=json.loads(mpath.read_text(encoding='utf-8-sig'))
    nat=json.loads(rpath.read_text(encoding='utf-8-sig'))
    result=audit(mat,nat)
    result['input_sha256']={f:hashlib.sha256(p.read_bytes()).hexdigest()
                           for f,p in [('matchete_tensors.json',mpath),('rgbeta_native_invariants.json',rpath)]}
    if check_stage26:
        result['input_sha256']['stage26_conditional_quartic_action.json'] = hashlib.sha256(previous.read_bytes()).hexdigest()
    result['stage26_fresh_evidence_checked']=bool(check_stage26)
    if output is not None:
        output.parent.mkdir(parents=True,exist_ok=True)
        output.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir',type=Path,default=DATA)
    parser.add_argument('--output',type=Path,default=DATA/'stage27_triplet_generator_witness.json')
    ns=parser.parse_args()
    try:
        report=run(ns.input_dir,ns.output)
    except (ValueError, OSError, KeyError, TypeError, sp.SympifyError) as exc:
        parser.exit(2,str(exc)+'\n')
    print('Stage27 one Matchete triplet CG / SU2 generator witness: 6/6 contractions')
    print('SU2 commutator, Casimir, unitary intertwiner residuals: ZERO (exact)')
    print('Native RGBeta S2 component basis and physical coupling mapping: UNCERTIFIED')
    print('Report:',ns.output)

# Independent generator, representation and group-factor projections
from fractions import Fraction
import re
from typing import Iterable

import sympy as sp
from sympy.parsing.mathematica import parse_mathematica


class ProjectionError(ValueError):
    """Expression could not be projected without assumptions."""


def C2(dim: int) -> Fraction:
    if type(dim) is not int or dim not in (1, 2, 3):
        raise ProjectionError(f"Unsupported SU(2) representation dimension: {dim}")
    return Fraction(dim * dim - 1, 4)


def T2(dim: int) -> Fraction:
    C2(dim)
    return Fraction(dim * (dim * dim - 1), 12)


def field_data(dims: tuple[int, int, int], alpha: int) -> dict[str, tuple[int, Fraction]]:
    d1, d2, dF = dims
    return {
        "H": (2, Fraction(1, 2)),
        "S1": (d1, Fraction(alpha, 2)),
        "S2": (d2, Fraction(alpha + 2, 2)),
        "F": (dF, Fraction(alpha + 1, 2)),
    }


def expected_gauge_betas(dims: tuple[int, int, int], alpha: int,
                         stage: str) -> dict[str, Fraction]:
    """b_i in beta(g_i)=b_i*g_i^3; SM with two complex scalars and 3 heavy flavours.

    For UV, F is 3 Majorana Weyl flavours when YF=0 (B/C alpha=-1),
    otherwise three Dirac/vector-like flavours. EFT1 contains no F.
    The new scalar fields are *complex* even when their SU(2) irreps are real.
    """
    if stage not in ("UV", "EFT1"):
        raise ProjectionError(f"Unknown RGE stage: {stage}")
    f = field_data(dims, alpha)
    b1 = Fraction(41, 6)
    b2 = Fraction(-19, 6)
    for species in ("S1", "S2"):
        d, y = f[species]
        b1 += Fraction(d, 3) * y * y
        b2 += Fraction(1, 3) * T2(d)
    if stage == "UV":
        dF, yF = f["F"]
        # Two Weyl flavours per vector-like fermion, one per real Majorana.
        mult = 1 if yF == 0 else 2
        b1 += Fraction(2 * 3 * mult * dF, 3) * yF * yF
        b2 += Fraction(2 * 3 * mult, 3) * T2(dF)
    return {"gY": b1, "g2": b2, "g3": Fraction(-7)}


def expected_scalar_gauge_factors(
    counts: Iterable[int], dims: tuple[int, int, int], alpha: int,
) -> dict[str, Fraction]:
    """-3 sum_i C2(R_i) and -3 sum_i Y_i^2 for a scalar interaction.

    `counts` orders H,Hdag,S1,S1dag,S2,S2dag and applies equally to scalar
    quartics (4 fields) and bilinears (2 fields). These diagonal gauge-linear
    coefficients follow from scalar wavefunctions in the chosen convention.
    They are not the full beta functions, which also mix scalar invariants.
    """
    c = tuple(counts)
    if len(c) != 6 or any(type(x) is not int or x < 0 for x in c) or sum(c) not in (2, 4):
        raise ProjectionError(f"Invalid scalar operator counts: {counts}")
    f = field_data(dims, alpha)
    dH, yH = f["H"]
    d1, y1 = f["S1"]
    d2, y2 = f["S2"]
    su2 = -3 * (sum(c[:2]) * C2(dH) + sum(c[2:4]) * C2(d1) + sum(c[4:]) * C2(d2))
    u1 = -3 * (sum(c[:2]) * yH**2 + sum(c[2:4]) * y1**2 + sum(c[4:]) * y2**2)
    return {"g2": su2, "gY": u1}


def expected_yukawa_gauge_factors(dims: tuple[int, int, int], alpha: int) -> dict[str, Fraction]:
    dF, yF = field_data(dims, alpha)["F"]
    return {"g2": -3 * (C2(2) + C2(dF)),
            "gY": -3 * (Fraction(1, 4) + yF**2)}


def _matching_bracket(text: str, opened: int) -> int:
    if text[opened] != "[":
        raise ProjectionError("Expected [")
    depth = 0
    for i in range(opened, len(text)):
        if text[i] == "[":
            depth += 1
        elif text[i] == "]":
            depth -= 1
            if depth == 0:
                return i
    raise ProjectionError("Unbalanced Mathematica brackets")


def _matrix_replacement(text: str, matrix_target: str) -> str:
    """Replace matrix-valued factors atomically, preserving only the target.

    RGBeta expresses Yukawa beta matrices as Matrix[y1][...] products. Only
    a linear target matrix may contribute to the diagonal gauge projection.
    Every other Matrix[...][...] is an independent dummy source set to zero.
    """
    target = "Matrix[" + matrix_target + "]"
    out: list[str] = []
    pos = 0
    while True:
        match = re.search(r"(?<![A-Za-z0-9])Matrix\[", text[pos:])
        if match is None:
            out.append(text[pos:])
            break
        start = pos + match.start()
        out.append(text[pos:start])
        opener = start + len("Matrix")
        close = _matching_bracket(text, opener)
        head = text[start:close + 1].replace(" ", "")
        end = close + 1
        # RGBeta optionally appends output flavour indices after the matrix.
        while end < len(text) and text[end] == "[":
            end = _matching_bracket(text, end) + 1
        out.append("TARGETM" if head == target else "OTHERMATRIX")
        pos = end
    return "".join(out)


def _top_level_terms(text: str) -> list[str]:
    """Split native InputForm at additive operators outside all delimiters."""
    terms: list[str] = []
    start = 0
    p = b = c = 0
    for i, char in enumerate(text):
        if char == "(": p += 1
        elif char == ")": p -= 1
        elif char == "[": b += 1
        elif char == "]": b -= 1
        elif char == "{": c += 1
        elif char == "}": c -= 1
        elif char in "+-" and i > start and p == b == c == 0:
            prev = text[:i].rstrip()
            if prev.endswith(("*", "/", "^", "E", "e")):
                continue
            terms.append(text[start:i].strip())
            start = i
        if min(p, b, c) < 0:
            raise ProjectionError("Unbalanced native beta expression")
    if p or b or c:
        raise ProjectionError("Unbalanced native beta expression")
    if text[start:].strip():
        terms.append(text[start:].strip())
    return terms


def _symbol_match(text: str, token: str) -> bool:
    return re.search(r"(?<![A-Za-z0-9_])" + re.escape(token) + r"(?![A-Za-z0-9_])", text) is not None


def _rational_coefficient(expr: sp.Expr, monomial: sp.Expr) -> Fraction:
    """Return the exact coefficient of `monomial` at zero other couplings.

    Never evaluate non-polynomial, symbolic or matrix-valued remainders as 0
    by implicit approximation; return an explicit `ProjectionError` instead.
    """
    if not isinstance(expr, sp.Expr) or not isinstance(monomial, sp.Expr):
        raise ProjectionError("Expression parser did not return SymPy algebra")
    # All non-target couplings and unidentified traces are independent variables.
    for symbol in expr.free_symbols - monomial.free_symbols:
        expr = expr.subs(symbol, 0)
    # If function heads survive, they have not been shown to vanish. Fail closed.
    if expr.atoms(sp.Function):
        raise ProjectionError("Unresolved function in projected gauge coefficient")
    expr = sp.expand(expr)
    try:
        coefficient = sp.Poly(expr, *sorted(monomial.free_symbols, key=str)).coeff_monomial(monomial)
    except (sp.PolynomialError, ValueError, TypeError) as exc:
        raise ProjectionError(f"Cannot isolate polynomial gauge coefficient: {exc}") from exc
    coefficient = sp.cancel(coefficient)
    if coefficient.is_Rational is not True:
        raise ProjectionError(f"Gauge coefficient not a rational number: {coefficient}")
    return Fraction(int(coefficient.p), int(coefficient.q))


def project_native_beta(
    raw: str, *, gauge: str, coupling: str | None = None,
    matrix_coupling: str | None = None, zero_is_valid: bool = False,
) -> Fraction:
    """Project b_g or a diagonal -g^2*coupling coefficient from native RGBeta.

    When coupling is None, the expected monomial is g^3.
    When coupling is given, the expected monomial is g^2*coupling.
    When matrix_coupling is given, it is g^2*Matrix[coupling] (Yukawa).
    Selects only syntactically relevant summands, reducing parse cost and
    preventing unrelated complicated scalar invariant functions from hiding a
    successful coefficient projection. Full expression remains unchanged.
    """
    if gauge not in ("gY", "g2", "g3"):
        raise ProjectionError(f"Unsupported gauge symbol: {gauge}")
    if (coupling is not None) and (matrix_coupling is not None):
        raise ProjectionError("Choose scalar or matrix coupling, not both")
    if not isinstance(raw, str) or not raw.strip():
        raise ProjectionError("Empty RGBeta beta expression")
    g = sp.Symbol(gauge)
    if matrix_coupling is not None:
        target = sp.Symbol("TARGETM")
    elif coupling is not None:
        target = sp.Symbol(coupling)
    else:
        target = None
    monomial = g**3 if target is None else g**2 * target
    selected: list[str] = []
    for term in _top_level_terms(raw):
        if not _symbol_match(term, gauge):
            continue
        if coupling is not None and not _symbol_match(term, coupling):
            continue
        if matrix_coupling is not None and not _symbol_match(term, "Matrix"):
            continue
        if target is None and ("Matrix[" in term or "Tr[" in term):
            # Gauge beta must be a pure gauge polynomial at one loop.
            raise ProjectionError("Unexpected trace or matrix in gauge beta")
        selected.append(_matrix_replacement(term, matrix_coupling) if matrix_coupling else term)
    if not selected:
        if zero_is_valid:
            return Fraction(0)
        raise ProjectionError(f"Missing gauge monomial {gauge}, target={coupling or matrix_coupling}")
    try:
        parsed = sp.Add(*(parse_mathematica(term) for term in selected))
    except (ValueError, TypeError, SyntaxError, IndexError, RecursionError) as exc:
        raise ProjectionError(f"Mathematica parser rejected relevant gauge terms: {exc}") from exc
    result = _rational_coefficient(parsed, monomial)
    if result == 0 and not zero_is_valid:
        raise ProjectionError("Target linear gauge monomial absent after exact polynomial projection")
    return result

if __name__=='__main__':
    main()
