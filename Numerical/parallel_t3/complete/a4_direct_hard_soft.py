"""Source-verified A(-4) direct LLHH hard/scalar-soft Laurent bridge.

Reads the F and S expressions *actually emitted* by the three-generation,
one-F-threshold/two-scalar-joint-threshold Matchete calculation.  Checks the
six explicit direct first-threshold LLHH structures and the scalar-soft
Laurent polynomial; computes their algebraic pole pairing and a finite
*ordered raw-operator* numerical diagnostic for the common-coupling limit.

NOT a renormalised EFT1 Wilson boundary, physical C5, or a replacement for
full operator mixing, counterterms, GammaCC/Weyl normalisation, or RG running.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
import math
from pathlib import Path
import re
from typing import Any

import numpy as np
from scipy.integrate import quad
import sympy as sp

from Numerical.lo_certification.physical_normalisation.parallel_A_spinor.complex_three_models import native_tensor
from Numerical.lo_certification.spinor.a_minus4_boundary_verify import parse_native_cg
from Numerical.lo_certification.spinor.a_minus4_connected_amplitude_gate import (
    exact_two_current_saddle, native_cg_identity, sample_connected_amplitudes, validate_actions,
)
from Numerical.parallel_t3.background.general_batch1_api import decode_native, encode_native
from Numerical.running.T3A4NativeWilsonBridge import native_fermion_mass_basis


class DirectBridgeError(ValueError):
    """Input does not obey the explicitly verified source contraction."""


@dataclass(frozen=True)
class DirectSourceAudit:
    total_first_threshold_terms: int
    direct_llhh_terms: int
    unique_raw_hh_structures: int
    direct_source_indices: dict[str, dict[str, int]]
    soft_residue: str
    soft_finite: str
    formal_ordered_pole_cancelled: bool


def _require(ok: bool, message: str) -> None:
    if not ok:
        raise DirectBridgeError(message)


def digest_file(path: Path) -> str:
    return sha256(Path(path).read_bytes()).hexdigest()


def split_matchete_sum(expression: str) -> list[str]:
    """Split only top-level + and - in Mathematica InputForm.

    Retains leading signs and never splits nested coupling, CG or NCM tensors.
    This is a bounded lexical splitter, *not* a general Mathematica evaluator.
    """
    s = expression.strip().lstrip('\ufeff')
    _require(bool(s), 'Empty Matchete expression')
    levels = {'(': 0, '[': 0, '{': 0}
    opens = '([{'
    closes = {')': '(', ']': '[', '}': '{'}
    quoted = escaped = False
    start = 0
    terms: list[str] = []
    for i, ch in enumerate(s):
        if quoted:
            if escaped:
                escaped = False
            elif ch == '\\':
                escaped = True
            elif ch == '"':
                quoted = False
            continue
        if ch == '"':
            quoted = True
            continue
        if ch in opens:
            levels[ch] += 1
        elif ch in closes:
            other = closes[ch]
            levels[other] -= 1
            _require(levels[other] >= 0, 'Unbalanced Matchete bracket')
        elif (ch in '+-' and i > 0 and s[i-1].isspace() and
              i+1 < len(s) and s[i+1].isspace() and
              all(depth == 0 for depth in levels.values())):
            term = s[start:i].strip()
            _require(bool(term), 'Empty Matchete summand')
            terms.append(term)
            start = i
    _require(not quoted and not any(levels.values()), 'Unbalanced input')
    last = s[start:].strip()
    _require(bool(last), 'Empty trailing Matchete summand')
    terms.append(last)
    return terms


_LOG_PATTERN = re.compile(
    r'\*Log\[μbar2/Coupling\[MF, \{Index\[([^,\]]+), NFlavor\]\}, 0\]\^2\]'
)
_YUK_PATTERN = {
    name: re.compile(r'Coupling\[' + name +
        r', \{Index\[([^,\]]+), Flavor\], Index\[([^,\]]+), NFlavor\]\}, 0\]')
    for name in ('y1', 'y2')
}
_MF_PATTERN = re.compile(
    r'Coupling\[MF, \{Index\[([^,\]]+), NFlavor\]\}, 0\]'
)
_POLE_FACTOR = re.compile(r'/\(((?:[1-9][0-9]*\*|Sqrt\[3\]\*)*)[ϵε]\*')
_BARE_MF_DENOMINATOR = re.compile(r'/\((' + _MF_PATTERN.pattern + r')\)$')
_LLSS_YUKAWA = re.compile(
    r'(Bar\[)?Coupling\[(y[12]), \{Index\[(d\$\$\d+), Flavor\], '
    r'Index\[(d\$\$\d+), NFlavor\]\}, 0\]'
)


def _llss_terms(source: str) -> tuple[int, dict[int, str]]:
    """Select the LLSS part of the complete A(-4) fermion threshold source."""
    terms = split_matchete_sum(source)
    llss = {}
    llhh = 0
    for i, term in enumerate(terms, start=1):
        if 'GammaCC' not in term:
            continue
        fields = Counter(re.findall(r'Field\[([^,\]]+),', term))
        if fields == {'l': 2, 'H': 2}:
            llhh += 1
            continue
        _require(fields == {'l': 2, 'NewScalar1': 1, 'NewScalar2': 1},
                 f'Unclassified A(-4) GammaCC operator at term {i}')
        llss[i] = term
    _require(llhh == 6, 'Changed A(-4) LLHH source term count')
    return len(terms), llss


def _llss_laurent_term(term: str) -> tuple[str, str, str | None]:
    """Return kind, signed tensor prefactor, and the log's heavy index."""
    poles = term.count('ϵ') + term.count('ε')
    logs = term.count('Log[')
    _require(poles+logs <= 1, 'Mixed or higher LLSS Laurent term')
    if poles:
        prefactor, count = _POLE_FACTOR.subn(r'/(\1', term)
        _require(count == 1, 'Unknown LLSS pole denominator')
        return 'pole', _BARE_MF_DENOMINATOR.sub(r'/\1', prefactor), None
    if logs:
        prefactor, count = _LOG_PATTERN.subn('', term)
        _require(count == 1, 'Unknown LLSS heavy-mass logarithm')
        return 'log', prefactor, _LOG_PATTERN.findall(term)[0]
    return 'constant', term, None


def audit_llss_first_threshold(source: str) -> dict:
    """Check raw source structure and record its relevance to one-loop C5."""
    n_terms, terms = _llss_terms(source)
    channels = {('gY', 1, 1): 'hypercharge', ('lambda12Inv1', 1, 1): 'lambda12',
                (None, 3, 1): 'four_yukawa_y1_cubic', (None, 1, 3): 'four_yukawa_y2_cubic'}
    counts = {chi: {name: Counter() for name in channels.values()} for chi in ('PL', 'PR')}
    pole_prefactors, log_prefactors = Counter(), Counter()
    mixed_mass_logs = []
    for i, term in terms.items():
        pl = 'Proj[-1]' in term
        _require(term.count('hbar') == term.count('GammaCC') == term.count('CG[') == 1 and
                 pl != ('Proj[1]' in term) and term.count('Bar[Field[l,') == (0 if pl else 2) and
                 ('Bar[Field[NewScalar1,' in term) == pl and
                 ('Bar[Field[NewScalar2,' in term) != pl and
                 ('CG[T3MixCG,' if pl else 'CG[Bar[T3MixCG],') in term,
                 f'Unexpected LLSS chirality or SU(2) tensor at term {i}')
        names = Counter(re.findall(r'Coupling\[([^,\]]+),', term))
        extra = set(names)-{'y1', 'y2', 'MF'}
        key = (next(iter(extra), None), names['y1'], names['y2'])
        _require(len(extra) <= 1 and key in channels and all(names[x] == 1 for x in extra),
                 f'Unexpected couplings at LLSS term {i}')
        kind, body, log_mass = _llss_laurent_term(term)
        mass = _MF_PATTERN.findall(body)
        denominator = body.rsplit('/', 1)[-1]
        _require(len(mass) == 1 and len(_MF_PATTERN.findall(denominator)) == 1,
                 f'Unknown LLSS inverse mass at term {i}')
        if kind == 'pole':
            pole_prefactors[body] += 1
        if kind == 'log':
            log_prefactors[body] += 1
            if log_mass != mass[0]:
                mixed_mass_logs.append(i)
        counts['PL' if pl else 'PR'][channels[key]][kind] += 1

    expected = dict(zip(channels.values(), (1, 1, 3, 3)))
    for chi, rows in counts.items():
        for channel, row in rows.items():
            _require(row == dict.fromkeys(('constant', 'pole', 'log'), expected[channel]),
                     f'Changed {chi} {channel} LLSS term inventory')
    _require(pole_prefactors == log_prefactors, 'LLSS pole and log tensor prefactors disagree')
    return {
        'status': 'NativeLLSSLaurentInventoryVerified',
        'LLHH_source_terms': 6,
        'LLSS_source_terms': len(terms),
        'other_source_terms': n_terms-6-len(terms),
        'LLSS_counts_by_chirality_and_channel': counts,
        'LLSS_pole_and_log_prefactors_agree': True,
        'LLSS_log_mass_differs_from_inverse_mass_source_indices': mixed_mass_logs,
        'first_possible_C5_loop_order_from_one_loop_LLSS': 2,
        'complete_finite_MSbar_LLSS_computed': False,
    }


def _hard_signature(term: str) -> tuple[str, str, str]:
    _require(term.startswith('(2*hbar*'), 'Changed direct LLHH prefactor or sign')
    _require(term.count('hbar') == 1 and term.count('GammaCC') == 1,
             'Malformed direct LLHH loop/spinor structure')
    _require(term.count('Field[H, Scalar') == 2 and
             term.count('Field[l, Fermion') == 2,
             'Direct LLHH term does not contain exactly HH and LL')
    _require('NewScalar' not in term, 'Unintegrated scalar in direct LLHH')
    _require(term.count('CG[') == 2, 'Direct LLHH CG tensor inventory changed')
    _require(term.count('Coupling[lambdaT3,') == 1,
             'Direct LLHH no longer has exactly one mixing quartic')
    _require('y2Conj' not in term, 'Nonbaseline Yukawa in A(-4)')
    heavy = []
    for name, pattern in _YUK_PATTERN.items():
        matches = pattern.findall(term)
        _require(len(matches) == 1, 'Changed Yukawa inventory for ' + name)
        heavy.append(matches[0][1])
    mf = _MF_PATTERN.findall(term)
    _require(len(mf) in (1, 2) and set(mf + heavy) == {heavy[0]},
             'Heavy flavour indices do not contract within one mass eigenstate')
    _require(term.count('Sqrt[3]') == 1,
             'Changed 2/sqrt(3) CG prefactor')
    if 'Proj[-1]' in term and 'Proj[1]' not in term:
        chirality = 'holomorphic_HH'
        _require('Bar[Coupling[y1,' in term and
                 'Bar[Coupling[y2,' in term and
                 'Bar[Coupling[lambdaT3,' not in term and
                 term.count('CG[Bar[eps[SU2L]]') == 2 and
                 'Bar[Field[H, Scalar' not in term,
                 'Changed holomorphic CG/coupling conventions')
    elif 'Proj[1]' in term and 'Proj[-1]' not in term:
        chirality = 'anti_holomorphic_HdagHdag'
        _require('Bar[Coupling[y1,' not in term and
                 'Bar[Coupling[y2,' not in term and
                 'Bar[Coupling[lambdaT3,' in term and
                 term.count('CG[eps[SU2L]') == 2 and
                 term.count('Bar[Field[H, Scalar') == 2,
                 'Changed antiholomorphic CG/coupling conventions')
    else:
        raise DirectBridgeError('Ambiguous LLHH projector')
    has_pole = 'ϵ' in term or 'ε' in term
    has_log = 'Log[' in term
    _require(not (has_pole and has_log), 'Unexpected mixed pole/log summand')
    kind = 'pole' if has_pole else ('log' if has_log else 'constant')
    if kind == 'pole':
        _require('/(Sqrt[3]*ϵ*Coupling[MF,' in term,
                 'Different pole normalization')
    else:
        _require('/(Sqrt[3]*Coupling[MF,' in term,
                 'Different regular normalization')
    if kind == 'log':
        _require(len(_LOG_PATTERN.findall(term)) == 1,
                 'Unknown direct LLHH mass logarithm')
    else:
        _require('Log[' not in term, 'Unknown source logarithm')
    base = term.replace('ϵ*', '').replace('ε*', '')
    if kind == 'log':
        base, count = _LOG_PATTERN.subn('', base)
        _require(count == 1, 'Could not remove canonical mass log')
    return chirality, kind, base


def audit_hard_first_threshold(source: str) -> tuple[int, dict[str, dict[str, int]]]:
    terms = split_matchete_sum(source)
    direct = [(source_position, term)
              for source_position, term in enumerate(terms, start=1)
              if 'GammaCC' in term and
                 term.count('Field[H, Scalar') == 2 and
                 term.count('Field[l, Fermion') == 2 and
                 'NewScalar' not in term]
    _require(len(direct) == 6,
             f'Expected exactly six fresh A(-4) direct LLHH terms; found {len(direct)}')
    groups: dict[str, dict[str, tuple[str, int]]] = {}
    for source_position, term in direct:
        # The additive separator is retained by the balanced splitter.
        # Remove ONLY an explicit positive separator; negative amplitudes
        # must still fail the exact normalization check.
        if term.startswith('+ '):
            term = term[2:].strip()
        chi, kind, base = _hard_signature(term)
        row = groups.setdefault(chi, {})
        _require(kind not in row, 'Duplicate direct LLHH Laurent monomial')
        row[kind] = (base, source_position)
    _require(set(groups) == {'holomorphic_HH', 'anti_holomorphic_HdagHdag'},
             'Missing direct LLHH chirality')
    for chi, row in groups.items():
        _require(set(row) == {'constant', 'pole', 'log'},
                 'Incomplete direct Laurent triplet for ' + chi)
        _require(len({base for base, _ in row.values()}) == 1,
                 'Pole/log/constant have different operator tensors for ' + chi)
    return len(terms), {chi: {k: i for k, (_, i) in row.items()}
                        for chi, row in groups.items()}


_SOFT_W = re.compile(
    r'Bar\[Coupling\[T3EFT1W12, \{Index\[[^,\]]+, Flavor\], '
    r'Index\[[^,\]]+, Flavor\]\}, 0\]\]'
)
_SOFT_NAMES = (
    ('Coupling[lambdaT3, {}, 0]', 'L'),
    ('Coupling[MS1, {}, 0]', 'M1'),
    ('Coupling[MS2, {}, 0]', 'M2'),
    ('μbar2', 'Q'),
    ('ϵ', 'eps'),
    ('ε', 'eps'),
    ('hbar', 'HB'),
)


def audit_scalar_soft(source: str) -> tuple[str, str]:
    """Symbolically check the complete native scalar-soft expression.

    Accepts any algebraically equivalent sum/product ordering. No guessed CG
    normalization: the numerical coefficient is derived from the actual text.
    """
    s = source.strip().lstrip('\ufeff')
    s, count = _SOFT_W.subn('WB', s)
    _require(count >= 2, 'No conjugated three-flavour W12 in soft expression')
    for old, new in _SOFT_NAMES:
        s = s.replace(old, new)
    _require(not re.search(r'(Coupling\[|Bar\[|Field\[|CG\[|Index\[)', s),
             'Unexpected scalar-soft couplings or operator structures')
    s = s.replace('Sqrt[3]', 'sqrt(3)').replace('Log[', 'log(')
    # Mathematica functions have only the validated Sqrt and Log heads now.
    s = s.replace('[', '(').replace(']', ')').replace('^', '**')
    _require(re.fullmatch(r'[A-Za-z0-9_+*/().\s-]+', s) is not None,
             'Unexpected token in symbolic scalar-soft source')
    symbols = sp.symbols('WB L M1 M2 Q eps HB', nonzero=True)
    WB, L, M1, M2, Q, eps, HB = symbols
    try:
        expr = sp.sympify(s, locals={**{str(x): x for x in symbols},
                                    'sqrt': sp.sqrt, 'log': sp.log})
        expr = sp.cancel(expr.subs(HB, 1))
        residue = sp.simplify(sp.limit(eps*expr, eps, 0))
        finite = sp.simplify(sp.limit(expr-residue/eps, eps, 0))
        wanted_residue = -2*WB*L/sp.sqrt(3)
        wanted_finite = wanted_residue * (
            1 + (M1**2*sp.log(Q/M1**2)-M2**2*sp.log(Q/M2**2)) /
            (M1**2-M2**2))
        _require(sp.simplify(residue-wanted_residue) == 0,
                 'Native scalar-soft residue is not -2/sqrt(3) Wbar lambda')
        _require(sp.simplify(finite-wanted_finite) == 0,
                 'Native scalar-soft finite bubble differs from source expectation')
    except (TypeError, ValueError, SyntaxError) as exc:
        raise DirectBridgeError('Could not parse native scalar-soft Laurent polynomial') from exc
    return sp.sstr(residue), sp.sstr(finite)


def audit_direct_sources(fresh_hard: str, fresh_soft: str) -> DirectSourceAudit:
    count, terms = audit_hard_first_threshold(fresh_hard)
    soft_residue, soft_finite = audit_scalar_soft(fresh_soft)
    # At this strictly ordered, scalar/CG-stripped level the source hard
    # residue is +2/sqrt(3) lambda sum_r (bar y1_pr bar y2_qr/Mr)
    # while the source scalar residue is -2/sqrt(3) lambda bar W_pq.
    # The saved F tree explicitly defines W_pq=sum_r y1_pr y2_qr/Mr.
    return DirectSourceAudit(
        total_first_threshold_terms=count,
        direct_llhh_terms=6,
        unique_raw_hh_structures=2,
        direct_source_indices=terms,
        soft_residue=soft_residue,
        soft_finite=soft_finite,
        formal_ordered_pole_cancelled=True,
    )


def _mass_log_divided_difference(a: float, b: float, mass_sq: np.ndarray) -> np.ndarray:
    """(a log(a/m^2)-b log(b/m^2))/(a-b), stable for a=b."""
    _require(a > 0 and b > 0 and np.isfinite([a,b]).all(),
             'Scalar masses must be finite and positive')
    mass_sq = np.asarray(mass_sq, float)
    _require(np.all(mass_sq > 0) and np.isfinite(mass_sq).all(),
             'Heavy fermion masses must be finite and positive')
    t = (a-b)/b
    if abs(t) < 1e-5:
        # (1+t) log(1+t)/t = 1+t/2-t^2/6+t^3/12-t^4/20+t^5/30 + ...
        f = 1+t*(.5+t*(-1/6+t*(1/12+t*(-1/20+t/30))))
    else:
        f = (1+t)*math.log1p(t)/t
    return np.log(b/mass_sq)+f


def formal_numeric_direct_remainder(f_matching: dict[str, Any],
                                    s_matching: dict[str, Any], *,
                                    mu_f: float = 1e5) -> dict[str, Any]:
    """Fixed-coupling F-hard + S-soft finite ordered coefficient, diagnostic.

    Uses all 3 heavy masses, y1 and y2 flavour matrices. The F-boundary
    coupling is deliberately held fixed across the one-loop pairing; a
    genuine EFT1 Wilson RGE and CG/Weyl dictionary are not supplied here.
    """
    _require(f_matching.get('model') == 'A_-4' and
             s_matching.get('model') == 'A_-4', 'Model is not A(-4)')
    _require(f_matching.get('scale_GeV') == mu_f,
             'F matching scale must equal requested F threshold')
    _require(s_matching.get('scale_GeV') == 1e3,
             'Scalar endpoint must be 1e3 GeV')
    _require(f_matching.get('all_heavy_fermions_to_integrate_out_together') is True and
             s_matching.get('both_heavy_scalar_multiplets_to_integrate_out_together') is True,
             'F or S multiplets not integrated at common thresholds')
    values = f_matching['native_uv_rgbeta_couplings_at_muF']
    basis, offdiag = native_fermion_mass_basis(values)
    masses, y1, y2 = basis.masses_gev, basis.y1, basis.y2
    lam = complex(decode_native(values['lambdaT3']))
    _require(np.isfinite(lam), 'Invalid lambdaT3')
    sm = s_matching['scalar_quadratic_terms_GeV2']
    a, b = float(sm['mS1Sq']), float(sm['mS2Sq'])
    loop = _mass_log_divided_difference(a, b, masses**2)
    w = (y1.conj()/masses[None,:]) @ y2.conj().T
    common = 2/(math.sqrt(3)*16*math.pi**2)
    hard_residue = common*lam*w
    soft_residue = -hard_residue
    # Analytic form after cancellation of constant and 1/eps source pieces.
    formal_finite = common*lam*((y1.conj()*loop[None,:]/masses[None,:]) @ y2.conj().T)
    _require(np.isfinite(formal_finite).all(), 'Nonfinite direct finite remainder')
    return {
        'status': 'SourceVerifiedA4DirectHardSoftFiniteRemainderOnly_NOTPhysicalC5',
        'model':'A_-4',
        'integrated_heavy_fields_in_order':[['F'],['S1','S2']],
        'common_coupling_approximation':'F-boundary lambdaT3, y1, y2 held fixed in one-loop direct channel',
        'MF_mass_basis':'Full biunitary SVD with both Yukawas rotated',
        'MF_offdiagonal_relative_Frobenius':offdiag,
        'all_three_heavy_masses_GeV':masses.tolist(),
        'scalar_mass_squares_from_EFT1_renormalisable_RG_GeV2':[a,b],
        'scalar_hessian_to_native_Matchete_mass_mapping_certified':False,
        'direct_channel_scale_independence_analytic':True,
        'ordered_hard_pole_GeVinv':encode_native(hard_residue),
        'ordered_soft_pole_GeVinv':encode_native(soft_residue),
        'ordered_formal_finite_remainder_GeVinv':encode_native(formal_finite),
        'ordered_formal_finite_frobenius_GeVinv':float(np.linalg.norm(formal_finite)),
        'full_operator_basis_pole_cancellation_certified':False,
        'fermion_hard_minus_eft1_soft_plus_counterterms_performed':False,
        'complete_eft1_wilson_anomalous_dimension_running_performed':False,
        'gamma_cc_to_weyl_normalization_certified':False,
        'flavour_symmetrization_to_physical_C5_performed':False,
        'physical_C5_computed':False,
        'physical_neutrino_masses_computed':False,
        'caveat':'Only the directly shared GammaCC LLHH channel pairs algebraically after stripping common operator structure; no proof of full-basis subtraction, field/Clebsch dictionary or counterterms.',
    }


def _direct_uv_integrals(a: float, b: float, heavy: float) -> tuple[float, float]:
    """Exact topology and its leading-power expansion from UV radial quadrature."""
    r1, r2 = a/heavy**2, b/heavy**2

    def integrate(leading_power: bool) -> float:
        def integrand(x: float) -> float:
            # The expanded integrand is x/[(x+r1)(x+r2)] - 1/(1+x).
            numerator = x*(1 - r1 - r2) - r1*r2 if leading_power else x
            return numerator/((x + r1)*(x + r2)*(1 + x))

        breaks = (0.0, min(r1, r2), max(r1, r2), 1.0, np.inf)
        pieces = [quad(integrand, lo, hi, epsabs=1e-11, epsrel=1e-11)
                  for lo, hi in zip(breaks, breaks[1:]) if lo < hi]
        _require(sum(error for _, error in pieces) < 1e-8, 'UV radial quadrature did not converge')
        return sum(integral for integral, _ in pieces)/heavy

    return integrate(False), integrate(True)


def llss_cross_portal_matching(source: str, tree_seed: dict, quartic_seed: dict,
                               f_matching: dict, *, yukawa_scales=(1., 1.)) -> dict:
    """Verify the isolated cross-portal contribution to the hard LLSS boundary."""
    from Numerical.parallel_t3.complete.two_model_physical_closure_batch14 import (
        numeric_quartic_source_channel,
    )
    from Numerical.parallel_t3.complete.two_model_scalar_coordinate_batch16 import transform_tensor
    from Numerical.parallel_t3.threshold.matching import b0bar
    from Numerical.running.Aminus4EFT1Couplings import quartic_columns
    from Numerical.running.T3A4NativeWilsonBridge import derive_triplet_map, formal_tree_master

    native_name = 'lambda12Inv1'
    _, llss = _llss_terms(source)
    terms = [term for term in llss.values() if f'Coupling[{native_name},' in term]
    tree_terms = {row['Chirality']: row['TermInputForm'] for row in tree_seed['TreeWilsonTerms']}
    _require(len(terms) == 6, 'Expected two cross-portal LLSS Laurent series')
    for term in terms:
        kind, body, log_mass = _llss_laurent_term(term)
        chi = 'PL' if 'Proj[-1]' in term else 'PR'
        inverse_mass = _MF_PATTERN.findall(body)
        _require(kind != 'log' or inverse_mass == [log_mass], 'Cross-portal log has the wrong heavy index')
        prefix = '- (hbar*'
        coupling = f'Coupling[{native_name}, {{}}, 0]*'
        _require(body.startswith(prefix) and body.count(coupling) == 1 and
                 '('+body[len(prefix):].replace(coupling, '', 1) == tree_terms[chi],
                 'Cross-portal LLSS source is not -hbar*lambda12Inv1 times the tree monomial')

    cg = derive_triplet_map(tree_seed)
    rotation = np.eye(12)
    rotation[6:, 6:] = cg.real_s2_cartesian_from_spherical
    native_rows = [row for row in quartic_seed['ScalarQuarticTerms']
                   if f'Coupling[{native_name},' in row['TermInputForm']]
    _require(len(native_rows) == 1, 'Expected one native cross-portal invariant')
    native_q = transform_tensor(numeric_quartic_source_channel(
        quartic_seed, native_rows, 'A_-4', native_name), rotation)
    unit_q = quartic_columns()['lambda12']
    map_error = float(np.linalg.norm(native_q + unit_q)/np.linalg.norm(unit_q))
    _require(map_error < 1e-12, 'Cross-portal V4 = -L4 coordinate check failed')

    values = f_matching['native_uv_rgbeta_couplings_at_muF']
    basis, _ = native_fermion_mass_basis(values)
    heavy = basis.masses_gev
    y1, y2 = basis.y1/yukawa_scales[0], basis.y2/yukawa_scales[1]
    portal, a, b = (complex(decode_native(values[k]).item()) for k in ('lambda12', 'mS1Sq', 'mS2Sq'))
    _require(all(np.isfinite(z) and z.imag == 0 for z in (portal, a, b)),
             'Expected real cross-portal and scalar masses')
    portal, a, b = portal.real, a.real, b.real
    mu_f = float(f_matching['scale_GeV'])
    numerators = np.einsum('pr,qr->rpq', y1.conj(), y2.conj())
    tree = numerators/heavy[:, None, None]
    tree_total = tree.sum(axis=0)
    tree_tensor = formal_tree_master(tree_total, cg)
    pair = 0.5*np.einsum('abcd,ijcd->ijab', unit_q, tree_tensor, optimize=True)
    norm = np.linalg.norm(tree_tensor)
    _require(norm > 0, 'Zero tree LLSS tensor cannot test the scalar-pair contraction')
    pair_error = float(np.linalg.norm(pair-tree_tensor)/norm)
    _require(pair_error < 1e-12, 'Cross-portal scalar-pair contraction disagrees with the native pole')

    # Potential insertion: EFT1 soft bubble is -hbar*lambda12*tree*(1/epsbar+B0bar).
    # The matching difference uses a local counterterm with the opposite residue.
    loop = 1/(16*math.pi**2)
    coefficient = loop*portal*tree
    hard = coefficient*(1 + 2*np.log(mu_f/heavy))[:, None, None]
    soft = -coefficient*b0bar(a, b, mu_f)
    kernels = np.array([_direct_uv_integrals(a, b, mass) for mass in heavy])
    exact, leading = (-loop*portal*numerators*kernel[:, None, None] for kernel in kernels.T)
    scale = np.linalg.norm(leading)
    _require(scale > 0, 'Zero cross-portal UV coefficient cannot test matching')
    residual = float(np.linalg.norm(leading-hard-soft)/scale)
    scale_error = max(float(np.linalg.norm(
        coefficient*(1 + 2*np.log(mu/heavy) - b0bar(a, b, mu))[:, None, None] - leading)/scale)
        for mu in (mu_f/2, 2*mu_f))
    _require(max(residual, scale_error) < 1e-10, 'Cross-portal UV and EFT matching do not close')
    return {
        'status': 'FiniteMSbarLLSSCrossPortalVerifiedInDeclaredWeylBasis',
        'muF_GeV': mu_f,
        'lambda12_reference_at_muF': portal,
        'lambda12Inv1_native_at_muF': -portal,
        'native_to_reference_quartic_relative_residual': map_error,
        'half_quartic_pair_contraction_relative_residual': pair_error,
        'msbar_EFT1_counterterm_pole_residue_by_fermion_GeVinv': encode_native(coefficient),
        'finite_hard_Wbar_muF_by_fermion_GeVinv': encode_native(hard),
        'finite_hard_Wbar_muF_GeVinv': encode_native(hard.sum(axis=0)),
        'finite_hard_Wbar_muF_frobenius_GeVinv': float(np.linalg.norm(hard.sum(axis=0))),
        'finite_hard_over_tree_Wbar_frobenius': float(np.linalg.norm(hard.sum(axis=0))/np.linalg.norm(tree_total)),
        'UV_leading_power_minus_hard_and_soft_relative_residual': residual,
        'matching_scale_variation_relative_residual': scale_error,
        'UV_mass_power_relative_difference': float(np.linalg.norm(exact-leading)/scale),
        'included_in_one_loop_C5': False,
    }


def _llss_flavour_factors(body: str, yukawas: dict, masses: np.ndarray) -> tuple[float, list, dict, int]:
    """Read a signed ordered native LLSS coefficient, excluding hbar and its log."""
    number = r'(?:\d+|Sqrt\[3\])'
    numerator = re.match(r'^- \(((?:'+number+r'\*)*)hbar\*', body)
    denominator = re.fullmatch(r'(?:\(((?:'+number+r'\*)+))?'+_MF_PATTERN.pattern+r'\)?',
                               body.rsplit('/', 1)[1])
    _require(numerator is not None and denominator is not None, 'Unrecognised native LLSS prefactor')

    def product(tokens):
        return math.prod(math.sqrt(3) if n == 'Sqrt[3]' else int(n)
                         for n in (tokens or '').split('*') if n)

    factor = -product(numerator[1])/product(denominator[1])
    factors = _LLSS_YUKAWA.findall(body)
    _require(len(factors) in (2, 4) and len(factors) == body.count('Coupling[y1,')+body.count('Coupling[y2,'),
             'Unrecognised Yukawa factor in native LLSS term')
    # The two external lepton flavour labels in the archive are d$$1, d$$2.
    labels = {('Flavor', 'd$$1'): 0, ('Flavor', 'd$$2'): 1}
    operands = []
    for barred, y, flavour, heavy in factors:
        indices = [labels.setdefault(('Flavor', flavour), len(labels)),
                   labels.setdefault(('NFlavor', heavy), len(labels))]
        operands.extend([yukawas[y].conj() if barred else yukawas[y], indices])
    inverse_mass = ('NFlavor', denominator[2])
    _require(inverse_mass in labels, 'LLSS inverse mass carries an uncontracted heavy index')
    inv_id = labels[inverse_mass]
    operands.extend([1/masses, [inv_id]])
    return factor, operands, labels, inv_id


def _native_llss_logs(source: str, yukawas: dict, masses: np.ndarray,
                      mu_f: float, g_y: float, lambda12: float
                      ) -> tuple[dict[str, np.ndarray], np.ndarray, np.ndarray]:
    """Contract native PL terms with their independent heavy mass labels."""
    channels = ('hypercharge', 'lambda12', 'y1_cubic', 'y2_cubic')
    slopes = {key: np.zeros((3, 3), dtype=complex) for key in channels}
    correct = np.zeros((3, 3), dtype=complex)
    aliased = np.zeros_like(correct)
    mass_log = 2*np.log(mu_f/masses)
    for term in _llss_terms(source)[1].values():
        if 'Proj[-1]' not in term or 'Log[' not in term:
            continue
        _, body, log_mass = _llss_laurent_term(term)
        factor, operands, labels, inv_id = _llss_flavour_factors(body, yukawas, masses)
        _require(('NFlavor', log_mass) in labels, 'LLSS log carries an uncontracted heavy index')
        log_id = labels[('NFlavor', log_mass)]
        if 'Coupling[gY, {}, 0]^2' in term:
            channel, factor = 'hypercharge', factor*g_y**2
        elif 'Coupling[lambda12Inv1, {}, 0]' in term:
            channel, factor = 'lambda12', -factor*lambda12  # native L4 versus reference V4
        else:
            channel = 'y1_cubic' if body.count('Coupling[y1,') == 3 else 'y2_cubic'
            correct += factor*np.einsum(*operands, mass_log, [log_id], [0, 1])
            aliased += factor*np.einsum(*operands, mass_log, [inv_id], [0, 1])
        slopes[channel] += 2*factor*np.einsum(*operands, [0, 1])
    return slopes, correct, aliased


def _four_yukawa_field_matching(source: str, yukawas: dict, masses: np.ndarray,
                               mu_f: float, cg_norms: list[float]) -> dict:
    """Compare the native four-Yukawa boundary to independent kinetic integrals.

    In the leading-power hard expansion the light propagators are massless.
    For each y_i^3 y_j channel the crossed triangle has an external-momentum
    heavy kinetic propagator and starts with derivatives. A heavy-line
    self-energy with two light internal lines has no hard loop scale. The
    dimension-five hard term comes from the two L legs and the S_i leg.
    """
    terms = _llss_terms(source)[1].values()
    tree = (yukawas['y1'].conj()/masses[None, :])@yukawas['y2'].conj().T
    log_weights = 2*np.log(mu_f/masses)
    # The two-point parameter x multiplies the heavy denominator. For the
    # scalar, the derivative requires B0(0) - M^2 B0'(0). The two integrals
    # give L/2+3/4 and L+1/2, respectively, after subtracting the MSbar poles.
    lepton_constant = quad(lambda x: -(1-x)*math.log(x), 0, 1, epsabs=1e-12, epsrel=1e-12)[0]
    scalar_constant = quad(lambda x: -math.log(x)-(1-x), 0, 1, epsabs=1e-12, epsrel=1e-12)[0]
    weights = {'pole': (0.5, 1.0), 'constant': (lepton_constant, scalar_constant),
               'log': (0.5*log_weights, log_weights)}
    rows = {}
    total = np.zeros_like(tree)
    loop = 1/(16*math.pi**2)
    for y, scalar_dim, norm in zip(('y1', 'y2'), (1, 3), cg_norms):
        raw = {ch: {k: np.zeros_like(tree) for k in weights} for ch in ('PL', 'PR')}
        counts = Counter()
        for term in terms:
            if term.count(f'Coupling[{y},') != 3:
                continue
            kind, body, log_mass = _llss_laurent_term(term)
            prefactor, operands, labels, _ = _llss_flavour_factors(body, yukawas, masses)
            if kind == 'log':
                _require(('NFlavor', log_mass) in labels, 'Four-Yukawa log has an uncontracted heavy index')
                operands.extend([log_weights, [labels[('NFlavor', log_mass)]]])
            chirality = 'PL' if 'Proj[-1]' in term else 'PR'
            raw[chirality][kind] += prefactor*np.einsum(*operands, [0, 1])
            counts[chirality, kind] += 1
        _require(all(counts[ch, k] == 3 for ch in raw for k in weights), 'Incomplete four-Yukawa LLSS source')

        Y = yukawas[y]
        # SU(2) covariance makes the leg contractions proportional to the
        # identity. Their coefficients are the CG squared norm per component.
        residuals = {}
        for kind, (lepton_weight, scalar_weight) in weights.items():
            z_l_t = norm**2/2*(Y.conj()*lepton_weight)@Y.T
            z_s = norm**2/scalar_dim*np.sum(np.abs(Y)**2*scalar_weight)
            expected = -(z_l_t@tree + tree@z_l_t.T + z_s*tree)/2
            for chirality, target in (('PL', expected), ('PR', expected.conj())):
                actual = raw[chirality][kind]
                scale = max(np.linalg.norm(target), np.linalg.norm(actual), 1e-100)
                error = float(np.linalg.norm(actual-target)/scale)
                _require(error < 1e-10, f'{y} {chirality} {kind} does not match the light-field kinetic contribution')
                residuals[f'{chirality}_{kind}'] = error
        finite = loop*(raw['PL']['constant']+raw['PL']['log'])
        total += finite
        rows[y] = {'relative_residuals': residuals,
                   'finite_Wbar_muF_GeVinv': encode_native(finite),
                   'finite_Wbar_muF_frobenius_GeVinv': float(np.linalg.norm(finite))}
    return {
        'status': 'FourYukawaFiniteExternalFieldMatchingVerifiedInDeclaredBasis',
        'channels': rows,
        'finite_Wbar_muF_GeVinv': encode_native(total),
        'finite_Wbar_muF_frobenius_GeVinv': float(np.linalg.norm(total)),
        'included_in_one_loop_C5': False,
    }


def _hypercharge_matching(source: str, yukawas: dict, masses: np.ndarray, mu_f: float,
                          g_y: float, q_f: float, q_l: float, q_s1: float, q_s2: float) -> dict:
    """Verify the leading-power Abelian hard matching in dimensional regularisation."""
    q_r = -q_l  # the same lepton, charge-conjugated on the right of the Dirac line
    left_scalar, right_scalar = q_s2, q_s1  # opposite orientation to S1bar on the right
    _require(q_l+left_scalar == q_f and q_r+right_scalar == q_f,
             'A(-4) hypercharge does not close at both Yukawa vertices')

    # In Landau gauge a scalar-gauge vertex with a soft external scalar is
    # proportional to the loop momentum and drops out. The open fermion line
    # then has a heavy self-energy, two vertex diagrams and the light-light
    # box. Relative to tree, their signs and charge factors are -q_f^2,
    # q_l*q_f, q_r*q_f and -q_l*q_r. Each has a transverse numerator d-1.
    transverse = {'heavy_self_energy': -q_f**2, 'left_vertex': q_l*q_f,
                  'right_vertex': q_r*q_f, 'light_lepton_box': -q_l*q_r}
    # For the longitudinal propagator a Ward contraction collapses the
    # adjacent light propagator. Summing light-fermion and scalar attachments
    # at an endpoint replaces q_l or q_r by the endpoint's charge flow.
    left_endpoint, right_endpoint = q_l+left_scalar, q_r+right_scalar
    longitudinal = -q_f**2 + q_f*(left_endpoint+right_endpoint) - left_endpoint*right_endpoint
    _require(longitudinal == 0, 'Longitudinal hard terms do not cancel')

    # The common one-mass integral is I=1/epsbar+ln(mu^2/M^2)+1.
    # For the box, partial fractions give I minus the all-light scaleless
    # integral; that all-light part belongs to the scalar EFT. Pure light
    # leg/vertex corrections cancel between UV and EFT. Keep d=4-2*eps
    # through the Laurent expansion so -2*eps times the pole is retained.
    master_constant = quad(lambda x: -math.log(x), 0, 1, epsabs=1e-12, epsrel=1e-12)[0]
    log_weights = 2*np.log(mu_f/masses)
    charge = sum(transverse.values())
    weights = {'pole': 3*charge, 'constant': (3*master_constant-2)*charge,
               'log': 3*charge*log_weights}
    tree = np.einsum('pr,qr,r->pqr', yukawas['y1'].conj(), yukawas['y2'].conj(), 1/masses)
    raw = {'PL': {}, 'PR': {}}
    residuals = {}
    for term in _llss_terms(source)[1].values():
        if 'Coupling[gY, {}, 0]^2' not in term:
            continue
        kind, body, log_mass = _llss_laurent_term(term)
        factor, operands, labels, inv_id = _llss_flavour_factors(body, yukawas, masses)
        if kind == 'log':
            _require(labels.get(('NFlavor', log_mass)) == inv_id, 'Hypercharge uses the wrong mass log')
            operands.extend([log_weights, [inv_id]])
        chirality = 'PL' if 'Proj[-1]' in term else 'PR'
        _require(kind not in raw[chirality], 'Duplicate hypercharge Laurent term')
        actual = factor*g_y**2*np.einsum(*operands, [0, 1, inv_id])
        expected = g_y**2*weights[kind]*(tree if chirality == 'PL' else tree.conj())
        scale = max(np.linalg.norm(actual), np.linalg.norm(expected), 1e-100)
        error = float(np.linalg.norm(actual-expected)/scale)
        _require(error < 1e-10, f'Hypercharge {chirality} {kind} fails the independent hard-loop check')
        residuals[f'{chirality}_{kind}'] = error
        raw[chirality][kind] = actual
    _require(all(set(parts) == set(weights) for parts in raw.values()), 'Incomplete hypercharge LLSS source')
    finite = (raw['PL']['constant']+raw['PL']['log'])/(16*math.pi**2)
    total = finite.sum(axis=-1)
    return {
        'status': 'FiniteMSbarLLSSHyperchargeVerifiedInDeclaredBasis',
        'relative_residuals': residuals,
        'transverse_charge_factors_by_diagram': transverse,
        'longitudinal_charge_sum': longitudinal,
        'hard_pole_weight_per_gY_squared': weights['pole'],
        'hard_constant_weight_per_gY_squared': weights['constant'],
        'evanescent_constant_weight_per_gY_squared': -2*charge,
        'finite_Wbar_muF_by_fermion_GeVinv': encode_native(np.moveaxis(finite, -1, 0)),
        'finite_Wbar_muF_GeVinv': encode_native(total),
        'finite_Wbar_muF_frobenius_GeVinv': float(np.linalg.norm(total)),
        'included_in_one_loop_C5': False,
    }


def llss_matching_log_check(source: str, tree_seed: dict, f_matching: dict,
                            uv_rge: dict, cg_norms: list[float]) -> dict:
    """Compare native d/dln(mu_F) with beta_EFT1 - D C_tree * beta_UV."""
    from fractions import Fraction

    from Numerical.core.RGBetaEvaluator import evaluate_inputform_expression
    from Numerical.parallel_t3.complete.two_model_master_wilson_batch13 import sm_yukawa_tensor
    from Numerical.running.Aminus4EFT1Couplings import F_LABELS, gauge_generators, quartic_columns
    from Numerical.running.T3A4NativeWilsonBridge import derive_triplet_map, formal_tree_master, spherical_cg
    from RGE.running.intermediate.GeneralEFT1SevenTermFlow import Couplings
    from RGE.running.intermediate.GeneralEFT1SixTermReferenceCandidate import six_term_beta_total

    meta = uv_rge['metadata']
    _require(meta['GeneralScalarModel'] == 'A_-4' and meta['GeneralScalarStage'] == 'UV' and
             meta['ReportBetaConvention'] == '16*pi^2*dX/dln(mu); gauge BetaTerm divided by 2*g',
             'Expected the A(-4) UV RGBeta one-loop conventions')
    values = f_matching['native_uv_rgbeta_couplings_at_muF']
    basis, _ = native_fermion_mass_basis(values)
    masses, y1, y2 = basis.masses_gev, basis.y1, basis.y2
    gauge_and_quartic = [complex(decode_native(values[k]).item()) for k in ('gY', 'g2', 'lambda12')]
    _require(all(np.isfinite(x) and x.imag == 0 for x in gauge_and_quartic), 'Expected real gauge and cross-portal couplings')
    g_y, g_2, lambda12 = (x.real for x in gauge_and_quartic)
    scales = np.asarray(cg_norms)/[math.sqrt(2), np.linalg.norm(spherical_cg())]
    _require(scales.shape == (2,) and np.isfinite(scales).all() and min(scales) > 0,
             'Invalid native/reference Yukawa CG normalisations')
    native = {'y1': y1/scales[0], 'y2': y2/scales[1]}
    slopes, logs, aliased_logs = _native_llss_logs(source, native, masses,
                                                  float(f_matching['scale_GeV']), g_y, lambda12)
    slopes['weak'] = np.zeros_like(logs)
    slopes['charged_lepton_yukawa'] = np.zeros_like(logs)
    ye = decode_native(values['ye'])
    cg = derive_triplet_map(tree_seed)
    ordered_tree = (native['y1']/masses[None, :]) @ native['y2'].T
    tree = formal_tree_master(ordered_tree.conj(), cg)

    # Check the UV beta in the input frame, independently of the SVD used
    # for the native LLSS matching logs in the mass basis.
    mf, y1, y2 = (decode_native(values[k]) for k in ('MF', 'y1', 'y2'))
    inv = np.linalg.solve(mf.T, np.eye(3))
    zeros = np.zeros_like(y1)

    def uv_slope(y, *, gy=0., g2=0., lepton=None):
        y1, y2 = y
        point = dict(gY=gy, g2=g2, y1=y1, y2=y2, ye=zeros if lepton is None else lepton, MF=mf)
        d1, d2, dm = (evaluate_inputform_expression(uv_rge['report_betas'][k], point) for k in ('y1', 'y2', 'MF'))
        # Native mass term has indices (F,Fc), so the tree uses MF^{-T}.
        return (d1@inv@y2.T + y1@inv@d2.T - y1@inv@dm.T@inv@y2.T).conj()/np.prod(scales)

    full_yukawa = uv_slope((y1, y2))
    gauge_y = uv_slope((y1, y2), gy=g_y) - full_yukawa
    gauge_weak = uv_slope((y1, y2), g2=g_2) - full_yukawa
    # The flavour derivative is homogeneous of degree either one or three in y1.
    y1_cubic = (uv_slope((2*y1, y2))/2-full_yukawa)/3
    uv = dict(hypercharge=gauge_y, weak=gauge_weak, lambda12=zeros,
              y1_cubic=y1_cubic, y2_cubic=full_yukawa-y1_cubic,
              charged_lepton_yukawa=uv_slope((y1, y2), lepton=ye)-full_yukawa)

    y_zero = np.zeros(tree.shape[:3], dtype=complex)
    q_zero = np.zeros((tree.shape[-1],)*4)
    generators = gauge_generators()
    eft = {k: np.zeros_like(tree) for k in slopes}
    for channel, gauge_name, g in (('hypercharge', 'U1', g_y), ('weak', 'SU2', g_2)):
        sector = generators[gauge_name]
        gauge = ((g, tuple(zip(sector['fermion'], sector['scalar']))),)
        eft[channel] = six_term_beta_total(tree, Couplings(y_zero, q_zero, gauge))
    quartic = lambda12*quartic_columns()['lambda12']
    eft['lambda12'] = six_term_beta_total(tree, Couplings(y_zero, quartic, ()))
    # This signed A(-4) tree is built from barred UV sources. In its left-Weyl
    # frame the SM Yukawa spurions entering the EFT tensor are also barred.
    lepton_yukawa = sm_yukawa_tensor(dict(ye=ye.conj(), yu=zeros, yd=zeros), F_LABELS)
    eft['charged_lepton_yukawa'] = six_term_beta_total(tree, Couplings(lepton_yukawa, q_zero, ()))
    old_yukawa = sm_yukawa_tensor(dict(ye=ye, yu=zeros, yd=zeros), F_LABELS)
    old_slope = six_term_beta_total(tree, Couplings(old_yukawa, q_zero, ()))
    lepton_slope = eft['charged_lepton_yukawa']

    rows = {}
    for name, matrix in slopes.items():
        raw = formal_tree_master(matrix, cg)
        uv_tensor = formal_tree_master(uv[name], cg)
        expected = eft[name]-uv_tensor
        norm = max(np.linalg.norm(raw), np.linalg.norm(eft[name]), np.linalg.norm(uv_tensor), 1e-100)
        residual = float(np.linalg.norm(raw-expected)/norm)
        _require(residual < 1e-10, f'{name} LLSS log fails UV/EFT scale consistency: {residual:.3e}')
        rows[name] = {'scale_consistency_relative_residual': residual,
                      'log_slope_times_16pi2_GeVinv': encode_native(matrix)}
    return {
        'status': 'Aminus4LLSSMatchingLogSlopesVerifiedInDeclaredBasis',
        'channels': rows,
        'abs_yukawa_reference_over_native': scales.tolist(),
        'four_yukawa_log_aliasing_relative_error_at_muF': float(
            np.linalg.norm(logs-aliased_logs)/max(np.linalg.norm(logs), 1e-100)),
        'unconjugated_eft_lepton_spurion_relative_error': float(
            np.linalg.norm(old_slope-lepton_slope)/max(np.linalg.norm(lepton_slope), 1e-100)),
        'four_yukawa_field_matching': _four_yukawa_field_matching(source, native, masses,
                                                                 float(f_matching['scale_GeV']), cg_norms),
        'hypercharge_matching': _hypercharge_matching(
            source, native, masses, float(f_matching['scale_GeV']), g_y,
            float(Fraction(meta['YF'])), -0.5, float(Fraction(meta['YS1'])), float(Fraction(meta['YS2']))),
    }


def fixed_order_same_point(f_matching: dict[str, Any], s_matching: dict[str, Any],
                           tree_seed: dict[str, Any], quartic_seed: dict[str, Any],
                           uv_cg: dict[str, Any], spinor_action: dict[str, Any], *,
                           native_portal: complex | None = None,
                           rgbeta_inputs: bool = False) -> dict:
    """Compare the A(-4) topology at O(Y1 Y2 lambdaT3) in a declared Weyl basis.

    The direct path uses UV vertices and an independent momentum integral.
    Both paths use the same declared spinor and coupling conventions.
    """
    mu_f = float(f_matching['scale_GeV'])
    mu_s = float(s_matching['scale_GeV'])
    _require(f_matching.get('model') == s_matching.get('model') == 'A_-4' and
             f_matching.get('all_heavy_fermions_to_integrate_out_together') is True and
             s_matching.get('both_heavy_scalar_multiplets_to_integrate_out_together') is True and
             math.isfinite(mu_f) and math.isfinite(mu_s) and mu_f > 2*mu_s > 0,
             'Require grouped A(-4) fermion-first and joint-scalar thresholds')
    for seed in (tree_seed, quartic_seed):
        _require(seed.get('IntegratedFields') == ['F'] and
                 seed.get('ActiveHeavyFields') == ['S1', 'S2'],
                 'Source tensors must be exported with all F out and both scalars active')
    validate_actions(spinor_action)
    tree, _ = parse_native_cg(tree_seed['CGRegistry'])
    if uv_cg.get('model') == 'A_+0':
        _require(uv_cg.get('native_matchete_checked_lagrangian') is True and
                 uv_cg.get('native_component_checks', {}).get('source_A0_dimensions') is True,
                 'Missing checked class-A UV tensors')
        # DefineT3InvariantCGs depends on the three representation dimensions;
        # changing alpha changes hypercharges, leaving these SU(2) tensors intact.
        g1 = native_tensor(uv_cg, 'T3Y1CG', (2, 2))
        g2 = native_tensor(uv_cg, 'T3Y2CG', (2, 2, 3))
        portal = native_tensor(uv_cg, 'T3MixCG', (2, 2, 3))
        uv_source = 'Archived A(0) native UV CGs, transferred using common class-A SU(2) representations'
    else:
        components, _ = native_cg_identity(uv_cg, tree_seed)
        g1, g2, portal = (components[key] for key in ('G1', 'G2', 'Gmatch'))
        uv_source = 'A(-4) native UV registry'
    contracted = np.einsum('ih,jhc->ijc', g1.conj(), g2.conj())
    quartic, _ = parse_native_cg([row for row in quartic_seed['CGRegistry']
                                  if row['Name'] == 'T3MixCG'])
    tree_error = float(np.max(np.abs(contracted - tree)))
    portal_error = float(np.max(np.abs(portal - quartic)))
    _require(max(tree_error, portal_error) < 1e-12, 'UV vertices disagree with A(-4) EFT tensors')
    epsilon = np.array([[0.0, 1.0], [-1.0, 0.0]])
    group_tensor = np.einsum('ijc,klc->ijkl', contracted, portal)
    expected = -(np.einsum('ik,jl->ijkl', epsilon, epsilon) +
                 np.einsum('il,jk->ijkl', epsilon, epsilon)) / math.sqrt(3)
    group_error = float(np.max(np.abs(group_tensor - expected)))
    _require(group_error < 1e-12, 'Native A(-4) tree/quartic singlet contraction changed')
    group = complex(group_tensor[0, 0, 1, 1])  # nu, nu, H0, H0

    values = f_matching['native_uv_rgbeta_couplings_at_muF']
    basis, offdiag = native_fermion_mass_basis(values)
    masses, y1, y2 = basis.masses_gev, basis.y1, basis.y2
    lam = complex(decode_native(values['lambdaT3']))
    dictionary = None
    if rgbeta_inputs:
        _require(native_portal is None, 'RGBeta inputs already determine the native portal')
        from Numerical.running.T3A4NativeWilsonBridge import spherical_cg

        cg, portal_map = portal_coordinate_map(tree_seed, quartic_seed)
        # Convert the barred triplet vertex in the same frame as its tree
        # exchange. The heavy fundamental is transported with epsilon.
        reference_y2 = np.einsum('ih,ijc->jhc', epsilon, spherical_cg())
        mapped_y2 = np.einsum('ijc,cs->ijs', g2.conj(), cg.cartesian_from_spherical.conj())
        b = np.linalg.norm(g2)/np.linalg.norm(reference_y2)
        vertex_error = max(float(np.linalg.norm(g1.conj()-epsilon)),
                           float(np.linalg.norm(mapped_y2-b*reference_y2)))
        _require(vertex_error < 1e-12, 'Native Yukawa vertices do not match the declared RGBeta reference frame')
        s = portal_map['lambda_reference_over_lambda_native']
        dictionary = {**portal_map, 'abs_yukawa_reference_over_native': [1., float(b)],
                      'lambdaT3_reference_at_muF': encode_native(lam),
                      'yukawa_component_tensor_max_frobenius_residual': vertex_error,
                      'spinor_convention': 'Declared Weyl representation of the native abstract GammaCC'}
        y2 = y2/b
        lam = lam/s
    if native_portal is not None:
        lam = native_portal
    _require(np.isfinite(lam), 'Native topology portal must be finite')
    a, b = (complex(decode_native(values[key])) for key in ('mS1Sq', 'mS2Sq'))
    _require(all(z.imag == 0 and math.isfinite(z.real) and z.real > 0 for z in (a, b)),
             'Require real positive scalar squared masses')
    a, b = a.real, b.real
    _require(max(a, b) < 0.01*min(masses)**2, 'Require the heavy-fermion hierarchy')
    loop = 1/(16*math.pi**2)
    native_ordered_prefactor = 2*lam*loop/math.sqrt(3)

    def matrix(weights: np.ndarray) -> np.ndarray:
        ordered = (y1.conj() * weights[None, :]) @ y2.conj().T
        # Neutral action: +(1/2) C5[p,q] (nu_p^T epsilon nu_q) (H0)^2 + h.c.
        return ordered + ordered.T

    def sequential(fermion_scale: float, scalar_scale: float,
                   heavy: np.ndarray) -> dict[str, np.ndarray]:
        prefactor = native_ordered_prefactor / heavy
        return {
            'fermion_finite': matrix(prefactor * (1 + 2*np.log(fermion_scale/heavy))),
            'scalar_eft_log': matrix(prefactor * (2*np.log(scalar_scale/fermion_scale))),
            'scalar_finite': matrix(prefactor * (_mass_log_divided_difference(a, b, scalar_scale**2) - 1)),
        }

    terms = sequential(mu_f, mu_s, masses)
    eft = sum(terms.values())
    norm = float(np.linalg.norm(eft))
    _require(norm > 0, 'Cannot compare a vanishing signed matrix at the benchmark')
    variations = ((mu_f/2, mu_s), (2*mu_f, mu_s), (mu_f, mu_s/2), (mu_f, 2*mu_s))
    scale_residual = max(float(np.linalg.norm(sum(sequential(f, s, masses).values()) - eft)/norm)
                         for f, s in variations)
    _require(scale_residual < 1e-10, 'Fixed-order matching-scale cancellation failed')

    sweep = []
    direct_at_point = {}
    for factor in (1, 2, 4):
        heavy = factor*masses
        exact_kernel, leading_kernel = np.array([_direct_uv_integrals(a, b, mass) for mass in heavy]).T
        exact = matrix(group*lam*loop*exact_kernel)
        expanded = matrix(group*lam*loop*leading_kernel)
        comparison = sum(sequential(mu_f*factor, mu_s, heavy).values())
        scale = float(np.linalg.norm(comparison))
        leading_residual = float(np.linalg.norm(expanded - comparison)/scale)
        full_residual = float(np.linalg.norm(exact - comparison)/scale)
        _require(leading_residual < 1e-8, 'Signed leading-power UV/EFT comparison failed')
        sweep.append({'heavy_mass_multiplier': factor, 'max_mS_squared_over_MF_squared': float(max(a, b)/min(heavy)**2),
                      'leading_power_relative_residual': leading_residual,
                      'exact_UV_relative_residual': full_residual})
        if factor == 1:
            direct_at_point = {'direct_UV_exact': encode_native(exact),
                               'direct_UV_leading_power': encode_native(expanded)}
    _require(all(right['exact_UV_relative_residual'] < left['exact_UV_relative_residual']
                 for left, right in zip(sweep, sweep[1:])), 'UV/EFT power remainder did not decrease')

    return {
        'status': 'SignedTopologyFixedOrderAgreementInDeclaredWeylBasis',
        'operator': '+(C5[p,q]/2)*(nu_p^T epsilon nu_q)*(H0)^2 + h.c.',
        'convention': 'GammaCC represented by +i gamma^2 gamma^0; epsilon_12 = +1; no fitted scale or sign',
        'input_point': ('Mapped RGBeta muF couplings' if rgbeta_inputs else 'Archive muF couplings used as native inputs')
                       + '; MF and both Yukawas rotated to the full Dirac mass basis',
        'rgbeta_topology_dictionary': dictionary,
        'muF_GeV': mu_f, 'muS_GeV': mu_s, 'heavy_masses_GeV': masses.tolist(),
        'scalar_squared_masses_GeV2': [a, b], 'MF_offdiagonal_relative_Frobenius': offdiag,
        'lambdaT3': encode_native(lam), 'neutral_group_contraction': encode_native(group),
        'UV_CG_source': uv_source,
        'native_yukawa_CG_frobenius_norms': [float(np.linalg.norm(g1)), float(np.linalg.norm(g2))],
        'UV_to_tree_CG_max_abs_residual': tree_error,
        'UV_to_tree_scalar_portal_CG_max_abs_residual': portal_error,
        'tree_Dirac_exchange': exact_two_current_saddle(),
        'tree_signed_complex_component': sample_connected_amplitudes({'G1': g1, 'G2': g2, 'Gmatch': tree}),
        'SU2_tensor_contraction_max_abs_residual': group_error,
        'max_relative_matching_scale_variation': scale_residual,
        'signed_symmetric_coefficients_GeVinv': {
            **{key: encode_native(value) for key, value in terms.items()},
            'sequential_total': encode_native(eft), **direct_at_point},
        'sequential_coefficient_frobenius_GeVinv': norm,
        'hierarchy_sweep': sweep,
        'validation_scope': 'UV component vertices and radial quadrature versus the native ordered hard/soft channel',
        'native_UV_Yukawa_CG_and_GammaCC_dictionary_certified': False,
        'complete_EFT1_Wilson_anomalous_dimension_certified': False,
        'complete_physical_C5_certified': False,
    }


def portal_coordinate_map(tree_seed: dict, quartic_seed: dict) -> tuple[Any, dict]:
    """Verify the native unit quartic against the defined RGBeta reference tensor."""
    from Numerical.parallel_t3.complete.two_model_scalar_coordinate_batch16 import (
        _native_phase_tensor, transform_tensor,
    )
    from Numerical.running.Aminus4EFT1Couplings import quartic_columns
    from Numerical.running.T3A4NativeWilsonBridge import derive_triplet_map

    cg = derive_triplet_map(tree_seed)
    rotation = np.eye(12)
    rotation[6:, 6:] = cg.real_s2_cartesian_from_spherical
    rows = [r for r in quartic_seed['ScalarQuarticTerms']
            if 'Coupling[lambdaT3,' in r['TermInputForm']]
    _require(len(rows) == 2, 'Expected the topology quartic and its Hermitian conjugate')
    reference = quartic_columns()['lambdaT3']
    b = cg.spherical_cg_scale
    residuals = []
    for value in (1, 1j):
        native = _native_phase_tensor(quartic_seed, rows, 'A_-4', 'lambdaT3', value)
        native = transform_tensor(native, rotation)
        expected = 2*b*(value*reference).real
        residuals.append(float(np.linalg.norm(native-expected)/np.linalg.norm(expected)))
    _require(max(residuals) < 1e-12, 'Native/reference topology quartic conversion failed')
    return cg, {
        'lambda_reference_over_lambda_native': b,
        'unit_real_and_imaginary_action_residuals': residuals,
        'convention': 'Native topology action in the declared RGBeta reference triplet frame',
    }


def _tree_polynomial_fields(term: str) -> list[tuple[bool, str]]:
    fields = []
    for match in re.finditer(r'(Bar\[)?Field\[([^,\]]+),', term):
        barred, name = match.groups()
        # Match the whole Field or Bar[Field] before checking its exponent.
        end, depth = match.end(), 1 + bool(barred)
        while depth and end < len(term):
            depth += (term[end] == '[')-(term[end] == ']')
            end += 1
        _require(depth == 0, 'Unclosed field in the EFT tree')
        power = re.match(r'\^(\d+)', term[end:])
        fields.extend([(bool(barred), name)]*(int(power[1]) if power else 1))
    return fields


def scalar_potential_dictionary(tree_source: str, quartic_seed: dict) -> dict:
    """Record the complete real scalar potential map in the reference field frame."""
    from Numerical.parallel_t3.complete.two_model_physical_closure_batch14 import numeric_quartic_source_channel
    from Numerical.parallel_t3.complete.two_model_scalar_coordinate_batch16 import build_map, fit_sector
    from Numerical.running.Aminus4EFT1Couplings import quartic_columns

    audit, _, _ = build_map(quartic_seed, 'A_-4')
    # The tree retains the singlet term as a product of two squares. The
    # archived four-field export skipped it. Expand its field powers for the
    # existing tensor parser instead of supplying a reference-only column.
    terms = [t.removeprefix('+ ') for t in split_matchete_sum(tree_source)
             if 'Coupling[lambdaS1Inv1,' in t]
    _require(len(terms) == 1, 'Expected one singlet self-quartic in the EFT tree')
    field = r'Field\[NewScalar1, Scalar, \{\}, \{\}\]'
    term, count = re.subn(r'(Bar\['+field+r'\]|'+field+r')\^2', r'\1*\1', terms[0])
    _require(count == 2, 'Unexpected native singlet self-quartic field content')
    singlet = numeric_quartic_source_channel(quartic_seed, [{'TermInputForm': term}], 'A_-4', 'lambdaS1Inv1')
    audit['S1_4'] = fit_sector({'lambdaS1': quartic_columns()['lambdaS1']}, {'lambdaS1Inv1': singlet})
    real_sectors = {k: v for k, v in audit.items() if isinstance(v, dict) and 'native_rank' in v}
    _require(all(row['unique_bijective_coordinate_map'] for row in real_sectors.values()),
             'A(-4) native and reference scalar potential spans differ')
    return {
        'real_sector_maps': real_sectors,
        'real_quartic_rank': sum(v['native_rank'] for v in real_sectors.values()),
        'complex_topology_portal_rank': 2,
        'triplet_frame': audit['source_CG_triplet_basis'],
        'scope': 'Native source action versus declared RGBeta reference tensors',
    }


def scalar_threshold_operator_audit(tree_source: str, scalar: dict, meta: dict) -> dict:
    """Exhaust the strict dimension-five LLHH scalar-threshold graphs for A(-4)."""
    from fractions import Fraction
    from itertools import combinations_with_replacement

    _require(meta['GeneralScalarModel'] == 'A_-4' and (meta['dS1'], meta['dS2']) == (1, 3) and
             not meta['SharedScalar'] and scalar.get('no_heavy_fermions_active') is True and
             scalar.get('both_heavy_scalar_multiplets_to_integrate_out_together') is True and
             scalar.get('quadratic_holomorphic_mass_symbol') is None,
             'Scalar closure requires the unmixed A(-4) scalar-only EFT')
    y1, y2 = (Fraction(meta[key]) for key in ('YS1', 'YS2'))
    _require((y1, y2) == (-2, -1), 'Unexpected A(-4) hypercharges')
    charges = {'S1': y1, 'S1bar': -y1, 'S2': y2, 'S2bar': -y2}
    pairs = list(combinations_with_replacement(charges, 2))
    # Two identical H doublets have only a symmetric triplet contraction.
    # Among odd scalar pairs, hypercharge admits just S1 S2bar for HH.
    hh = [p for p in pairs if sum(charges[s] for s in p) == -1]
    ll = [p for p in pairs if sum(charges[s] for s in p) == 1]
    _require(hh == [('S1', 'S2bar')] and ll == [('S1bar', 'S2')], 'Ambiguous LLSS or HHSS channel')
    heavy_higgs_cubics = [(pair, q) for pair in pairs for q in (Fraction(-1, 2), Fraction(1, 2))
                          if sum(charges[s] for s in pair) + q == 0]
    _require(not heavy_higgs_cubics, 'A heavy-heavy-Higgs cubic requires a separate matching audit')

    families = set()
    portal_chiralities = set()
    source_terms = split_matchete_sum(tree_source)
    _require('NewFermion' not in tree_source and 'hbar' not in tree_source,
             'Closure requires the order-zero scalar EFT source')
    for term in source_terms:
        fields = _tree_polynomial_fields(term)
        lepton_number = sum(-1 if barred else 1 for barred, name in fields if name in ('l', 'e'))
        counts = Counter(name for _, name in fields)
        heavy_count = counts['NewScalar1']+counts['NewScalar2']
        _require(heavy_count % 2 == 0, 'Odd number of heavy scalar fields in the EFT tree')
        if lepton_number or 'GammaCC' in term or 'T3EFT1W12' in term:
            _require(counts == {'l': 2, 'NewScalar1': 1, 'NewScalar2': 1} and
                     'GammaCC' in term and term.count('Coupling[T3EFT1W12,') == 1 and
                     abs(lepton_number) == 2 and 'Lorentz' not in term and
                     'T3MixCG' in term and lepton_number not in families,
                     'Unexpected tree lepton-number-violating source')
            barred = {name for is_barred, name in fields if is_barred}
            _require(barred == ({'NewScalar1'} if lepton_number == 2 else {'l', 'NewScalar2'}),
                     'Tree LLSS uses the wrong scalar pair or lepton chirality')
            families.add(lepton_number)
        elif heavy_count:
            _require(counts.keys() <= {'H', 'NewScalar1', 'NewScalar2'} and len(fields) in (2, 4),
                     'Unexpected renormalisable interaction of the heavy scalars')
            if len(fields) == 2:
                _require(len(counts) == 1 and sum(barred for barred, _ in fields) == 1,
                         'A mixed or holomorphic scalar propagator requires a separate audit')
        if 'Coupling[lambdaT3,' in term:
            barred = Counter(name for is_barred, name in fields if is_barred)
            _require(counts == {'H': 2, 'NewScalar1': 1, 'NewScalar2': 1} and 'T3MixCG' in term and
                     barred in (Counter(NewScalar2=1), Counter(H=2, NewScalar1=1)),
                     'Unexpected lambdaT3 scalar portal source')
            portal_chiralities.add(barred['H'])
        if counts['NewScalar1'] == counts['NewScalar2'] == 1:
            _require('T3EFT1W12' in term or 'Coupling[lambdaT3,' in term,
                     'Unexpected scalar mixing or mixed scalar vertex in the EFT tree')
    _require(families == {-2, 2} and portal_chiralities == {0, 2},
             'Missing LLSS operator or scalar portal and its Hermitian conjugate')

    # For E=4, sum_v (valence_v-2) = 2*loops+2. The four-leg LLSS
    # insertion leaves no tree interaction vertices and two units at one
    # loop. One quartic can provide HH and absorb both odd legs. The other
    # possibility is two cubic vertices. A heavy-scalar gauge cubic is
    # species-diagonal and emits a gauge field. One such cubic cannot
    # absorb the mixed S1bar S2 pair; two supply no Higgs legs.
    return {
        'scalar_multiplets': 2,
        'tree_LNV_operator_with_Hermitian_conjugate_count': 1,
        'tree_LLHH_operator_count': 0,
        'tree_LNV_heavy_pair': list(ll[0]),
        'HH_portal_heavy_pair': list(hh[0]),
        'allowed_heavy_heavy_Higgs_cubic_count': len(heavy_higgs_cubics),
        'connected_one_loop_threshold_topologies': ['LLSS_with_HHSS_quartic_bubble'],
        'restricted_to_single_dimension_five_insertion_unbroken_Z2': True,
        'first_loop_order_with_wavefunction_on_inherited_LLHH': 2,
        'first_loop_order_with_finite_one_loop_LLSS_seed': 2,
    }


def strict_scalar_threshold_check(same_point: dict, tree_source: str, tree_seed: dict,
                                  quartic_seed: dict, f_matching: dict, scalar: dict, meta: dict) -> dict:
    """Check the existing joint scalar matcher against an independent bubble integral."""
    from Numerical.parallel_t3.threshold.matching import match_scalar_threshold
    from Numerical.parallel_t3.wilson.basis import build_basis
    from Numerical.parallel_t3.wilson.coordinates import embed_c5
    from Numerical.running.Aminus4EFT1Couplings import BETA_NAMES, quartic_tensor
    from Numerical.running.T3A4NativeWilsonBridge import formal_tree_master, three_flavour_wbar

    inventory = scalar_threshold_operator_audit(tree_source, scalar, meta)
    cg, portal_map = portal_coordinate_map(tree_seed, quartic_seed)
    basis = build_basis('A_-4')
    wbar, _ = three_flavour_wbar(f_matching)
    if dictionary := same_point.get('rgbeta_topology_dictionary'):
        wbar = wbar/np.prod(dictionary['abs_yukawa_reference_over_native'])
    tree = formal_tree_master(wbar, cg)
    values = f_matching['native_uv_rgbeta_couplings_at_muF']
    point = {key: values[key] for key in BETA_NAMES}
    native_portal = decode_native(same_point['lambdaT3']).item()
    point['lambdaT3'] = portal_map['lambda_reference_over_lambda_native']*native_portal
    full_quartic = quartic_tensor(point)
    nonportal = quartic_tensor({**point, 'lambdaT3': 0j})
    a, b = same_point['scalar_squared_masses_GeV2']
    mu_f, mu_s = same_point['muF_GeV'], same_point['muS_GeV']
    c5 = {name: decode_native(value) for name, value in same_point['signed_symmetric_coefficients_GeVinv'].items()}
    log_slope = c5['scalar_eft_log']/math.log(mu_s/mu_f)
    uv = c5['direct_UV_leading_power']
    strength = (decode_native(same_point['neutral_group_contraction']).item()*native_portal*
                (wbar+wbar.T)/(16*math.pi**2))

    def match(q, masses, scale):
        inherited = c5['fermion_finite']+math.log(scale/mu_f)*log_slope
        boundary = tree+embed_c5(inherited, basis)
        return match_scalar_threshold(
            full_wilson_ms=boundary, full_wilson_strict_ms=boundary,
            full_wilson_tree_mf=tree, lepton_indices=np.array(basis.leptons),
            higgs_indices=np.array(basis.higgs), heavy_indices=np.arange(4, 12),
            full_quartic_ms=q, scalar_mass2_background=np.diag(np.repeat(masses, [2, 6])),
            R_wilson_from_background=np.eye(8), mu_s=scale, mode='strict_one_loop')

    def quadrature(masses, scale):
        m1, m2 = masses
        result, error = quad(lambda x: -math.log((m2+x*(m1-m2))/scale**2), 0, 1,
                             epsabs=1e-13, epsrel=1e-13)
        _require(error < 1e-10, 'Scalar-bubble quadrature did not converge')
        return strength*result

    norm = np.linalg.norm(uv)

    def bubble_residual(actual, reference):
        # Near a zero of B0 use a small floor based on the nonzero total C5.
        return float(np.linalg.norm(actual-reference)/max(np.linalg.norm(reference), 1e-4*norm))

    scan = [(scale, match(full_quartic, (a, b), scale)) for scale in (mu_s, mu_s/2, 2*mu_s)]
    central = scan[0][1]
    checks = []
    for scale, matched in scan:
        bubble = matched['c5_scalar_bubble']
        reference_bubble = quadrature((a, b), scale)
        checks.append({
            'muS_GeV': scale,
            'bubble_vs_Feynman_parameter_integral_relative_residual': bubble_residual(bubble, reference_bubble),
            'total_vs_direct_UV_leading_power_relative_residual': float(
                np.linalg.norm(matched['c5_smeft_at_ms']-uv)/norm),
        })
    other = match(nonportal, (a, b), mu_s)['c5_scalar_bubble']
    degenerate = match(full_quartic, (a, a), mu_s)['c5_scalar_bubble']
    reference_degenerate = quadrature((a, a), mu_s)
    degenerate_residual = bubble_residual(degenerate, reference_degenerate)
    nonportal_residual = float(np.linalg.norm(other)/norm)
    source_residual = bubble_residual(central['c5_scalar_bubble'], c5['scalar_finite'])
    _require(max(degenerate_residual, nonportal_residual, source_residual,
                 *(v for row in checks for k, v in row.items() if k.endswith('residual'))) < 1e-10,
             'Strict A(-4) scalar threshold failed its independent checks')
    return {
        'status': 'StrictOneLoopAminus4ScalarThresholdClosedInDeclaredBasis',
        'operator_audit': inventory,
        'real_scalar_components_integrated_together': central['scalar_components_removed'],
        'scalar_mass_squares_frozen_at_muF_GeV2': [a, b],
        'matching_scale_scan': checks,
        'degenerate_bubble_relative_residual_vs_quadrature': degenerate_residual,
        'nonportal_bubble_norm_relative_to_total_C5': nonportal_residual,
        'native_scalar_finite_relative_residual': source_residual,
        'finite_scalar_bubble_C5_GeVinv': encode_native(central['c5_scalar_bubble']),
        'strict_C5_SMEFT_muS_GeVinv': encode_native(central['c5_smeft_at_ms']),
        'scope': 'Unbroken Z2 scalar EFT, leading heavy-fermion power, strict one-loop order, declared native Weyl point',
    }


def evolve_topology(same_point: dict, cg: Any, trajectory: Any,
                    f_matching: dict, s_matching: dict, *,
                    finite_llss_wbar: np.ndarray | None = None) -> dict:
    """Evolve the signed LLSS and hard LLHH seeds, then match both scalars."""
    from Numerical.parallel_t3.threshold.matching import match_scalar_threshold
    from Numerical.parallel_t3.wilson.coordinates import embed_c5
    from Numerical.running.T3A4NativeWilsonBridge import formal_tree_master, three_flavour_wbar
    from RGE.running.intermediate.GeneralEFT1SevenTermFlow import (
        Couplings, LOOP, TensorBasis, c5_projection, evolve,
    )
    from RGE.running.intermediate.GeneralEFT1SixTermReferenceCandidate import six_term_beta_total

    mu_f, mu_s = same_point['muF_GeV'], same_point['muS_GeV']
    coefficients = {k: decode_native(v) for k, v in
                    same_point['signed_symmetric_coefficients_GeVinv'].items()}
    wbar, _ = three_flavour_wbar(f_matching)
    if dictionary := same_point.get('rgbeta_topology_dictionary'):
        wbar = wbar/np.prod(dictionary['abs_yukawa_reference_over_native'])
    tree = formal_tree_master(wbar, cg)
    contexts = [trajectory.context(mu, mu_f, mu_s) for mu in trajectory.mu]
    at_s, at_f = contexts[0], contexts[-1]
    basis = TensorBasis(at_f.nf, at_f.ns, at_f.leptons, at_f.higgs)
    samples = [Couplings(c.yukawa, c.quartic, c.gauge) for c in contexts]
    hard = embed_c5(coefficients['fermion_finite'], basis)
    leading_log = LOOP*math.log(mu_s/mu_f)*six_term_beta_total(tree, samples[-1])

    def relative(actual, expected):
        return float(np.linalg.norm(actual-expected)/np.linalg.norm(expected))

    log_residual = relative(c5_projection(leading_log, basis), coefficients['scalar_eft_log'])
    _require(log_residual < 1e-10, 'EFT1 ADM log disagrees with the signed hard/soft subtraction')
    _require(s_matching.get('no_heavy_fermions_active') is True and
             s_matching.get('quadratic_holomorphic_mass_symbol') is None,
             'Expected the A(-4) scalar-only endpoint with diagonal multiplet masses')
    strict_wilson = tree + hard + leading_log
    matching_indices = dict(lepton_indices=np.array(basis.leptons),
                            higgs_indices=np.array(basis.higgs), heavy_indices=np.arange(4, 12),
                            R_wilson_from_background=np.eye(8), mu_s=mu_s)
    strict = match_scalar_threshold(
        full_wilson_ms=strict_wilson, full_wilson_tree_mf=tree,
        full_wilson_strict_ms=strict_wilson, full_quartic_ms=at_f.quartic,
        scalar_mass2_background=np.diag(np.repeat(same_point['scalar_squared_masses_GeV2'], [2, 6])),
        mode='strict_one_loop', **matching_indices)
    soft_residual = relative(strict['c5_scalar_bubble'], coefficients['scalar_finite'])
    uv_residual = relative(strict['c5_smeft_at_ms'], coefficients['direct_UV_leading_power'])
    _require(max(soft_residual, uv_residual) < 1e-10,
             'Frozen EFT1 ADM plus scalar-threshold bubble disagrees with signed UV reference')

    flow = evolve(basis, tree+hard, mu_f, mu_s, trajectory.mu, samples, points=2,
                  rtol=1e-8, atol=1e-23, beta_mode='fonseca_eq22_six_term')
    final = flow['final']
    leptons = np.array(basis.leptons).ravel()
    allowed = np.zeros(final.shape, dtype=bool)
    for a, b in ((range(4), range(4)), (range(4, 6), range(6, 12)), (range(6, 12), range(4, 6))):
        allowed[np.ix_(leptons, leptons, a, b)] = True
    leakage = float(np.linalg.norm(final[~allowed])/np.linalg.norm(final))
    _require(leakage < 1e-10, 'Evolved A(-4) Wilson tensor leaks outside LLSS and LLHH')
    masses_s = [s_matching['scalar_quadratic_terms_GeV2'][key] for key in ('mS1Sq', 'mS2Sq')]
    matched = match_scalar_threshold(
        full_wilson_ms=final, full_quartic_ms=at_s.quartic,
        scalar_mass2_background=np.diag(np.repeat(masses_s, [2, 6])),
        mode='rge_improved', **matching_indices)
    result = {
        'status': 'RunningAminus4TopologyWithFiniteScalarBubble',
        'fermion_seed_LLHH_GeVinv': encode_native(coefficients['fermion_finite']),
        'scalar_EFT_LLHH_muS_GeVinv': encode_native(matched['c5_eft1']),
        'scalar_finite_muS_GeVinv': encode_native(matched['c5_scalar_bubble']),
        'C5_muS_GeVinv': encode_native(matched['c5_smeft_at_ms']),
        'strict_fixed_order_C5_muS_GeVinv': encode_native(strict['c5_smeft_at_ms']),
        'frozen_EFT1_log_relative_residual': log_residual,
        'frozen_scalar_bubble_relative_residual': soft_residual,
        'frozen_total_vs_direct_UV_relative_residual': uv_residual,
        'running_vs_fixed_order_relative_difference': relative(matched['c5_smeft_at_ms'], strict['c5_smeft_at_ms']),
        'evolved_block_leakage_relative': leakage,
        'LLHH_projection_relative_residual': matched['rge_input_C5_residual'],
        'scalar_bubble_projection_relative_residual': matched['scalar_bubble_projection_residual'],
        'scalar_squared_masses_at_muS_GeV2': masses_s,
        'real_scalar_components_integrated_together': matched['scalar_components_removed'],
        'fixed_order_log_added_after_evolution': False,
        'wilson_solver_evaluations': flow['solver']['nfev'],
        'wilson_beta': flow['beta_mode'],
        'fermion_boundary_basis': 'Tree LLSS and finite one-loop LLHH from the direct topology',
        'finite_one_loop_LLSS_included': False,
        'complete_joint_scalar_finite_matching_included': False,
        'complete_physical_C5_certified': False,
    }
    if finite_llss_wbar is not None:
        # The Wilson evolution is linear on the fixed renormalisable trajectory.
        # Evolve the extra seed separately to resolve its small effect directly.
        delta_seed = formal_tree_master(finite_llss_wbar, cg)
        delta_flow = evolve(basis, delta_seed, mu_f, mu_s, trajectory.mu, samples, points=2,
                            rtol=1e-8, atol=1e-25, beta_mode=flow['beta_mode'])
        threshold_args = dict(full_quartic_ms=at_s.quartic,
                              scalar_mass2_background=np.diag(np.repeat(masses_s, [2, 6])),
                              mode='rge_improved', **matching_indices)
        delta = match_scalar_threshold(full_wilson_ms=delta_flow['final'], **threshold_args)
        combined = match_scalar_threshold(full_wilson_ms=final+delta_flow['final'], **threshold_args)
        c5_shift = delta['c5_smeft_at_ms']
        c5_base = matched['c5_smeft_at_ms']
        closure = relative(combined['c5_smeft_at_ms'], c5_base+c5_shift)
        _require(closure < 1e-10, 'Finite LLSS threshold contributions failed to add linearly')
        result['finite_llss_impact'] = {
            'scope': 'Isolated finite one-loop LLSS boundary correction on the same EFT1 trajectory',
            'first_overall_C5_loop_order_of_shift': 2,
            'delta_Wbar_muF_GeVinv': encode_native(finite_llss_wbar),
            'delta_LLHH_from_EFT1_running_muS_GeVinv': encode_native(delta['c5_eft1']),
            'delta_C5_from_scalar_bubble_muS_GeVinv': encode_native(delta['c5_scalar_bubble']),
            'delta_C5_muS_GeVinv': encode_native(c5_shift),
            'C5_with_finite_LLSS_muS_GeVinv': encode_native(combined['c5_smeft_at_ms']),
            'fractional_C5_shift_muS': float(np.linalg.norm(c5_shift)/np.linalg.norm(c5_base)),
            'scalar_threshold_linearity_residual': closure,
            'wilson_solver_evaluations': delta_flow['solver']['nfev'],
        }
    return result
