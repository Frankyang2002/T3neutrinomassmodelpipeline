#!/usr/bin/env python3
"""Project live A(-4) LLHH terms onto C5 and compare to the signed fixed-order audit."""
from __future__ import annotations


import argparse
import json
from pathlib import Path
import re

import numpy as np
import sympy as sp
from sympy.parsing.mathematica import parse_mathematica

from validation.matching.background.general_batch1_api import decode_native, encode_native, read_json
from validation.matching.conditional.a4_direct_hard_soft import digest_file, split_matchete_sum
from validation.rge.T3A4NativeWilsonBridge import native_fermion_mass_basis
from validation.matching.aminus4.RunT3A4DirectHardSoft import B1, _matches_text_digest

Bar, CG, Coupling, DiracProduct, Field, Index, NCM, Proj, SU2L, Transp, eps = map(
    sp.Function, 'Bar CG Coupling DiracProduct Field Index NCM Proj SU2L Transp eps'.split()
)
H, L, SCALAR, FERMION, FUND, FLAVOUR, HEAVY, EMPTY, GAMMA_CC, SU2, REG, HBAR = sp.symbols(
    'H l Scalar Fermion fund Flavor NFlavor EmptyList GammaCC SU2L EPS hbar'
)
MF, S1, S2, MU2 = sp.symbols('MassF MassS1 MassS2 MU2', positive=True)
Y1, Y2, PORTAL = sp.symbols('YukawaOne YukawaTwo Portal')
MASS_SYMBOLS = {'MF': MF, 'MS1': S1, 'MS2': S2}
LOOP = 1 / (16 * np.pi**2)
RTOL = 1e-11
ATOL_FRACTION = 1e-14
CHECKS = ('nonzero_opposite_poles', 'hard_operator_agrees', 'soft_operator_agrees',
          'common_matching_scale_cancels', 'leading_power_UV_operator_agrees')
INPUTFORM_SYMBOLS = set(
    'Bar CG Coupling DiracProduct Field Index NCM Proj SU2L Transp eps H l Scalar '
    'Fermion fund Flavor NFlavor EmptyList GammaCC EPS hbar MU2 Log Sqrt '
    'y1 y2 lambdaT3 MF MS1 MS2'.split()
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def field_indices(field, name, kind):
    require(field.func == Field and len(field.args) == 4 and field.args[:2] == (name, kind)
            and field.args[3] == EMPTY, 'Unexpected LLHH field or derivative')
    return field.args[2]


def is_index(index, rep):
    return index.func == Index and len(index.args) == 2 and index.args[1] == rep


def parse_term(raw):
    # Matchete's dummy labels and literal empty lists need ASCII placeholders
    # for the offline SymPy InputForm parser.
    raw = re.sub(r'd\$\$(\d+)', r'DummyIndex\1', raw)
    raw = raw.replace('{}', 'EmptyList').replace('μbar2', 'MU2').replace('ϵ', 'EPS').replace('ε', 'EPS')
    require(re.fullmatch(r'[ A-Za-z0-9\n\r\t+,*/^(){}\[\]-]+', raw),
            'Unsupported characters in native LLHH term')
    names = set(re.findall(r'[A-Za-z][A-Za-z0-9]*', raw))
    require(all(re.fullmatch(r'DummyIndex\d+', name) for name in names - INPUTFORM_SYMBOLS),
            'Unknown symbol in native LLHH term')
    return parse_mathematica(raw.removeprefix('+').strip()).xreplace({sp.Symbol('MU2'): MU2})


def project_term(term, indexed):
    factors = sp.Mul.make_args(term)
    chains = [x for x in factors if x.func == NCM]
    require(len(chains) == 1 and len(chains[0].args) == 3, 'Expected one two-lepton spin chain')
    chain = chains[0]
    left, spin, right = chain.args
    require(spin in (DiracProduct(GAMMA_CC, Proj(-1)), DiracProduct(GAMMA_CC, Proj(1))),
            'Unexpected charge-conjugated spin chain')
    pl = spin == DiracProduct(GAMMA_CC, Proj(-1))
    if pl:
        require(left.func == Transp and len(left.args) == 1, 'Missing PL transpose')
        left = left.args[0]
    else:
        require(left.func == Bar and len(left.args) == 1 and right.func == Transp
                and len(right.args) == 1 and right.args[0].func == Bar
                and len(right.args[0].args) == 1, 'Unexpected PR field orientation')
        left, right = left.args[0], right.args[0].args[0]

    leptons = [field_indices(x, L, FERMION) for x in (left, right)]
    require(all(len(indices) == 2 and is_index(indices[0], SU2L(FUND))
                and is_index(indices[1], FLAVOUR) for indices in leptons),
            'Invalid lepton weak or flavour index')
    require(leptons[0][1] != leptons[1][1], 'Expected two independent external flavour indices')
    higgs = [x for x in factors if x.func == Field or (x.func == Bar and x.args[0].func == Field)]
    require(len(higgs) == 2 and all((x.func == Field) == pl for x in higgs),
            'Unexpected Higgs field inventory')
    higgs_indices = [field_indices(x if pl else x.args[0], H, SCALAR) for x in higgs]
    require(all(len(idx) == 1 and is_index(idx[0], SU2L(FUND)) for idx in higgs_indices),
            'Invalid Higgs weak index')
    # H^0 is component 2 and nu is component 1. The two epsilons
    # contract these slots with epsilon_12=+1.
    components = dict([(x[0], 0) for x in leptons] + [(x[0], 1) for x in higgs_indices])
    tensors = [x for x in factors if x.func == CG]
    require(len(components) == 4 and len(tensors) == 2, 'Unexpected weak-index inventory')
    weak_sign = 1
    weak_slots = []
    for tensor in tensors:
        name, slots = tensor.args
        require(name == (Bar(eps(SU2)) if pl else eps(SU2)) and len(slots) == 2,
                'Unexpected LLHH weak tensor')
        if pl:
            require(all(x.func == Bar and len(x.args) == 1 for x in slots),
                    'Invalid PL epsilon indices')
            slots = [x.args[0] for x in slots]
        require(all(x in components for x in slots), 'Uncontracted weak index')
        weak_slots.extend(slots)
        weak_sign *= components[slots[1]] - components[slots[0]]
    require(len(set(weak_slots)) == 4 and weak_sign != 0, 'Invalid neutral weak contraction')
    scalar = term.xreplace(dict.fromkeys([chain, *higgs, *tensors], sp.S.One)) * weak_sign

    atoms = scalar.atoms(Coupling)
    couplings = {str(x.args[0]): x for x in atoms}
    require({'y1', 'y2', 'lambdaT3', 'MF'} <= couplings.keys()
            and couplings.keys() <= {'y1', 'y2', 'lambdaT3', *MASS_SYMBOLS}
            and len(couplings) == len(atoms)
            and all(len(x.args) == 3 and x.args[2] == 0 for x in couplings.values()),
            'Unexpected LLHH coupling inventory')
    y1, y2, portal = (couplings[key] for key in ('y1', 'y2', 'lambdaT3'))
    idx1, idx2 = y1.args[1], y2.args[1]
    require(len(idx1) == len(idx2) == 2 and {idx1[0], idx2[0]} == {x[1] for x in leptons}
            and idx1[1] == idx2[1] and is_index(idx1[1], HEAVY),
            'Yukawa indices do not link the external leptons to the same heavy eigenstate')
    require(couplings['MF'].args[1] == (sp.Tuple(idx1[1]) if indexed else EMPTY),
            'Mass and Yukawas use different heavy flavours')
    require(portal.args[1] == EMPTY
            and all(couplings[k].args[1] == EMPTY for k in ('MS1', 'MS2') if k in couplings),
            'Unexpected portal or scalar mass index')
    spurions = (Bar(y1), Bar(y2), portal) if pl else (y1, y2, Bar(portal))
    replacements = dict(zip(spurions, (Y1, Y2, PORTAL)))
    replacements.update({couplings[k]: v for k, v in MASS_SYMBOLS.items() if k in couplings})
    scalar = scalar.xreplace(replacements)
    powers = scalar.as_powers_dict()
    require(all(powers[x] == 1 for x in (Y1, Y2, PORTAL, HBAR)), 'Nonlinear LLHH spurions or loop order')
    pole = -powers[REG]
    require(pole in (0, 1), 'Unexpected LLHH regulator power')
    weight = scalar / (Y1 * Y2 * PORTAL * HBAR) * REG**pole
    require(weight.free_symbols <= {MF, S1, S2, MU2} and weight.atoms(sp.Function) <= weight.atoms(sp.log),
            'Leftover LLHH tensor or unrecognized scalar factor')
    return pl, pole, weight


def project_source(source, indexed):
    kernels = {(pl, pole): sp.S.Zero for pl in (False, True) for pole in (0, 1)}
    for raw in split_matchete_sum(source):
        pl, pole, weight = project_term(parse_term(raw), indexed)
        kernels[pl, pole] += weight
    for pole in (0, 1):
        require(sp.simplify(kernels[True, pole] - kernels[False, pole]) == 0,
                'PL and PR weights do not form a Hermitian pair')
    require(kernels[True, 0] != 0, 'Missing finite PL weight')
    return kernels[True, 0], kernels[True, 1]


def matrix_at(kernel, *, masses, scalar_sq, y1, y2, portal, scale):
    a, b = scalar_sq
    if a == b:
        kernel = sp.limit(kernel, S2, S1)
    inputs = {S1: sp.sqrt(sp.Float(a, 32)), S2: sp.sqrt(sp.Float(b, 32)),
              MU2: sp.Float(scale, 32)**2}
    weights = np.array([float(kernel.evalf(27, subs={**inputs, MF: mass})) for mass in masses])
    ordered = (y1.conj() * (weights * (LOOP * portal))) @ y2.conj().T
    # The upper-left block of +i gamma^2 gamma^0 is epsilon.
    # A_pq multiplies nu_p^T epsilon nu_q. The action uses C5/2.
    return ordered + ordered.T


def matrix_comparison(actual, reference):
    require(actual.shape == reference.shape == (3, 3)
            and np.isfinite(actual).all() and np.isfinite(reference).all(),
            'Expected finite 3x3 comparison matrices')
    scale = float(np.max(np.abs(reference)))
    require(scale > 0, 'Vanishing comparison matrix')
    error = np.abs(actual - reference)
    mask = error <= RTOL * np.abs(reference) + ATOL_FRACTION * scale
    return {'all_entries_agree': bool(mask.all()), 'entries_agree': int(mask.sum()),
            'max_absolute_difference_GeVinv': float(error.max()),
            'relative_frobenius_difference': float(np.linalg.norm(error) / np.linalg.norm(reference)),
            'actual_GeVinv': encode_native(actual), 'reference_GeVinv': encode_native(reference),
            'absolute_entrywise_difference_GeVinv': encode_native(error)}


def run(native_path, benchmark_path, endpoint_path):
    native, audit, endpoint = (read_json(p) for p in (native_path, benchmark_path, endpoint_path))
    require(native['format'] == 't3-a4-native-weinberg-match-v1' and native['passed'] is True
            and native['dimension'] == 5 and native['loop_order'] == 1 and native['fermion_flavours'] == 3
            and native['threshold_groups'] == [['F'], ['S1', 'S2']]
            and all(native['checks'][k] is True for k in CHECKS), 'Expected a passed native Weinberg match')
    require(native['model'] == audit['model'] == endpoint['model'] == 'A_-4'
            and endpoint['all_heavy_fermions_to_integrate_out_together'] is True,
            'Mismatched model or threshold order')
    require(_matches_text_digest(endpoint_path, audit['source_files']['batch1_fermion_endpoint']['sha256']),
            'Fermion endpoint does not match the one used by the benchmark')
    reference = audit['fixed_order_same_point']
    dictionary = reference['rgbeta_topology_dictionary']
    values = endpoint['native_uv_rgbeta_couplings_at_muF']
    basis, _ = native_fermion_mass_basis(values)
    y1_scale, y2_scale = dictionary['abs_yukawa_reference_over_native']
    portal_scale = dictionary['lambda_reference_over_lambda_native']
    require(all(x > 0 and np.isfinite(x) for x in (y1_scale, y2_scale, portal_scale)),
            'Expected positive finite basis conversion factors')
    portal = decode_native(values['lambdaT3']).item() / portal_scale
    scalar_sq = [decode_native(values[key]).item() for key in ('mS1Sq', 'mS2Sq')]
    require(all(x.imag == 0 and x.real > 0 and np.isfinite(x) for x in scalar_sq),
            'Expected positive real scalar squared masses')
    a, b = (x.real for x in scalar_sq)
    mu_f, mu_s = reference['muF_GeV'], reference['muS_GeV']
    require(mu_f == endpoint['scale_GeV'] and 0 < mu_s <= mu_f and np.isfinite(mu_f)
            and np.allclose(basis.masses_gev, reference['heavy_masses_GeV'], rtol=1e-13, atol=0)
            and np.allclose([a, b], reference['scalar_squared_masses_GeV2'], rtol=1e-13, atol=0)
            and np.isclose(portal, decode_native(reference['lambdaT3']).item(), rtol=1e-13, atol=0),
            'Native numerical point disagrees with the benchmark inputs')
    indexed = native['indexed_diagonal_fermion_masses']
    require(type(indexed) is bool and (indexed or np.all(basis.masses_gev == basis.masses_gev[0])),
            'This benchmark needs a native report with independently indexed fermion masses')
    point = dict(masses=basis.masses_gev, scalar_sq=(a, b), y1=basis.y1/y1_scale,
                 y2=basis.y2/y2_scale, portal=portal)

    hard, hard_pole = project_source(native['fermion_hard_LLHH_inputform'], indexed)
    soft, soft_pole = project_source(native['scalar_soft_LLHH_inputform'], indexed)
    total, total_pole = project_source(native['combined_finite_LLHH_inputform'], indexed)
    require(hard_pole != 0 and sp.simplify(hard_pole + soft_pole) == 0 and total_pole == 0,
            'Projected LLHH poles do not cancel')

    c_hard = matrix_at(hard, **point, scale=mu_f)
    c_log = matrix_at(hard, **point, scale=mu_s) - c_hard
    c_soft = matrix_at(soft, **point, scale=mu_s)
    c_total = matrix_at(total, **point, scale=mu_f)
    expected = reference['signed_symmetric_coefficients_GeVinv']
    comparisons = {key: matrix_comparison(actual, decode_native(expected[key])) for key, actual in {
        'fermion_finite': c_hard, 'scalar_eft_log': c_log, 'scalar_finite': c_soft,
        'sequential_total': c_total, 'direct_UV_leading_power': c_total,
    }.items()}
    comparisons['native_two_scale_sum'] = matrix_comparison(c_hard + c_log + c_soft, c_total)

    # The fitted point is nearly real. Give both lepton rows and the portal
    # finite phases to test complex conjugation in the declared convention.
    phases = np.exp(1j * np.array([0.37, -0.51, 0.83]))
    portal_phase = np.exp(0.41j)
    rotated = {**point, 'y1': phases[:, None] * point['y1'], 'y2': phases[:, None] * point['y2'],
               'portal': portal_phase * portal}
    rotated_reference = (portal_phase * phases.conj()[:, None] * phases.conj()[None, :]
                         * decode_native(expected['sequential_total']))
    comparisons['complex_phase_check'] = matrix_comparison(matrix_at(total, **rotated, scale=mu_f),
                                                           rotated_reference)
    return {
        'format': 't3-a4-native-weinberg-numerics-v1', 'model': 'A_-4',
        'passed': all(row['all_entries_agree'] for row in comparisons.values()),
        'comparison_relative_tolerance': RTOL, 'comparison_absolute_tolerance_fraction': ATOL_FRACTION,
        'operator': '+(C5[p,q]/2)*(nu_p^T epsilon nu_q)*(H0)^2 + h.c.',
        'scope': 'Strict one-loop, leading fermion power, frozen benchmark couplings in the benchmark lepton basis',
        'flavour_order': 'Rows and columns 1,2,3 of the benchmark lepton basis',
        'sources': {k: {'path': str(p), 'sha256': digest_file(p)} for k, p in
                    zip(('native_match', 'fixed_order_audit', 'fermion_endpoint'),
                        (native_path, benchmark_path, endpoint_path))},
        'muF_GeV': mu_f, 'muS_GeV': mu_s,
        'native_inputs': {'heavy_masses_GeV': basis.masses_gev.tolist(), 'scalar_squared_masses_GeV2': [a, b],
                          'y1': encode_native(point['y1']), 'y2': encode_native(point['y2']),
                          'lambdaT3': encode_native(portal)},
        'comparisons': comparisons,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('native_report', type=Path)
    parser.add_argument('--benchmark', type=Path, required=True)
    parser.add_argument('--fermion-endpoint', type=Path, default=B1/'fermion_matching_input.json')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    try:
        report = run(args.native_report, args.benchmark, args.fermion_endpoint)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        payload = json.dumps(report, indent=2, allow_nan=False) + '\n'
        with args.output.open('x', encoding='utf-8') as handle:
            handle.write(payload)
    except (ValueError, KeyError, TypeError, OSError, SyntaxError, IndexError) as exc:
        parser.exit(2, f'BLOCKED: {exc}\n')
    for key, row in report['comparisons'].items():
        print(f'{key}: {row["entries_agree"]}/9 entries, relative residual '
              f'{row["relative_frobenius_difference"]:.3e}')
    print(f'Report: {args.output}')
    return 0 if report['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
