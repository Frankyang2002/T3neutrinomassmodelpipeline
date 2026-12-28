"""Independent validation calculations: native a4 running.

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
import re
import numpy as np
import sympy as sp
from sympy.parsing.mathematica import parse_mathematica
from validation.matching.background.general_batch1_api import decode_native
from validation.matching.background.general_batch1_api import encode_native
from validation.matching.background.general_batch1_api import read_json
from validation.matching.NativeExpressionChecks import digest_file
from validation.matching.NativeExpressionChecks import split_matchete_sum
from validation.rge.T3A4NativeWilsonBridge import native_fermion_mass_basis
from validation.matching.aminus4.RunT3A4DirectHardSoft import B1
from validation.matching.aminus4.RunT3A4DirectHardSoft import _matches_text_digest
from Reports.diagnostics.RunningDiagnostics import mixing_angles_from_pmns_abs
from validation.matching.aminus4.RunT3A4DirectHardSoft import _run_smeft
from validation.matching.conditional.a4_direct_hard_soft import evolve_topology
from validation.matching.conditional.a4_direct_hard_soft import portal_coordinate_map
from Numerical.matching.ScalarMatching import match_scalar_threshold
from validation.rge.T3A4NativeWilsonBridge import formal_tree_master
from validation.rge.T3A4NativeWilsonBridge import three_flavour_wbar
from validation.matching.aminus4.RunT3A4DirectHardSoft import A4
from validation.matching.aminus4.RunT3A4WilsonMixing import build_running_context

# CheckT3A4NativeWeinbergNumerics reference
#!/usr/bin/env python3


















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
checkt3a4_native_weinberg_numerics_RTOL = 1e-11
checkt3a4_native_weinberg_numerics_ATOL_FRACTION = 1e-14
CHECKS = ('nonzero_opposite_poles', 'hard_operator_agrees', 'soft_operator_agrees',
          'common_matching_scale_cancels', 'leading_power_UV_operator_agrees')
INPUTFORM_SYMBOLS = set(
    'Bar CG Coupling DiracProduct Field Index NCM Proj SU2L Transp eps H l Scalar '
    'Fermion fund Flavor NFlavor EmptyList GammaCC EPS hbar MU2 Log Sqrt '
    'y1 y2 lambdaT3 MF MS1 MS2'.split()
)


def checkt3a4_native_weinberg_numerics_require(condition, message):
    if not condition:
        raise ValueError(message)


def field_indices(field, name, kind):
    checkt3a4_native_weinberg_numerics_require(field.func == Field and len(field.args) == 4 and field.args[:2] == (name, kind)
            and field.args[3] == EMPTY, 'Unexpected LLHH field or derivative')
    return field.args[2]


def is_index(index, rep):
    return index.func == Index and len(index.args) == 2 and index.args[1] == rep


def parse_term(raw):
    # Matchete's dummy labels and literal empty lists need ASCII placeholders
    # for the offline SymPy InputForm parser.
    raw = re.sub(r'd\$\$(\d+)', r'DummyIndex\1', raw)
    raw = raw.replace('{}', 'EmptyList').replace('μbar2', 'MU2').replace('ϵ', 'EPS').replace('ε', 'EPS')
    checkt3a4_native_weinberg_numerics_require(re.fullmatch(r'[ A-Za-z0-9\n\r\t+,*/^(){}\[\]-]+', raw),
            'Unsupported characters in native LLHH term')
    names = set(re.findall(r'[A-Za-z][A-Za-z0-9]*', raw))
    checkt3a4_native_weinberg_numerics_require(all(re.fullmatch(r'DummyIndex\d+', name) for name in names - INPUTFORM_SYMBOLS),
            'Unknown symbol in native LLHH term')
    return parse_mathematica(raw.removeprefix('+').strip()).xreplace({sp.Symbol('MU2'): MU2})


def project_term(term, indexed):
    factors = sp.Mul.make_args(term)
    chains = [x for x in factors if x.func == NCM]
    checkt3a4_native_weinberg_numerics_require(len(chains) == 1 and len(chains[0].args) == 3, 'Expected one two-lepton spin chain')
    chain = chains[0]
    left, spin, right = chain.args
    checkt3a4_native_weinberg_numerics_require(spin in (DiracProduct(GAMMA_CC, Proj(-1)), DiracProduct(GAMMA_CC, Proj(1))),
            'Unexpected charge-conjugated spin chain')
    pl = spin == DiracProduct(GAMMA_CC, Proj(-1))
    if pl:
        checkt3a4_native_weinberg_numerics_require(left.func == Transp and len(left.args) == 1, 'Missing PL transpose')
        left = left.args[0]
    else:
        checkt3a4_native_weinberg_numerics_require(left.func == Bar and len(left.args) == 1 and right.func == Transp
                and len(right.args) == 1 and right.args[0].func == Bar
                and len(right.args[0].args) == 1, 'Unexpected PR field orientation')
        left, right = left.args[0], right.args[0].args[0]

    leptons = [field_indices(x, L, FERMION) for x in (left, right)]
    checkt3a4_native_weinberg_numerics_require(all(len(indices) == 2 and is_index(indices[0], SU2L(FUND))
                and is_index(indices[1], FLAVOUR) for indices in leptons),
            'Invalid lepton weak or flavour index')
    checkt3a4_native_weinberg_numerics_require(leptons[0][1] != leptons[1][1], 'Expected two independent external flavour indices')
    higgs = [x for x in factors if x.func == Field or (x.func == Bar and x.args[0].func == Field)]
    checkt3a4_native_weinberg_numerics_require(len(higgs) == 2 and all((x.func == Field) == pl for x in higgs),
            'Unexpected Higgs field inventory')
    higgs_indices = [field_indices(x if pl else x.args[0], H, SCALAR) for x in higgs]
    checkt3a4_native_weinberg_numerics_require(all(len(idx) == 1 and is_index(idx[0], SU2L(FUND)) for idx in higgs_indices),
            'Invalid Higgs weak index')
    # H^0 is component 2 and nu is component 1. The two epsilons
    # contract these slots with epsilon_12=+1.
    components = dict([(x[0], 0) for x in leptons] + [(x[0], 1) for x in higgs_indices])
    tensors = [x for x in factors if x.func == CG]
    checkt3a4_native_weinberg_numerics_require(len(components) == 4 and len(tensors) == 2, 'Unexpected weak-index inventory')
    weak_sign = 1
    weak_slots = []
    for tensor in tensors:
        name, slots = tensor.args
        checkt3a4_native_weinberg_numerics_require(name == (Bar(eps(SU2)) if pl else eps(SU2)) and len(slots) == 2,
                'Unexpected LLHH weak tensor')
        if pl:
            checkt3a4_native_weinberg_numerics_require(all(x.func == Bar and len(x.args) == 1 for x in slots),
                    'Invalid PL epsilon indices')
            slots = [x.args[0] for x in slots]
        checkt3a4_native_weinberg_numerics_require(all(x in components for x in slots), 'Uncontracted weak index')
        weak_slots.extend(slots)
        weak_sign *= components[slots[1]] - components[slots[0]]
    checkt3a4_native_weinberg_numerics_require(len(set(weak_slots)) == 4 and weak_sign != 0, 'Invalid neutral weak contraction')
    scalar = term.xreplace(dict.fromkeys([chain, *higgs, *tensors], sp.S.One)) * weak_sign

    atoms = scalar.atoms(Coupling)
    couplings = {str(x.args[0]): x for x in atoms}
    checkt3a4_native_weinberg_numerics_require({'y1', 'y2', 'lambdaT3', 'MF'} <= couplings.keys()
            and couplings.keys() <= {'y1', 'y2', 'lambdaT3', *MASS_SYMBOLS}
            and len(couplings) == len(atoms)
            and all(len(x.args) == 3 and x.args[2] == 0 for x in couplings.values()),
            'Unexpected LLHH coupling inventory')
    y1, y2, portal = (couplings[key] for key in ('y1', 'y2', 'lambdaT3'))
    idx1, idx2 = y1.args[1], y2.args[1]
    checkt3a4_native_weinberg_numerics_require(len(idx1) == len(idx2) == 2 and {idx1[0], idx2[0]} == {x[1] for x in leptons}
            and idx1[1] == idx2[1] and is_index(idx1[1], HEAVY),
            'Yukawa indices do not link the external leptons to the same heavy eigenstate')
    checkt3a4_native_weinberg_numerics_require(couplings['MF'].args[1] == (sp.Tuple(idx1[1]) if indexed else EMPTY),
            'Mass and Yukawas use different heavy flavours')
    checkt3a4_native_weinberg_numerics_require(portal.args[1] == EMPTY
            and all(couplings[k].args[1] == EMPTY for k in ('MS1', 'MS2') if k in couplings),
            'Unexpected portal or scalar mass index')
    spurions = (Bar(y1), Bar(y2), portal) if pl else (y1, y2, Bar(portal))
    replacements = dict(zip(spurions, (Y1, Y2, PORTAL)))
    replacements.update({couplings[k]: v for k, v in MASS_SYMBOLS.items() if k in couplings})
    scalar = scalar.xreplace(replacements)
    powers = scalar.as_powers_dict()
    checkt3a4_native_weinberg_numerics_require(all(powers[x] == 1 for x in (Y1, Y2, PORTAL, HBAR)), 'Nonlinear LLHH spurions or loop order')
    pole = -powers[REG]
    checkt3a4_native_weinberg_numerics_require(pole in (0, 1), 'Unexpected LLHH regulator power')
    weight = scalar / (Y1 * Y2 * PORTAL * HBAR) * REG**pole
    checkt3a4_native_weinberg_numerics_require(weight.free_symbols <= {MF, S1, S2, MU2} and weight.atoms(sp.Function) <= weight.atoms(sp.log),
            'Leftover LLHH tensor or unrecognized scalar factor')
    return pl, pole, weight


def project_source(source, indexed):
    kernels = {(pl, pole): sp.S.Zero for pl in (False, True) for pole in (0, 1)}
    for raw in split_matchete_sum(source):
        pl, pole, weight = project_term(parse_term(raw), indexed)
        kernels[pl, pole] += weight
    for pole in (0, 1):
        checkt3a4_native_weinberg_numerics_require(sp.simplify(kernels[True, pole] - kernels[False, pole]) == 0,
                'PL and PR weights do not form a Hermitian pair')
    checkt3a4_native_weinberg_numerics_require(kernels[True, 0] != 0, 'Missing finite PL weight')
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


def checkt3a4_native_weinberg_numerics_matrix_comparison(actual, reference):
    checkt3a4_native_weinberg_numerics_require(actual.shape == reference.shape == (3, 3)
            and np.isfinite(actual).all() and np.isfinite(reference).all(),
            'Expected finite 3x3 comparison matrices')
    scale = float(np.max(np.abs(reference)))
    checkt3a4_native_weinberg_numerics_require(scale > 0, 'Vanishing comparison matrix')
    error = np.abs(actual - reference)
    mask = error <= checkt3a4_native_weinberg_numerics_RTOL * np.abs(reference) + checkt3a4_native_weinberg_numerics_ATOL_FRACTION * scale
    return {'all_entries_agree': bool(mask.all()), 'entries_agree': int(mask.sum()),
            'max_absolute_difference_GeVinv': float(error.max()),
            'relative_frobenius_difference': float(np.linalg.norm(error) / np.linalg.norm(reference)),
            'actual_GeVinv': encode_native(actual), 'reference_GeVinv': encode_native(reference),
            'absolute_entrywise_difference_GeVinv': encode_native(error)}


def checkt3a4_native_weinberg_numerics_run(native_path, benchmark_path, endpoint_path):
    native, audit, endpoint = (read_json(p) for p in (native_path, benchmark_path, endpoint_path))
    checkt3a4_native_weinberg_numerics_require(native['format'] == 't3-a4-native-weinberg-match-v1' and native['passed'] is True
            and native['dimension'] == 5 and native['loop_order'] == 1 and native['fermion_flavours'] == 3
            and native['threshold_groups'] == [['F'], ['S1', 'S2']]
            and all(native['checks'][k] is True for k in CHECKS), 'Expected a passed native Weinberg match')
    checkt3a4_native_weinberg_numerics_require(native['model'] == audit['model'] == endpoint['model'] == 'A_-4'
            and endpoint['all_heavy_fermions_to_integrate_out_together'] is True,
            'Mismatched model or threshold order')
    checkt3a4_native_weinberg_numerics_require(_matches_text_digest(endpoint_path, audit['source_files']['batch1_fermion_endpoint']['sha256']),
            'Fermion endpoint does not match the one used by the benchmark')
    reference = audit['fixed_order_same_point']
    dictionary = reference['rgbeta_topology_dictionary']
    values = endpoint['native_uv_rgbeta_couplings_at_muF']
    basis, _ = native_fermion_mass_basis(values)
    y1_scale, y2_scale = dictionary['abs_yukawa_reference_over_native']
    portal_scale = dictionary['lambda_reference_over_lambda_native']
    checkt3a4_native_weinberg_numerics_require(all(x > 0 and np.isfinite(x) for x in (y1_scale, y2_scale, portal_scale)),
            'Expected positive finite basis conversion factors')
    portal = decode_native(values['lambdaT3']).item() / portal_scale
    scalar_sq = [decode_native(values[key]).item() for key in ('mS1Sq', 'mS2Sq')]
    checkt3a4_native_weinberg_numerics_require(all(x.imag == 0 and x.real > 0 and np.isfinite(x) for x in scalar_sq),
            'Expected positive real scalar squared masses')
    a, b = (x.real for x in scalar_sq)
    mu_f, mu_s = reference['muF_GeV'], reference['muS_GeV']
    checkt3a4_native_weinberg_numerics_require(mu_f == endpoint['scale_GeV'] and 0 < mu_s <= mu_f and np.isfinite(mu_f)
            and np.allclose(basis.masses_gev, reference['heavy_masses_GeV'], rtol=1e-13, atol=0)
            and np.allclose([a, b], reference['scalar_squared_masses_GeV2'], rtol=1e-13, atol=0)
            and np.isclose(portal, decode_native(reference['lambdaT3']).item(), rtol=1e-13, atol=0),
            'Native numerical point disagrees with the benchmark inputs')
    indexed = native['indexed_diagonal_fermion_masses']
    checkt3a4_native_weinberg_numerics_require(type(indexed) is bool and (indexed or np.all(basis.masses_gev == basis.masses_gev[0])),
            'This benchmark needs a native report with independently indexed fermion masses')
    point = dict(masses=basis.masses_gev, scalar_sq=(a, b), y1=basis.y1/y1_scale,
                 y2=basis.y2/y2_scale, portal=portal)

    hard, hard_pole = project_source(native['fermion_hard_LLHH_inputform'], indexed)
    soft, soft_pole = project_source(native['scalar_soft_LLHH_inputform'], indexed)
    total, total_pole = project_source(native['combined_finite_LLHH_inputform'], indexed)
    checkt3a4_native_weinberg_numerics_require(hard_pole != 0 and sp.simplify(hard_pole + soft_pole) == 0 and total_pole == 0,
            'Projected LLHH poles do not cancel')

    c_hard = matrix_at(hard, **point, scale=mu_f)
    c_log = matrix_at(hard, **point, scale=mu_s) - c_hard
    c_soft = matrix_at(soft, **point, scale=mu_s)
    c_total = matrix_at(total, **point, scale=mu_f)
    expected = reference['signed_symmetric_coefficients_GeVinv']
    comparisons = {key: checkt3a4_native_weinberg_numerics_matrix_comparison(actual, decode_native(expected[key])) for key, actual in {
        'fermion_finite': c_hard, 'scalar_eft_log': c_log, 'scalar_finite': c_soft,
        'sequential_total': c_total, 'direct_UV_leading_power': c_total,
    }.items()}
    comparisons['native_two_scale_sum'] = checkt3a4_native_weinberg_numerics_matrix_comparison(c_hard + c_log + c_soft, c_total)

    # The fitted point is nearly real. Give both lepton rows and the portal
    # finite phases to test complex conjugation in the declared convention.
    phases = np.exp(1j * np.array([0.37, -0.51, 0.83]))
    portal_phase = np.exp(0.41j)
    rotated = {**point, 'y1': phases[:, None] * point['y1'], 'y2': phases[:, None] * point['y2'],
               'portal': portal_phase * portal}
    rotated_reference = (portal_phase * phases.conj()[:, None] * phases.conj()[None, :]
                         * decode_native(expected['sequential_total']))
    comparisons['complex_phase_check'] = checkt3a4_native_weinberg_numerics_matrix_comparison(matrix_at(total, **rotated, scale=mu_f),
                                                           rotated_reference)
    return {
        'format': 't3-a4-native-weinberg-numerics-v1', 'model': 'A_-4',
        'passed': all(row['all_entries_agree'] for row in comparisons.values()),
        'comparison_relative_tolerance': checkt3a4_native_weinberg_numerics_RTOL, 'comparison_absolute_tolerance_fraction': checkt3a4_native_weinberg_numerics_ATOL_FRACTION,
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


def checkt3a4_native_weinberg_numerics_main():
    parser = argparse.ArgumentParser(description='Project live A(-4) LLHH terms onto C5 and compare to the signed fixed-order audit.')
    parser.add_argument('native_report', type=Path)
    parser.add_argument('--benchmark', type=Path, required=True)
    parser.add_argument('--fermion-endpoint', type=Path, default=B1/'fermion_matching_input.json')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    try:
        report = checkt3a4_native_weinberg_numerics_run(args.native_report, args.benchmark, args.fermion_endpoint)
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

# CheckT3A4NativeSMEFTHandoff reference
#!/usr/bin/env python3













checkt3a4_nativesmeft_handoff_ATOL_FRACTION = checkt3a4_native_weinberg_numerics_ATOL_FRACTION
checkt3a4_nativesmeft_handoff_RTOL = checkt3a4_native_weinberg_numerics_RTOL
checkt3a4_nativesmeft_handoff_matrix_comparison = checkt3a4_native_weinberg_numerics_matrix_comparison
checkt3a4_nativesmeft_handoff_require = checkt3a4_native_weinberg_numerics_require


checkt3a4_nativesmeft_handoff_MZ_GEV = 91.1876
NATIVE_BOUNDARY = 'comparisons.sequential_total.actual_GeVinv'
BENCHMARK_BOUNDARY = 'fixed_order_same_point.signed_symmetric_coefficients_GeVinv.sequential_total'
checkt3a4_nativesmeft_handoff_SPLITTINGS = ('delta_m21_sq_eV2', 'delta_m31_sq_eV2', 'delta_m32_sq_eV2')
checkt3a4_nativesmeft_handoff_ANGLES = ('12', '13', '23')


def checkt3a4_nativesmeft_handoff_evolve(c5, endpoint, scale, boundary):
    result = _run_smeft(c5, endpoint, scale, boundary=boundary,
                       status='FixedOrderAminus4BoundaryEvolvedInSMEFT')
    sin2 = mixing_angles_from_pmns_abs(result['PMNS_abs'])
    checkt3a4_nativesmeft_handoff_require(all(0 <= s <= 1 for s in sin2), 'Invalid PMNS mixing parameters')
    result['sin2_theta'] = dict(zip(checkt3a4_nativesmeft_handoff_ANGLES, sin2))
    result['theta_deg'] = dict(zip(checkt3a4_nativesmeft_handoff_ANGLES, np.degrees(np.arcsin(np.sqrt(sin2))).tolist()))
    return result


def observable_comparison(actual, reference):
    actual = np.asarray(actual, dtype=float)
    reference = np.asarray(reference, dtype=float)
    checkt3a4_nativesmeft_handoff_require(actual.shape == reference.shape
            and np.isfinite(actual).all() and np.isfinite(reference).all(),
            'Observable comparison needs matching finite arrays')
    error = np.abs(actual - reference)
    tolerance = checkt3a4_nativesmeft_handoff_RTOL * np.abs(reference) + checkt3a4_nativesmeft_handoff_ATOL_FRACTION * np.max(np.abs(reference))
    return {'all_entries_agree': bool(np.all(error <= tolerance)),
            'entries_agree': int(np.count_nonzero(error <= tolerance)),
            'entries': int(error.size), 'max_absolute_difference': float(error.max()),
            'absolute_difference': error.tolist()}


def checkt3a4_nativesmeft_handoff_run(native_path, benchmark_path, endpoint_path, scale=checkt3a4_nativesmeft_handoff_MZ_GEV):
    native, audit, endpoint = (read_json(p) for p in (native_path, benchmark_path, endpoint_path))
    checkt3a4_nativesmeft_handoff_require(native.get('format') == 't3-a4-native-weinberg-numerics-v1'
            and native.get('passed') is True
            and native['comparisons']['sequential_total']['all_entries_agree'] is True,
            'Expected a passed native A(-4) numerical comparison')
    checkt3a4_nativesmeft_handoff_require(native['model'] == audit['model'] == endpoint['model'] == 'A_-4'
            and endpoint['no_heavy_fermions_active'] is True
            and endpoint['both_heavy_scalar_multiplets_to_integrate_out_together'] is True,
            'Expected the A(-4) joint scalar endpoint')
    checkt3a4_nativesmeft_handoff_require(_matches_text_digest(benchmark_path, native['sources']['fixed_order_audit']['sha256']),
            'Fixed-order audit differs from the one used by the native comparison')
    checkt3a4_nativesmeft_handoff_require(_matches_text_digest(endpoint_path, audit['source_files']['batch1_scalar_endpoint']['sha256']),
            'Scalar endpoint differs from the one used by the fixed-order audit')
    fixed = audit['fixed_order_same_point']
    checkt3a4_nativesmeft_handoff_require(native['operator'] == fixed['operator'] and native['muS_GeV'] == fixed['muS_GeV']
            == endpoint['scale_GeV'] and 0 < scale <= endpoint['scale_GeV'],
            'Inconsistent C5 convention or SMEFT scales')

    c_native = decode_native(native['comparisons']['sequential_total']['actual_GeVinv'])
    c_ref = decode_native(fixed['signed_symmetric_coefficients_GeVinv']['sequential_total'])
    at_threshold = checkt3a4_nativesmeft_handoff_matrix_comparison(c_native, c_ref)
    native_low = checkt3a4_nativesmeft_handoff_evolve(c_native, endpoint, scale, NATIVE_BOUNDARY)
    ref_low = checkt3a4_nativesmeft_handoff_evolve(c_ref, endpoint, scale, BENCHMARK_BOUNDARY)
    comparisons = {
        'C5_muS': at_threshold,
        'C5_low': checkt3a4_nativesmeft_handoff_matrix_comparison(decode_native(native_low['C5_low_GeVinv']),
                                    decode_native(ref_low['C5_low_GeVinv'])),
        'masses_eV': observable_comparison(native_low['masses_eV'], ref_low['masses_eV']),
        'mass_splittings_eV2': observable_comparison([native_low[k] for k in checkt3a4_nativesmeft_handoff_SPLITTINGS],
                                                    [ref_low[k] for k in checkt3a4_nativesmeft_handoff_SPLITTINGS]),
        'PMNS_abs': observable_comparison(native_low['PMNS_abs'], ref_low['PMNS_abs']),
    }
    for key in ('sin2_theta', 'theta_deg'):
        comparisons[key] = observable_comparison([native_low[key][k] for k in checkt3a4_nativesmeft_handoff_ANGLES],
                                                 [ref_low[key][k] for k in checkt3a4_nativesmeft_handoff_ANGLES])
    ordering_agrees = native_low['ordering'] == ref_low['ordering']
    return {
        'format': 't3-a4-native-smeft-handoff-v1', 'model': 'A_-4',
        'passed': ordering_agrees and all(x['all_entries_agree'] for x in comparisons.values()),
        'scope': 'Leading-power fixed-order C5 at muS with one-loop SMEFT evolution below muS',
        'comparison_relative_tolerance': checkt3a4_nativesmeft_handoff_RTOL, 'comparison_absolute_tolerance_fraction': checkt3a4_nativesmeft_handoff_ATOL_FRACTION,
        'observable_order': {'mass_splittings_eV2': list(checkt3a4_nativesmeft_handoff_SPLITTINGS), 'angles': list(checkt3a4_nativesmeft_handoff_ANGLES)},
        'sources': {key: {'path': str(p), 'sha256': digest_file(p)} for key, p in
                    zip(('native_numerics', 'fixed_order_audit', 'scalar_endpoint'),
                        (native_path, benchmark_path, endpoint_path))},
        'native': native_low, 'fixed_order_reference': ref_low,
        'ordering_agrees': ordering_agrees, 'comparisons': comparisons,
    }


def checkt3a4_nativesmeft_handoff_main():
    parser = argparse.ArgumentParser(description='Evolve the verified native A(-4) C5 and the fixed-order reference in SMEFT.')
    parser.add_argument('native_numerics', type=Path)
    parser.add_argument('--benchmark', required=True, type=Path)
    parser.add_argument('--scalar-endpoint', type=Path, default=B1/'scalar_matching_input.json')
    parser.add_argument('--scale', default=checkt3a4_nativesmeft_handoff_MZ_GEV, type=float, help='SMEFT endpoint in GeV')
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    try:
        report = checkt3a4_nativesmeft_handoff_run(args.native_numerics, args.benchmark, args.scalar_endpoint, args.scale)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        payload = json.dumps(report, indent=2, allow_nan=False) + '\n'
        with args.output.open('x', encoding='utf-8') as handle:
            handle.write(payload)
    except (OSError, ValueError, KeyError, TypeError, RuntimeError) as exc:
        parser.exit(2, f'BLOCKED: {exc}\n')

    native = report['native']
    checks = report['comparisons']
    print(f'A(-4) native SMEFT handoff at {native["mu_low_GeV"]:g} GeV: '
          f'{"PASSED" if report["passed"] else "FAILED"}')
    print(f'C5 low-scale relative residual: {checks["C5_low"]["relative_frobenius_difference"]:.3e}')
    print(f'Ordering: {native["ordering"]}')
    print('Masses [eV]:', ', '.join(f'{m:.9g}' for m in native['masses_eV']))
    print('Angles (12, 13, 23) [deg]:', ', '.join(f'{v:.9g}' for v in native['theta_deg'].values()))
    print('Report:', args.output)
    return 0 if report['passed'] else 1

# CompareT3A4NativeEFT1Running reference
#!/usr/bin/env python3















comparet3a4_nativeeft1_running_ANGLES = checkt3a4_nativesmeft_handoff_ANGLES
comparet3a4_nativeeft1_running_MZ_GEV = checkt3a4_nativesmeft_handoff_MZ_GEV
comparet3a4_nativeeft1_running_SPLITTINGS = checkt3a4_nativesmeft_handoff_SPLITTINGS
comparet3a4_nativeeft1_running_evolve = checkt3a4_nativesmeft_handoff_evolve
check_fixed_order_handoff = checkt3a4_nativesmeft_handoff_run
comparet3a4_nativeeft1_running_matrix_comparison = checkt3a4_native_weinberg_numerics_matrix_comparison
comparet3a4_nativeeft1_running_require = checkt3a4_native_weinberg_numerics_require



FIXED_PIECES = ('fermion_finite', 'scalar_eft_log', 'scalar_finite', 'sequential_total')


def relative_difference(value, reference):
    return float(np.linalg.norm(value - reference) / np.linalg.norm(reference))


def matrix_shift(delta, reference):
    return {'delta_GeVinv': encode_native(delta),
            'norm_relative_to_fixed_order': float(np.linalg.norm(delta) / np.linalg.norm(reference))}


def observable_shifts(running, fixed):
    masses = np.array(fixed['masses_eV'])
    running_masses = np.array(running['masses_eV'])
    return {
        'mass_absolute_shift_eV': (running_masses - masses).tolist(),
        'mass_relative_shift_percent': [100 * (new - old) / old if old else None
                                        for new, old in zip(running_masses.tolist(), masses.tolist())],
        'mass_splitting_shift_eV2': {key: running[key] - fixed[key] for key in comparet3a4_nativeeft1_running_SPLITTINGS},
        'theta_shift_deg': {key: running['theta_deg'][key] - fixed['theta_deg'][key] for key in comparet3a4_nativeeft1_running_ANGLES},
        'sin2_theta_shift': {key: running['sin2_theta'][key] - fixed['sin2_theta'][key] for key in comparet3a4_nativeeft1_running_ANGLES},
    }


def tree_bubble_at_running_point(first, running, cg, trajectory, fixed):
    # Change the scalar-threshold inputs while holding LLSS at its tree boundary.
    mu_f, mu_s = fixed['muF_GeV'], fixed['muS_GeV']
    context = trajectory.context(mu_s, mu_f, mu_s)
    wbar, _ = three_flavour_wbar(first)
    scales = fixed['rgbeta_topology_dictionary']['abs_yukawa_reference_over_native']
    tree = formal_tree_master(wbar / np.prod(scales), cg)
    heavy = np.arange(len(context.higgs), context.ns)
    result = match_scalar_threshold(
        full_wilson_ms=tree, full_quartic_ms=context.quartic,
        lepton_indices=np.asarray(context.leptons), higgs_indices=np.asarray(context.higgs),
        heavy_indices=heavy, R_wilson_from_background=np.eye(len(heavy)), mu_s=mu_s,
        scalar_mass2_background=np.diag(np.repeat(running['scalar_squared_masses_at_muS_GeV2'], [2, 6])),
        mode='rge_improved',
    )
    return result['c5_scalar_bubble']


def comparet3a4_nativeeft1_running_run(native_path, benchmark_path, a4, batch1, scale=comparet3a4_nativeeft1_running_MZ_GEV):
    paths = {
        'batch1_fermion_endpoint': batch1/'fermion_matching_input.json',
        'batch1_scalar_endpoint': batch1/'scalar_matching_input.json',
        'batch1_manifest': batch1/'manifest.json',
        'batch1_trajectory': batch1/'trajectories.npz',
        'tree_seed': a4/'data/eft1_after_F_wilson_seed.json',
        'quartic_seed': a4/'data/eft1_after_F_scalar_quartic_seed.json',
    }
    audit = read_json(benchmark_path)
    for key, path in paths.items():
        expected = audit['source_files'][key]['sha256']
        same = digest_file(path) == expected if key == 'batch1_trajectory' else _matches_text_digest(path, expected)
        comparet3a4_nativeeft1_running_require(same, f'Source differs from the benchmark: {key}')
    baseline = check_fixed_order_handoff(native_path, benchmark_path, paths['batch1_scalar_endpoint'], scale)
    comparet3a4_nativeeft1_running_require(baseline['passed'], 'Native fixed-order SMEFT handoff differs from the reference')

    native = read_json(native_path)
    fixed = audit['fixed_order_same_point']
    benchmark = fixed['signed_symmetric_coefficients_GeVinv']
    seeds = {key: native['comparisons'][key]['actual_GeVinv'] for key in FIXED_PIECES}
    for key, value in seeds.items():
        comparet3a4_nativeeft1_running_require(comparet3a4_nativeeft1_running_matrix_comparison(decode_native(value), decode_native(benchmark[key]))['all_entries_agree'],
                f'Native fixed-order coefficient differs from the benchmark: {key}')
    point = {**fixed, 'signed_symmetric_coefficients_GeVinv': {**benchmark, **seeds}}
    first = read_json(paths['batch1_fermion_endpoint'])
    scalar = read_json(paths['batch1_scalar_endpoint'])
    cg, portal_map = portal_coordinate_map(read_json(paths['tree_seed']), read_json(paths['quartic_seed']))
    comparet3a4_nativeeft1_running_require(np.isclose(portal_map['lambda_reference_over_lambda_native'],
                       fixed['rgbeta_topology_dictionary']['lambda_reference_over_lambda_native'],
                       rtol=1e-12, atol=0), 'Native portal conversion changed')
    print('Evolving tree LLSS and finite hard LLHH from the common fermion threshold...')
    trajectory = build_running_context(batch1, fixed['muF_GeV'], fixed['muS_GeV'])
    running = evolve_topology(point, cg, trajectory, first, scalar)
    archived = audit['eft1_running_topology']
    c5_running = decode_native(running['C5_muS_GeVinv'])
    c5_fixed = decode_native(seeds['sequential_total'])
    comparet3a4_nativeeft1_running_require(comparet3a4_nativeeft1_running_matrix_comparison(decode_native(running['strict_fixed_order_C5_muS_GeVinv']),
                              c5_fixed)['all_entries_agree'], 'Frozen EFT1 control disagrees with native C5')
    reproduced = {key: relative_difference(decode_native(running[key]), decode_native(archived[key]))
                  for key in ('C5_muS_GeVinv', 'scalar_EFT_LLHH_muS_GeVinv', 'scalar_finite_muS_GeVinv')}
    comparet3a4_nativeeft1_running_require(max(reproduced.values()) < 5e-8, 'Evolved EFT1 disagrees with the archived running case')

    bubble_tree = tree_bubble_at_running_point(first, running, cg, trajectory, fixed)
    bubble_fixed = decode_native(seeds['scalar_finite'])
    bubble_run = decode_native(running['scalar_finite_muS_GeVinv'])
    llhh_fixed = decode_native(seeds['fermion_finite']) + decode_native(seeds['scalar_eft_log'])
    contributions = {
        'LLHH_evolution_beyond_fixed_order': decode_native(running['scalar_EFT_LLHH_muS_GeVinv']) - llhh_fixed,
        'scalar_quartics_and_masses_at_muS': bubble_tree - bubble_fixed,
        'evolved_LLSS_in_scalar_bubble': bubble_run - bubble_tree,
    }
    delta = c5_running - c5_fixed
    closure = float(np.linalg.norm(sum(contributions.values()) - delta) / np.linalg.norm(c5_fixed))
    comparet3a4_nativeeft1_running_require(closure < 1e-12, 'Scalar-EFT shift decomposition does not close')

    fixed_low = baseline['native']
    running_low = comparet3a4_nativeeft1_running_evolve(c5_running, scalar, scale, 'eft1_running_topology.C5_muS_GeVinv')
    running_low['status'] = 'RunningAminus4TopologyEvolvedInSMEFT'
    return {
        'format': 't3-a4-native-eft1-running-comparison-v1', 'model': 'A_-4', 'passed': True,
        'scope': 'Tree LLSS plus finite hard LLHH with the existing six-term EFT1 evolution and finite joint scalar bubble',
        'comparison': 'Fixed-order native boundary versus EFT1 running and scalar matching with running inputs',
        'sources': {k: {'path': str(p), 'sha256': digest_file(p)} for k, p in
                    {**paths, 'native_numerics': native_path, 'fixed_order_audit': benchmark_path}.items()},
        'muF_GeV': fixed['muF_GeV'], 'muS_GeV': fixed['muS_GeV'], 'mu_low_GeV': scale,
        'eft1_running_topology': running,
        'archived_running_relative_residuals': reproduced,
        'C5_muS_fixed_GeVinv': encode_native(c5_fixed),
        'C5_muS_total_shift': matrix_shift(delta, c5_fixed),
        'C5_muS_shift_components': {k: matrix_shift(v, c5_fixed) for k, v in contributions.items()},
        'C5_muS_shift_closure_relative_to_fixed_order': closure,
        'C5_low_relative_shift': relative_difference(decode_native(running_low['C5_low_GeVinv']),
                                                     decode_native(fixed_low['C5_low_GeVinv'])),
        'fixed_order_at_low_scale': fixed_low, 'eft1_running_at_low_scale': running_low,
        'low_scale_observable_shifts': observable_shifts(running_low, fixed_low),
    }


def comparet3a4_nativeeft1_running_main():
    parser = argparse.ArgumentParser(description='Compare fixed-order and scalar-EFT-evolved A(-4) at the native benchmark.')
    parser.add_argument('native_numerics', type=Path)
    parser.add_argument('--benchmark', required=True, type=Path)
    parser.add_argument('--a4-dir', type=Path, default=A4)
    parser.add_argument('--batch1-dir', type=Path, default=B1)
    parser.add_argument('--scale', type=float, default=comparet3a4_nativeeft1_running_MZ_GEV, help='SMEFT endpoint in GeV')
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    try:
        comparet3a4_nativeeft1_running_require(not args.output.exists(), f'Output already exists: {args.output}')
        report = comparet3a4_nativeeft1_running_run(args.native_numerics, args.benchmark, args.a4_dir, args.batch1_dir, args.scale)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        payload = json.dumps(report, indent=2, allow_nan=False) + '\n'
        with args.output.open('x', encoding='utf-8') as handle:
            handle.write(payload)
    except (OSError, ValueError, KeyError, TypeError, RuntimeError) as exc:
        parser.exit(2, f'BLOCKED: {exc}\n')
    print('A(-4) scalar EFT running comparison: PASSED')
    print(f'C5 shift at muS: {100*report["C5_muS_total_shift"]["norm_relative_to_fixed_order"]:.4f}%')
    print(f'C5 shift at {args.scale:g} GeV: {100*report["C5_low_relative_shift"]:.4f}%')
    low = report['eft1_running_at_low_scale']
    print('Masses [eV]:', ', '.join(f'{m:.9g}' for m in low['masses_eV']))
    print('Angles (12, 13, 23) [deg]:', ', '.join(f'{v:.9g}' for v in low['theta_deg'].values()))
    print('Report:', args.output)
    return 0


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('CheckT3A4NativeWeinbergNumerics', 'CheckT3A4NativeSMEFTHandoff', 'CompareT3A4NativeEFT1Running')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.matching.native_a4_running <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'CheckT3A4NativeWeinbergNumerics':
        raise SystemExit(checkt3a4_native_weinberg_numerics_main())
    elif check == 'CheckT3A4NativeSMEFTHandoff':
        raise SystemExit(checkt3a4_nativesmeft_handoff_main())
    elif check == 'CompareT3A4NativeEFT1Running':
        raise SystemExit(comparet3a4_nativeeft1_running_main())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
