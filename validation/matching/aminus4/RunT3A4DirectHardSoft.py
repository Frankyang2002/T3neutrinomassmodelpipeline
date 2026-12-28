#!/usr/bin/env python3
"""Audit the A(-4) three-F/joint-two-S direct hard/soft channel.

Uses saved Matchete outputs and the existing running boundary. The optional
UV registry enables a signed fixed-order topology comparison in a declared
Weyl convention. The same signed boundary can be evolved with the existing
SMEFT solver to obtain benchmark masses and PMNS magnitudes. The optional
scalar-EFT running uses the archived renormalisable trajectory.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from validation.matching.NativeExpressionChecks import DirectBridgeError, digest_file
from validation.matching.conditional.a4_direct_hard_soft import audit_direct_sources, audit_llss_first_threshold, evolve_topology, fixed_order_same_point, formal_numeric_direct_remainder, llss_cross_portal_matching, llss_matching_log_check, portal_coordinate_map, scalar_potential_dictionary, strict_scalar_threshold_check
from validation.matching.background.general_batch1_api import decode_native, encode_native
from Numerical.running.SMEFT import (
    SMWeinbergInitialConditions, evolve_sm_weinberg,
)
from Numerical.observables.Neutrinos import calculate_neutrino_observables
from Numerical.observables.Neutrinos import (
    charged_lepton_mass_basis_matrix, neutrino_mass_from_c5,
)

A4 = ROOT/'output/parallel_t3/full_general_final_one_batch/thesis_a4_fresh_f_v3/A_-4'
B1 = ROOT/'output/parallel_t3/full_general_batch1/thesis_full_general_batch1_v1/A_-4'
DEFAULT_OUT = ROOT/'output/parallel_t3/a4_direct_hard_soft_bridge_v1/A_-4'
CLASS_A_UV = (ROOT/'output/general_observable/physical_normalisation/'
              'a0_native_quadratic_20261103_113349/A_+0_native_action.json')
SPINOR_ACTION = ROOT/'output/general_observable/a_minus4_boundary_batch1/native_spinor_action.json'
UV_RGBETA = (ROOT/'output/studies/general_scalar_extended/complete_scalar_symbolic'
             /'thesis_full_general_sym_v1/A_m4/uv_rgbeta.json')


def _json(path: Path) -> dict:
    data = json.loads(path.read_text(encoding='utf-8-sig'))
    if not isinstance(data, dict):
        raise DirectBridgeError('Not a JSON object: '+str(path))
    return data


def _require(ok: bool, message: str) -> None:
    if not ok:
        raise DirectBridgeError(message)


def _matches_text_digest(path: Path, expected_sha: str) -> bool:
    lf = path.read_bytes().replace(b'\r\n', b'\n')
    return expected_sha in (sha256(lf).hexdigest(), sha256(lf.replace(b'\n', b'\r\n')).hexdigest())


def _run_smeft(c5: np.ndarray, scalar_endpoint: dict, mu_low_gev: float,
               *, boundary: str, status: str) -> dict:
    mu_s = float(scalar_endpoint['scale_GeV'])
    _require(0 < mu_low_gev <= mu_s, 'SMEFT scale must satisfy 0 < mu_low <= muS')
    _require(scalar_endpoint.get('no_heavy_fermions_active') is True,
             'SMEFT handoff requires the scalar-only EFT endpoint')
    values = scalar_endpoint['native_eft1_rgbeta_couplings_at_muS']
    sm = {}
    for name in ('gY', 'g2', 'g3', 'lambdaH'):
        value = complex(decode_native(values[name]).item())
        _require(np.isfinite(value) and value.imag == 0, f'{name} must be finite and real')
        sm[name] = value.real

    # In the signed A(-4) frame the scalar-EFT tensor uses conjugated archive
    # entries on left-Weyl bilinears. The SMEFT solver uses Dirac matrices.
    yukawas = {name: decode_native(values[name]) for name in ('ye', 'yu', 'yd')}
    initial = SMWeinbergInitialConditions(**sm, **yukawas, K=c5)
    low = evolve_sm_weinberg(initial, mu_s, mu_low_gev, rtol=1e-9, atol=1e-25)
    vev_gev = 246.22
    mass = neutrino_mass_from_c5(low.K, vev_gev=vev_gev)
    mass_flavour = charged_lepton_mass_basis_matrix(mass, low.ye)
    obs = calculate_neutrino_observables(mass_flavour)
    _require(obs.takagi_residual < 1e-10, 'Low-scale Takagi diagonalisation failed')
    return {
        'status': status,
        'boundary': boundary,
        'renormalisable_boundary': 'Tree continuity from the archived scalar EFT endpoint',
        'sm_yukawa_convention': 'Archived SM Yukawas used as Dirac matrices with doublet-row indices',
        'muS_GeV': low.mu_initial,
        'mu_low_GeV': low.mu_final,
        'vev_GeV': vev_gev,
        'solver_evaluations': low.nfev,
        'C5_low_GeVinv': encode_native(low.K),
        'm_nu_low_GeV': encode_native(mass),
        'masses_eV': obs.masses_ev.tolist(),
        'delta_m21_sq_eV2': obs.delta_m21_sq_ev2,
        'delta_m31_sq_eV2': obs.delta_m31_sq_ev2,
        'delta_m32_sq_eV2': obs.delta_m32_sq_ev2,
        'ordering': obs.ordering,
        'PMNS_abs': obs.pmns_abs.tolist(),
        'takagi_relative_residual': obs.takagi_residual,
    }


def run(a4: Path, batch1: Path, uv_cg_path: Path | None = None,
        *, mu_low_gev: float | None = None, eft1_running: bool = False,
        llss_rg_check: bool = False, scalar_threshold_check: bool = False,
        llss_finite_impact: bool = False) -> dict:
    if llss_finite_impact:
        llss_rg_check = eft1_running = True
        if mu_low_gev is None:
            mu_low_gev = 91.1876
    need_uv_rge = llss_rg_check or scalar_threshold_check
    _require((mu_low_gev is None and not eft1_running and not need_uv_rge) or uv_cg_path is not None,
             'RG checks and evolution require the signed UV CG comparison')
    status_path = a4/'native_two_threshold_status.json'
    audit_path = a4/'A_joint_scalar_lagrangian_audit.json'
    match_path = a4/'A_joint_scalar_match_diagnostics.json'
    hard_path = a4/'data/eft1_after_F_one_loop_inputform.txt'
    soft_path = a4/'A_scalar_soft_only_unrenormalized.txt'
    w_path = a4/'A_EFT1_Wilson_definitions.json'
    f_path = batch1/'fermion_matching_input.json'
    s_path = batch1/'scalar_matching_input.json'
    all_paths = {
        'fresh_native_status': status_path,
        'fresh_lagrangian_audit': audit_path,
        'fresh_joint_match_audit': match_path,
        'fresh_full_F_one_loop_source': hard_path,
        'fresh_scalar_soft_Weinberg_source': soft_path,
        'fresh_three_flavour_W_definition': w_path,
        'batch1_fermion_endpoint': f_path,
        'batch1_scalar_endpoint': s_path,
    }
    if uv_cg_path is not None:
        all_paths.update(uv_cg_registry=uv_cg_path, a4_uv_spinor_action=SPINOR_ACTION,
                         tree_seed=a4/'data/eft1_after_F_wilson_seed.json',
                         quartic_seed=a4/'data/eft1_after_F_scalar_quartic_seed.json')
    if eft1_running or need_uv_rge:
        all_paths['batch1_manifest'] = batch1/'manifest.json'
    if eft1_running:
        all_paths['batch1_trajectory'] = batch1/'trajectories.npz'
    if need_uv_rge:
        all_paths['batch1_uv_rgbeta'] = UV_RGBETA
    if scalar_threshold_check:
        all_paths['fresh_contracted_scalar_EFT_tree'] = a4/'A_EFT1_tree_contracted.txt'
    for p in all_paths.values():
        _require(p.is_file(), 'Required source missing: '+str(p))
    if eft1_running or need_uv_rge:
        manifest = _json(all_paths['batch1_manifest'])
        for stage, path in (('fermion', f_path), ('scalar', s_path)):
            _require(_matches_text_digest(path, manifest[f'{stage}_matching_input_sha256']),
                     f'The {stage} endpoint does not match the Batch 1 manifest')
    if need_uv_rge:
        _require(_matches_text_digest(UV_RGBETA, manifest['symbolic_provenance']['uv_sha256']),
                 'The UV RGBeta source does not match the Batch 1 manifest')
        uv_rge = _json(UV_RGBETA)
    status = _json(status_path)
    lag = _json(audit_path)
    match = _json(match_path)
    w = _json(w_path)
    _require(status.get('status') ==
             'A_PhysicalScalarSoftOnly_HardInheritanceAndWilsonRGPending',
             'Fresh A4 joint scalar-soft run did not succeed')
    _require(status.get('model') == 'A_-4' and
             status.get('heavy_fermion_flavours') == 3 and
             status.get('fermion_groups') == [['F']] and
             status.get('scalar_groups') == [['S1','S2']] and
             status.get('first_threshold_reused') is False and
             status.get('A_joint_scalar_match_performed') is True and
             status.get('A_physical_scalar_soft_Weinberg_terms') == 10 and
             status.get('exploratory_source_theory_used') is False,
             'Full three-F/fresh-F/joint-two-S source conditions changed')
    _require(lag.get('CheckLagrangian_original') == 'True' and
             lag.get('accepted_canonicalisation') == 'ExactSavedTree' and
             lag.get('projection_used_for_physical_match') is False,
             'A4 saved native EFT1 did not validate exactly')
    _require(match.get('matching_at_one_loop_succeeded') is True and
             match.get('source_theory') == 'ExactSavedTree' and
             match.get('exploratory_non_equivalent_source') is False,
             'Native scalar matching was not source-exact')
    _require(w.get('all_three_fermions_integrated_together') is True and
             w.get('W12[p,q]') == 'Sum[y1[p,r]*y2[q,r]/MF[r],{r,1,3}]',
             'F boundary three-flavour Wilson definition changed')
    hard_source = hard_path.read_text(encoding='utf-8-sig')
    symbolic = audit_direct_sources(hard_source, soft_path.read_text(encoding='utf-8-sig'))
    f_matching, s_matching = _json(f_path), _json(s_path)
    numeric = formal_numeric_direct_remainder(f_matching, s_matching)
    report = {
        'format':'t3-a4-direct-hard-soft-source-bridge-v1',
        'status':'SourceVerifiedFormalDirectChannel_PolePairedNotFullC5',
        'model':'A_-4',
        'fresh_first_threshold_recomputed':False,
        'matching_engine':'Matchete; existing exact saved outputs only; no re-execution',
        'source_files':{key:{'project_path':str(path.relative_to(ROOT))
                             if path.is_relative_to(ROOT) else str(path),
                             'sha256':digest_file(path)}
                        for key, path in all_paths.items()},
        'source_audit':asdict(symbolic),
        'fermion_llss_source_audit':audit_llss_first_threshold(hard_source),
        'numerical_formal_channel':numeric,
        'full_F_finite_MSbar_Wilson_boundary_computed':False,
        'all_F_one_loop_operator_mixing_inherited':False,
        'one_loop_EFT1_Wilson_RG_performed':False,
        'full_joint_scalar_hard_plus_soft_matching_performed':False,
        'physical_C5_computed':False,
        'next_physics_blocker':(
            'Resolve the finite hypercharge and four-Yukawa LLSS terms with '
            'renormalised matching, and certify operator and field normalisation '
            'for any scalar-threshold contributions outside the LLSS bubble.'),
    }
    if uv_cg_path is not None:
        uv_cg = _json(uv_cg_path)
        if uv_cg.get('model') == 'A_+0':
            for relative in ('Lagrangian/model/T3Fields.wl', 'Lagrangian/model/T3ModelCatalog.wl',
                             'Lagrangian/model/SU2Invariants.wl', 'Lagrangian/interactions/T3Topology.wl'):
                _require(_matches_text_digest(ROOT/relative, uv_cg['source_sha256'].get(relative)),
                         'Class-A CG construction source changed: '+relative)
        tree_seed, quartic_seed = (_json(all_paths[key]) for key in ('tree_seed', 'quartic_seed'))
        same_point = fixed_order_same_point(f_matching, s_matching, tree_seed, quartic_seed,
                                            uv_cg, _json(SPINOR_ACTION), rgbeta_inputs=True)
        dictionary = same_point['rgbeta_topology_dictionary']
        yukawa_scales = dictionary['abs_yukawa_reference_over_native']
        report['fixed_order_same_point'] = same_point
        report['fermion_llss_cross_portal'] = llss_cross_portal_matching(
            hard_source, tree_seed, quartic_seed, f_matching, yukawa_scales=yukawa_scales)
        if llss_rg_check:
            from validation.rge.T3A4NativeWilsonBridge import three_flavour_wbar

            checks = llss_matching_log_check(
                hard_source, tree_seed, f_matching, uv_rge,
                same_point['native_yukawa_CG_frobenius_norms'])
            _require(np.allclose(checks['abs_yukawa_reference_over_native'], yukawa_scales, rtol=1e-12, atol=0),
                     'RGBeta Yukawa conversion differs between C5 and LLSS')
            tree, _ = three_flavour_wbar(f_matching)
            tree = tree/np.prod(yukawa_scales)
            cross = decode_native(report['fermion_llss_cross_portal']['finite_hard_Wbar_muF_GeVinv'])
            gauge = decode_native(checks['hypercharge_matching']['finite_Wbar_muF_GeVinv'])
            four_yukawa = decode_native(checks['four_yukawa_field_matching']['finite_Wbar_muF_GeVinv'])
            correction = cross+gauge+four_yukawa
            checks['renormalised_LLSS_boundary'] = {
                'status': 'AllArchivedLLSSChannelsMatchedInDeclaredBasis',
                'cross_portal_finite_Wbar_GeVinv': encode_native(cross),
                'tree_Wbar_GeVinv': encode_native(tree),
                'one_loop_Wbar_GeVinv': encode_native(correction),
                'tree_plus_one_loop_Wbar_GeVinv': encode_native(tree+correction),
                'one_loop_Wbar_frobenius_GeVinv': float(np.linalg.norm(correction)),
                'included_in_one_loop_C5': False,
            }
            report['fermion_llss_rg_check'] = checks
            report['next_physics_blocker'] = (
                'Certify the scalar threshold beyond the tested LLSS bubble and '
                'extend the operator and matching checks to the other models.')
        if scalar_threshold_check:
            tree_source = all_paths['fresh_contracted_scalar_EFT_tree'].read_text(encoding='utf-8-sig')
            report['strict_scalar_threshold_check'] = strict_scalar_threshold_check(
                same_point, tree_source, tree_seed, quartic_seed, f_matching, s_matching, uv_rge['metadata'])
            report['scalar_potential_dictionary'] = scalar_potential_dictionary(tree_source, quartic_seed)
            report['next_physics_blocker'] = (
                'Verify native RGBeta action components against the reference tensors and '
                'establish same-point physical checks for the other models.')
        if eft1_running:
            from validation.matching.aminus4.RunT3A4WilsonMixing import build_running_context

            cg, portal_map = portal_coordinate_map(tree_seed, quartic_seed)
            trajectory = build_running_context(batch1, same_point['muF_GeV'], same_point['muS_GeV'])
            delta_wbar = (decode_native(report['fermion_llss_rg_check']
                                       ['renormalised_LLSS_boundary']['one_loop_Wbar_GeVinv'])
                          if llss_finite_impact else None)
            report['eft1_running_topology'] = {
                **evolve_topology(same_point, cg, trajectory, f_matching, s_matching,
                                  finite_llss_wbar=delta_wbar),
                'portal_coordinate_map': portal_map,
                'lambdaT3_reference_at_muF': dictionary['lambdaT3_reference_at_muF'],
            }
            report['one_loop_EFT1_Wilson_RG_performed'] = True
        if mu_low_gev is not None:
            if eft1_running:
                c5 = decode_native(report['eft1_running_topology']['C5_muS_GeVinv'])
                report['running_topology_smeft'] = _run_smeft(
                    c5, s_matching, mu_low_gev, boundary='eft1_running_topology.C5_muS_GeVinv',
                    status='RunningAminus4TopologyEvolvedInSMEFT')
                if llss_finite_impact:
                    impact = report['eft1_running_topology']['finite_llss_impact']
                    corrected = _run_smeft(
                        decode_native(impact['C5_with_finite_LLSS_muS_GeVinv']),
                        s_matching, mu_low_gev,
                        boundary='eft1_running_topology.finite_llss_impact.C5_with_finite_LLSS_muS_GeVinv',
                        status='Aminus4SMEFTWithIsolatedFiniteLLSSBoundaryCorrection')
                    base = report['running_topology_smeft']
                    low = decode_native(base['C5_low_GeVinv'])
                    shift = decode_native(corrected['C5_low_GeVinv']) - low
                    impact['SMEFT_with_finite_LLSS'] = corrected
                    impact['delta_C5_low_GeVinv'] = encode_native(shift)
                    impact['fractional_C5_shift_low'] = float(np.linalg.norm(shift)/np.linalg.norm(low))
                    impact['mass_shifts_eV'] = (np.asarray(corrected['masses_eV'])
                                                - np.asarray(base['masses_eV'])).tolist()
            else:
                if scalar_threshold_check:
                    boundary = 'strict_scalar_threshold_check.strict_C5_SMEFT_muS_GeVinv'
                    c5 = decode_native(report['strict_scalar_threshold_check']['strict_C5_SMEFT_muS_GeVinv'])
                else:
                    boundary = 'fixed_order_same_point.signed_symmetric_coefficients_GeVinv.sequential_total'
                    c5 = decode_native(same_point['signed_symmetric_coefficients_GeVinv']['sequential_total'])
                report['fixed_order_smeft'] = _run_smeft(
                    c5, s_matching, mu_low_gev, boundary=boundary,
                    status='SignedFixedOrderTopologyEvolvedInSMEFT')
    return report


def main(argv: list[str] | None=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--a4-dir', type=Path, default=A4)
    p.add_argument('--batch1-a4-dir', type=Path, default=B1)
    p.add_argument('--output-dir', type=Path, default=DEFAULT_OUT)
    p.add_argument('--uv-cg-registry', type=Path, nargs='?', const=CLASS_A_UV,
                   help='Run the signed fixed-order comparison using an A(-4) registry or the archived class-A CGs')
    p.add_argument('--smeft-low-scale', type=float, metavar='GEV',
                   help='Evolve the selected signed topology boundary in SMEFT (requires --uv-cg-registry)')
    p.add_argument('--eft1-running', action='store_true',
                   help='Run the signed topology with scalar-EFT Wilson evolution and a joint scalar bubble')
    p.add_argument('--llss-rg-check', action='store_true',
                   help='Check LLSS matching logs and all finite terms in the archived LLSS inventory')
    p.add_argument('--llss-finite-impact', action='store_true',
                   help='Propagate the finite LLSS correction through EFT1 and SMEFT using the same inputs')
    p.add_argument('--scalar-threshold-check', action='store_true',
                   help='Audit the A(-4) scalar operator inventory and strict one-loop scalar matching')
    args = p.parse_args(argv)
    if args.smeft_low_scale is not None and args.uv_cg_registry is None:
        p.error('--smeft-low-scale requires --uv-cg-registry')
    if args.eft1_running and args.uv_cg_registry is None:
        p.error('--eft1-running requires --uv-cg-registry')
    if args.llss_rg_check and args.uv_cg_registry is None:
        p.error('--llss-rg-check requires --uv-cg-registry')
    if args.llss_finite_impact and args.uv_cg_registry is None:
        p.error('--llss-finite-impact requires --uv-cg-registry')
    if args.scalar_threshold_check and args.uv_cg_registry is None:
        p.error('--scalar-threshold-check requires --uv-cg-registry')
    dest = args.output_dir/'A4_direct_hard_soft_formal_audit.json'
    if dest.exists():
        p.error('Refusing to overwrite existing result: '+str(dest))
    try:
        report = run(args.a4_dir.resolve(), args.batch1_a4_dir.resolve(), args.uv_cg_registry,
                     mu_low_gev=args.smeft_low_scale, eft1_running=args.eft1_running,
                     llss_rg_check=args.llss_rg_check, scalar_threshold_check=args.scalar_threshold_check,
                     llss_finite_impact=args.llss_finite_impact)
    except (OSError, ValueError, KeyError, TypeError, RuntimeError) as exc:
        p.exit(2, 'BLOCKED: '+str(exc)+'\n')
    dest.parent.mkdir(parents=True, exist_ok=True)
    temporary = dest.with_suffix('.json.partial')
    temporary.write_text(json.dumps(report, indent=2, sort_keys=True,
                                    allow_nan=False)+'\n', encoding='utf-8')
    temporary.replace(dest)
    norm = report['numerical_formal_channel']['ordered_formal_finite_frobenius_GeVinv']
    print('A(-4) direct hard/soft Laurent source audit: PASSED')
    print('A(-4) heavy-flavour mass basis:', report['numerical_formal_channel']['MF_mass_basis'])
    print('A(-4) native LLSS Laurent terms audited:', report['fermion_llss_source_audit']['LLSS_source_terms'])
    print('A(-4) ordered formal finite remainder norm [GeV^-1]:',f'{norm:.9e}')
    if 'fixed_order_same_point' in report:
        residual = report['fixed_order_same_point']['hierarchy_sweep'][0]['leading_power_relative_residual']
        print('A(-4) signed leading-power UV/EFT matrix residual:', f'{residual:.3e}')
        llss = report['fermion_llss_cross_portal']
        print('A(-4) finite cross-portal LLSS norm [GeV^-1]:', f'{llss["finite_hard_Wbar_muF_frobenius_GeVinv"]:.9e}')
        print('A(-4) cross-portal LLSS hard/soft vs UV:',
              f'{llss["UV_leading_power_minus_hard_and_soft_relative_residual"]:.3e}')
    if 'fermion_llss_rg_check' in report:
        checks = report['fermion_llss_rg_check']
        maximum = max(c['scale_consistency_relative_residual'] for c in checks['channels'].values())
        print('A(-4) LLSS matching-log scale consistency residual:', f'{maximum:.3e}')
        print('A(-4) four-Yukawa error from conflating heavy mass labels:',
              f'{checks["four_yukawa_log_aliasing_relative_error_at_muF"]:.3%}')
        fields = checks['four_yukawa_field_matching']
        maximum = max(r for ch in fields['channels'].values() for r in ch['relative_residuals'].values())
        print('A(-4) four-Yukawa LLSS kinetic matching residual:', f'{maximum:.3e}')
        print('A(-4) finite four-Yukawa LLSS norm [GeV^-1]:', f'{fields["finite_Wbar_muF_frobenius_GeVinv"]:.9e}')
        gauge = checks['hypercharge_matching']
        print('A(-4) hypercharge LLSS hard-loop matching residual:', f'{max(gauge["relative_residuals"].values()):.3e}')
        print('A(-4) finite hypercharge LLSS norm [GeV^-1]:', f'{gauge["finite_Wbar_muF_frobenius_GeVinv"]:.9e}')
        total = checks['renormalised_LLSS_boundary']['one_loop_Wbar_frobenius_GeVinv']
        print('A(-4) total archived finite LLSS correction norm [GeV^-1]:', f'{total:.9e}')
    if 'eft1_running_topology' in report:
        running = report['eft1_running_topology']
        print('A(-4) frozen EFT1 ADM + scalar bubble vs UV:',
              f'{running["frozen_total_vs_direct_UV_relative_residual"]:.3e}')
        print('A(-4) scalar-EFT running vs fixed-order C5 shift:',
              f'{running["running_vs_fixed_order_relative_difference"]:.3%}')
        if impact := running.get('finite_llss_impact'):
            print('A(-4) finite LLSS contribution to C5 at muS:',
                  f'{impact["fractional_C5_shift_muS"]:.6%}')
            print('A(-4) finite LLSS contribution to C5 at the low scale:',
                  f'{impact["fractional_C5_shift_low"]:.6%}')
    if 'strict_scalar_threshold_check' in report:
        threshold = report['strict_scalar_threshold_check']
        maximum = max(row['total_vs_direct_UV_leading_power_relative_residual']
                      for row in threshold['matching_scale_scan'])
        print('A(-4) strict dimension-five scalar-threshold topology: one LLSS portal bubble')
        print('A(-4) scalar-scale scan vs direct UV maximum matrix residual:', f'{maximum:.3e}')
        counts = report['scalar_potential_dictionary']
        print('A(-4) mapped scalar potential real directions:',
              counts['real_quartic_rank']+counts['complex_topology_portal_rank'])
    if low := report.get('running_topology_smeft', report.get('fixed_order_smeft')):
        masses = ', '.join(f'{mass:.9e}' for mass in low['masses_eV'])
        print(f'A(-4) signed topology masses at {low["mu_low_GeV"]:g} GeV [eV]: {masses}')
    print('Full EFT matching/renormalised physical C5: NOT COMPUTED')
    print('Output:',dest)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
