"""Independent validation calculations: scalar registry census.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

from hashlib import sha256
from pathlib import Path
import numpy as np
from validation.rge.wilson.nonportal_native_dictionary_v16 import read
from validation.rge.wilson.nonportal_native_dictionary_v16 import sha as full_scalar_census_v17_sha
from validation.rge.wilson.nonportal_native_dictionary_v16 import audit_from_paths as audit_v16
from validation.rge.wilson.nonportal_native_dictionary_v16 import require as full_scalar_census_v17_require
from validation.rge.wilson.nonportal_native_dictionary_v16 import EXPECTED_MODELS
from validation.rge.wilson.nonportal_native_dictionary_v16 import DIMENSIONS
from validation.rge.wilson.nonportal_native_dictionary_v16 import FORMAT as V16_FORMAT
from validation.rge.wilson.nonportal_native_dictionary_v16 import STATUS as V16_STATUS
from validation.rge.wilson.portal_real_action_v9 import STATUS as V9_STATUS
from validation.rge.wilson.portal_real_action_v9 import FORMAT as V9_FORMAT
from validation.rge.wilson.native_context_quartic_v14 import audit_from_paths as audit_v14
from validation.rge.wilson.native_context_quartic_v14 import STATUS as V14_STATUS
from validation.rge.wilson.complex_channels import complex_scalar_bridge_v19_FORMAT as V19_FORMAT
from validation.rge.wilson.complex_channels import complex_scalar_bridge_v19_STATUS as V19_STATUS
from validation.rge.wilson.complex_channels import audit as audit_v19
from validation.rge.wilson.complex_channels import load
from validation.rge.wilson.complex_channels import sha as full_scalar_census_v20_sha
from validation.rge.wilson.complex_channels import require as full_scalar_census_v20_require
from validation.rge.wilson.native_context_quartic_v14 import audit_witness
from validation.rge.wilson.native_context_quartic_v14 import read as read_v14

# full_scalar_census_v17 reference
full_scalar_census_v17_FORMAT='t3-parallel-a-full-real-scalar-census-conditional-v17'
full_scalar_census_v17_STATUS='RealQuartic150of150SourceFrameCensus_NativeProjectorsVerified_PhysicalDictionaryConditional'

def audit_from_paths(root:Path,v16_native:Path,v5_portal:Path,native14:Path,
                     v16_saved:Path,v9_saved:Path,v14_saved:Path)->dict:
    root=Path(root).resolve()
    v16_new=audit_v16(v16_native,v5_portal,native14,root,samples=5)
    v16_old=read(v16_saved)
    full_scalar_census_v17_require(v16_old.get('format')==v16_new['format']==V16_FORMAT and
            v16_old.get('status')==v16_new['status']==V16_STATUS and
            v16_old.get('input_sha256')==v16_new.get('input_sha256'),
            'v16 saved report missing or changed source provenance')
    full_scalar_census_v17_require(v16_old.get('nonportal_coupling_slots')==76 and
            v16_old.get('nonportal_sectors')==48 and
            v16_old.get('certification')==v16_new.get('certification') and
            float(v16_old.get('max_relative_residual',1.))<1e-10 and
            set(v16_old.get('models',{}))==EXPECTED_MODELS,
            'v16 report does not cover 76/48 sectors')
    for tag in EXPECTED_MODELS:
        for fam in ('self1','self2','cross'):
            left=v16_old['models'][tag][fam]
            right=v16_new['models'][tag][fam]
            full_scalar_census_v17_require(left.get('matchete_couplings')==right['matchete_couplings'] and
                    left.get('rgbeta_couplings')==right['rgbeta_couplings'] and
                    np.allclose(left.get('conditional_rgbeta_from_matchete_real_matrix',[]),
                                right['conditional_rgbeta_from_matchete_real_matrix'],atol=1e-10),
                    f'{tag}/{fam}: saved v16 map altered')
    v14_current=audit_v14(root,native14,v9_saved)
    v14_old=read(v14_saved)
    full_scalar_census_v17_require(v14_old.get('status')==v14_current.get('status')==V14_STATUS and
            v14_old.get('input_sha256')==v14_current.get('input_sha256') and
            v14_old.get('source_census')==v14_current.get('source_census') and
            v14_old.get('real_projector_conditionally_verified') is True and
            v14_old.get('physical_Wilson_evolution_authorized') is False and
            v14_old.get('full_scalar_potential_dictionary_certified') is False and
            v14_old.get('native_numeric_S2_frame_verified') is False,
            'saved native RGBeta v14 summary is stale, incomplete or blocked')
    census=v14_current['source_census']
    full_scalar_census_v17_require(census.get('real_registered')==150 and
            census.get('real_diagonal_unit')==150 and
            census.get('portal_response_numeric')==110,
            'native RGBeta full real projectors not 150/110')
    v9=read(v9_saved)
    full_scalar_census_v17_require(v9.get('format')==V9_FORMAT and v9.get('status')==V9_STATUS and
            v9.get('native_Matchete_portal_coupling_slots')==58 and
            v9.get('models_checked')==16 and
            set(v9.get('models',{}))==EXPECTED_MODELS and
            v9.get('certification',{}).get('physical_Wilson_evolution_authorized') is False,
            'saved v9 portal action 58 evidence incomplete')
    models={};total=0
    for tag in sorted(EXPECTED_MODELS):
        nr=sum(len(v16_new['models'][tag][fam]['rgbeta_couplings'])
               for fam in ('self1','self2','cross'))
        nh=sum(len(s['rgbeta_registered_couplings']) for s in v9['models'][tag])
        total+=1+nh+nr
        models[tag]={'SM_Higgs_real_couplings':['lambdaH'],
                     'Higgs_portal_real_coupling_slots':nh,
                     'nonportal_scalar_real_coupling_slots':nr,
                     'total_real_quartic_slots':1+nh+nr,
                     'native_RGBeta_real_projector_diagonals_verified':True,
                     'physical_coupling_dictionary_certified':False}
    full_scalar_census_v17_require(total==150,'real quartic 16+58+76 != 150')
    return {'format':full_scalar_census_v17_FORMAT,'status':full_scalar_census_v17_STATUS,
            'native_RGBeta_real_quartic_slots':150,
            'native_RGBeta_real_projector_unit_diagonals':150,
            'native_RGBeta_portal_response_matrix_entries':110,
            'Matchete_Higgs_quartic_slots':16,
            'Matchete_Higgs_portal_slots':58,
            'Matchete_nonportal_scalar_slots':76,
            'Matchete_nonportal_sectors':48,
            'native_RGBeta_complex_quartics_exploratory_only':28,
            'models':models,
            'input_sha256':{name:full_scalar_census_v17_sha(p) for name,p in (
                ('Matchete_nonportal_v16',v16_native),('Matchete_portals_v5',v5_portal),
                ('native_RGBeta_v14',native14),('nonportal_dictionary_v16',v16_saved),
                ('portal_real_action_v9',v9_saved),('native_quartic_v14_summary',v14_saved))},
            'certification':{
                'real_quartic_registration_census_complete':True,
                'native_RGBeta_real_projector_unit_responses_verified':True,
                'Matchete_nonportal_real_CG_action_in_source_aligned_SU2_span':True,
                'independent_Matchete_RGBeta_scalar_component_frame_verified':False,
                'all_complex_matchete_rgbeta_actions_certified':False,
                'BC_minus1_mixed_scalar_mass_diagonalization_certified':False,
                'signed_GammaCCWeyl_certified':False,
                'physical_Wilson_evolution_authorized':False,
                'EFT_order':'UV -> integrate out ALL fermions -> integrate out ALL scalars -> SMEFT'
            }}

# full_scalar_census_v20 reference
V17_FORMAT = full_scalar_census_v17_FORMAT
V17_STATUS = full_scalar_census_v17_STATUS


full_scalar_census_v20_FORMAT='t3-parallel-a-178-real-complex-scalar-registry-census-v20'
full_scalar_census_v20_STATUS='Real150Complex28NativeRegistrationAndConditionalSourceActionCensusComplete_PhysicsBlocked'

def audit(root:Path, v17:Path, v19:Path, native14:Path,
          native18_topology:Path, native18_bc:Path, v15:Path,
          mat50:Path,rgb50:Path,v3:Path)->dict:
    root=root.resolve()
    new=audit_v19(root,native18_topology,native18_bc,native14,v15,mat50,rgb50,v3,samples=3)
    saved=load(v19);real=load(v17)
    full_scalar_census_v20_require(saved.get('format')==new['format']==V19_FORMAT and
            saved.get('status')==new['status']==V19_STATUS and
            saved.get('input_sha256')==new['input_sha256'] and
            saved.get('certification')==new['certification'] and
            saved.get('native_Matchete_topology_CGs')==16 and
            saved.get('native_Matchete_BC_extra_CGs_rechecked')==14 and
            saved.get('baseline_EFT1_complex_slots')==28 and
            saved.get('max_native_topology_6_over_24_real_action_relative_residual',1.)<1e-9,
            'saved v19 missing, stale or inconsistently certified')
    for tag in new['models']:
        full_scalar_census_v20_require(saved['models'][tag]['baseline_complex_quartic_slots']==
                new['models'][tag]['baseline_complex_quartic_slots'],
                tag+': saved v19 complex census tampered')
    # v17 was produced by a source-guarded read-only audit. Recheck every
    # exact witness-file hash rather than relying on its status string alone.
    v17_inputs={
        'Matchete_nonportal_v16':'matchete_nonportal_native_v16.json',
        'Matchete_portals_v5':'matchete_portals_native_v5.json',
        'native_RGBeta_v14':'rgbeta_quartic_projectors_native_v14.json',
        'nonportal_dictionary_v16':'nonportal_dictionary_conditional_v16.json',
        'portal_real_action_v9':'portal_real_action_conditional_v9.json',
        'native_quartic_v14_summary':'native_quartic_projectors_conditional_v14.json',
    }
    recorded=real.get('input_sha256',{})
    full_scalar_census_v20_require(isinstance(recorded,dict) and set(recorded)==set(v17_inputs),
            'v17 recorded input-hash inventory incomplete')
    for label,name in v17_inputs.items():
        witness=root/'output/parallel_t3/wilson'/name
        full_scalar_census_v20_require(witness.is_file() and recorded[label]==full_scalar_census_v20_sha(witness),
                'v17 source-input witness changed: '+name)
    full_scalar_census_v20_require(real.get('format')==V17_FORMAT and real.get('status')==V17_STATUS and
            real.get('native_RGBeta_real_quartic_slots')==150 and
            real.get('native_RGBeta_real_projector_unit_diagonals')==150 and
            real.get('native_RGBeta_portal_response_matrix_entries')==110 and
            real.get('Matchete_nonportal_scalar_slots')==76 and
            real.get('Matchete_Higgs_portal_slots')==58 and
            real.get('Matchete_Higgs_quartic_slots')==16 and
            real.get('certification',{}).get('physical_Wilson_evolution_authorized') is False,
            'saved v17 real-quartic census invalid')
    native=read_v14(native14)
    check=audit_witness(native,root)
    full_scalar_census_v20_require(check['source_census'].get('quartic_registered')==178 and
            check['source_census'].get('real_registered')==150 and
            check['source_census'].get('complex_registered')==28 and
            check['source_census'].get('real_diagonal_unit')==150 and
            check['complex_probe_census'].get('complex_direct_unit_conj_zero')==28,
            'actual installed RGBeta native quartic census changed')
    models={}
    for tag in sorted(new['models']):
        rr=real['models'][tag]['total_real_quartic_slots']
        cc=new['models'][tag]['baseline_complex_quartic_slots']
        models[tag]={'native_RGBeta_real_slots':rr,'native_RGBeta_complex_slots':cc,
                     'quartic_slots_total':rr+cc,
                     'physical_Matchete_RGBeta_dictionary_certified':False}
    full_scalar_census_v20_require(sum(m['quartic_slots_total'] for m in models.values())==178 and
            sum(m['native_RGBeta_real_slots'] for m in models.values())==150 and
            sum(m['native_RGBeta_complex_slots'] for m in models.values())==28,
            'full scalar registry tally is not 178=150+28')
    return {'format':full_scalar_census_v20_FORMAT,'status':full_scalar_census_v20_STATUS,'models_checked':16,
        'total_EFT1_scalar_quartic_registration_slots':178,
        'native_RGBeta_real_quartics':150,'native_RGBeta_complex_quartics':28,
        'Matchete_native_Higgs_portal_CG_slots':58,
        'Matchete_native_nonportal_real_CG_slots':76,
        'Matchete_native_topology_complex_CG_slots':16,
        'Matchete_BC_current_extra_complex_CG_slots':14,
        'real_native_RGBeta_projector_diagonal_checks':150,
        'real_native_RGBeta_portal_response_checks':110,
        'complex_native_RGBeta_direct_conjugate_checks':28,
        'models':models,
        'input_sha256':{x:full_scalar_census_v20_sha(p) for x,p in (
            ('real_census_v17',v17),('complex_bridge_v19',v19),
            ('native_rgbeta_v14',native14))},
        'certification':{
            'native_EFT1_quartic_registration_inventory_complete':True,
            'real_scalar_source_conditional_dictionary_checked':True,
            'complex_quartic_baseline_subspace_source_conditioned_checked':True,
            'native_RGBeta_triplet_numerical_frame_certified':False,
            'complete_physical_scalar_coupling_dictionary_certified':False,
            'BC_minus1_mixed_scalar_mass_basis_certified':False,
            'signed_GammaCCWeyl_certified':False,
            'one_loop_Wilson_ADM_physical_certified':False,
            'physical_Wilson_evolution_authorized':False,
            'EFT_order':'UV -> integrate out ALL fermions -> integrate out ALL scalars -> SMEFT'}}
