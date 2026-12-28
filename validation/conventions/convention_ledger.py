"""Independent validation calculations: convention ledger.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

from RGE.general.GenerateGeneralT3RGBetaBasis import quartic_declaration_source
from pathlib import Path
import hashlib
import json
import re
from typing import Any
from Numerical.observables.conditional import T3RGAssistedExtendedC5 as BR
from validation.matching.conditional import T3ExtendedC5ExpressionReduction as C5
from typing import Mapping
import numpy as np
from Numerical.running.conditional.T3GeneralYukawaCoupledUV import DynamicLayout
from Numerical.running.conditional.T3GeneralYukawaCoupledUV import evaluate_betas
from Numerical.running.conditional.T3GeneralYukawaCoupledUV import norm
from Numerical.running.conditional.T3GeneralYukawaCoupledUV import require as t3_general_yukawa_phase_audit_require

# T3ExtendedConventionLedger reference
ROOT=Path(__file__).resolve().parents[2]
BASE=Path('Lagrangian/interactions/T3Topology.wl')
SCALAR=Path('Lagrangian/interactions/ScalarPotential.wl')
RG=Path('RGE/running/rgbeta/T3RGBetaModel.wl')


def t3_extended_convention_ledger_require(ok:bool, message:str)->None:
    if not ok:raise ValueError(message)


def audited_source(path:Path,words:list[str])->dict[str,Any]:
    t3_extended_convention_ledger_require(path.is_file(),'Missing source '+str(path))
    data=path.read_text(encoding='utf-8-sig')
    for word in words:
        t3_extended_convention_ledger_require(word in data, 'Changed source contract: '+str(path)+' expected '+word)
    return {'path':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}


def audit(root:Path=ROOT, *,native_source:Path|None=None)->dict[str,Any]:
    root=Path(root)
    sources={
        'Matchete_T3_topology':audited_source(root/BASE, ['lambdaT3[] H[i] H[j] s1 s2 CG[T3MixCG, labels]',
                                                    '"Expression" -> PlusHc[']),
        'Matchete_general_quartic':audited_source(root/SCALAR, ['"Expression" -> PlusHc[contribution]',
                                                           'contribution = coupling[] product If[cg === None, 1, CG[cg, labels]]']),
        'RGBeta_T3_model':audited_source(root/RG,['T3RGBetaAddMixingQuartic[','lambdaT3,',
                                                   '{H, H, S1, Bar @ S2}','T3RGBetaYukawaInvariant[']),
    }
    container=Path(native_source) if native_source is not None else root/'Reports/output/workstream_a/extended_c5_native/native'
    rows=[]
    for model,(matchete_quartic,rgbeta_quartic) in BR.EXTRA_QUARTIC.items():
        native=C5.verify_model(container,model)
        sourcefile,text,source_hashes=quartic_declaration_source(root,f'{model[0]}_{(0 if model.endswith("p0") else -2):+d}',allow_legacy_archive=True)
        t3_extended_convention_ledger_require(text!='','Missing extra-quartic RGBeta source '+str(sourcefile))
        suffix=model.split('_')[1]
        word='{Bar @ H, Bar @ H, S1, S2}' if suffix=='p0' else '{Bar @ H, Bar @ H, Bar @ S1, Bar @ S2}'
        t3_extended_convention_ledger_require(re.search(r'AddQuartic\[\s*'+re.escape(rgbeta_quartic)+r'\s*,\s*'+re.escape(word)+r'\s*,\s*GroupInvariant\s*->',text,re.S) is not None,
                'Extra-quartic RGBeta field monomial changed for '+model)
        t3_extended_convention_ledger_require(native['extra_quartic_matchete']==matchete_quartic,'Matchete quartic name mismatch '+model)
        rows.append({'model':model,'extra_yukawa':native['extra_yukawa'],
                     'Matchete_extra_quartic':matchete_quartic,'RGBeta_extra_quartic':rgbeta_quartic,
                     'RGBeta_field_word':word,
                     'RGBeta_source_sha256':hashlib.sha256(sourcefile.read_bytes()).hexdigest(),
                     'RGBeta_registration_source_sha256':source_hashes,
                     'native_Matchete_export_digests':native['source_sha256'],
                     'native_exact_one_step_C5_reduced':True,
                     'field_word_correspondence_established':True,
                     'native_SU2_tensor_coordinate_ratio_certified':False,
                     'physical_complex_coupling_conversion_certified':False})
    prior=root/'Reports/output/workstream_a/yukawa_spinor_phase/a0_spinor_phase.json'
    phase_status='NotPresent'
    if prior.exists():
        p=json.loads(prior.read_text(encoding='utf-8-sig'))
        t3_extended_convention_ledger_require(p.get('physical_cross_package_yukawa_dictionary_certified') is False,
                'Prior spinor phase evidence unexpectedly claims a physical dictionary')
        phase_status=str(p.get('status','Unknown'))
    return {
        'status':'SixModelNativeC5AndSourceFieldWordsCheckedPhysicalDictionaryBlocked',
        'sources':sources,'models':rows,'n_native_matchete_reductions':len(rows),
        'prior_A0_spinor_phase_status':phase_status,
        'candidate_relative_Lagrangian_sign':
            'Matchete topology/extra scalar interactions PlusHc(+coupling*monomial); RGBeta scalar sector has conventional minus sign. A sign candidate alone is not sufficient to transport field coordinate phases/CG normalization.',
        'required_remaining_native_certificates':[
            'Same-component Matchete/RGBeta Clebsch-Gordan tensor normalization and phase for each A/D/E scalar vertex',
            'Absolute Weyl/Dirac charge-conjugation and heavy-flavour mass-basis map for all four Yukawas',
            'S1/S2 triplet basis conversion for all A/D/E models, including conjugate representations',
            'Full EFT1 fermion/scalar sequential matching with new Yukawa and quartic operators',
            'Counterterm and matching-scale cancellation through the declared loop order'
        ],
        'physical_coupling_dictionary_certified':False,
        'hierarchical_threshold_matching_certified':False,
        'physical_neutrino_mass_prediction_certified':False,
        'production_files_changed':False}

# T3GeneralYukawaPhaseAudit reference
def vectorlike_phase_transform(values:Mapping[str,Any], theta:float) -> dict:
    t3_general_yukawa_phase_audit_require(bool(np.isfinite(theta)),'Nonfinite rephase angle')
    plus=np.exp(1j*theta)
    minus=np.conjugate(plus)
    transformed={k:(v.copy() if isinstance(v,np.ndarray) else v)
                 for k,v in values.items()}
    for key in ('y1','y1Conj'):
        if key in transformed:transformed[key] *= plus
    for key in ('y2','y2Conj'):
        if key in transformed:transformed[key] *= minus
    return transformed


def test_rephase_covariance(expressions:Mapping[str,str], state:Mapping[str,Any], *,
                            theta:float=0.43, evaluator=evaluate_betas,
                            tol:float=5e-7) ->dict:
    t3_general_yukawa_phase_audit_require(set(expressions)==set(state),'Incompatible beta/state keys')
    layout=DynamicLayout(expressions.keys())
    # These are identical group elements acting on input and output.
    b0=evaluator(expressions,state)
    rotated=vectorlike_phase_transform(state,theta)
    b1=evaluator(expressions,rotated)
    expected=vectorlike_phase_transform(b0,theta)
    layout.pack(b0);layout.pack(b1);layout.pack(expected)
    residual={k:norm(b1[k]-expected[k]) / max(norm(b0[k]),norm(b1[k]),1e-10)
              for k in expressions}
    bad={k:v for k,v in residual.items() if v>tol}
    return {
        'status':'RGBetaVectorlikeFieldRephaseCovariant' if not bad else 'RGBetaVectorlikeFieldRephaseDiagnosticFailed',
        'theta_radians':theta,'tolerance':tol,
        'max_relative_residual':max(residual.values(),default=0.),
        'relative_residual_by_coupling':residual,
        'mismatched_couplings':bad,
        'absolute_matchete_rgbeta_coupling_dictionary_certified':False,
        'note':'Independent RGBeta F/Fc vectorlike rephase; does not certify four-to-two component spinor sign, SU2 triplet orientation, or physical threshold matching.',
    }


def self_test():
    raw={'y1':np.eye(3,dtype=complex),'y2':np.eye(3,dtype=complex),
         'MF':np.eye(3,dtype=complex)*1e5,'gY':.37,'lambdaT3':.1+0.01j,
         'y1Conj':np.eye(3,dtype=complex)*.1}
    ex={k:'unused' for k in raw}
    def covariant(expressions,state):
        # U(1) equivariant cubic for each complex Yukawa, identity for others.
        return {k:v*np.linalg.norm(v)**2 if k in ('y1','y2','y1Conj') else
                np.asarray(v)*1.2 if isinstance(v,np.ndarray) else v*1.2
                for k,v in state.items()}
    result=test_rephase_covariance(ex,raw,evaluator=covariant)
    t3_general_yukawa_phase_audit_require(result['status']=='RGBetaVectorlikeFieldRephaseCovariant','Expected phase covariance')
    def broken(expressions,state):
        r=covariant(expressions,state)
        r['y1']=r['y1']+state['y2']
        return r
    result=test_rephase_covariance(ex,raw,evaluator=broken)
    t3_general_yukawa_phase_audit_require(result['status']=='RGBetaVectorlikeFieldRephaseDiagnosticFailed','Broken phase covariance undetected')
    print('PASS: RGBeta F/Fc mass-preserving rephase, Yukawa ±θ covariance, broken-beta negative control')


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('T3GeneralYukawaPhaseAudit',)
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.conventions.convention_ledger <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'T3GeneralYukawaPhaseAudit':
        self_test()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
