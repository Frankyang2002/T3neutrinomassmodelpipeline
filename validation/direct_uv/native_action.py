"""Independent validation calculations: native action.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations
import sys as _v59_sys

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import hashlib
import json
import re
from pathlib import Path
from typing import Any
import numpy as np
import sympy as sp
from hashlib import sha256
from validation.direct_uv.certification import CLASSES as spinor_mass_dictionary_CLASSES
from validation.direct_uv.certification import all_models

# native_fermion_action_bridge reference
native_fermion_action_bridge_CLASSES = {
    'A': (1, 3, 2, (-4, -2, 0)),
    'B': (2, 2, 1, (-3, -1, 1)),
    'C': (2, 2, 3, (-3, -1, 1)),
    'D': (3, 1, 2, (-2, 0, 2)),
    'E': (3, 3, 2, (-4, -2, 0, 2)),
}
REPRESENTATIVES = {'A_p0': 'A_+0', 'B_m1': 'B_-1', 'C_m1': 'C_-1'}
SRC = {
    'rgbeta': 'RGE/running/rgbeta/T3RGBetaModel.wl',
    'topology': 'Lagrangian/interactions/T3Topology.wl',
    'model': 'Lagrangian/model/T3Fields.wl',
    'builder': 'validation/direct_uv/runner.py',
}
COMPONENT_AUDITS = Path('output/general_observable/lo_direct_one_loop/source_audits')
FROZEN = Path('output/general_observable/lo_direct_one_loop/provisional_inputs')
BENCHMARK = Path('configs/benchmarks')


class FermionBridgeError(ValueError):
    pass


def native_fermion_action_bridge_require(condition: bool, message: str) -> None:
    if not condition:
        raise FermionBridgeError(message)


def load(path: Path) -> dict:
    native_fermion_action_bridge_require(path.is_file(), 'Missing evidence: '+str(path))
    data = json.loads(path.read_text(encoding='utf-8-sig'))
    native_fermion_action_bridge_require(isinstance(data, dict), 'Expected JSON object: '+str(path))
    return data


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compact(source: str) -> str:
    # Source-level contract only; this isn't a Mathematica parser.
    return re.sub(r'\s+', '', re.sub(r'\(\*.*?\*\)', '', source, flags=re.S))


def native_fermion_action_bridge_guard_sources(root: Path) -> dict:
    data = {}
    for name, relative in SRC.items():
        p = root / relative
        native_fermion_action_bridge_require(p.is_file(), 'Missing original source '+str(p))
        data[name] = compact(p.read_text(encoding='utf-8-sig'))
    guards = {
        'rgbeta': (
            'AddYukawa[y1,{Bar@S1,l,F},',
            'AddYukawa[y2,{S2,l,secondHeavy},',
            'secondHeavy=If[yF===0,F,Fc];',
            'AddFermionMass[MF,{F,F},GroupInvariant->fermionInvariant,',
            'AddFermionMass[MF,{F,Fc},GroupInvariant->fermionInvariant,',
            'dF===2,(eps[T3RGBetaRep[dF],#1,#2]&)',
            'dF===3,(del[T3RGBetaRep[dF],#1,#2]&)',
        ),
        'topology': (
            'useCConj=which===1;',
            'scalarBar=which===2;',
            'y[p,r]NCM[Bar[l[i,p]],f]scalarCG[cg,labels]',
            'lambdaT3[]H[i]H[j]s1s2CG[T3MixCG,labels]',
        ),
        'model': (
            'SelfConjugate->True',
            'Mass->T3MassSpec["F",Lookup[f,"MassSymbol",MF]]',
        ),
        'builder': (
            "metric=np.asarray(us[df].T*us[df],complex)",
            "y1dag[:,index,s]+=np.conjugate(y1[:,r])*factor",
            "y2plain[:,r*df+f,ds1+s]+=np.conjugate(y2[:,r])*factor",
        ),
    }
    for name, needles in guards.items():
        for needle in needles:
            native_fermion_action_bridge_require(needle in data[name], 'Source contract changed '+name+': '+needle)
    return {name: {'path': rel, 'sha256': sha(root / rel)}
            for name, rel in SRC.items()}


def validate_native(rgb: dict, mat: dict, label: str) -> dict:
    native_fermion_action_bridge_require(rgb.get('format') == 't3-ws4-simultaneous-native-rgbeta-yukawa-mass-v1'
            and rgb.get('status') == 'NativeRGBetaYukawaAndMassRegistryVerified'
            and rgb.get('model') == label, label+': RGBeta native evidence failed')
    native_fermion_action_bridge_require(mat.get('format') == 't3-ws4-restricted-native-matchete-fermion-action-v1'
            and mat.get('status') == 'NativeRestrictedFermionActionCaptured'
            and mat.get('model') == label
            and mat.get('native_lagrangian_validation') is True,
            label+': Matchete native evidence failed')
    native_fermion_action_bridge_require(mat.get('checks') and all(v is True for v in mat['checks'].values()),
            label+': failed Matchete action checks')
    native_fermion_action_bridge_require(rgb.get('physical_Matchete_RGBeta_dictionary_certified') is False
            and mat.get('physical_Matchete_RGBeta_dictionary_certified') is False
            and rgb.get('four_spinor_to_weyl_phase_measured') is False
            and rgb.get('native_su2_numeric_component_axes_measured') is False
            and mat.get('physical_charge_conjugation_phase_measured') is False,
            label+': unsupported native physical certificate claim')
    expected_dims = {'A_p0':[1,3,2,0], 'B_m1':[2,2,1,-1], 'C_m1':[2,2,3,-1]}[label]
    native_fermion_action_bridge_require(rgb.get('dimensions_alpha') == expected_dims, label+': model dimensions changed')
    maj = label != 'A_p0'
    native_fermion_action_bridge_require(rgb.get('majorana') is maj, label+': wrong heavy fermion type')
    ys = rgb.get('yukawas')
    native_fermion_action_bridge_require(isinstance(ys,list) and len(ys)==2
            and [y.get('name') for y in ys]==['y1','y2'], label+': missing Yukawas')
    for y in ys:
        native_fermion_action_bridge_require(y.get('chirality')=='Right' and
                y.get('coupling_internal_factor') in ('2^Rational[1, 2]', 'Sqrt[2]', '2^(1/2)')
                and y.get('couplingbar_internal_factor') in ('2^Rational[1, 2]', 'Sqrt[2]', '2^(1/2)')
                and y.get('physical_action_coefficient_certified') is False,
                label+': unexpected Yukawa prefactors')
    native_fermion_action_bridge_require(ys[0]['fields_inputform'].replace(' ','') == '{Bar[S1],l,F}'
            and ys[1]['fields_inputform'].replace(' ','') == ('{S2,l,F}' if maj else '{S2,l,Fc}'),
            label+': Yukawa field orientation inconsistent')
    mass = rgb.get('mass')
    native_fermion_action_bridge_require(isinstance(mass,dict) and mass.get('fields_inputform').replace(' ','') ==
            ('{F,F}' if maj else '{F,Fc}')
            and mass.get('chirality') == 'Right'
            and mass.get('invariant_kind') == ('epsilon' if label=='A_p0' else 'singlet' if label=='B_m1' else 'delta')
            and mass.get('factor_is_physical_Lagrangian_coefficient') is False,
            label+': mass registry incompatible')
    factor = sp.sympify(mass['mass_internal_tensor_factor'].replace('^','**'),
                        locals={'Rational':sp.Rational,'Sqrt':sp.sqrt})
    native_fermion_action_bridge_require(bool(factor.is_number and factor.is_finite and factor!=0),
            label+': invalid internal MF tensor factor')
    lt = mat['yukawa_and_mixing_interactions_inputform']
    lf = mat['mass_free_lagrangian_inputform']
    native_fermion_action_bridge_require(all(x in lt for x in ('Coupling[y1,','Coupling[y2,','NewFermion','GammaCC')),
            label+': native assembled Yukawa expression incomplete')
    native_fermion_action_bridge_require('MF' in lf and 'NewFermion' in lf,
            label+': native assembled free mass expression incomplete')
    return {'model':REPRESENTATIVES[label],
            'native_rgbeta_yukawa_mass_simultaneously_registered':True,
            'native_matchete_action_extracted':True,
            'mf_internal_factor':str(factor),
            'mass_invariant':mass['invariant_kind'],
            'yukawa_internal_factors':'sqrt(2) for both registered Yukawas',
            'rgbeta_y2_heavy_field':'F' if maj else 'Fc',
            'matchete_gamma_cc_numerical_phase_fixed':False,
            'physical_cross_package_normalisation_certified':False}


def arr(obj: Any, label: str) -> np.ndarray:
    if isinstance(obj, dict):
        native_fermion_action_bridge_require(set(obj)=={'real','imag'}, label+': malformed complex array')
        a=np.asarray(obj['real'],dtype=float)+1j*np.asarray(obj['imag'],dtype=float)
    else:
        a=np.asarray(obj,dtype=complex)
    native_fermion_action_bridge_require(np.all(np.isfinite(a)), label+': nonfinite matrix')
    return a


def exact(value: str) -> complex:
    val=sp.sympify(value,locals={'I':sp.I,'Sqrt':sp.sqrt,'Rational':sp.Rational})
    native_fermion_action_bridge_require(bool(val.is_number and val.is_finite), 'Non-numeric exact CG value '+str(value))
    return complex(val.evalf(18))


def rotated_tensor(vertex: dict, flags: tuple[bool,...], us: dict[int,np.ndarray]) -> np.ndarray:
    dims = vertex['dimensions']
    native_fermion_action_bridge_require(len(flags)==len(dims),'Bad native tensor axes')
    maps=[np.conjugate(us[d]) if conj else us[d] for d,conj in zip(dims,flags)]
    result=np.zeros(tuple(dims),dtype=complex)
    for component in vertex['components']:
        idx=tuple(int(z)-1 for z in component['indices'])
        native_fermion_action_bridge_require(len(idx)==len(dims) and all(0<=v<d for v,d in zip(idx,dims)),
                'Native CG support index out of range')
        r=exact(component['cg'])
        outer=np.asarray(r,complex)
        for axis,old in enumerate(idx):
            outer=np.multiply.outer(outer,maps[axis][old])
        result +=outer
    return result


def rotations(analysis:dict) -> dict[int,np.ndarray]:
    us={1:np.ones((1,1),complex)}
    for rec in analysis['representations']:
        d=int(rec['dimension'])
        raw=rec['U_columns_are_weight_eigenvectors']
        u=np.array([[exact(z) for z in row] for row in raw],complex)
        native_fermion_action_bridge_require(u.shape==(d,d) and np.linalg.norm(u.conj().T@u-np.eye(d))<1e-10,
                'Generator weight transform not unitary')
        native_fermion_action_bridge_require(rec.get('status')=='generator_algebra_verified','Generator audit status changed')
        us[d]=u
    native_fermion_action_bridge_require(set(us)=={1,2,3},'Incomplete generator audit representations')
    return us


def benchmark_name(short: str) -> str:
    label=short[0];alpha=int(short[2:]);d1,d2,df,_=native_fermion_action_bridge_CLASSES[label]
    return f'T3_dS1_{d1}_dS2_{d2}_dF_{df}_alpha_{"m" if alpha<0 else "p"}{abs(alpha)}'


def charge(d:int,y:float,i:int)->float:
    return (d-1)/2-i+y


def conditional_mass_and_vertices(short:str, case:dict, bench:dict, inp:dict,
                                  us:dict[int,np.ndarray]) -> dict:
    label=short[0];alpha=int(short[2:]);d1,d2,df,_=native_fermion_action_bridge_CLASSES[label]
    cc=case['model'];native_fermion_action_bridge_require((cc['dS1'],cc['dS2'],cc['dF'],cc['alpha'])==
        (d1,d2,df,alpha),short+': CG case mismatch')
    top={k:rotated_tensor(case['vertices'][k],flags,us) for k,flags in {
        'T3Y1CG':(True,True,False), 'T3Y2CG':(True,False,True)}.items()}
    base=bench['base_state']['ordinary'];y1=arr(base['y1'],'y1');y2=arr(base['y2'],'y2')
    mf=arr(base['MF'],'MF'); native_fermion_action_bridge_require(all(x.shape==(3,3) for x in (y1,y2,mf)),
                              short+': unexpected flavour dimensions')
    maj=bool(df%2 and alpha==-1); nc=3*df; nf=nc if maj else 2*nc;ns=d1+d2
    metric=us[df].T@us[df]
    m=np.zeros((nf,nf),complex)
    for r in range(3):
        for t in range(3):
            if maj:
                m[r*df:(r+1)*df,t*df:(t+1)*df]=mf[r,t]*metric
            else:
                for k in range(df):
                    m[r*df+k,nc+t*df+k]=mf[r,t]
                    m[nc+t*df+k,r*df+k]=mf[r,t]
    native_fermion_action_bridge_require(np.linalg.norm(m-m.T)<1e-9*max(np.linalg.norm(m),1),
            short+': heavy Weyl mass symmetry broken')
    y=np.zeros((3,nf,ns),complex);z=np.zeros((3,nf,ns),complex)
    for r in range(3):
        for k in range(df):
            q=charge(df,(alpha+1)/2,k)
            for s in range(d1):
                fac=np.conjugate(top['T3Y1CG'][0,k,s]);
                if abs(fac)<1e-13:continue
                native_fermion_action_bridge_require(abs(q-charge(d1,alpha/2,s))<1e-10,
                        short+': y1 charge mismatch')
                ix=r*df+k if maj else nc+r*df+k
                z[:,ix,s]+=np.conjugate(y1[:,r])*fac
            for s in range(d2):
                fac=np.conjugate(top['T3Y2CG'][0,k,s]);
                if abs(fac)<1e-13:continue
                native_fermion_action_bridge_require(abs(q-charge(d2,(alpha+2)/2,s))<1e-10,
                        short+': y2 charge mismatch')
                if maj:
                    for j in range(df):
                        y[:,r*df+j,d1+s]+=np.conjugate(y2[:,r])*fac*metric[k,j]
                else:
                    y[:,r*df+k,d1+s]+=np.conjugate(y2[:,r])*fac
    im=arr(inp['fermion_mass_gev'],'frozen mass')
    yy=next(v for v in inp['vertices'] if v['name']=='y2_HC')
    zz=next(v for v in inp['vertices'] if v['name']=='y1_HC')
    yf=arr(yy['field'],'frozen y2');zf=arr(zz['conjugate'],'frozen y1')
    native_fermion_action_bridge_require(im.shape==m.shape and yf.shape==y.shape and zf.shape==z.shape,
            short+': frozen tensor shapes changed')
    def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1.e-25))
    residuals={'mass':rel(m,im),'y1_conjugate_scalar':rel(z,zf),'y2_field_scalar':rel(y,yf)}
    native_fermion_action_bridge_require(max(residuals.values())<2e-10,
            short+': frozen Weyl candidate differs from original CG source: '+str(residuals))
    return {'model':short,'fermion_type':'Majorana' if maj else 'Dirac',
            'n_heavy_weyl_components':nf, 'recomputed_candidate_vertex_and_mass_residuals':residuals,
            'native_absolute_spinor_phase_certified':False,
            'original_conditional_frozen_components_reproduced':True}


def evaluate(root:Path,native:Path, *, source:Path|None=None) -> dict:
    source=source or (root / COMPONENT_AUDITS)
    guard=native_fermion_action_bridge_guard_sources(root)
    for name in ('component_support_audit.json','matchete_generator_analysis.json',
                 'cg_covariance_audit.json'):
        native_fermion_action_bridge_require((source/name).is_file(),'Missing canonical source audit: '+str(source/name))
    cases=load(source/'component_support_audit.json')
    generators=load(source/'matchete_generator_analysis.json')
    covariance=load(source/'cg_covariance_audit.json')
    native_fermion_action_bridge_require(not cases.get('errors') and len(cases['cases'])==16,
            'Incomplete component-source coverage')
    native_fermion_action_bridge_require(covariance.get('status')=='cg_generator_covariance_verified',
            'CG covariance audit not verified')
    us=rotations(generators)
    lookup={(int(c['model']['dS1']),int(c['model']['dS2']),int(c['model']['dF']),int(c['model']['alpha'])):c
            for c in cases['cases']}
    cov={(int(c['model']['dS1']),int(c['model']['dS2']),int(c['model']['dF']),int(c['model']['alpha'])):c['all_covariant']
            for c in covariance['models']}
    native_rows=[]
    for label in REPRESENTATIVES:
        nr=load(native/(label+'_rgbeta.json'))
        nm=load(native/(label+'_matchete.json'))
        native_rows.append(validate_native(nr,nm,label))
    records=[]
    for label,(d1,d2,df,alphas) in native_fermion_action_bridge_CLASSES.items():
        for alpha in alphas:
            short=f'{label}_{alpha:+d}';key=(d1,d2,df,alpha)
            native_fermion_action_bridge_require(key in lookup and cov.get(key) is True,short+': no covariant native CG case')
            frozen_file=root/FROZEN/(short+'.json')
            if not frozen_file.is_file():frozen_file=root/'input/lo_direct_one_loop'/(short+'.json')
            inp=load(frozen_file)
            prov=inp['provenance']
            native_fermion_action_bridge_require(prov.get('cg_support_sha256')==sha(source/'component_support_audit.json')
                    and prov.get('generator_analysis_sha256')==sha(source/'matchete_generator_analysis.json'),
                    short+': frozen provenance hash differs from current component source')
            benchmark_file=root/BENCHMARK/(benchmark_name(short)+'.json')
            native_fermion_action_bridge_require(prov.get('benchmark_sha256')==sha(benchmark_file),
                    short+': frozen benchmark provenance hash mismatch')
            native_fermion_action_bridge_require(inp.get('model')==short,short+': wrong frozen model id')
            records.append(conditional_mass_and_vertices(short,lookup[key],load(benchmark_file),inp,us))
    native_fermion_action_bridge_require(len(records)==16,'Wrong all-16 model coverage')
    return {'format':'t3-ws4-native-fermion-spinor-bridge-v1',
            'status':'native_registry_and_candidate_weyl_components_verified_physical_phase_pending',
            'source_guards':guard,
            'native_simultaneous_yukawa_and_mass_representatives':native_rows,
            'native_representative_count':len(native_rows),
            'original_frozen_mass_and_yukawa_tensors_recomputed':len(records),
            'model_count':len(records),'models':records,
            'physical_source_to_weyl_normalisation_certified_models':0,
            'not_measured':[
                'Matchete installed numerical GammaCC phase in a chosen 4x4 representation',
                'RGBeta native SU2 epsilon/triplet axes aligned to Matchete',
                'cross-package signed and complex-conjugation-aware y1,y2,MF mapping',
                'physical relative lambdaT3 coupling across independent packages'],
            'EFT1_heavy_fermion_matching_performed':False,
            'SMEFT_scalar_matching_performed':False,
            'order':'UV -> integrate out all fermions -> integrate out both scalars -> SMEFT'}

# spinor_mass_dictionary reference
FORMAT = 't3-lo-direct-uv-native-mass-ward-conditional-spinor-spurions-v1'
RGB = Path('RGE/running/rgbeta/T3RGBetaModel.wl')
TOP = Path('Lagrangian/interactions/T3Topology.wl')
FIELDS = Path('Lagrangian/model/T3Fields.wl')
OLD_MASS = Path('Reports/output/workstream_a/a0_dirac_mass_ward/a0_dirac_mass_ward.json')
A0_PHASE = Path('Reports/output/workstream_a/yukawa_spinor_phase/a0_spinor_phase.json')


class DictionaryError(ValueError):
    pass


def spinor_mass_dictionary_require(test: bool, why: str) -> None:
    if not test:
        raise DictionaryError(why)


def without_wl_comments(s: str) -> str:
    """Remove Mathematica (* ... *) comments, including nested comments."""
    out: list[str] = []
    depth = 0
    i = 0
    while i < len(s):
        if s.startswith('(*', i):
            depth += 1
            i += 2
        elif s.startswith('*)', i):
            spinor_mass_dictionary_require(depth > 0, 'Unmatched Mathematica comment terminator')
            depth -= 1
            i += 2
        else:
            if depth == 0:
                out.append(s[i])
            i += 1
    spinor_mass_dictionary_require(depth == 0, 'Unclosed Mathematica comment')
    return ''.join(out)


def _compact(s: str) -> str:
    return re.sub(r'\s+', '', without_wl_comments(s))


def spinor_mass_dictionary_guard_sources(root: Path) -> dict[str, Any]:
    """Inspect *the installed files* and fail closed on source drift.

    In particular, this rejects the old SU(2) doublet DELTA Dirac mass.
    It does not turn the source into a native RGBeta execution certificate.
    """
    paths = {str(p): root/p for p in (RGB, TOP, FIELDS)}
    for rel, p in paths.items():
        spinor_mass_dictionary_require(p.is_file(), 'Required current local source missing: '+rel)
    rgb = _compact(paths[str(RGB)].read_text(encoding='utf-8-sig'))
    top = _compact(paths[str(TOP)].read_text(encoding='utf-8-sig'))
    fields = _compact(paths[str(FIELDS)].read_text(encoding='utf-8-sig'))

    head = 'T3RGBetaAddMasses[dS1_Integer,dS2_Integer,dF_Integer,yF_]:=Module['
    spinor_mass_dictionary_require(rgb.count(head) == 1, 'RGBeta mass function signature changed or duplicated')
    fragment = rgb.split(head, 1)[1].split('(*',1)[0]  # no comments remain
    # Bound to subsequent functions, but do not assume every nested ] is local.
    fragment = fragment.split('T3RGBetaAddBasicQuartics[',1)[0]
    for needle in (
        'If[yF===0,fermionInvariant=If[dF===1,(1&),(del[T3RGBetaRep[dF],#1,#2]&)];',
        'AddFermionMass[MF,{F,F},GroupInvariant->fermionInvariant,',
        'fermionInvariant=Which[dF===1,(1&),dF===2,(eps[T3RGBetaRep[dF],#1,#2]&),dF===3,(del[T3RGBetaRep[dF],#1,#2]&),True,Return[$Failed]];',
        'AddFermionMass[MF,{F,Fc},GroupInvariant->fermionInvariant,',
        'MassIndices->({heavy[#1],heavy[#2]}&),Chirality->Right',
    ):
        spinor_mass_dictionary_require(needle in fragment, 'RGBeta fermion mass source contract changed: '+needle)
    for needle in (
        'T3RGBetaRep[1]:=None;',
        'T3RGBetaRep[2]:=SU2L[fund];',
        'T3RGBetaRep[3]:=SU2L[S2];',
        'GaugeRep->T3RGBetaGaugeRep[dF,yF]',
        'GaugeRep->T3RGBetaGaugeRep[dF,-yF]',
        'secondHeavy=If[yF===0,F,Fc];',
        'AddYukawa[y1,{Bar@S1,l,F},',
        'AddYukawa[y2,{S2,l,secondHeavy},',
    ):
        spinor_mass_dictionary_require(needle in rgb, 'RGBeta field/source convention changed: '+needle)
    for needle in (
        'useCConj=which===1;',
        'scalarBar=which===2;',
        'If[useCConj,CConj[NewFermion[r]],NewFermion[r]]',
        'y[p,r]NCM[Bar[l[i,p]],f]scalarCG[cg,labels]',
        'lambdaT3[]H[i]H[j]s1s2CG[T3MixCG,labels]',
        's1=If[d1===1,NewScalar1[],NewScalar1[a]];',
        's2=If[d2===1,Bar[NewScalar2[]],Bar[NewScalar2[b]]];',
        'scalar=If[dS===1,ScalarFieldValue[which,conjugated],ScalarFieldValue[which,conjugated,k]];',
        'conjugated=which===1;',
        'coupling[p,r]NCM[Bar[l[i,p]],f]scalarCG[cg,labels]',
    ):
        spinor_mass_dictionary_require(needle in top, 'Matchete Yukawa/mixing source contract changed: '+needle)
    for needle in (
        'DefineCoupling[y1,Indices->{Flavor,NFlavor},SelfConjugate->False];',
        'DefineCoupling[y2,Indices->{Flavor,NFlavor},SelfConjugate->False];',
        'DefineCoupling[lambdaT3,SelfConjugate->False];',
        'selfConj=TrueQ[PossibleZeroQ[f["Y"]]]&&OddQ[f["SU2"]];',
        'SelfConjugate->True',
        'SelfConjugate->False',
    ):
        spinor_mass_dictionary_require(needle in fields, 'Matchete field definition changed: '+needle)
    return {
        'source_sha256': {rel:sha256(path.read_bytes()).hexdigest() for rel,path in paths.items()},
        'rgbeta_mass_contract_checked':True,
        'rgbeta_dirac_doublet_mass_tensor':'epsilon_of_two_left_fundamentals',
        'rgbeta_dirac_triplet_mass_tensor':'delta_in_real_triplet_representation',
        'rgbeta_majorana_odd_representation_contract':'delta',
        'source_read_live_on_local_filesystem':True,
        'installed_native_rgbeta_mass_amplitude_executed':False,
        'absolute_spinor_phase_measured':False,
        'Matchete_topology_y1_spinor':'CConj[NewFermion]',
        'Matchete_topology_y2_spinor':'NewFermion',
        'RGBeta_y1_spinor_name':'F',
        'RGBeta_y2_spinor_name':'Fc for Dirac, F for Majorana',
        'mapping_of_Matchete_CConj_to_RGBeta_Fc_in_common_left_Weyl_basis':'CONDITIONAL_NOT_NATIVE_PROVED',
    }


def ward_generators(d: int) -> list[sp.Matrix]:
    if d == 1:
        return [sp.zeros(1) for _ in range(3)]
    if d == 2:
        return [sp.Matrix([[0, 1], [1, 0]])/2,
                sp.Matrix([[0, -sp.I], [sp.I, 0]])/2,
                sp.diag(1, -1)/2]
    if d == 3:
        # Cartesian adjoint basis: Hermitian spin-1 generators, (T_a)bc=-i eps_abc.
        return [sp.Matrix(3,3,lambda b,c:-sp.I*sp.LeviCivita(a,b,c))
                for a in range(3)]
    raise DictionaryError('Not a supported SU(2) dimension')


def invariant_tensor(d: int) -> sp.Matrix:
    if d==1:
        return sp.eye(1)
    if d==2:
        return sp.Matrix([[0,1],[-1,0]])
    if d==3:
        return sp.eye(3)
    raise DictionaryError('Not a supported SU(2) dimension')


def exact_zero(matrix: sp.Matrix) -> bool:
    return all(sp.simplify(x)==0 for x in matrix)


def mass_ward(d: int, *, force_delta_doublet:bool=False) -> dict[str,Any]:
    c = (sp.eye(2) if force_delta_doublet and d==2 else invariant_tensor(d))
    residuals=[sp.simplify(t.T*c+c*t) for t in ward_generators(d)]
    passed=all(exact_zero(r) for r in residuals)
    return {
        'dimension':d,
        'candidate_representation_basis':'singlet' if d==1 else 'fundamental' if d==2 else 'Cartesian_adjoint',
        'tensor':'delta' if force_delta_doublet else ('epsilon' if d==2 else 'delta'),
        'all_su2_generators_ward_zero':passed,
        'nonzero_generator_numbers':[i+1 for i,r in enumerate(residuals) if not exact_zero(r)],
        'mass_tensor_rows':[[str(e) for e in row] for row in c.tolist()],
        'native_component_basis_cross_package_measured':False,
    }


# Charges of the conditional source operators under rephasings of F,Fc,S1,S2.
# y1 * nu Fc S1, y2 * nu F S2*, MF * F Fc, lambda * HH S1 S2*.
DIRAC = {'y1':(0,1,1,0),'y2':(1,0,0,-1),
         'MF':(1,1,0,0),'lambdaT3':(0,0,1,-1),
         'y1Conj':(0,1,-1,0),'y2Conj':(1,0,0,1)}
MAJORANA = {'y1':(1,0,1,0),'y2':(1,0,0,-1),
            'MF':(2,0,0,0),'lambdaT3':(0,0,1,-1),
            'y1Conj':(1,0,-1,0),'y2Conj':(1,0,0,1)}


def phase_sum(terms: dict[str,int], majorana:bool) -> tuple[int,...]:
    charges=MAJORANA if majorana else DIRAC
    spinor_mass_dictionary_require(all(c in charges for c in terms), 'Unknown T3 source operator phase label')
    return tuple(sum(power*charges[name][j] for name,power in terms.items()) for j in range(4))


def spurion_witness(majorana:bool,extra:str|None=None) -> dict[str,Any]:
    terms={'y1':1,'y2':1,'MF':-1,'lambdaT3':-1}
    correct=phase_sum(terms,majorana)
    wrong=phase_sum({**terms,'lambdaT3':1},majorana)
    spinor_mass_dictionary_require(correct==(0,0,0,0),'Conditional source-loop spurion not rephasing invariant')
    spinor_mass_dictionary_require(wrong!=(0,0,0,0),'Wrong lambda-conjugation negative control unexpectedly invariant')
    wrong_same_handedness=(None if majorana else tuple(
        DIRAC['y2'][j]+DIRAC['y2'][j]-DIRAC['MF'][j]-DIRAC['lambdaT3'][j]
        for j in range(4)))
    spinor_mass_dictionary_require(majorana or wrong_same_handedness!=(0,0,0,0),
            'Incorrect same-heavy-Weyl-field Dirac Yukawa assignment was not detected')
    # A candidate epsilon / GammaCC orientation is not a physical coefficient.
    info={
        'conditional_left_weyl_action':'y1 nu Fc S1 + y2 nu F S2* + MF F Fc + lambdaT3 HH S1 S2* + hc' if not majorana else
            'y1 nu F S1 + y2 nu F S2* + MF/2 F F + lambdaT3 HH S1 S2* + hc',
        'rephasing_variables':['F','Fc','S1','S2'],
        'MF_monomial_charge':list((MAJORANA if majorana else DIRAC)['MF']),
        'loop_spurion':'y1*y2*conjugate(MF)*conjugate(lambdaT3)',
        'operator_powers':terms,
        'loop_spurion_rephasing_charge':list(correct),
        'incorrect_nonconjugated_lambda_charge':list(wrong),
        'negative_control_rejected':True,
        'incorrect_same_chirality_dirac_assignment_charge':None if majorana else list(wrong_same_handedness),
        'absolute_Matchete_RGBeta_coefficient_certified':False,
        'MF_and_GammaCC_sign_transport_certified':False,
        'native_complex_field_conjugations_physically_projected':False,
    }
    if extra is not None:
        spinor_mass_dictionary_require(extra in ('y1Conj','y2Conj'), 'Unknown extra Yukawa')
        info['additional_source_allowed_independent_yukawa']={
            'name':extra,'operator_charge':list((MAJORANA if majorana else DIRAC)[extra]),
            'independent_complex_coefficient':True,
            'included_in_restricted_frozen_benchmark':False,
        }
    return info


def _read_optional(root:Path, relative:Path) -> dict[str,Any]|None:
    p=root/relative
    if not p.is_file():
        return None
    value=json.loads(p.read_text(encoding='utf-8-sig'))
    spinor_mass_dictionary_require(isinstance(value,dict),'Malformed optional source report '+str(relative))
    return value


def optional_evidence(root:Path) -> dict[str,Any]:
    # Preserve upstream native result as distinct from our independent Ward.
    a0=_read_optional(root,OLD_MASS)
    spinor=_read_optional(root,A0_PHASE)
    mass_record=({'available':False} if a0 is None else {
        'available':True,'status':a0.get('status'),
        'registered_MF_invariant':a0.get('registered_MF_invariant'),
        'local_rgbeta_source_sha256':a0.get('local_rgbeta_source_sha256'),
        'actual_su2_mass_ward_passed':a0.get('actual_su2_mass_ward_passed'),
        'current_source_mass_ward_certificate':False,
    })
    if a0 is not None:
        mass_record['current_source_mass_ward_certificate']=(
            a0.get('local_rgbeta_source_sha256')==sha256((root/RGB).read_bytes()).hexdigest()
            and a0.get('registered_MF_invariant')=='eps[SU2L[fund], dm1, dm2]'
            and a0.get('actual_su2_mass_ward_passed') is True)
        mass_record['stale_or_incompatible_native_report']=(not mass_record['current_source_mass_ward_certificate'])
    phase_record=({'available':False} if spinor is None else {
        'available':True,'status':spinor.get('status'),
        'chosen_CC_basis_y1_R':spinor.get('coupling_dictionary_in_explicitly_chosen_CC_and_epsilon_basis',{}).get('y1_R'),
        'physical_cross_package_yukawa_dictionary_certified':spinor.get('physical_cross_package_yukawa_dictionary_certified'),
        'MF_and_y2_transport_proved':spinor.get('global_dirac_mass_and_y2_phase_transport_proved'),
    })
    return {'a0_native_mass_report':mass_record,'a0_spinor_witness':phase_record}


def audit(root:Path) -> dict[str,Any]:
    root=root.resolve()
    evidence=spinor_mass_dictionary_guard_sources(root)
    ward={d:mass_ward(d) for d in (1,2,3)}
    spinor_mass_dictionary_require(all(v['all_su2_generators_ward_zero'] for v in ward.values()),
            'Native-source candidate fermion mass representation fails SU2 Ward')
    wrong=mass_ward(2,force_delta_doublet=True)
    spinor_mass_dictionary_require(not wrong['all_su2_generators_ward_zero'],
            'SU2 doublet delta negative control unexpectedly passed')
    items=[]
    for model,key in all_models():
        kind,alpha=model[0],int(model[2:])
        ds1,ds2,df,_=spinor_mass_dictionary_CLASSES[kind]
        majorana=(df%2==1 and alpha==-1)
        extra='y1Conj' if alpha==0 else 'y2Conj' if alpha==-2 else None
        # Extra Yukawas only when the corresponding scalar hypercharge is zero.
        if extra is not None:
            spinor_mass_dictionary_require((extra=='y1Conj' and alpha/2==0) or
                    (extra=='y2Conj' and (alpha+2)/2==0),
                    'Extra Yukawa scalar hypercharge test failed')
        items.append({
            'model':model,'frozen_benchmark_key':key,
            'fields':{'dS1':ds1,'dS2':ds2,'dF':df,'alpha':alpha},
            'fermion_kind':'Majorana' if majorana else 'Dirac',
            'rgbeta_source_mass_invariant':ward[df]['tensor'],
            'su2_ward_satisfied_for_declared_representation':ward[df]['all_su2_generators_ward_zero'],
            'source_operator_orientation_verified':True,
            'conditional_spurion':spurion_witness(majorana,extra),
            'physical_source_certified':False,
        })
    return {'format':FORMAT,
            'status':'16of16_native_source_mass_Ward_and_conditional_spurions_checked_absolute_dictionary_pending',
            'source_contract':evidence,
            'mass_ward_witnesses':[ward[d] for d in (1,2,3)],
            'negative_control_doublet_delta':wrong,
            'optional_native_evidence':optional_evidence(root),
            'model_count':len(items),
            'model_counts':{'Dirac':sum(x['fermion_kind']=='Dirac' for x in items),
                            'Majorana':sum(x['fermion_kind']=='Majorana' for x in items),
                            'extra_yukawa_allowed':sum('additional_source_allowed_independent_yukawa' in x['conditional_spurion'] for x in items)},
            'physical_source_certified_models':0,
            'outstanding':[
                'Native installed Matchete GammaCC 4x4 orientation and RGBeta epsilon component orientation',
                'Physical two-Yukawa and MF normalisation in one common all-left Weyl basis',
                'Physical Matchete-RGBeta signed portal and scalar-mixing coupling dictionary',
                'Additional allowed Yukawas absent from restricted benchmark numeric coefficients',
                'Complete same-input two-threshold EFT C5 comparison after source matching',
            ],
            'all_heavy_fermions_at_muF_then_both_heavy_scalars_at_muS':True,
            'SM_fermions_never_integrated_out':True,
            'models':items}


# native_amplitude_contract independent reference
nativeamplitudecontract__doc = 'Workstream 4: read-only UV source-operator / fermion-amplitude contract.\n\nThis checks the CURRENT local Matchete/RGBeta source forms, constructs exact\nDirac-doublet and Majorana-singlet Gaussian mass-insertion witnesses, and\nidentifies the physical factors which source text does not fix.\n\nIt NEVER certifies a numerical 4-component->Weyl map. In particular, it does\nnot equate RGBeta beta-function normalisations with Matchete Feynman rules.\nThere is no modification to the existing engine, benchmark, EFT, or matrices.\n'

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
from typing import Any


CLASSES = {
    'A': (1, 3, 2, (-4, -2, 0)),
    'B': (2, 2, 1, (-3, -1, 1)),
    'C': (2, 2, 3, (-3, -1, 1)),
    'D': (3, 1, 2, (-2, 0, 2)),
    'E': (3, 3, 2, (-4, -2, 0, 2)),
}
SOURCES = {
    'model': 'Lagrangian/model/T3ModelCatalog.wl',
    'fields': 'Lagrangian/model/T3Fields.wl',
    'cg': 'Lagrangian/model/SU2Invariants.wl',
    'topology': 'Lagrangian/interactions/T3Topology.wl',
    'scalar_potential': 'Lagrangian/interactions/ScalarPotential.wl',
    'rgbeta': 'RGE/running/rgbeta/T3RGBetaModel.wl',
    'input_builder': 'validation/direct_uv/runner.py',
    'core': 'validation/direct_uv/core.py',
}
# These are literal *executed-source structural* guards, not a search in comments.
# Source changes cause a BLOCKED report until the physical contract is reviewed.
GUARDS = {
    'model': (
        '"A"->{1,3,2}', '"B"->{2,2,1}', '"C"->{2,2,3}',
        '"D"->{3,1,2}', '"E"->{3,3,2}',
        '"Scalar1"->alpha/2', '"Scalar2"->(alpha+2)/2',
        '"Fermion"->(alpha+1)/2',
    ),
    'fields': (
        'DefineCoupling[y1,Indices->{Flavor,NFlavor},SelfConjugate->False]',
        'DefineCoupling[y2,Indices->{Flavor,NFlavor},SelfConjugate->False]',
        'DefineCoupling[lambdaT3,SelfConjugate->False]',
        'SelfConjugate->True', 'Mass->T3MassSpec["F",',
    ),
    'cg': (
        'T3Y1CG,{2,dF,d1},{True,True,False},{},{1}',
        'T3Y2CG,{2,dF,d2},{True,False,True},{},{1}',
        'T3MixCG,{2,2,d1,d2},{False,False,False,True},{1,2},{1,2}',
    ),
    'topology': (
        'useCConj=which===1;', 'scalarBar=which===2;',
        'cg=If[which===1,T3Y1CG,T3Y2CG]',
        'If[useCConj,CConj[NewFermion[r]],NewFermion[r]]',
        'If[useCConj,CConj[NewFermion[j,r]],NewFermion[j,r]]',
        'y[p,r]NCM[Bar[l[i,p]],f]scalarCG[cg,labels]',
        'lambdaT3[]H[i]H[j]s1s2CG[T3MixCG,labels]',
        'T3ExperimentalGeneralFermionsQ[]',
        'BuildT3ExtraYukawaCandidates',
    ),
    'scalar_potential': (
        'coupling[]Bar[H[i]]H[i]ScalarNorm[which,d,j]',
        'BuildHiggsPortalInvariantCandidates',
        'coupling[]fieldProductIf[cg===None,1,CG[cg,labels]]',
    ),
    'rgbeta': (
        'secondHeavy=If[yF===0,F,Fc]',
        'AddYukawa[y1,{Bar@S1,l,F}',
        'AddYukawa[y2,{S2,l,secondHeavy}',
        'AddFermionMass[MF,{F,F}',
        'AddFermionMass[MF,{F,Fc}',
        'dF===2,(eps[T3RGBetaRep[dF],#1,#2]&)',
        'dF===3,(del[T3RGBetaRep[dF],#1,#2]&)',
    ),
    'input_builder': (
        "'name':'y1_HC','conjugate':encoded(y1dag)",
        "'name':'y2_HC','field':encoded(y2plain)",
        'factor=cg[\'T3Y1CG\'][0,f,s].conjugate()',
        'factor=cg[\'T3Y2CG\'][0,f,s].conjugate()',
        'mm[nc+t*df+w,r*df+w]=mf[r,t]',
    ),
    'core': (
        "_complex(data['fermion_mass_gev']", "_complex(data['scalar_A_gev2']",
        "_complex(data['scalar_B_gev2']", 'b0_finite(',
    ),
}


class ContractError(ValueError):
    pass


def _require(condition: bool, msg: str) -> None:
    if not condition:
        raise ContractError(msg)


def _wl_without_comments(data: str) -> str:
    """Remove Mathematica nested comments and whitespace, preserving strings."""
    out: list[str] = []
    level, in_string, i = 0, False, 0
    while i < len(data):
        if not in_string and data.startswith('(*', i):
            level += 1; i += 2; continue
        if level and data.startswith('*)', i):
            level -= 1; i += 2; continue
        if level:
            i += 1; continue
        c = data[i]
        if c == '"' and (i == 0 or data[i-1] != '\\'):
            in_string = not in_string
        if not c.isspace():
            out.append(c)
        i += 1
    _require(level == 0 and not in_string, 'Malformed Mathematica comment/string')
    return ''.join(out)


def _python_without_comments(data: str) -> str:
    """Tokenise Python; do not allow a commented-out guard to count as code."""
    import io
    import tokenize
    tokens = tokenize.generate_tokens(io.StringIO(data).readline)
    parts = []
    for tok in tokens:
        if tok.type in (tokenize.COMMENT, tokenize.NL, tokenize.NEWLINE,
                        tokenize.INDENT, tokenize.DEDENT, tokenize.ENDMARKER):
            continue
        parts.append(tok.string)
    return ''.join(parts)


def source_audit(root: Path) -> dict[str, Any]:
    details = {}
    errors = []
    for name, rel in SOURCES.items():
        p = root / rel
        if not p.is_file():
            errors.append(f'{rel}: missing source file')
            continue
        content = p.read_text(encoding='utf-8-sig')
        compact = (_python_without_comments(content) if p.suffix == '.py'
                   else _wl_without_comments(content))
        missing = [expr for expr in GUARDS[name] if expr not in compact]
        if missing:
            errors.append(f'{rel}: required source form changed: {missing}')
        details[name] = {'path': rel, 'sha256': sha256(p.read_bytes()).hexdigest(),
                         'source_forms_satisfied': not missing,
                         'missing_forms': missing}
    return {'status': 'source_forms_verified' if not errors else 'blocked_source_forms',
            'all_required_sources_present': len(details) == len(SOURCES),
            'source_files': details, 'errors': errors}


def epsilon_doublet_mass_insertion(mass: int = 7) -> dict[str, Any]:
    """Explicit source {F,Fc} epsilon contraction in UNBARRED fund axes.

    In the ordered left-Weyl basis (F0,F1,Fc0,Fc1), the symmetric M in
    -psi.T M psi/2 contains the upper-right block mass*epsilon and its
    transpose. This is not the post-rotation identity pairing used by the
    existing numerical input builder.
    """
    _require(mass > 0, 'Mass must be positive')
    m = Fraction(mass)
    mat = [[Fraction(0) for _ in range(4)] for _ in range(4)]
    eps = [[0, 1], [-1, 0]]
    for i in range(2):
        for j in range(2):
            mat[i][2+j] = m*eps[i][j]
            mat[2+j][i] = m*eps[i][j]
    square = [[sum(mat[i][k]*mat[k][j] for k in range(4))
               for j in range(4)] for i in range(4)]
    _require(all(square[i][j] == (m*m if i == j else 0)
                 for i in range(4) for j in range(4)),
             'Epsilon Dirac mass square not scalar identity')
    inv = [[mat[i][j]/(m*m) for j in range(4)] for i in range(4)]
    # No ad-hoc x2: the source-pair Gaussian cross term gives J1.T M^-1 J2.
    _require(inv[0][3] == 1/m and inv[1][2] == -1/m,
             'Off-diagonal SU2 orientation/mass insertion wrong')
    # Negative control: delta is NOT invariant for 2 x 2 unbarred fundamentals.
    # For T3=diag(1/2,-1/2), T3^T delta + delta T3 != 0.
    # T3^T*I + I*T3 = diag(+1,-1), whereas T3^T*eps+eps*T3=0.
    T3 = [Fraction(1, 2), Fraction(-1, 2)]
    delta_residual = [[(T3[i]+T3[j]) * (1 if i == j else 0)
                       for j in range(2)] for i in range(2)]
    eps_residual = [[(T3[i]+T3[j]) * eps[i][j]
                     for j in range(2)] for i in range(2)]
    _require(any(v != 0 for row in delta_residual for v in row) and
             all(v == 0 for row in eps_residual for v in row),
             'Doublet epsilon versus delta generator Ward check failed')
    return {'model': 'A_+0', 'basis': ['F0', 'F1', 'Fc0', 'Fc1'],
            'unbarred_fundamental_epsilon': eps,
            'symmetric_mass_matrix_in_units_MF':
                [[int(x/m) for x in row] for row in mat],
            'fermion_mass_square_MF2_identity': True,
            'inverse_mixed_component_plus': str(inv[0][3]),
            'inverse_mixed_component_minus': str(inv[1][2]),
            'coefficient_of_mixed_sources_has_no_extra_factor_two': True,
            'native_GammaCC_and_RGBeta_epsilon_numeric_alignment': 'UNRESOLVED'}


def majorana_singlet_mass_insertion(mass: int = 7) -> dict[str, Any]:
    """B_-1: -MF chi chi/2, J=g1*x+g2*y; L_eff=J**2/(2MF).

    The *distinct* x*y term has coefficient g1*g2/MF, not 2*g1*g2/MF.
    Only a source-normalised MF may be substituted for the numerical mass.
    """
    m = Fraction(mass)
    _require(m > 0, 'Mass must be positive')
    lhs = Fraction(1, 2) * (2*Fraction(1, m))
    _require(lhs == Fraction(1, m), 'Majorana Gaussian cross factor failed')
    _require(lhs != 2*Fraction(1, m), 'Majorana overcount negative control')
    return {'model': 'B_-1', 'basis': ['F'],
            'quadratic_action': '-MF/2 * F F + h.c.',
            'source_action': '-F*(J1+J2) + h.c.',
            'mixed_LLSS_coefficient_in_units_y1y2': str(lhs),
            'coefficient_of_mixed_sources_has_no_extra_factor_two': True,
            'native_Matchete_MF_half_factor_and_phase': 'UNRESOLVED'}


def model_dictionary() -> list[dict[str, Any]]:
    rows = []
    for family, (ds1, ds2, df, alphas) in CLASSES.items():
        for alpha in alphas:
            majorana = df % 2 == 1 and alpha == -1
            extra = ('y1Conj' if alpha == 0 else
                     'y2Conj' if alpha == -2 else None)
            if family not in ('A', 'D', 'E'):
                extra = None
            rows.append({
                'model': f'{family}_{alpha:+d}',
                'SU2_dimensions': {'S1': ds1, 'S2': ds2, 'F': df},
                'hypercharges_Y': {'S1': alpha/2, 'S2': (alpha+2)/2,
                                   'F': (alpha+1)/2},
                'fermion_type': 'Majorana' if majorana else 'Dirac',
                'Matchete_original_y1': 'Bar[L] CConj[F] S1 * T3Y1CG + h.c.',
                'Matchete_original_y2': 'Bar[L] F Bar[S2] * T3Y2CG + h.c.',
                'RGBeta_y1': '{Bar[S1], l, F}',
                'RGBeta_y2': '{S2,l,F}' if majorana else '{S2,l,Fc}',
                'RGBeta_mass': '{F,F}' if majorana else '{F,Fc}',
                'RGBeta_SU2_mass': 'epsilon' if df == 2 else
                                   ('delta' if df == 3 else 'singlet'),
                'input_builder_vertex1': 'y1_HC in conjugate scalar channel',
                'input_builder_vertex2': 'y2_HC in field scalar channel',
                'extra_symmetry_allowed_yukawa': extra,
                'extra_yukawa_restricted_benchmark_value':
                    'assumed_zero' if extra else 'not_applicable',
                'source_operator_form_checked': True,
                'physical_component_normalisation_certified': False,
            })
    _require(len(rows) == 16, 'Incorrect number of frozen models')
    _require(sum(x['fermion_type'] == 'Majorana' for x in rows) == 2,
             'Incorrect Majorana count')
    _require(sum(x['extra_symmetry_allowed_yukawa'] is not None for x in rows) == 6,
             'Incorrect conjugate-scalar Yukawa count')
    return rows


def report(root: Path) -> dict[str, Any]:
    source = source_audit(root)
    if source['status'] != 'source_forms_verified':
        raise ContractError('; '.join(source['errors']))
    return {
        'format': 't3-ws4-native-amplitude-source-contract-v1',
        'status': 'source_operator_and_mass_insertion_verified_not_physical',
        'source_audit': source,
        'native_amplitude_witnesses': {
            'A_+0_Dirac_doublet': epsilon_doublet_mass_insertion(),
            'B_-1_Majorana_singlet': majorana_singlet_mass_insertion(),
        },
        'models': model_dictionary(),
        'model_count': 16,
        'physical_source_normalisation_certified_count': 0,
        'native_inputs_missing_for_physical_certification': [
            'Installed Matchete GammaCC numerical phase in common left-Weyl field basis',
            'RGBeta native epsilon and triplet component axes including relative phase',
            'Full y1, y2 and MF signed map under a single heavy-field rephasing',
            'Native scalar potential-to-Hessian portal and T3 mixing coefficient map',
            'Nonzero independent extra BSM operators (zero under frozen restriction)',
        ],
        'frozen_restricted_benchmark_assumptions': {
            'general_yukawas': 'y1Conj/y2Conj set to zero in six allowed models',
            'additional_quadratics': 'set to zero unless explicitly present in frozen input',
            'nonminimal_scalar_invariants': 'not included unless frozen component inputs supply them',
            'representative_nonminimal_couplings': [
                'lambdaHHdagS2S2', 'lambdaHHdagS1barS1bar',
                'lambdaHHdagS1barS2barCross', 'lambdaH1Adj',
                'lambdaH2Adj', 'lambdaS1Adj', 'lambdaS2Adj',
            ],
            'these_zeros_are_not_symmetry_predictions': True,
        },
        'formal_EFT_bridge': {
            'action': 'L = -psi.T MF psi/2 - psi.T J + h.c.',
            'tree_level_only': 'L_eff = +J.T MF^-1 J/2 + h.c.',
            'all_BSM_fermions_eliminated': True,
            'both_BSM_scalars_retained_in_EFT1': True,
            'no_MSbar_hard_one_loop_matching': True,
            'mu0_gev': 10000000,
            'muF_gev': 100000,
            'muS_gev': 1000,
            'same_scale_EFT1_matching_certified': False,
        },
        'numerical_UV_matrices_recomputed': False,
        'physical_masses_claimed': False,
    }


def audit_frozen_inputs(root: Path) -> dict[str, Any]:
    """Check all 16 *existing* frozen component tensors, without evaluating Mnu.

    The checks are necessary source-structure tests, not a proof of the four-
    component spinor phase or of scalar potential normalization. In particular,
    the Dirac input is already in the conjugate-index basis, where its mass
    off-diagonal SU2 block is identity rather than unbarred epsilon.
    """
    import numpy as np
    directory = root / 'output/general_observable/lo_direct_one_loop/provisional_inputs'

    def z(raw: Any, shape: tuple[int, ...], label: str) -> Any:
        if isinstance(raw, dict) and set(raw) == {'real', 'imag'}:
            v = np.asarray(raw['real'], float) + 1j * np.asarray(raw['imag'], float)
        else:
            v = np.asarray(raw, complex)
        _require(v.shape == shape, f'{label}: wrong shape {v.shape}, expected {shape}')
        _require(np.isfinite(v.real).all() and np.isfinite(v.imag).all(),
                 f'{label}: non-finite components')
        return v

    results = []
    for model in model_dictionary():
        label = model['model']
        path = directory / f'{label}.json'
        _require(path.is_file(), f'Missing frozen component input {path}')
        data = json.loads(path.read_text(encoding='utf-8-sig'))
        _require(data.get('model') == label, f'{label}: signed model label mismatch')
        d1, d2, df = (model['SU2_dimensions'][x] for x in ('S1', 'S2', 'F'))
        majorana = model['fermion_type'] == 'Majorana'
        n = 3*df*(1 if majorana else 2)
        ns = d1+d2
        m = z(data['fermion_mass_gev'], (n,n), f'{label} MF')
        A = z(data['scalar_A_gev2'], (ns,ns), f'{label} A')
        B = z(data['scalar_B_gev2'], (ns,ns), f'{label} B')
        scale = max(float(np.linalg.norm(m)), 1.)
        _require(np.linalg.norm(m-m.T) < 1e-10*scale,
                 f'{label}: left-Weyl mass is not symmetric')
        _require(np.linalg.norm(A-A.conj().T) < 1e-10*max(np.linalg.norm(A), 1.),
                 f'{label}: Hermitian scalar A is invalid')
        _require(np.linalg.norm(B-B.T) < 1e-10*max(np.linalg.norm(B), 1.),
                 f'{label}: scalar B is not symmetric')
        _require(np.linalg.norm(B) == 0.,
                 f'{label}: frozen restricted benchmark requires no B quadratic')
        if not majorana:
            half = n//2
            _require(np.linalg.norm(m[:half,:half]) < 1e-10*scale and
                     np.linalg.norm(m[half:,half:]) < 1e-10*scale,
                     f'{label}: incorrect Dirac left-Weyl block basis')
        vertices = data['vertices']
        _require(len(vertices) == 2 and
                 [v.get('name') for v in vertices] == ['y1_HC','y2_HC'],
                 f'{label}: unexpected restricted Yukawa vertex basis')
        _require('conjugate' in vertices[0] and 'field' not in vertices[0] and
                 'field' in vertices[1] and 'conjugate' not in vertices[1],
                 f'{label}: source scalar conjugation/orientation changed')
        v1 = z(vertices[0]['conjugate'], (3,n,ns), f'{label} y1')
        v2 = z(vertices[1]['field'], (3,n,ns), f'{label} y2')
        _require(np.linalg.norm(v1[:,:,d1:]) == 0. and
                 np.linalg.norm(v2[:,:,:d1]) == 0.,
                 f'{label}: scalar source families are swapped')
        if not majorana:
            half = n//2
            _require(np.linalg.norm(v1[:,:half,:]) == 0. and
                     np.linalg.norm(v2[:,half:,:]) == 0.,
                     f'{label}: wrong heavy-Dirac chirality vertex sector')
        results.append({'model':label,
                        'source_tensor_structure_verified':True,
                        'provisional_input_sha256':sha256(path.read_bytes()).hexdigest(),
                        'complex_fermion_states':n,
                        'complex_scalar_states':ns,
                        'native_phase_and_normalisation_verified':False})
    return {'format':'t3-ws4-existing-provisional-input-shape-audit-v1',
            'status':'restricted_component_structure_verified_not_physical',
            'models_checked':len(results), 'results':results,
            'UV_mass_matrices_recomputed':False,
            'physical_source_mapping_certified':False}
