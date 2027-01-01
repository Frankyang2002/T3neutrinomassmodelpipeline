"""Independent B(-1)/C(-1) Majorana loop from live native Matchete witnesses.

Verifies the full two-invariant portal identity before integrating the finite
divided difference. C(-1) additionally requires the Cartesian/weight metric
witness. No production B0, EFT evolution or physical source certification.
"""
from __future__ import annotations

if __name__ == "__main__" and not __package__:
    import sys as _t3_cli_sys
    from pathlib import Path as _t3_cli_path
    _t3_cli_sys.path.insert(0, str(_t3_cli_path(__file__).resolve().parents[2]))
    _t3_cli_sys.dont_write_bytecode = True

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
import mpmath as mp
import numpy as np

from dataclasses import dataclass


@dataclass(frozen=True)
class ModelSpec:
    model: str
    d_f: int
    native_format: str
    native_status: str
    output_format: str
    output_file: str
    phase_assumption: str

    @property
    def frozen(self):
        return f'configs/benchmarks/T3_dS1_2_dS2_2_dF_{self.d_f}_alpha_m1.json'

    @property
    def provisional(self):
        return f'output/general_observable/lo_direct_one_loop/provisional/{self.model}_direct_one_loop.json'


SPECS = {
    'B_-1': ModelSpec('B_-1', 1, 't3-b1-bm1-live-native-scalar-quadratic-v2',
        'NativeBm1ScalarAndMajoranaActionExtracted_ExactPortalIdentityMap_PhysicalDictionaryPending',
        't3-b1-bm1-independent-native-loop-v2', 'B_-1_independent_native_loop_v2.json',
        'installed numeric GammaCC phase not measured; native action Majorana 1/2 measured'),
    'C_-1': ModelSpec('C_-1', 3, 't3-b1-cm1-live-native-scalar-quadratic-v1',
        'NativeCm1TripletScalarAndMajoranaActionExtracted_ExactPortalIdentityMap_PhysicalDictionaryPending',
        't3-b1-cm1-independent-native-loop-v1', 'C_-1_independent_native_loop_v1.json',
        'installed numeric GammaCC phase not measured; native triplet Majorana 1/2 measured; Cartesian adjoint metric source-supported but weight-axis map pending'),
}
OUTPUT_BASE = 'output/general_observable/physical_normalisation'


def require(ok: bool, msg: str) -> None:
    if not ok:
        raise ValueError(msg)


def read_json(path: Path) -> dict:
    require(path.is_file(), f'Missing source: {path}')
    value = json.loads(path.read_text(encoding='utf-8-sig'))
    require(isinstance(value, dict), f'Not JSON object: {path}')
    return value


def hash_file(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def decode(obj: object) -> np.ndarray:
    if isinstance(obj, dict) and set(obj) == {'real', 'imag'}:
        a = np.asarray(obj['real'], dtype=float) + 1j*np.asarray(obj['imag'], dtype=float)
    else:
        a = np.asarray(obj, dtype=complex)
    require(np.isfinite(a.real).all() and np.isfinite(a.imag).all(), 'Nonfinite tensor')
    return a


def native_tensor(native: dict, key: str, shape: tuple[int, ...]) -> np.ndarray:
    row = native['native_tensors'][key]
    require(tuple(row['shape']) == shape, f'{key}: shape mismatch')
    arr = np.asarray(row['real_flat'], dtype=float) + 1j*np.asarray(row['imag_flat'], dtype=float)
    require(arr.size == int(np.prod(shape)) and np.isfinite(arr).all(), f'{key}: bad data')
    return arr.reshape(shape)


def native_project(native: dict, key: str, shape: tuple[int, ...]) -> np.ndarray:
    row = native['native_H0_projection'][key]
    require(tuple(row['shape']) == shape, f'{key}: projected shape mismatch')
    return (np.asarray(row['real_flat'],float)+1j*np.asarray(row['imag_flat'],float)).reshape(shape)


def verify_source(native: dict, root: Path, *, spec: ModelSpec) -> tuple[complex, complex, complex, dict]:
    require(native.get('format') == spec.native_format and native.get('model') == spec.model,
            'Wrong native witness format/model')
    require(native.get('status') == spec.native_status
            and native.get('native_lagrangian_validated') is True,
            'Live Matchete validation missing')
    require(native.get('physical_source_certified') is False, 'Witness overclaims certification')
    checks=native.get('native_checks',{})
    require(len(checks) >= 8 and all(v is True for v in checks.values()), 'Failed native CG/action checks')
    require(native['native_mass_term']['coefficients'] == ['-1/2'], 'Majorana mass 1/2 missing')
    if spec.d_f == 3:
        require('T3BSMd3' in native['native_mass_term']['terms_inputform'][0],
                'Triplet Majorana mass source does not carry real adjoint index')
    for name in ('S1Inv1','S1Inv2','S2Inv1','S2Inv2','mixing','mixing_hc','y1','y2','y1_hc','y2_hc'):
        require(native['native_action_terms'][name]['coefficients'] == ['1'],
                f'{name}: unexpected source interaction coefficient')
    require(all(native['restricted_environment']['effective'][key]=='0' for key in
            ('T3_EXPERIMENTAL_GENERAL_FERMIONS','T3_EXPERIMENTAL_GENERAL_QUADRATICS',
             'T3_EXPERIMENTAL_GENERAL_QUARTICS','T3_EXPERIMENTAL_FLAVOR_MASSES')),
            'Nonrestricted source environment')
    for rel,expected in native['source_sha256'].items():
        require(hash_file(root/rel).lower() == expected.lower(), f'Native source changed after extraction: {rel}')
    shape=(2,3,2) if spec.d_f==3 else (2,2)
    y1=native_tensor(native,'T3Y1CG',shape)
    y2=native_tensor(native,'T3Y2CG',shape)
    mix=native_tensor(native,'T3MixCG',(2,2,2,2))
    p11=native_tensor(native,'T3HiggsPortal1CGInv1',(2,2,2,2))
    p12=native_tensor(native,'T3HiggsPortal1CGInv2',(2,2,2,2))
    p21=native_tensor(native,'T3HiggsPortal2CGInv1',(2,2,2,2))
    p22=native_tensor(native,'T3HiggsPortal2CGInv2',(2,2,2,2))
    unit=np.einsum('ij,ab->ijab',np.eye(2),np.eye(2))
    analytic=np.array([0.5,np.sqrt(3.)/2])
    couplings={}
    for label,p,q in (('S1',p11,p12),('S2',p21,p22)):
        # Independently SOLVE from measured full four-index native tensors.
        # We then require the exact analytically-derived coefficients; this
        # is not a fit to any neutrino mass or provisional benchmark output.
        columns=np.column_stack((p.ravel(),q.ravel()))
        system=np.vstack((columns.real,columns.imag))
        target=np.concatenate((unit.ravel().real,unit.ravel().imag))
        fitted,_,rank,_=np.linalg.lstsq(system,target,rcond=None)
        require(rank==2, f'{label}: native portal tensors not independent')
        require(np.max(abs(fitted-analytic))<2e-13,
                f'{label}: full-index identity coefficients are not (1/2,sqrt(3)/2): {fitted}')
        residual=float(np.max(abs(fitted[0]*p+fitted[1]*q-unit)))
        require(residual<2e-13,f'{label}: full 4-index identity residual {residual}')
        # Also independently inspect and compare each actual H[2] Hbar[2]
        # quadratic projection. Inv1 is exchange, not the identity!
        pr1=native_project(native,label+'Inv1',(2,2))
        pr2=native_project(native,label+'Inv2',(2,2))
        projected1=(p[1,1]+p[1,1].conj().T)/2
        projected2=(q[1,1]+q[1,1].conj().T)/2
        require(np.allclose(pr1,projected1,rtol=0,atol=2e-13) and
                np.allclose(pr2,projected2,rtol=0,atol=2e-13),
                f'{label}: witness H0 portal projection disagrees with native CG')
        require(np.allclose(pr1,np.diag([0,1]),rtol=0,atol=2e-13) and
                np.allclose(pr2,np.diag([2/np.sqrt(3),1/np.sqrt(3)]),
                            rtol=0,atol=2e-13),
                f'{label}: native portal component projectors changed')
        require(np.allclose(analytic[0]*pr1+analytic[1]*pr2,np.eye(2),
                            rtol=0,atol=2e-13),
                f'{label}: full tensor identity fails after EWSB')
        couplings[label]={'Inv1':float(fitted[0]),'Inv2':float(fitted[1]),
                          'max_four_index_residual':residual,
                          'measured_Inv1_H0_projector':pr1.real.tolist(),
                          'measured_Inv2_H0_projector':pr2.real.tolist(),
                          'checked_full_offshell_tensor':True}
    native_map=native.get('exact_native_identity_portal_map',{})
    require(native_map.get('full_four_index_proof') is True and
            native_map.get('Inv1_coefficient')=='1/2' and
            native_map.get('Inv2_coefficient')=='Sqrt[3]/2',
            'Missing native exact portal identity map proof')
    mu=mix[1,1]
    require(np.count_nonzero(abs(mu)>1e-12)==1, 'More than one Higgs-neutral mixing channel')
    if spec.d_f == 3:
        # Only the neutral F^0 (Cartesian adjoint axis 2) propagates through
        # the H^0-induced neutral S1/S2 mixing. Charged triplet states cannot
        # join this mixing; do not assign a triplet factor of three.
        require(np.count_nonzero(abs(y1[0,:,0])>1e-12)==1 and
                np.count_nonzero(abs(y2[0,:,1])>1e-12)==1,
                'Neutral scalar vertices do not select one Cartesian F component')
        require(np.argmax(abs(y1[0,:,0]))==1 and np.argmax(abs(y2[0,:,1]))==1,
                'Neutral fermion component is not F Cartesian index 2')
        c1=complex(y1[0,1,0]);c2=complex(y2[0,1,1]);cm=complex(mu[0,1])
        require(abs(c1-3**(-.25))<2e-13 and abs(c2+3**(-.25))<2e-13 and
                abs(cm+2/np.sqrt(3))<2e-13, 'Unexpected native neutral component values')
    else:
        c1=complex(y1[0,0]);c2=complex(y2[0,1]);cm=complex(mu[0,1])
        require(abs(c1-1)<2e-13 and abs(c2-1)<2e-13 and
                abs(cm+2/np.sqrt(3))<2e-13, 'Unexpected native neutral component values')
    require(abs(native_project(native,'mixing_S1_S2bar',(2,2))[0,1]-cm)<2e-13,
            'Inconsistent source mixing projection')
    return c1,c2,cm,{'y1':c1,'y2':c2,'mix':cm,'portal_identity_map':couplings}


def verify_triplet_weight_metric(root: Path) -> dict:
    """Independent generator witness, NOT a frozen amplitude or provisional input.

    The native real-adjoint (Cartesian) mass contraction is delta_ab.  A
    charge/weight-basis triplet instead has G=U.T@U; charged components pair
    +1 with -1, never themselves.  Do not use identity in weight axes.
    """
    import sympy as sp
    path=root/'output/general_observable/lo_direct_one_loop/source_audits/matchete_generator_analysis.json'
    report=read_json(path)
    rows=[r for r in report.get('representations',[]) if r.get('dimension')==3]
    require(len(rows)==1, 'Missing unique source-native triplet generator witness')
    row=rows[0]
    def matrix(key):
        return np.asarray([[complex(sp.N(sp.sympify(x,locals={'I':sp.I,'sqrt':sp.sqrt}),18))
                            for x in rr] for rr in row[key]],complex)
    U=matrix('U_columns_are_weight_eigenvectors')
    t3=matrix('T3_in_original_matchete_basis')
    require(U.shape==(3,3) and t3.shape==(3,3), 'Triplet generator shapes invalid')
    require(np.linalg.norm(U.conj().T@U-np.eye(3))<1e-12,
            'Triplet charged weight rotation not unitary')
    require(np.linalg.norm(t3@U-U@np.diag([1.,0.,-1.]))<1e-12,
            'Triplet T3 charge orientation inconsistent')
    G=U.T@U
    target=np.array([[0,0,1],[0,1,0],[1,0,0]],complex)
    require(np.linalg.norm(G-target)<1e-12,
            'Triplet Majorana weight-mass pairing is not the +,0,- conjugate metric')
    return {'native_generator_source_path':str(path.relative_to(root)),
            'native_generator_source_sha256':hash_file(path),
            'native_cartesian_majorana_metric':'identity_3',
            'weight_G_real':G.real.tolist(), 'weight_G_imag':G.imag.tolist(),
            'charge_eigenvalues':[1,0,-1], 'metric_verified':True,
            'live_Matchete_generator_reextracted_here':False}


def mp_complex(z: complex) -> mp.mpc:
    z=complex(z)
    return mp.mpc(str(z.real),str(z.imag))


def finite_divided_difference(mf2: mp.mpf, small: mp.mpf, large: mp.mpf) -> mp.mpf:
    """Finite scalar propagator divided difference, no production B0 used."""
    delta=large-small
    if delta==0:
        return -mp.quad(lambda x: (1-x)/(x*mf2+(1-x)*small),[0,1])
    return -mp.quad(lambda x: mp.log1p((1-x)*delta/(x*mf2+(1-x)*small))/delta,[0,1])


def evaluate(source: dict, coeff: tuple[complex,complex,complex], *,
             portal: str, masses: str, portal_map: dict, spec: ModelSpec) -> dict:
    mp.mp.dps=60
    ordinary=source['base_state']['ordinary']
    v=mp.mpf(str(source['numerical']['vev_gev']))
    lam=complex(ordinary['lambdaT3']['real'],ordinary['lambdaT3']['imag'])
    m1=mp.mpf(str(ordinary['mS1Sq']))
    m2=mp.mpf(str(ordinary['mS2Sq']))
    actual_native_couplings={
        'lambdaH1Inv1':0., 'lambdaH1Inv2':0.,
        'lambdaH2Inv1':0., 'lambdaH2Inv2':0.
    }
    if portal=='benchmark-identity':
        # Identity is selected as the EXACT SOURCE-derived linear combination,
        # not an assumption that Inv1 alone acts like the identity. No fitted
        # neutrino mass is used. The two nonidentity invariants are nonzero.
        for key,lam_key in (('S1','lambdaH1'),('S2','lambdaH2')):
            coef=portal_map[key]
            require(abs(coef['Inv1']-.5)<2e-13 and
                    abs(coef['Inv2']-np.sqrt(3)/2)<2e-13,
                    f'{key}: physical portal identity direction not established')
            base=float(ordinary[lam_key])
            actual_native_couplings[lam_key+'Inv1']=base*coef['Inv1']
            actual_native_couplings[lam_key+'Inv2']=base*coef['Inv2']
        # Full 4-index tensor identity is already checked in verify_source.
        # The following are its exactly normalized diagonal H0 consequences.
        m1-=mp.mpf(str(ordinary['lambdaH1']))*v*v/2
        m2-=mp.mpf(str(ordinary['lambdaH2']))*v*v/2
    else:
        require(portal=='zero', 'Unknown portal assignment')
    # Ensure no additional source terms are silently treated as zero.
    for key in ('lambdaH1Adj','lambdaH2Adj','lambda12Adj',
                'lambdaHHdagS2S2','lambdaHHdagS1barS1bar',
                'lambdaHHdagS1barS2barCross'):
        val=ordinary.get(key,0)
        if isinstance(val,dict):val=complex(val['real'],val['imag'])
        require(abs(complex(val)) < 1e-16, f'Nonzero extra scalar coupling {key}: unsupported')
    mf=decode(ordinary['MF'])
    require(mf.shape==(3,3) and np.linalg.norm(mf-np.diag(np.diag(mf)))<1e-12,
            'Native source requires diagonal heavy masses')
    raw=np.diag(mf)
    require(np.max(abs(raw.imag))<1e-11 and (raw.real>0).all(), 'Nonpositive/complex masses')
    if masses=='native-common':
        heavy=np.repeat(float(raw.real[0]),3)
    else:
        require(masses=='benchmark-diagonal','Unknown fermion mass assumption')
        heavy=raw.real
    c1,c2,cm=coeff
    A21=-(mp_complex(lam)*v*v/2)*mp_complex(cm)
    diff=mp.sqrt((m1-m2)**2+4*abs(A21)**2)
    smin=(m1+m2-diff)/2;smax=(m1+m2+diff)/2
    require(smin>0 and smax>0, 'Nonpositive scalar eigenmass squared')
    y1=decode(ordinary['y1']);y2=decode(ordinary['y2'])
    require(y1.shape==(3,3) and y2.shape==(3,3),'Wrong Yukawa flavour shape')
    g1=-np.conjugate(y1*c1);g2=-np.conjugate(y2*c2)
    mass_eV=np.zeros((3,3),complex)
    loop_per_flavour=[]
    for r,Mi in enumerate(heavy):
        mm=mp.mpf(str(Mi))
        D=finite_divided_difference(mm*mm,smin,smax)
        pref=complex(mm*A21*D/(16*mp.pi**2)*mp.mpf('1e9'))
        mass_eV+=pref*(np.outer(g1[:,r],g2[:,r])+np.outer(g2[:,r],g1[:,r]))
        loop_per_flavour.append({'heavy_M_gev':float(mm),'divided_difference_gev_minus2':float(D),
                                 'prefactor_eV_before_Yukawas':{'real':pref.real,'imag':pref.imag}})
    require(np.linalg.norm(mass_eV-mass_eV.T)<1e-12*max(np.linalg.norm(mass_eV),1e-100),
            'Unexpected nonsymmetric Majorana mass matrix')
    masses_eV=np.linalg.svd(mass_eV,compute_uv=False)
    diag=[m1,m2]
    A=np.diag([float(m1),float(m1),float(m2),float(m2)]).astype(complex)
    A[3,0]=complex(A21);A[0,3]=complex(A21).conjugate()
    return {
      'source_point':{'portal_assignment':portal,
           'native_portal_couplings':actual_native_couplings,
           'identity_portal_coefficients_obtained_from_full_native_CG':portal_map,
           'fermion_mass_assignment':masses,
           'source_F_Matchete_one_symbol':'MF',
           'three_distinct_frozen_flavour_masses_directly_native':False},
      'physical_neutral_channel':{'y1_CG':{'real':c1.real,'imag':c1.imag},
           'y2_CG':{'real':c2.real,'imag':c2.imag},
           'mix_CG':{'real':cm.real,'imag':cm.imag},
           'neutral_scalar_A21_gev2':{'real':complex(A21).real,'imag':complex(A21).imag}},
      'scalar_A_gev2':{'real':A.real.tolist(),'imag':A.imag.tolist()},
      'neutral_scalar_eigenmass_squared_gev2':[float(smin),float(smax)],
      'loop_terms':loop_per_flavour,
      'neutrino_mass_matrix_eV':{'real':mass_eV.real.tolist(),'imag':mass_eV.imag.tolist()},
      'takagi_singular_values_eV_descending':masses_eV.tolist(),
      'neutrino_matrix_symmetric':True,
      'integral':'-int_0^1 dx log(1+(1-x)*(splus-sminus)/(x*M^2+(1-x)*sminus))/(splus-sminus)',
      'uv_selfenergy':'sum_r (M_r*A21*D_r/(16*pi^2)) * (g1_ar*g2_br+g2_ar*g1_br)',
      'additional_majorana_loop_multiplier':1,
      'source_real_C_matrix_phase_measurement':False,
      **({'triplet_cartesian_majorana_mass_metric_assumption':'Identity in native real adjoint basis; weight-basis G=U.T@U; requires native axis witness',
          'physical_charged_triplet_loop_channels':0} if spec.d_f==3 else {}),
      'physical_source_certified':False,
    }


def main(argv=None) -> int:
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--model',choices=SPECS,required=True)
    ap.add_argument('--repo-root',type=Path,default=Path(__file__).resolve().parents[2])
    ap.add_argument('--native-json',type=Path,required=True)
    ap.add_argument('--output-dir',type=Path,required=True)
    ap.add_argument('--portal-assignment',choices=['zero','benchmark-identity'],default='zero')
    ap.add_argument('--fermion-masses',choices=['native-common','benchmark-diagonal'],default='native-common')
    ap.add_argument('--compare-frozen',action='store_true')
    args=ap.parse_args(argv)
    spec=SPECS[args.model]
    root=args.repo_root.resolve()
    path=lambda p: p.resolve() if p.is_absolute() else (root/p).resolve()
    out=path(args.output_dir)
    try:
        require(out.is_relative_to((root/OUTPUT_BASE).resolve()), 'Output must be in owned evidence directory')
        require(not out.exists(),'Refusing to overwrite existing evidence directory')
        if args.compare_frozen:
            require(args.portal_assignment=='benchmark-identity' and
                    args.fermion_masses=='benchmark-diagonal',
                    'Frozen comparison only at the EXACT frozen portal and three-mass point')
        native_path=path(args.native_json)
        native=read_json(native_path)
        c1,c2,cm,verified=verify_source(native,root,spec=spec)
        benchmark_path=root/spec.frozen
        benchmark=read_json(benchmark_path)
        rep=benchmark.get('representation',{})
        require(tuple(rep.get(x) for x in ('d_s1','d_s2','d_f','alpha')) == (2,2,spec.d_f,-1),
                f'Frozen benchmark is not {spec.model}')
        triplet_metric=verify_triplet_weight_metric(root) if spec.d_f==3 else None
        result=evaluate(benchmark,(c1,c2,cm),portal=args.portal_assignment,
                        masses=args.fermion_masses,
                        portal_map=verified['portal_identity_map'],spec=spec)
        print(f'{spec.model} independent LIVE-NATIVE-source scalar amplitude (eV):')
        print(np.array(result['neutrino_mass_matrix_eV']['real'])+
              1j*np.array(result['neutrino_mass_matrix_eV']['imag']))
        print('Takagi masses descending (eV):',result['takagi_singular_values_eV_descending'])
        compare=None
        if args.compare_frozen:  # deliberately read only AFTER independent evaluation
            provisional_path=root/spec.provisional
            reference=read_json(provisional_path)
            ref=decode(reference['total']['complex_symmetric_matrix_gev'])*1e9
            current=decode(result['neutrino_mass_matrix_eV'])
            residual=float(np.linalg.norm(ref-current)/max(np.linalg.norm(ref),1e-100))
            compare={'comparison_is_conditional':True,'frozen_path':spec.provisional,
                     'frozen_sha256':hash_file(provisional_path),
                     'relative_frobenius_matrix_residual':residual}
            print('CONDITIONAL frozen matrix residual:',residual)
        report={'format':spec.output_format,
            'status':'IndependentMajoranaLoopEvaluated_NoFullPhysicalSourceCertificate',
            'model':spec.model,'method':'direct Feynman parameter integral, not production B0',
            'native_witness':{'path':str(native_path.relative_to(root)) if native_path.is_relative_to(root) else str(native_path),
                              'sha256':hash_file(native_path),
                              'native_source_git_head':native.get('source_git_head','')},
            'benchmark_input':{'path':spec.frozen,'sha256':hash_file(benchmark_path)},
            'independent':result,**({'triplet_mass_metric':triplet_metric} if spec.d_f==3 else {}),
            'conditional_comparison':compare,
            'source_assumptions':['single MF native declaration; benchmark 3 diagonal masses requires an extension',
                                  'identity portals use source-verified Inv1/2=(1/2,sqrt(3)/2); benchmark to native coupling assignment is selected',
                                  spec.phase_assumption],
            'physical_certified_model_count_increment':0,'eft_or_rge_performed':False}
        out.mkdir(parents=True,exist_ok=False)
        output=out/spec.output_file
        output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
        print('Evidence:',output)
        print('Physical source-certified models: 0/16')
        return 0
    except (ValueError,KeyError,TypeError,OSError,OverflowError) as exc:
        print('BLOCKED: '+str(exc),file=sys.stderr)
        return 2

# Independent native source-loop comparisons in the Majorana and scalar-quadratic channels
#!/usr/bin/env python3



import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BENCHMARK = Path('configs/benchmarks/T3_dS1_1_dS2_3_dF_2_alpha_p0.json')
FROZEN = Path('output/general_observable/lo_direct_one_loop/provisional/A_+0_direct_one_loop.json')
NATIVE_STATUS = 'NativeA0QuadraticActionAndRegisteredCGExtracted_IndependentLoopPending'


def require_a0(condition: bool, detail: str) -> None:
    if not condition:
        raise ValueError(detail)


def read_a0_json(path: Path) -> dict:
    require_a0(path.is_file(), f'Missing source: {path}')
    value = json.loads(path.read_text(encoding='utf-8-sig'))
    require_a0(isinstance(value, dict), f'Expected JSON object: {path}')
    return value


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_complex(value: dict) -> np.ndarray:
    return np.asarray(value['real'], dtype=float) + 1j*np.asarray(value['imag'], dtype=float)


def cpayload(value: dict) -> np.ndarray:
    shape = tuple(value['shape'])
    re = np.asarray(value['real_flat'], dtype=float)
    im = np.asarray(value['imag_flat'], dtype=float)
    require_a0(re.size == math.prod(shape) == im.size, 'Native tensor flat dimension mismatch')
    v = (re + 1j*im).reshape(shape)
    require_a0(np.isfinite(v).all(), 'Nonfinite native tensor')
    return v


def encode(value: np.ndarray) -> dict:
    return {'real': value.real.tolist(), 'imag': value.imag.tolist()}


def loop_b0(mf2: float, ms2: float, mu2: float) -> float:
    """Exact finite p=0 scalar/fermion B0 via its Feynman-parameter primitive.

    B0_fin = - integral_0^1 dx ln[(x mf2+(1-x) ms2)/mu2].
    For nearby masses use a stable log1p expansion. No UV core imported.
    """
    require_a0(min(mf2, ms2, mu2) > 0, 'Non-positive squared mass in B0')
    x = (ms2 - mf2)/mf2
    if abs(x) < 1e-5:
        ratio = 1 + x*(0.5 + x*(-1/6 + x*(1/12 + x*(-1/20))))
    else:
        ratio = (1+x)*math.log1p(x)/x
    return 1 - math.log(mf2/mu2) - ratio


def validate_native(native: dict) -> dict[str, np.ndarray]:
    require_a0(native.get('format') == 't3-b1-a0-live-native-scalar-quadratic-v1'
            and native.get('status') == NATIVE_STATUS
            and native.get('model') == 'A_+0'
            and native.get('native_matchete_checked_lagrangian') is True
            and native.get('physical_source_certified') is False,
            'Native Matchete action witness missing or unexpectedly certified')
    require_a0(native.get('source_determined_operator_coefficients') is True,
            'Native operator prefactors not measured')
    flags = native.get('restricted_environment', {}).get('effective', {})
    require_a0(len(flags) == 4 and all(x == '0' for x in flags.values()),
            'Native action did not enforce original restricted topology')
    checks = native.get('native_component_checks', {})
    require_a0(len(checks) == 7 and all(x is True for x in checks.values()),
            'Native source CG-component validation failed')
    expected = {'scalar1_mass': ['-1'], 'scalar2_mass': ['-1'],
                'scalar1_portal': ['1'], 'scalar2_portal_inv1': ['1/2', '1/2'],
                'scalar2_portal_inv2': ['1/2', '1/2'],
                'mixing_original': ['1'], 'mixing_hc': ['1']}
    measured = native['assembled_native_operator_terms']
    for name, coefficients in expected.items():
        require_a0(measured[name]['coefficients'] == coefficients,
                f'Unexpected measured native coefficient: {name}')
        require_a0(len(measured[name]['native_terms_inputform']) == len(coefficients),
                f'Missing source action terms: {name}')
    require_a0(native['scalar_free_kinetic_coefficients'] == ['1', '1'],
            'Canonical scalar kinetic normalisation missing')
    shapes = {'T3Y1CG': (2, 2), 'T3Y2CG': (2, 2, 3), 'T3MixCG': (2, 2, 3),
              'T3HiggsPortal1CGInv1': (2, 2),
              'T3HiggsPortal2CGInv1': (2, 2, 3, 3),
              'T3HiggsPortal2CGInv2': (2, 2, 3, 3)}
    cg = {name: cpayload(native['native_tensors'][name]) for name in shapes}
    require_a0(all(cg[name].shape == size for name, size in shapes.items()),
            'Native tensor shape mismatch')
    require_a0(np.allclose(cg['T3Y1CG'][0, 1], 1, rtol=0, atol=1e-13),
            'Neutral y1 Clebsch is not 1')
    # Reconstruct projections afresh rather than importing prior/conditional matrices.
    h1 = cg['T3HiggsPortal1CGInv1'][1, 1]
    p21 = cg['T3HiggsPortal2CGInv1'][1, 1]
    p22 = cg['T3HiggsPortal2CGInv2'][1, 1]
    p21 = (p21 + p21.conj().T)/2
    p22 = (p22 + p22.conj().T)/2
    require_a0(abs(h1-1) < 1e-13 and np.linalg.norm(p21) < 1e-13
            and np.linalg.norm(p22-np.eye(3)) < 1e-13,
            'Native Higgs portal projections violate measured identity/zero result')
    cm = cg['T3MixCG'][1, 1]
    cy2 = cg['T3Y2CG'][0, 1]
    require_a0(np.linalg.norm(cm+cy2) < 1e-13,
            'Source y2/mixing axes or relative phases disagree')
    return cg


def calculate(native: dict, benchmark: dict, portal: str) -> dict:
    cg = validate_native(native)
    rep = benchmark['representation']
    require_a0(tuple(rep[x] for x in ('d_s1', 'd_s2', 'd_f', 'alpha')) == (1, 3, 2, 0),
            'Source benchmark is not A_+0')
    ordinary = benchmark['base_state']['ordinary']
    y1, y2, mf = (source_complex(ordinary[x]) for x in ('y1', 'y2', 'MF'))
    require_a0(y1.shape == y2.shape == mf.shape == (3, 3), 'Unexpected source flavour shape')
    require_a0(np.linalg.norm(mf-np.diag(np.diag(mf))) < 1e-10 and
            np.max(np.abs(np.diag(mf).imag)) < 1e-12 and
            np.min(np.diag(mf).real) > 0,
            'Only the source positive diagonal flavour MF case is measured')
    mfs = mf.diagonal().real
    v = float(benchmark['numerical']['vev_gev'])
    mu = float(benchmark['base_state']['mu_gev'])
    require_a0(v > 0 and mu > 0, 'Invalid source benchmark vev/scale')
    lam = source_complex(ordinary['lambdaT3']).item()
    require_a0(portal in ('zero', 'benchmark-identity'), 'Unknown portal assignment')
    if portal == 'zero':
        h1 = h21 = h22 = 0.0
    else:
        # This is an EXPLICIT IDENTIFICATION of coupling values, not a
        # certified RGBeta -> Matchete mapping. Matchete has two S2 couplings.
        h1 = float(ordinary['lambdaH1'])
        h21 = 0.0
        h22 = float(ordinary['lambdaH2'])
    m1sq = float(ordinary['mS1Sq'])
    m2sq = float(ordinary['mS2Sq'])
    p21 = cg['T3HiggsPortal2CGInv1'][1, 1]
    p22 = cg['T3HiggsPortal2CGInv2'][1, 1]
    p21 = (p21+p21.conj().T)/2
    p22 = (p22+p22.conj().T)/2
    A = np.zeros((4, 4), dtype=complex)
    A[0, 0] = m1sq - v*v/2*h1*cg['T3HiggsPortal1CGInv1'][1, 1]
    A[1:, 1:] = m2sq*np.eye(3) - v*v/2*(h21*p21 + h22*p22)
    A[1:, 0] = -lam*v*v/2*cg['T3MixCG'][1, 1, :]
    A[0, 1:] = A[1:, 0].conj()
    require_a0(np.linalg.norm(A-A.conj().T) < 1e-10, 'Scalar mass Hessian not Hermitian')
    ms2, U = np.linalg.eigh(A)
    require_a0(np.min(ms2) > 0 and np.isfinite(ms2).all(), 'Unphysical scalar squared mass')
    mu2 = mu*mu
    mnu = np.zeros((3, 3), dtype=complex)
    pole = np.zeros_like(mnu)
    # Exact Dirac chirality-flip propagator <xi chi> ~ MF.
    # L_Y = -nu [Y2 xi S2 + Z1 chi S1*] + H.c. in the declared
    # two-component convention, from the ORIGINAL four-component y1,y2 H.c.
    # Diagonal complex scalar S = U Phi, Phi = (R+i I)/sqrt(2).
    # Summing R and I cancels YY,ZZ and gives YZ+ZY once (no 1/2).
    for r, M in enumerate(mfs):
        Y2 = np.zeros((3, 4), dtype=complex)
        Z1 = np.zeros((3, 4), dtype=complex)
        Y2[:, 1:] = -np.conj(y2[:, r, None]*cg['T3Y2CG'][0, 1, :][None, :])
        Z1[:, 0] = -np.conj(y1[:, r]*cg['T3Y1CG'][0, 1])
        gY = Y2 @ U
        gZ = Z1 @ U.conj()
        for k, mass2 in enumerate(ms2):
            pair = (np.outer(gY[:, k], gZ[:, k])+
                    np.outer(gZ[:, k], gY[:, k]))
            pole += M/(16*math.pi**2)*pair
            mnu += M/(16*math.pi**2)*loop_b0(M*M, float(mass2), mu2)*pair
    # This cancellation is physical: no local tree neutrino mass counterterm.
    pole_residual = float(np.linalg.norm(pole))
    require_a0(pole_residual < 1e-15, f'UV divergence did not cancel: {pole_residual}')
    require_a0(np.linalg.norm(mnu-mnu.T) < 1e-15, 'Neutrino mass matrix not symmetric')
    mass_ev = 1e9*mnu
    singular = np.linalg.svd(mass_ev, compute_uv=False)
    return {
        'model': 'A_+0',
        'status': 'independent_A0_loop_evaluated_from_live_native_scalar_action_not_certified',
        'portal_assignment': portal,
        'portal_coupling_values': {'lambdaH1Inv1': h1, 'lambdaH2Inv1': h21,
                                   'lambdaH2Inv2': h22},
        'benchmark_portal_equivalence_physically_certified': False,
        'normalisation': 'Dirac mass chirality flip once, complex scalar real-mode sum, 1/(16*pi^2)',
        'scalar_native_cartesian_mass_squared_gev2': encode(A),
        'scalar_eigenmass_squared_gev2': ms2.tolist(),
        'scalar_eigenmass_gev': np.sqrt(ms2).tolist(),
        'neutrino_majorana_mass_matrix_ev': encode(mass_ev),
        'neutrino_takagi_singular_values_ev_descending': singular.tolist(),
        'uv_pole_absolute_frobenius_gev': pole_residual,
        'physical_source_certified': False,
        'no_eft_or_running': True,
    }


def scalar_quadratic_main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--repo-root', type=Path, default=ROOT)
    ap.add_argument('--native-json', type=Path, required=True)
    ap.add_argument('--output-dir', type=Path, required=True)
    ap.add_argument('--portal-assignment', choices=('zero', 'benchmark-identity'), default='zero')
    ap.add_argument('--compare-frozen', action='store_true')
    args = ap.parse_args()
    root = args.repo_root.resolve()
    def path(p: Path) -> Path:
        return p if p.is_absolute() else root / p
    out = path(args.output_dir)
    if out.exists():
        print(f'BLOCKED: refusing to overwrite existing evidence directory {out}', file=sys.stderr)
        return 2
    try:
        require_a0(not(args.compare_frozen and args.portal_assignment != 'benchmark-identity'),
                '--compare-frozen needs --portal-assignment benchmark-identity')
        npath = path(args.native_json)
        bpath = root / BENCHMARK
        native = read_a0_json(npath)
        record = calculate(native, read_a0_json(bpath), args.portal_assignment)
        record['evidence_sources_sha256'] = {
            str(npath): sha(npath), str(BENCHMARK): sha(bpath)}
        if args.compare_frozen:
            old = read_a0_json(root / FROZEN)
            old_matrix = source_complex(old['total']['complex_symmetric_matrix_gev'])*1e9
            new_matrix = source_complex(record['neutrino_majorana_mass_matrix_ev'])
            relative = float(np.linalg.norm(new_matrix-old_matrix)/np.linalg.norm(old_matrix))
            record['conditional_frozen_comparison'] = {
                'relative_frobenius_residual': relative,
                'not_a_source_certification': True,
                'frozen_path': str(FROZEN)}
        out.mkdir(parents=True, exist_ok=False)
        target = out / 'A_+0_native_quadratic_independent_loop.json'
        target.write_text(json.dumps(record, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    except (ValueError, KeyError, TypeError, OSError, np.linalg.LinAlgError) as exc:
        print(f'BLOCKED: {exc}', file=sys.stderr)
        return 3
    print('A_+0 native Cartesian scalar A (GeV^2):')
    print(source_complex(record['scalar_native_cartesian_mass_squared_gev2']))
    print('Independent A_+0 mass matrix (eV):')
    print(source_complex(record['neutrino_majorana_mass_matrix_ev']))
    print('Takagi singular values (eV), descending:',
          record['neutrino_takagi_singular_values_ev_descending'])
    if args.compare_frozen:
        print('CONDITIONAL frozen relative residual:',
              record['conditional_frozen_comparison']['relative_frobenius_residual'])
    print('Evidence saved:', target)
    print('Physical source-certified: False (benchmark portal identification and installed spinor phase pending)')
    return 0

if __name__=='__main__':
    raise SystemExit(main())
