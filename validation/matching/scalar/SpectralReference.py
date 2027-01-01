"""Independent self-bilinear scalar Hessian, normal propagator and tensor transport reference."""
from __future__ import annotations

import math

import re
from Numerical.matching.mass_basis.ScalarMassBasis import parse_matchete_constant


import argparse
import csv
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from typing import Any
import numpy as np

from Numerical.matching.mass_basis.ScalarMassBasis import SelfBilinearMassBasis, native_tensors_for_model, evaluate_tensor
from validation.matching import ReferenceContracts as neutrino
from validation.rge.background import ContinuousScalarReference as continuous

ROOT=continuous.ROOT
SELF=('A_+0','A_-2','D_+0','D_-2','E_+0','E_-2')
FORMAT='t3-self-bilinear-normal-propagator-one-loop-v1'
STATUS='CandidateSelfBilinearNormalPropagatorResummedC5AnomalousNotMatched'
MAT_TENSORS=ROOT/'output/general_t3_stage22/matchete_tensors.json'


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError('T3 self-bilinear matching: '+message)


def split_species(model: str) -> str:
    require(model in SELF,'unsupported self-bilinear T3 model')
    return 'S1' if model.endswith('+0') else 'S2'


def candidate_basis(model: str, endpoint: dict) -> SelfBilinearMassBasis:
    """Construct the actual 1/3-dimensional neutral real mass basis."""
    species=split_species(model)
    rep=endpoint['eft1_scalar_endpoint_state']['representation']
    scalar=endpoint['eft1_scalar_endpoint_state']
    dim=rep['d_s1' if species=='S1' else 'd_s2']
    mass=scalar['mS1Sq' if species=='S1' else 'mS2Sq']
    mu=neutrino.complex_pair(endpoint['quadratic_mu2_at_scalar_endpoint_gev2'],'mu2')
    basis=SelfBilinearMassBasis.build(species,dim,mass,mu)
    require(not basis.tachyonic,'nonpositive split scalar mass squared')
    require(endpoint['quadratic_kind']==('self_s1' if species=='S1' else 'self_s2'),
            'quadratic registry does not match the selected self-scalar')
    recorded=np.asarray(endpoint['scalar_endpoint_spectrum']['mass_squared_eigenvalues_gev2'],dtype=float)
    require(np.isfinite(recorded).all(),'nonfinite saved mass spectrum')
    # Both real eigenmultiplets and the unsplit second scalar must appear,
    # with multiplicities matching the full Hessian (2 real per complex component).
    other_dim=rep['d_s2' if species=='S1' else 'd_s1']
    other_sq=float(scalar['mS2Sq' if species=='S1' else 'mS1Sq'])
    expected=np.sort(np.r_[np.repeat(basis.eigen_masses_squared[0],dim),
                              np.repeat(basis.eigen_masses_squared[1],dim),
                              np.repeat(other_sq,2*other_dim)])
    require(recorded.shape==expected.shape and np.allclose(recorded,expected,rtol=2e-10,atol=2e-6),
            'saved 16-model Hessian disagrees with proposed real scalar mass basis')
    return basis


def normal_propagator_c5(kernel: Any, uv: Any, eft: Any,
                         basis: SelfBilinearMassBasis) -> tuple[np.ndarray,np.ndarray,list[np.ndarray]]:
    """Exact normal-propagator channel of the existing one-scalar-line kernel.

    C5_normal = [C5(m_+²) + C5(m_-²)]/2, where the original kernel
    contains one normal propagator for the chosen scalar representation.
    No naive m² -> mean(m²) replacement is performed.
    """
    attr='mS1Sq' if basis.species=='S1' else 'mS2Sq'
    base=neutrino.validated_c5(kernel.evaluate(uv,eft))
    pieces=[]
    for mass_sq in basis.eigen_masses_squared:
        state=replace(eft,**{attr:float(mass_sq)}).validated()
        pieces.append(neutrino.validated_c5(kernel.evaluate(uv,state)))
    resummed=neutrino.validated_c5(0.5*(pieces[0]+pieces[1]))
    return base,resummed,pieces


def _rel(a: np.ndarray,b:np.ndarray) -> float | None:
    den=float(np.linalg.norm(b))
    return float(np.linalg.norm(a-b)/den) if den>0 else None


def _hash(path: Path) -> str:
    require(path.is_file(),'missing required source '+str(path))
    return sha256(path.read_bytes()).hexdigest()


def native_vertex_transport(model: str, basis: SelfBilinearMassBasis) -> dict:
    """Rotate all 5/6 saved extra Matchete quartics as candidate tensors.

    The native-Matchete-to-spherical component identification is still only
    a declared hypothesis. No vertex is inserted into C5 by this operation.
    """
    vertices=native_tensors_for_model(MAT_TENSORS,model,basis)
    records=[]
    rng=np.random.default_rng(9121)
    for item in vertices:
        species=item['species']
        tensor=item['tensor']
        rotated=item['rotated']
        # This confirms field-polynomial transport, not native gauge-CG parity.
        worst=0.0
        for _ in range(3):
            real=rng.normal(size=basis.dim)
            imaginary=rng.normal(size=basis.dim)
            original_self=basis.fields(real,imaginary)
            independent={}
            for species_name,dim in zip(species,tensor.shape):
                core=species_name.removesuffix('dag')
                if core!=basis.species and core not in independent:
                    independent[core]=rng.normal(size=dim)+1j*rng.normal(size=dim)
            old=[]
            for name in species:
                if name.removesuffix('dag')==basis.species:
                    z=original_self
                else:
                    z=independent[name.removesuffix('dag')]
                old.append(z.conjugate() if name.endswith('dag') else z)
            new=dict(independent)
            new[basis.species+'_R']=real
            new[basis.species+'_I']=imaginary
            for core,z in independent.items():
                new[core+'dag']=z.conjugate()
            before=evaluate_tensor(tensor,old)
            after=sum(evaluate_tensor(val,[new[name] for name in names])
                      for names,val in rotated.items())
            err=abs(before-after)/max(1.,abs(before),abs(after))
            worst=max(worst,float(err))
        require(worst<3e-12,model+': rotated quartic tensor fails field-polynomial equality')
        records.append({'matchete_symbol':item['symbol'],
           'source_species':list(species),
           'complex_coupling_plus_hermitian_conjugate':'source Matchete potential; conjugate implicit',
           'component_axes_dimensions':list(tensor.shape),
           'rotation_identity_max_relative_residual':worst,
           'rotated_terms':[{'real_multiplet_fields':list(names),
                             'coeff_tensor_real':np.asarray(val).real.tolist(),
                             'coeff_tensor_imag':np.asarray(val).imag.tolist()}
                            for names,val in sorted(rotated.items())]})
    return {'format':'t3-self-bilinear-rotated-native-extra-vertices-v1',
            'model':model,'source_matchete_tensor_sha256':_hash(MAT_TENSORS),
            'native_matchete_tensor_is_spherical_basis_certified':False,
            'component_map_status':'CandidateMatcheteAxisEqualsDeclaredSphericalAxisHypothesis',
            'extra_quartic_vertices_rotated':len(records),
            'all_vertices_included_in_c5':False,
            'vertices':records}

# Anomalous spectral channel and native scalar tensors
# T3 A/D/E self-bilinears: tensor-checked anomalous one-loop spectral term.
# 
# At one quartic insertion, the two-Higgs extra operator is the conjugate of
# an independent Stage22 Hdag Hdag S S vertex. In the native Matchete triplet
# basis the self-scalar invariant metric is delta_ab (not the declared RGBeta
# spherical metric). The rotated anomalous scalar propagator contributes
# 
#   K_A(p) = (mu2/abs(mu2))**eta * [G(p,m_plus)-G(p,m_minus)]/2,
# 
# where eta=-1 for alpha=0 (S1dag S1dag), +1 for alpha=-2 (S2 S2).
# The loop is evaluated by spectral replacement in the *existing* original
# one-loop C5 kernel, after setting its lambdaT3 to one. The source tensors
# must prove proportionality of the new conjugate HH tensor to T3MixCG.
# 
# Only a CANDIDATE matching: the Matchete/RGBeta coupling identification is
# an explicit sign assumption, and complete sequential Wilson matching is not
# claimed. No independent one-loop formula or group factor is invented.

MODELS=('A_+0','A_-2','D_+0','D_-2','E_+0','E_-2')
EXTRA={0:'lambdaT3GeneralQ021010I1',-2:'lambdaT3GeneralQ020101I1'}
MATCHE_TE={0:'lambdaT3ExtraQ021010I1',-2:'lambdaT3ExtraQ020101I1'}


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError('T3 self-bilinear anomalous C5: '+message)


def model_alpha(model: str) -> int:
    _require(model in MODELS, 'unsupported model '+str(model))
    return int(model.split('_')[1])


def native_self_metric(dim: int) -> np.ndarray:
    """Matchete real Cartesian singlet/triplet metric; not RGBeta spherical C."""
    _require(dim in (1,3), 'only singlet and triplet real irreps are supported')
    return np.eye(dim,dtype=complex)


def _number_list(raw: str) -> list[int]:
    _require(bool(re.fullmatch(r'\d+(?:\s*,\s*\d+)*',raw.strip())), 'invalid sparse-array index list')
    return [int(x) for x in raw.split(',')]


def parse_matchete_sparse(raw: str) -> np.ndarray:
    """Restricted parser for the exact Stage group-factor SparseArray InputForm.

    The source stores CSR with one-based column-index tuples; the first
    (row) index is encoded by row pointers. A general Mathematica parser is
    deliberately not used here.
    """
    pattern=(r'^SparseArray\[Automatic,\s*\{(?P<dims>[0-9, ]+)\},\s*0,\s*'
             r'\{1,\s*\{\{(?P<ptr>[0-9, ]+)\},\s*\{(?P<cols>(?:\{[0-9, ]+\},?\s*)+)\}\},\s*'
             r'\{(?P<vals>.*?)\}\}\]$')
    match=re.fullmatch(pattern,raw.strip(),flags=re.S)
    _require(match is not None,'T3MixCG is not a supported native sparse tensor')
    dims=_number_list(match.group('dims'))
    ptr=_number_list(match.group('ptr'))
    _require(len(dims) in (2,3,4) and all(0<d<=3 for d in dims), 'invalid CG dimensions')
    _require(len(ptr)==dims[0]+1 and ptr[0]==0 and all(a<=b for a,b in zip(ptr,ptr[1:])),
             'invalid CG CSR row pointers')
    coords=[_number_list(x[1:-1]) for x in re.findall(r'\{[0-9, ]+\}',match.group('cols'))]
    value_strings=[x.strip() for x in match.group('vals').split(',')]
    _require(ptr[-1]==len(coords)==len(value_strings) and
             all(len(c)==len(dims)-1 and all(1<=v<=d for v,d in zip(c,dims[1:])) for c in coords),
             'CG CSR coordinates/values mismatch')
    tensor=np.zeros(dims,dtype=complex)
    for row in range(dims[0]):
        for index in range(ptr[row],ptr[row+1]):
            tup=(row,)+tuple(v-1 for v in coords[index])
            _require(tensor[tup]==0,'duplicate nonzero CG sparse index')
            tensor[tup]=parse_matchete_constant(value_strings[index])
    _require(np.linalg.norm(tensor)>0,'zero T3 mixing tensor')
    return tensor


def topology_tensor(group_record: dict, ds1: int,ds2: int) -> np.ndarray:
    _require(group_record.get('status')=='Success','invalid source SU2 CG registry')
    tensors=[entry for entry in group_record.get('CGRegistry',[])
             if entry.get('Name')=='T3MixCG']
    _require(len(tensors)==1,'missing/ambiguous T3MixCG')
    t=parse_matchete_sparse(tensors[0]['TensorInputForm'])
    expected=tuple(d for d in (2,2,ds1,ds2) if d!=1)
    _require(t.shape==expected,'CG topology has unexpected SU2 representation dimensions')
    return t.reshape((2,2,ds1,ds2))


def extra_hh_tensor(stage22: dict,model: str,ds1: int,ds2: int) -> tuple[np.ndarray,str]:
    _require(stage22.get('format')=='stage22-exact-tensors-v1' and
             stage22.get('source')=='MatcheteInvariantTensors' and
             stage22.get('quartic_slot_count')==50 and stage22.get('model_count')==16,
             'unexpected Stage22 Matchete tensor catalogue')
    row=stage22.get('models',{}).get(model,{})
    alpha=model_alpha(model)
    symbol=MATCHE_TE[alpha]
    match=[x for x in row.get('tensors',[]) if x.get('symbol')==symbol]
    _require(len(match)==1,'missing/ambiguous independent HH extra quartic: '+symbol)
    obj=match[0]
    species=(['Hdag','Hdag','S1','S2'] if alpha==0
             else ['Hdag','Hdag','S1dag','S2dag'])
    _require(obj.get('species')==species and
             obj.get('dimensions')==[2,2,ds1,ds2] and
             obj.get('potential_prefactor')=='1',
             'wrong fields, tensor axes or quartic prefactor')
    components=obj.get('components')
    _require(isinstance(components,list) and len(components)==4*ds1*ds2,
             'unexpected native HH component count')
    t=np.array([parse_matchete_constant(x) for x in components],dtype=complex)
    return t.reshape((2,2,ds1,ds2)),symbol


def verify_native_self_metric(stage22:dict,model:str,dim:int) -> float:
    """Use the independent 4-self-field Matchete tensor to determine delta.

    Its source-contracted invariant is sym(delta_ab delta_cd), not the
    spherical C_ab; this is an explicit basis check, not a RGBeta map.
    """
    alpha=model_alpha(model)
    symbol=('lambdaT3ExtraQ000400I1' if alpha==0
            else 'lambdaT3ExtraQ000004I1')
    obj=[x for x in stage22['models'][model]['tensors'] if x['symbol']==symbol]
    _require(len(obj)==1 and obj[0].get('dimensions')==[dim]*4,
             'missing native self-quartic metric witness')
    vals=np.asarray([parse_matchete_constant(x) for x in obj[0]['components']],dtype=complex)
    source=vals.reshape((dim,dim,dim,dim))
    eye=native_self_metric(dim)
    expected=(np.einsum('ab,cd->abcd',eye,eye)+
              np.einsum('ac,bd->abcd',eye,eye)+
              np.einsum('ad,bc->abcd',eye,eye))/3
    err=float(np.linalg.norm(source-expected)/np.linalg.norm(expected))
    _require(err<2e-12,'Matchete self-tensor does not certify native delta metric')
    return err


def tensor_ratio(stage22:dict,group_record:dict,model:str,ds1:int,ds2:int)->dict:
    """Require the anomalous HH tensor and old topology be proportional.

    Conjugation changes Hdag Hdag to H H and one scalar orientation;
    anomalous propagator supplies native delta_ab. No fitted factor.
    """
    alpha=model_alpha(model)
    _require((ds1,ds2) in ((1,3),(3,1),(3,3)),'unexpected A/D/E dimensions')
    dim=ds1 if alpha==0 else ds2
    metric_res=verify_native_self_metric(stage22,model,dim)
    old=topology_tensor(group_record,ds1,ds2)
    candidate,symbol=extra_hh_tensor(stage22,model,ds1,ds2)
    candidate=candidate.conj()
    # The self scalar index is 2 for alpha=0, 3 for alpha=-2.
    axis=2 if alpha==0 else 3
    candidate=np.moveaxis(np.tensordot(candidate,native_self_metric(dim),
                                      axes=([axis],[0])),-1,axis)
    den=np.vdot(old,old)
    _require(den.real>0,'zero topology normalization')
    ratio=complex(np.vdot(old,candidate)/den)
    res=float(np.linalg.norm(candidate-ratio*old)/np.linalg.norm(candidate))
    _require(res<2e-12,'extra HH tensor not proportional to original topology')
    _require(abs(ratio.imag)<1e-12 and abs(ratio.real-1)<1e-12,
             'unexpected HH anomalous/topology CG ratio')
    return {'ratio':ratio,'relative_tensor_residual':res,
            'native_self_metric_residual':metric_res,
            'matchete_extra_symbol':symbol,'rgbeta_extra_symbol':EXTRA[alpha],
            'metric_basis':'native Matchete Cartesian delta; RGBeta spherical map not certified'}


def anomalous_phase(mu_sq:complex,alpha:int)->complex:
    """The <Sdag Sdag> (alpha=0) or <S S> (alpha=-2) phase."""
    _require(alpha in (0,-2),'invalid holomorphic mass model alpha')
    z=complex(mu_sq)
    _require(np.isfinite([z.real,z.imag]).all(),'nonfinite holomorphic mass')
    if z==0:return 0j
    p=z/abs(z)
    return p.conjugate() if alpha==0 else p


def anomalous_from_unit_kernels(unit_plus:np.ndarray,unit_minus:np.ndarray,
                                 *, mu_sq:complex,alpha:int,
                                 matchete_extra:complex,tensor_factor:complex=1+0j)->np.ndarray:
    """One-anomalous-scalar-line spectral reweighting of the source C5 kernel."""
    a,b=(np.asarray(x,dtype=complex) for x in (unit_plus,unit_minus))
    _require(a.shape==b.shape==(3,3),'expected two 3x3 unit-topology kernels')
    _require(np.isfinite(a).all() and np.isfinite(b).all(),'nonfinite kernels')
    _require(np.allclose(a,a.T,rtol=1e-10,atol=1e-18) and
             np.allclose(b,b.T,rtol=1e-10,atol=1e-18),'non-symmetric kernels')
    phase=anomalous_phase(mu_sq,alpha)
    lam=complex(matchete_extra)
    fac=complex(tensor_factor)
    _require(np.isfinite([lam.real,lam.imag,fac.real,fac.imag]).all(),
             'nonfinite quartic or group factor')
    result=(lam.conjugate()*phase*fac/2)*(a-b)
    _require(np.isfinite(result).all() and np.allclose(result,result.T,atol=1e-18),
             'nonfinite or asymmetric anomalous result')
    return result


def unit_topology_kernels(kernel:Any,uv:Any,eft:Any,basis:Any,normal_saved:np.ndarray):
    """Evaluate source λT3-linear kernel at one, not divide by tiny λT3.

    Enforce exact linearity with the saved original topology C5 result.
    """
    _require(basis.species in ('S1','S2'),'bad self species')
    attr='mS1Sq' if basis.species=='S1' else 'mS2Sq'
    lam=complex(eft.lambdaT3)
    expected=np.asarray(normal_saved,dtype=complex)
    _require(expected.shape==(3,3),'missing saved normal C5')
    unit=[]
    for msq in basis.eigen_masses_squared:
        new=replace(eft,**{attr:float(msq),'lambdaT3':1+0j}).validated()
        val=np.asarray(kernel.evaluate(uv,new),dtype=complex)
        _require(val.shape==(3,3) and np.isfinite(val).all(),
                 'invalid source C5 at unit topology coupling')
        unit.append(val)
    reconstructed=lam*0.5*(unit[0]+unit[1])
    relative=float(np.linalg.norm(reconstructed-expected)/max(np.linalg.norm(expected),1e-35))
    _require(relative<3e-8,'existing kernel is not linear in λT3 at mass-split endpoint')
    return unit[0],unit[1],relative

# Mass-dependent normal and anomalous spectral C5
# Mass-sensitive *one-scale* T3 A/D/E self-bilinear C5 spectral continuation.
# 
# Use only a mass-dependent source kernel. A hierarchical Wilson coefficient with
# no MS1/MS2 dependence CANNOT be split by numerical mass substitution.
# 
# This is a conditional one-scale calculation, not sequential EFT matching.

def _spectral_require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError('T3 mass-dependent self-bilinear C5: ' + message)


def source_path(root: Path, model: str) -> Path:
    _spectral_require(model in MODELS, 'unsupported model')
    group, alpha = model.split('_')
    tag = ('m' if alpha.startswith('-') else 'p') + alpha[1:]
    return Path(root) / f'output/hypercharge/T3_{group}_alpha_{tag}/data/c5_coefficient.txt'


def verify_legacy_source(path: Path) -> dict:
    """Check exact structural mass dependence before parsing with project code."""
    path = Path(path)
    _spectral_require(path.is_file(), 'missing mass-dependent Matchete source: ' + str(path))
    raw = path.read_text(encoding='utf-8-sig')
    _spectral_require(bool(raw.strip()) and len(raw) > 120, 'empty/unexpected one-scale C5 source')
    required = ('Coupling[MF,', 'Coupling[MS1,', 'Coupling[MS2,',
                'Coupling[lambdaT3,', 'Coupling[y1,', 'Coupling[y2,')
    _spectral_require(all(s in raw for s in required),
            'source does not contain both scalar masses and the T3 topology')
    _spectral_require(not any(s in raw for s in ('$Failed', 'Missing[', 'BetaTerm[')),
            'source contains unevaluated/failure expression')
    return {'status':'ExplicitMassDependentLegacyOneScaleSource',
            'scalar_mass_symbols':['MS1','MS2'], 'source_length':len(raw)}


def checked_c5(value: np.ndarray, label: str) -> np.ndarray:
    arr = np.asarray(value, dtype=complex)
    _spectral_require(arr.shape == (3, 3) and np.isfinite(arr.real).all()
            and np.isfinite(arr.imag).all(), label + ': nonfinite 3x3 C5')
    _spectral_require(np.allclose(arr, arr.T, rtol=1e-10, atol=1e-25),
            label + ': nonsymmetric C5')
    return 0.5 * (arr + arr.T)


def split_unit_kernels(kernel, uv, eft, basis) -> tuple[np.ndarray, np.ndarray, float]:
    """Vary the actual self-scalar mass in an independently mass-sensitive C5.

    λT3 is set to 1 for unit kernels, to avoid dividing by small fitted λT3.
    The result must change with m_±² if the split is nonzero.
    """
    _spectral_require(basis.species in ('S1', 'S2'), 'unsupported self-scalar species')
    sq = tuple(float(x) for x in basis.eigen_masses_squared)
    _spectral_require(len(sq) == 2 and all(math.isfinite(x) and x > 0 for x in sq),
            'invalid split masses')
    key = 'mS1Sq' if basis.species == 'S1' else 'mS2Sq'
    unit = []
    for mass_sq in sq:
        candidate = replace(eft, **{key: mass_sq, 'lambdaT3': 1+0j}).validated()
        unit.append(checked_c5(kernel.evaluate(uv, candidate), 'unit one-scale C5'))
    plus, minus = unit
    scale = max(float(np.linalg.norm(plus)), float(np.linalg.norm(minus)), 1e-300)
    sensitivity = float(np.linalg.norm(plus - minus) / scale)
    _spectral_require(math.isfinite(sensitivity), 'nonfinite scalar-mass response')
    if not math.isclose(sq[0], sq[1], rel_tol=0, abs_tol=0):
        _spectral_require(sensitivity > 1e-12,
                'one-scale kernel is insensitive to the split scalar mass; '
                'refuse spurious zero anomalous matching')
    # Verify λT3-linear topology against direct nonunit numerical evaluation.
    lam = complex(eft.lambdaT3)
    check = checked_c5(kernel.evaluate(uv, eft), 'unsplit one-scale C5')
    center = replace(eft, lambdaT3=1+0j).validated()
    base = checked_c5(kernel.evaluate(uv, center), 'unsplit unit C5')
    parity = float(np.linalg.norm(check-lam*base) /
                   max(float(np.linalg.norm(check)), float(np.linalg.norm(lam*base)), 1e-300))
    _spectral_require(parity < 3e-8, 'legacy source is not linear in lambdaT3')
    return plus, minus, sensitivity


def spectral_c5(plus: np.ndarray, minus: np.ndarray, *,
                lam_t3: complex, mu_sq: complex, alpha: int,
                extra_matchete: complex, tensor_factor: complex) -> dict:
    plus = checked_c5(plus, 'plus kernel')
    minus = checked_c5(minus, 'minus kernel')
    lam = complex(lam_t3)
    _spectral_require(np.isfinite([lam.real, lam.imag]).all(), 'invalid topology coupling')
    normal = checked_c5(0.5 * lam * (plus+minus), 'normal channel')
    anomalous = checked_c5(anomalous_from_unit_kernels(
        plus, minus, mu_sq=mu_sq, alpha=alpha,
        matchete_extra=extra_matchete, tensor_factor=tensor_factor), 'anomalous channel')
    combined = checked_c5(normal+anomalous, 'combined channel')
    denominator = float(np.linalg.norm(normal))
    return {'normal': normal, 'anomalous': anomalous, 'combined': combined,
            'anomalous_over_normal': (float(np.linalg.norm(anomalous)/denominator)
                                      if denominator > 0 else None)}
