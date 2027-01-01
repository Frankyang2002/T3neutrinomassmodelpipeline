"""Read-only-source-derived T3 model registry and scalar mass-basis constructors.

Conventions: real fields of each complex multiplet are interleaved
(Re S[0], Im S[0], ...), where S=(R+i I)/sqrt(2). All mass matrices
are real symmetric Hessians of V2 and have units GeV^2.  Source-native
self-bilinear and mixed-doublet field maps are EXPLICIT, not assumed to be
identical to the A/B tensor coordinate labels.

Reference source inspected: T3ModelCatalog.wl, special_mass_v6.py,
GeneralT3MixedScalarMassBasis.py (public main a944e003...).
"""
from __future__ import annotations
from dataclasses import dataclass
import re
import numpy as np

from common.T3Model import DIMS, ALPHAS, ALL_MODELS, MIXED, SELF_S1, SELF_S2
EPS = np.array([[0., 1.],[-1.,0.]], dtype=complex)


def normalize_model(value: str) -> str:
    value = str(value).strip().replace('T3-', '')
    match = re.fullmatch(r'([A-E])_([mp]\d+|[+-]?\d+)', value)
    if not match:
        raise ValueError(f"Unsupported model label: {value}")
    part = match.group(2)
    alpha = (-int(part[1:]) if part.startswith('m') else
             int(part[1:]) if part.startswith('p') else int(part))
    model = f'{match.group(1)}_{alpha:+d}' if alpha >= 0 else f'{match.group(1)}_{alpha}'
    if model not in ALL_MODELS:
        raise ValueError(f'Not one of the production T3 models: {model}')
    return model


def dimensions(model: str) -> tuple[int,int,int]:
    return DIMS[normalize_model(model)[0]]


def n_real(model: str) -> int:
    d1,d2,_ = dimensions(model)
    return 2*(d1+d2)


def special_kind(model: str) -> str:
    model=normalize_model(model)
    if model in MIXED: return 'mixed_doublets'
    if model in SELF_S1: return 'self_s1'
    if model in SELF_S2: return 'self_s2'
    return 'ordinary'


def scalar_labels(model: str, basis: str='canonical_interleaved') -> list[str]:
    model=normalize_model(model)
    d1,d2,_=dimensions(model)
    if basis == 'canonical_interleaved':
        return [f'{name}[{i}].{part}' for name,d in [('S1',d1),('S2',d2)]
                for i in range(1,d+1) for part in ('R','I')]
    if basis != 'native_named':
        raise ValueError('basis must be canonical_interleaved or native_named')
    if model in MIXED:
        return [f'{s}[{i}].{p}' for s in ('X','Y') for i in (1,2) for p in ('R','I')]
    if model in SELF_S1:
        return ([f'S1Minus[{i}]' for i in range(1,d1+1)] +
                [f'S1Plus[{i}]' for i in range(1,d1+1)] +
                [f'S2[{i}].{p}' for i in range(1,d2+1) for p in ('R','I')])
    if model in SELF_S2:
        return ([f'S1[{i}].{p}' for i in range(1,d1+1) for p in ('R','I')] +
                [f'S2Minus[{i}]' for i in range(1,d2+1)] +
                [f'S2Plus[{i}]' for i in range(1,d2+1)])
    return scalar_labels(model,'canonical_interleaved')


def _finite(value: object, name: str) -> float:
    a=float(value)
    if not np.isfinite(a): raise ValueError(f'Nonfinite {name}')
    return a


def _interleave_from_named(dim: int) -> np.ndarray:
    """S[k]=(Minus[k]+i Plus[k])/sqrt2, no spherical W."""
    r=np.zeros((2*dim,2*dim))
    for j in range(dim):
        r[2*j,j]=1.
        r[2*j+1,dim+j]=1.
    return r


def _real_pack(z: np.ndarray) -> np.ndarray:
    x=np.asarray(z,complex)
    return np.stack((x.real,x.imag),axis=-1).reshape(-1)*np.sqrt(2.)


def _real_unpack(r: np.ndarray) -> np.ndarray:
    return (r[::2]+1j*r[1::2])/np.sqrt(2.)


def _mixed_rotation(unitary: np.ndarray) -> np.ndarray:
    """(S1,S2) canonical real = R @ (X,Y) canonical real."""
    out=np.zeros((8,8))
    for j in range(8):
        e=np.zeros(8);e[j]=1.
        x,y=_real_unpack(e[:4]),_real_unpack(e[4:])
        s1=unitary[0,0]*x+unitary[0,1]*y
        t2=unitary[1,0]*x+unitary[1,1]*y
        s2=-EPS @ t2.conjugate()
        out[:,j]=np.r_[_real_pack(s1),_real_pack(s2)]
    return out


@dataclass(frozen=True)
class ScalarMassAdapter:
    model: str
    kind: str
    mass2_canonical_gev2: np.ndarray
    R_canonical_from_native: np.ndarray
    mass2_native_gev2: np.ndarray
    native_labels: tuple[str,...]
    extra: dict

    def physical_eigenbasis(self) -> tuple[np.ndarray, np.ndarray]:
        """Positive real masses² and rotation from physical eigenstates to canonical fields."""
        from Numerical.matching.ScalarMatching import mass_eigenbasis
        return mass_eigenbasis(self.mass2_canonical_gev2)


def quadratic_tensors(model: str, m_s1_sq: float, m_s2_sq: float,
                      mu_sq: complex | None = None, *,
                      convention: str) -> tuple[np.ndarray, np.ndarray]:
    """Common V2 = S† A S + (S^T B S + h.c.)/2 for all 16 points.

    Explicitly distinguish the existing Cartesian native L_int convention
    from the spherical potential prototype: self-bilinears have opposite
    signs and different real-irrep metrics. The mixed doublet convention
    is identical in both. No RGBeta/Matchete coupling map is inferred.
    """
    model = normalize_model(model)
    d1, d2, _ = dimensions(model)
    m1, m2 = _finite(m_s1_sq, 'mS1Sq'), _finite(m_s2_sq, 'mS2Sq')
    if convention not in ('native_cartesian', 'spherical_potential'):
        raise ValueError('Explicit quadratic convention required')
    kind = special_kind(model)
    if kind != 'ordinary' and mu_sq is None:
        raise ValueError(f'{model}: complex quadratic parameter mu_sq must be explicitly supplied')
    mu = 0j if mu_sq is None else complex(mu_sq)
    if not np.isfinite([mu.real, mu.imag]).all():
        raise ValueError('Nonfinite complex mu_sq')
    if kind == 'ordinary' and mu != 0:
        raise ValueError(f'{model}: nonzero mu2 has no allowed operator')
    A = np.diag([m1]*d1 + [m2]*d2).astype(complex)
    B = np.zeros_like(A)
    if kind == 'mixed_doublets':
        B[:d1,d1:] = mu.conjugate()*EPS
        B[d1:,:d1] = B[:d1,d1:].T
    elif kind != 'ordinary':
        dim = d1 if kind == 'self_s1' else d2
        block = slice(0,d1) if kind == 'self_s1' else slice(d1,d1+d2)
        metric = -np.eye(dim) if convention == 'native_cartesian' else invariant_metric(dim)
        B[block,block] = 2*mu.conjugate()*metric
    return A, B


def interleaved_real_hessian(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Real Hessian in (Re S1, Im S1, Re S2, Im S2, ...) component order."""
    H = real_quadratic_hessian(A, B)
    n = H.shape[0]//2
    order = np.column_stack((np.arange(n), np.arange(n)+n)).ravel()
    return H[np.ix_(order,order)]


def from_parameters(model: str, m_s1_sq: float, m_s2_sq: float,
                    mu_sq: complex | None=None) -> ScalarMassAdapter:
    """Generate all 16 mass structures; explicit mu is REQUIRED for special cases.

    This is an unbroken-gauge quadratic-parameter construction, not an
    EWSB-resummed physical-mass construction. It does not generate quartics.
    """
    model=normalize_model(model)
    d1,d2,_=dimensions(model)
    m1,m2=_finite(m_s1_sq,'mS1Sq'),_finite(m_s2_sq,'mS2Sq')
    kind=special_kind(model)
    n=2*(d1+d2)
    R=np.eye(n)
    A, B = quadratic_tensors(model, m1, m2, mu_sq, convention='native_cartesian')
    mass = interleaved_real_hessian(A, B)
    extra={'source':'T3 native ordinary interleaved real-component mass convention',
           'native_phase_alignment_certified':False}
    if kind != 'ordinary':
        if mu_sq is None:
            raise ValueError(f'{model}: complex quadratic parameter mu_sq must be explicitly supplied')
        mu=complex(mu_sq)
        if not np.isfinite([mu.real,mu.imag]).all():
            raise ValueError('Nonfinite complex mu_sq')
        extra.update(mu_sq_real=mu.real,mu_sq_imag=mu.imag)
        if kind == 'mixed_doublets':
            # (S1, epsilon S2*) = U (X,Y), with mu in A[0,1].
            mixed = MixedDoubletMassBasis.build(model, m1, m2, mu)
            ev, U = mixed.eigenvalues_sq, mixed.U
            R = _mixed_rotation(U)
            # Independent complex-doublet diagonalisation must agree with
            # the full holomorphic real-component Hessian, not just spectrum.
            reconstructed = R @ np.diag(np.repeat(ev,4)) @ R.T
            if not np.allclose(mass, reconstructed, rtol=1e-11,
                               atol=2e-12*max(1., np.linalg.norm(mass))):
                raise RuntimeError('Mixed complex and full real Hessians disagree')
            extra.update(complex_flavour_rotation_real=U.real.tolist(),
                         complex_flavour_rotation_imag=U.imag.tolist(),
                         eigen_doublet_masses2_gev2=ev.tolist(),
                         field_map='(S1, epsilon conjugate(S2)) = U (X,Y); epsilon_12=+1')
        else:
            dim=d1 if kind=='self_s1' else d2
            offset=0 if kind=='self_s1' else 2*d1
            m=m1 if kind=='self_s1' else m2
            # Named minus/plus coordinates are not mass eigenstates
            # for a general complex mu; keep the legacy coordinate map.
            R[offset:offset+2*dim,offset:offset+2*dim]=_interleave_from_named(dim)
            extra.update(split_masses2_gev2=[m-2*abs(mu),m+2*abs(mu)],
                         phase_handling='Complex mu retained as R/I offdiagonal; not set real',
                         field_map='S[k]=(Minus[k]+i Plus[k])/sqrt2, unchanged Cartesian SU2 index')
    if not np.allclose(R.T@R,np.eye(n),atol=2e-12):
        raise RuntimeError('Nonorthogonal scalar native map')
    mass=.5*(mass+mass.T)
    eig=np.linalg.eigvalsh(mass)
    if eig[0]<=0:raise ValueError(f'{model}: non-positive mass-squared eigenstate {eig[0]:g} GeV^2')
    native=R.T@mass@R
    if not np.allclose(np.linalg.eigvalsh(native),eig,rtol=1e-11,atol=1e-7):
        raise RuntimeError('Scalar field map does not preserve mass eigenvalues')
    return ScalarMassAdapter(model,kind,mass,R,native,
                             tuple(scalar_labels(model,'native_named')),extra)


# General real-Hessian and operator-rotation APIs.
import argparse
import json
from pathlib import Path
from typing import Any, Mapping, Sequence
from dataclasses import dataclass
from itertools import product
import numpy as np


def _read_complex(value: Any) -> complex:
    if isinstance(value, dict):
        if set(value) != {'real','imag'}:
            raise ValueError('Complex objects must have only real, imag')
        return complex(float(value['real']),float(value['imag']))
    return complex(value)


def _matrix(raw: Any, name: str) -> np.ndarray:
    if not isinstance(raw,list) or not raw or any(not isinstance(row,list) for row in raw):
        raise ValueError(name+' must be a square nested list')
    n=len(raw)
    if any(len(row)!=n for row in raw):
        raise ValueError(name+' must be square')
    result=np.array([[_read_complex(v) for v in row] for row in raw],dtype=complex)
    if not np.all(np.isfinite(result.real)) or not np.all(np.isfinite(result.imag)):
        raise ValueError(name+' contains nonfinite entries')
    return result


def real_quadratic_hessian(A: np.ndarray,B: np.ndarray) -> np.ndarray:
    """Return real Hessian in ordering (Re phi_1..n, Im phi_1..n)."""
    A=np.asarray(A,complex)
    B=np.asarray(B,complex)
    if A.ndim!=2 or A.shape[0]!=A.shape[1] or B.shape!=A.shape:
        raise ValueError('A and B must be square with equal dimensions')
    if not np.allclose(A,A.conj().T,rtol=1e-11,atol=1e-11):
        raise ValueError('A must be Hermitian')
    if not np.allclose(B,B.T,rtol=1e-11,atol=1e-11):
        raise ValueError('B must be symmetric')
    # xTx(A_R+B_R)x/2 + yTy(A_R-B_R)y/2
    #  - xT(A_I+B_I)y, where A_I is antisymmetric.
    top=np.column_stack((A.real+B.real, -A.imag-B.imag))
    bottom=np.column_stack((A.imag-B.imag, A.real-B.real))
    H=np.concatenate((top,bottom),axis=0)
    return (H+H.T)/2


def mass_basis(A: np.ndarray,B: np.ndarray, *,tachyon_tolerance:float=1e-10) -> dict[str,Any]:
    H=real_quadratic_hessian(A,B)
    eigenvalues,O=np.linalg.eigh(H)
    scale=max(np.linalg.norm(H,ord=2),1.)
    if np.min(eigenvalues)<-tachyon_tolerance*scale:
        raise ValueError('Tachyonic quadratic eigenvalue: '+str(np.min(eigenvalues)))
    if np.any(eigenvalues < 0):
        eigenvalues=np.maximum(eigenvalues,0.)
    n=A.shape[0]
    U=(O[:n,:]+1j*O[n:,:])/np.sqrt(2.)
    check=np.linalg.norm(O.T@H@O-np.diag(eigenvalues))/max(np.linalg.norm(H),1.)
    return {'mass_squared_gev2':eigenvalues.tolist(),
            'masses_gev':np.sqrt(eigenvalues).tolist(),
            'real_rotation':O.tolist(),
            'complex_field_from_real_eigenstate':_encode(U),
            'residual':float(check),
            'field_convention':'phi = U @ real_eigenstates; V2 = 0.5 * sum(m2_i * real_i**2)',
            'matching_status':'PhysicalQuadraticBasisOnly_NoMatcheteMatching'}


def _encode(obj):
    if isinstance(obj,np.ndarray): return _encode(obj.tolist())
    if isinstance(obj,list): return [_encode(x) for x in obj]
    if isinstance(obj,complex):return {'real':float(obj.real),'imag':float(obj.imag)}
    return obj


def run(args=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--quadratic-json',type=Path,required=True,
                   help='JSON with Hermitian A and symmetric B, in GeV^2, V=phi^dag A phi + (phi^T B phi+h.c.)/2')
    p.add_argument('--output-json',type=Path,required=True)
    a=p.parse_args(args)
    data=json.loads(a.quadratic_json.read_text(encoding='utf-8-sig'))
    A=_matrix(data['A'],'A'); B=_matrix(data['B'],'B')
    if A.shape!=B.shape: raise ValueError('A and B dimensions differ')
    result=mass_basis(A,B)
    result['input_fields']=data.get('fields',[])
    result['quadratic_input']=str(a.quadratic_json)
    a.output_json.parent.mkdir(parents=True,exist_ok=True)
    a.output_json.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print('Diagonalized',2*len(A),'real scalar modes ->',a.output_json)
    return 0




# T3 model-derived quadratic structures and Hessians.
REP = {'A': (1,3,2), 'B': (2,2,1), 'C': (2,2,3),
       'D': (3,1,2), 'E': (3,3,2)}


def _metric(dim: int) -> np.ndarray:
    """Invariant bilinear in the declared spherical isospin basis."""
    if dim == 1:
        return np.eye(1, dtype=float)
    if dim == 2:
        return np.array([[0., 1.], [-1., 0.]])
    if dim == 3:
        return np.array([[0., 0., 1.], [0., -1., 0.], [1., 0., 0.]])
    raise ValueError('Only SU(2) dimensions 1, 2 and 3 are supported')


def quadratic_structure(manifest: Mapping[str, Any], model: str) -> list[dict]:
    records = manifest.get('models')
    if not isinstance(records, dict) or model not in records:
        raise ValueError(f'Unknown quadratic T3 model: {model}')
    structures = records[model].get('quadratic_structures_not_enabled')
    if not isinstance(structures, list) or len(structures) > 1:
        raise ValueError(f'Unexpected quadratic multiplicity for {model}')
    if records[model].get('quadratic_complex_couplings_not_enabled') != len(structures):
        raise ValueError(f'Quadratic registry mismatch for {model}')
    return structures


def quadratic_kind(manifest: Mapping[str, Any], model: str) -> str:
    structures = quadratic_structure(manifest, model)
    if not structures:
        return 'none'
    counts = structures[0].get('counts')
    if not isinstance(counts, list) or len(counts) != 6 or sum(counts) != 2:
        raise ValueError(f'Malformed quadratic counts: {model}')
    names = [name for name, count in zip(SPECIES, counts) for _ in range(count)]
    kinds = {('S1dag', 'S1dag'): 'self_s1',
             ('S2dag', 'S2dag'): 'self_s2',
             ('S1dag', 'S2dag'): 'mixed'}
    kind = kinds.get(tuple(names))
    if kind is None or structures[0].get('invariants') != 1:
        raise ValueError(f'Unrecognised quadratic invariant: {model}/{names}')
    family, alpha_s = model.split('_')
    if family not in REP:
        raise ValueError(f'Unrecognised T3 representation: {model}')
    d1, d2, _ = REP[family]
    alpha = int(alpha_s)
    if kind == 'self_s1' and not (alpha == 0 and d1 % 2 == 1):
        raise ValueError('S1 holomorphic invariant requires a neutral integer-isospin scalar')
    if kind == 'self_s2' and not (alpha == -2 and d2 % 2 == 1):
        raise ValueError('S2 holomorphic invariant requires a neutral integer-isospin scalar')
    if kind == 'mixed' and not (alpha == -1 and d1 == d2 == 2):
        raise ValueError('Mixed bilinear quantum-number inconsistency')
    return kind


def analytic_mass_squared(manifest: Mapping[str, Any], model: str,
                          m_s1_sq: float, m_s2_sq: float,
                          extra_mu_sq: complex = 0j) -> np.ndarray:
    """Independent analytic spectrum of the gauge-unbroken quadratic potential."""
    family = model.split('_')[0]
    d1, d2, _ = REP[family]
    kind = quadratic_kind(manifest, model)
    m1, m2 = float(m_s1_sq), float(m_s2_sq)
    mu = complex(extra_mu_sq)
    if not all(np.isfinite(x) for x in (m1, m2, mu.real, mu.imag)):
        raise ValueError('Nonfinite quadratic inputs')
    if kind == 'none':
        if mu != 0:
            raise ValueError(f'{model} has no independent extra quadratic')
        values = [m1] * (2*d1) + [m2] * (2*d2)
    elif kind == 'self_s1':
        values = ([m1-2*abs(mu)]*d1 + [m1+2*abs(mu)]*d1
                  + [m2]*(2*d2))
    elif kind == 'self_s2':
        values = ([m1]*(2*d1) + [m2-2*abs(mu)]*d2
                  + [m2+2*abs(mu)]*d2)
    else:
        middle = 0.5*(m1+m2)
        split = np.hypot(0.5*(m1-m2), abs(mu))
        values = ([middle-split]*(2*d1) + [middle+split]*(2*d1))
    return np.sort(np.asarray(values, dtype=float))


def quadratic_mass_hessian(manifest: Mapping[str, Any], model: str,
                           m_s1_sq: float, m_s2_sq: float,
                           extra_mu_sq: complex = 0j) -> dict[str, Any]:
    """Construct 2(d1+d2) Cartesian-real Hessian; test independent spectrum."""
    if model.split('_')[0] not in REP:
        raise ValueError('Unknown ordinary T3 model')
    d1, d2, _ = REP[model.split('_')[0]]
    kind = quadratic_kind(manifest, model)
    m1, m2 = float(m_s1_sq), float(m_s2_sq)
    mu = complex(extra_mu_sq)
    if not all(np.isfinite(x) for x in (m1, m2, mu.real, mu.imag)):
        raise ValueError('Nonfinite quadratic mass input')
    if kind == 'none' and mu != 0:
        raise ValueError(f'{model}: nonzero mu2 has no allowed operator')
    actual_kind = {'ordinary':'none', 'mixed_doublets':'mixed'}.get(
        special_kind(model), special_kind(model))
    if kind != actual_kind:
        raise ValueError(f'{model}: quadratic manifest and representation registry disagree')
    A, B = quadratic_tensors(model, m1, m2, mu, convention='spherical_potential')
    H = real_quadratic_hessian(A, B)
    if not np.allclose(H, H.T, atol=1e-13, rtol=0):
        raise RuntimeError('Cartesian mass Hessian is not symmetric')
    eigen = np.linalg.eigvalsh(H)
    predicted = analytic_mass_squared(manifest, model, m1, m2, mu)
    # Check the entire spectrum, not just the trace or average eigenvalue.
    if not np.allclose(eigen, predicted, rtol=2e-12, atol=2e-9):
        raise RuntimeError(f'{model}: numerical Hessian does not match analytic spectrum')
    return {
        'status': 'SphericalBasisQuadraticPrototype',
        'model': model,
        'quadratic_kind': kind,
        'additional_quadratic_structures': int(kind != 'none'),
        'dimensions': [d1, d2],
        'extra_mass_coefficient_gev2': {'real':mu.real, 'imag':mu.imag},
        'mass_squared_eigenvalues_gev2': eigen.tolist(),
        'analytic_mass_squared_eigenvalues_gev2': predicted.tolist(),
        'analytic_spectrum_verified': True,
        'minimum_mass_squared_gev2': float(eigen[0]),
        'tachyonic': bool(np.any(eigen < 0)),
        'real_scalar_hessian_gev2': H.tolist(),
        'su2_component_basis': 'chosen spherical m=j,...,-j',
        'quadratic_potential_prefactor': 'mu2 * invariant + h.c.; no 1/2',
        'matchete_mass_basis_verified': False,
        'rgbeta_mass_normalisation_verified': False,
        'included_in_threshold_matching': False,
    }


def load_manifest(path: Path | str) -> dict[str, Any]:
    result = json.loads(Path(path).read_text(encoding='utf-8'))
    if not isinstance(result, dict) or result.get('model_count') != 16:
        raise ValueError('Incomplete quadratic manifest')
    if set(result.get('models',{})) != {
            'A_-4','A_-2','A_+0','B_-3','B_-1','B_+1',
            'C_-3','C_-1','C_+1','D_-2','D_+0','D_+2',
            'E_-4','E_-2','E_+0','E_+2'}:
        raise ValueError('Wrong ordinary T3 manifest model set')
    if sum(len(quadratic_structure(result,name)) for name in result['models']) != 8:
        raise ValueError('Expected exactly eight catalogued independent quadratic slots')
    return result


# Source compatibility imports (implementation is in the neighbouring ScalarBasis.py).
from Numerical.matching.mass_basis.ScalarBasis import (
    SPECIES, EPS, I2, MIXED_MODELS, OLD_HYPERCHARGE2, NEW_HYPERCHARGE2, _finite_real, _finite_complex, cjson, matrix_json, MixedDoubletMassBasis, field_map, transport_operator, _tensor_contract, evaluate_transported_tensor, verify_tensor_transport, quadratic_mass_tensor_transport, verify_su2_covariance, invariant_metric, real_intertwiner, SelfBilinearMassBasis, rotate_component_tensor, evaluate_tensor, parse_matchete_constant, native_tensors_for_model,
)

if __name__=='__main__':raise SystemExit(run())

