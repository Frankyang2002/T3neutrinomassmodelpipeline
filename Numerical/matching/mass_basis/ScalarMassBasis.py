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
SPECIES = ('H', 'Hdag', 'S1', 'S1dag', 'S2', 'S2dag')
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


# Mixed-complex doublet mass basis, native operator transport.
EPS = np.array([[0., 1.], [-1., 0.]], dtype=np.complex128)
I2 = np.eye(2, dtype=np.complex128)
MIXED_MODELS = ('B_-1', 'C_-1')
OLD_HYPERCHARGE2 = {'H':1, 'Hdag':-1, 'S1':-1, 'S1dag':1,
                     'S2':1, 'S2dag':-1}
NEW_HYPERCHARGE2 = {'H':1, 'Hdag':-1, 'X':-1, 'Xdag':1,
                     'Y':-1, 'Ydag':1}


def _finite_real(value: float, name: str) -> float:
    v = float(value)
    if not np.isfinite(v):
        raise ValueError(f'{name} must be finite')
    return v


def _finite_complex(value: complex, name: str) -> complex:
    v = complex(value)
    if not (np.isfinite(v.real) and np.isfinite(v.imag)):
        raise ValueError(f'{name} must be finite')
    return v


def cjson(z: complex) -> dict[str, float]:
    z = _finite_complex(z, 'serialization scalar')
    return {'real': float(z.real), 'imag': float(z.imag)}


def matrix_json(m: np.ndarray) -> dict[str, list[list[float]]]:
    a = np.asarray(m, dtype=np.complex128)
    if a.ndim != 2 or not (np.isfinite(a.real).all() and np.isfinite(a.imag).all()):
        raise ValueError('Nonfinite/nonmatrix complex array')
    return {'real': a.real.tolist(), 'imag': a.imag.tolist()}


@dataclass(frozen=True)
class MixedDoubletMassBasis:
    model: str
    m_s1_sq: float
    m_s2_sq: float
    mu_sq: complex
    eigenvalues_sq: np.ndarray
    U: np.ndarray

    @classmethod
    def build(cls, model: str, m_s1_sq: float, m_s2_sq: float,
              mu_sq: complex) -> 'MixedDoubletMassBasis':
        if model not in MIXED_MODELS:
            raise ValueError('Only T3 B_-1/C_-1 have this mixed-doublet basis')
        m1 = _finite_real(m_s1_sq, 'mS1Sq')
        m2 = _finite_real(m_s2_sq, 'mS2Sq')
        mu = _finite_complex(mu_sq, 'mu_sq')
        A = np.array([[m1, mu], [mu.conjugate(), m2]], dtype=np.complex128)
        values, U = np.linalg.eigh(A)
        # A deterministic phase convention for reproducible logs/output.
        for a in range(2):
            pivot = int(np.argmax(abs(U[:, a])))
            if abs(U[pivot, a]) > 0:
                U[:, a] *= np.conjugate(U[pivot, a] / abs(U[pivot, a]))
        obj = cls(model, m1, m2, mu, values, U)
        obj.verify()
        return obj

    @property
    def A(self) -> np.ndarray:
        return np.array([[self.m_s1_sq, self.mu_sq],
                         [self.mu_sq.conjugate(), self.m_s2_sq]], dtype=complex)

    @property
    def tachyonic(self) -> bool:
        return bool(np.any(self.eigenvalues_sq < 0.))

    @property
    def degenerate(self) -> bool:
        return bool(np.isclose(self.eigenvalues_sq[0], self.eigenvalues_sq[1],
                               rtol=1e-12, atol=1e-12))

    @property
    def mixing_sin_2theta(self) -> float:
        delta = self.m_s1_sq - self.m_s2_sq
        length = float(np.hypot(delta, 2*abs(self.mu_sq)))
        return 0.0 if length == 0.0 else 2*abs(self.mu_sq)/length

    def verify(self, atol: float = 1e-8) -> None:
        scale = max(abs(self.m_s1_sq), abs(self.m_s2_sq),
                    abs(self.mu_sq), 1.0)
        if not np.allclose(self.U.conj().T @ self.U, I2,
                           rtol=1e-12, atol=1e-12):
            raise RuntimeError('Mass-basis transformation not unitary')
        if not np.allclose(self.U.conj().T @ self.A @ self.U,
                           np.diag(self.eigenvalues_sq), rtol=1e-11,
                           atol=max(atol, scale*1e-12)):
            raise RuntimeError('Mixed-doublet mass matrix not diagonalized')
        avg = (self.m_s1_sq+self.m_s2_sq)/2.0
        gap = np.hypot((self.m_s1_sq-self.m_s2_sq)/2.0, abs(self.mu_sq))
        if not np.allclose(self.eigenvalues_sq, [avg-gap,avg+gap],
                           rtol=1e-11, atol=max(atol,scale*1e-12)):
            raise RuntimeError('Analytic scalar mass eigenvalue mismatch')

    def original_fields(self, x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return (S1,S2) from two hypercharge -1/2 eigen-doublets."""
        x = np.asarray(x, dtype=complex)
        y = np.asarray(y, dtype=complex)
        if x.shape != (2,) or y.shape != (2,):
            raise ValueError('X and Y must have two SU(2) components')
        s1 = self.U[0,0]*x + self.U[0,1]*y
        tilde_s2 = self.U[1,0]*x + self.U[1,1]*y
        s2 = -EPS @ tilde_s2.conjugate()
        return s1, s2

    def eigen_fields(self, s1: np.ndarray, s2: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        s1 = np.asarray(s1, dtype=complex)
        s2 = np.asarray(s2, dtype=complex)
        if s1.shape != (2,) or s2.shape != (2,):
            raise ValueError('S1 and S2 must have two SU(2) components')
        vec = self.U.conj().T @ np.stack([s1, EPS @ s2.conjugate()])
        return vec[0], vec[1]

    def old_potential(self, s1: np.ndarray, s2: np.ndarray) -> float:
        value = (self.m_s1_sq*np.vdot(s1,s1) + self.m_s2_sq*np.vdot(s2,s2)
                 + 2*np.real(self.mu_sq*np.vdot(s1,EPS @ s2.conjugate())))
        return float(np.real(value))

    def new_potential(self, x: np.ndarray, y: np.ndarray) -> float:
        return float(self.eigenvalues_sq[0]*np.vdot(x,x).real
                     + self.eigenvalues_sq[1]*np.vdot(y,y).real)

    def info(self) -> dict:
        return {'model':self.model,'basis':'(S1, epsilon*conjugate(S2)) = U @ (X,Y)',
                'epsilon':EPS.real.tolist(),
                'eigenstate_hypercharge':-0.5,
                'mass_squared_flavour_matrix_gev2':matrix_json(self.A),
                'unitary_flavour_rotation_U':matrix_json(self.U),
                'masses_squared_gev2':self.eigenvalues_sq.tolist(),
                'masses_gev':[float(np.sqrt(z)) if z>=0 else None
                              for z in self.eigenvalues_sq],
                'tachyonic':self.tachyonic,
                'degenerate_basis_nonunique':self.degenerate,
                'sin_2theta':self.mixing_sin_2theta,
                'unitarity_verified':True,'diagonal_mass_verified':True,
                'matchete_field_redefinition_installed':False,
                'rgbeta_matchete_component_map_certified':False,
                'threshold_matching_performed':False}


def field_map(field: str, U: np.ndarray) -> tuple[tuple[str, np.ndarray], ...]:
    """OLD component field f_i = sum_out M[i,j] NEW component field_j.

    For S2 and S2dag the -epsilon factor is indispensable. Omitting it is
    wrong even if the flavour-space mass matrix diagonalizes numerically.
    """
    if field == 'H': return (('H',I2.copy()),)
    if field == 'Hdag': return (('Hdag',I2.copy()),)
    if field == 'S1':
        return tuple((n, U[0,k]*I2) for k,n in enumerate(('X','Y')))
    if field == 'S1dag':
        return tuple((n, U[0,k].conjugate()*I2)
                     for k,n in enumerate(('Xdag','Ydag')))
    if field == 'S2':
        return tuple((n, -U[1,k].conjugate()*EPS)
                     for k,n in enumerate(('Xdag','Ydag')))
    if field == 'S2dag':
        return tuple((n, -U[1,k]*EPS)
                     for k,n in enumerate(('X','Y')))
    raise ValueError('Unknown species: '+str(field))


def transport_operator(fields: Sequence[str], U: np.ndarray) -> list[dict[str, Any]]:
    """Ordered tensor pushforward for a symbolic interaction T_{i...} fields_i.

    The returned term's index maps do NOT contain the original invariant tensor.
    The same T_{i...} must be contracted against the term maps. This retains
    each distinct source CG tensor, including the B/C 2-dimensional sector.
    """
    old_fields = tuple(fields)
    if not old_fields or len(old_fields)>4 or any(f not in SPECIES for f in old_fields):
        raise ValueError('Need 1-4 supported ordered scalar field factors')
    if not isinstance(U,np.ndarray) or U.shape!=(2,2):
        raise ValueError('U must be 2x2 numpy matrix')
    terms = []
    for choice in product(*(field_map(name,U) for name in old_fields)):
        names = [item[0] for item in choice]
        if sum(OLD_HYPERCHARGE2[f] for f in old_fields) != sum(NEW_HYPERCHARGE2[f] for f in names):
            raise ValueError('Field replacement violates U(1) hypercharge')
        terms.append({'fields':names,
                      'index_maps':[matrix_json(item[1]) for item in choice]})
    return terms


def _tensor_contract(tensor: np.ndarray, vectors: Sequence[np.ndarray]) -> complex:
    out = np.asarray(tensor,dtype=complex)
    for v in vectors:
        out = np.tensordot(out,v,axes=(0,0))
    return complex(out)


def evaluate_transported_tensor(tensor: np.ndarray, fields: Sequence[str],
                                U: np.ndarray, x: np.ndarray,
                                y: np.ndarray, h: np.ndarray) -> tuple[complex,complex]:
    """Compare arbitrary original SU(2) tensor vs its full rotated expansion."""
    fields = tuple(fields)
    n=len(fields)
    t=np.asarray(tensor,dtype=complex)
    if t.shape!=(2,)*n:
        raise ValueError('One doublet component index required per field')
    # For this check, the user-provided U defines the basis; don't use basis.U.
    s1=(U[0,0]*x+U[0,1]*y)
    s2=-EPS @ (U[1,0]*x+U[1,1]*y).conjugate()
    old={'H':h,'Hdag':h.conjugate(),'S1':s1,'S1dag':s1.conjugate(),
         'S2':s2,'S2dag':s2.conjugate()}
    new={'H':h,'Hdag':h.conjugate(),'X':x,'Xdag':x.conjugate(),
         'Y':y,'Ydag':y.conjugate()}
    before=_tensor_contract(t,[old[f] for f in fields])
    after=0j
    for choice in product(*(field_map(f,U) for f in fields)):
        new_vectors=[M @ new[name] for name,M in choice]
        after += _tensor_contract(t,new_vectors)
    return before,after


def verify_tensor_transport(fields: Sequence[str], U: np.ndarray,
                            *, seed: int = 4, trials: int = 5) -> float:
    """An identity test for arbitrary complex coefficient tensors, not gauge cert."""
    rng=np.random.default_rng(seed)
    residual=0.0
    for _ in range(trials):
        z=lambda *size: rng.normal(size=size)+1j*rng.normal(size=size)
        old,new=evaluate_transported_tensor(z(*(2,)*len(fields)),fields,U,
                                             z(2),z(2),z(2))
        err=abs(old-new)/max(1.,abs(old),abs(new))
        residual=max(residual,float(err))
    if residual>3e-12:
        raise RuntimeError(f'Operator tensor rotation failed: {fields} residual={residual}')
    return residual


def quadratic_mass_tensor_transport(basis: MixedDoubletMassBasis) -> dict[str, Any]:
    """Transport EVERY scalar mass term, including holomorphic mixing + h.c.

    This is an independent index-level check of the epsilon convention. The
    resulting coefficients of Chi_a^dag Chi_b must equal the diagonal masses.
    """
    sources=(
        (basis.m_s1_sq,('S1dag','S1'),I2),
        (basis.m_s2_sq,('S2dag','S2'),I2),
        (basis.mu_sq,('S1dag','S2dag'),EPS),
        (basis.mu_sq.conjugate(),('S1','S2'),EPS),
    )
    entries=np.zeros((2,2),dtype=np.complex128)
    names={'X':0,'Y':1,'Xdag':0,'Ydag':1}
    for coefficient,fields,tensor in sources:
        for name0,m0 in field_map(fields[0],basis.U):
            for name1,m1 in field_map(fields[1],basis.U):
                component_tensor=coefficient*(m0.T@tensor@m1)
                coeff=complex(np.trace(component_tensor)/2.)
                if not np.allclose(component_tensor,coeff*I2,
                                   rtol=1e-12,atol=1e-7):
                    raise RuntimeError('Quadratic transformed tensor not an SU2 singlet')
                if name0.endswith('dag') and not name1.endswith('dag'):
                    entries[names[name0],names[name1]]+=coeff
                elif name1.endswith('dag') and not name0.endswith('dag'):
                    # Bosonic fields commute; swapping their order also swaps
                    # the component indices, which are proportional to I here.
                    entries[names[name1],names[name0]]+=coeff
                else:
                    raise RuntimeError('Rotated mixed mass term violates charge')
    residual=float(np.max(np.abs(entries-np.diag(basis.eigenvalues_sq))))
    scale=max(1.,abs(basis.m_s1_sq),abs(basis.m_s2_sq),abs(basis.mu_sq))
    if residual>2e-10*scale:
        raise RuntimeError('Full bilinear tensor transport did not diagonalize mass')
    return {'rotated_bilinear_coefficient_matrix':matrix_json(entries),
            'absolute_offdiagonal_max_gev2':float(np.max(np.abs(entries-np.diag(np.diag(entries))))),
            'mass_tensor_diagonalization_residual_gev2':residual,
            'holomorphic_term_and_hermitian_conjugate_included':True}


def verify_su2_covariance(basis: MixedDoubletMassBasis, trials:int=16,
                          *,seed:int=0) -> float:
    """Check epsilon*g.conj() == g*epsilon and inverse/forward gauge action."""
    rng=np.random.default_rng(seed)
    max_error=0.
    for _ in range(trials):
        q=rng.normal(size=4);q/=np.linalg.norm(q)
        a,b,c,d=q
        g=np.array([[a+1j*b,c+1j*d],[-c+1j*d,a-1j*b]])
        x=rng.normal(size=2)+1j*rng.normal(size=2)
        y=rng.normal(size=2)+1j*rng.normal(size=2)
        s1,s2=basis.original_fields(x,y)
        t1,t2=basis.original_fields(g@x,g@y)
        err=max(np.max(abs(t1-g@s1)),np.max(abs(t2-g@s2)),
                np.max(abs(EPS@g.conjugate()-g@EPS)))
        max_error=max(max_error,float(err))
    if max_error>3e-12:
        raise RuntimeError('SU2-doublet covariance check failed')
    return max_error


# Neutral self-bilinear mass basis, retaining the spherical-to-real convention.
def invariant_metric(dim: int) -> np.ndarray:
    if dim == 1:
        return np.eye(1)
    if dim == 3:
        return np.array([[0., 0., 1.], [0., -1., 0.], [1., 0., 0.]])
    raise ValueError('Only integer-isospin scalar dimensions 1 and 3 are supported')


def real_intertwiner(dim: int) -> np.ndarray:
    """Deterministic unitary W: W^T C W = I, C W* = W."""
    C=invariant_metric(dim)
    eigen,V=np.linalg.eigh(C)
    phases=np.where(eigen > 0,1.0+0j,1.0j)
    W=V.astype(complex)@np.diag(phases)
    I=np.eye(dim)
    if not (np.allclose(W.conj().T@W,I,atol=1e-13) and
            np.allclose(W.T@C@W,I,atol=1e-13) and
            np.allclose(C@W.conj(),W,atol=1e-13)):
        raise RuntimeError('SU(2) spherical-to-real unitary intertwiner failed')
    return W


@dataclass(frozen=True)
class SelfBilinearMassBasis:
    species: str
    dim: int
    diagonal_mass_squared: float
    mu_squared: complex
    eigen_masses_squared: tuple[float,float]
    intertwiner: np.ndarray
    phase: complex

    @classmethod
    def build(cls, species: str, dim: int, mass_squared: float,
              mu_squared: complex) -> 'SelfBilinearMassBasis':
        if species not in ('S1','S2'):
            raise ValueError('Self-bilinear must belong to S1 or S2')
        m=float(mass_squared)
        mu=_finite_complex(mu_squared,'mu_squared')
        if not np.isfinite(m):
            raise ValueError('Diagonal scalar squared mass is nonfinite')
        W=real_intertwiner(dim)
        phase=np.exp(0.5j*np.angle(mu)) if mu != 0 else (1+0j)
        masses=(float(m+2*abs(mu)),float(m-2*abs(mu)))
        basis=cls(species,dim,m,mu,masses,W,complex(phase))
        basis.verify()
        return basis

    @property
    def tachyonic(self) -> bool:
        return min(self.eigen_masses_squared) <= 0

    def verify(self) -> None:
        m=self.diagonal_mass_squared
        mu=self.mu_squared
        C=invariant_metric(self.dim)
        B=2*mu.conjugate()*C
        H=np.block([[m*np.eye(self.dim)+B.real,-B.imag],
                    [-B.imag,m*np.eye(self.dim)-B.real]])
        expected=np.sort(np.repeat(self.eigen_masses_squared,self.dim))
        if not np.allclose(np.linalg.eigvalsh(H),expected,rtol=1e-12,atol=1e-8):
            raise RuntimeError('Self-bilinear Hessian and mass eigenvalues disagree')
        if not np.allclose(self.phase*self.phase*mu.conjugate(),abs(mu),rtol=1e-12,atol=1e-9):
            raise RuntimeError('Self-bilinear field phase does not diagonalize mu2')

    def fields(self, real: Sequence[float], imaginary: Sequence[float]) -> np.ndarray:
        R=np.asarray(real,dtype=float);I=np.asarray(imaginary,dtype=float)
        if R.shape!=(self.dim,) or I.shape!=(self.dim,):
            raise ValueError('Real multiplets have incorrect SU(2) dimensions')
        return self.phase*(self.intertwiner@(R+1j*I))/np.sqrt(2)

    def potential_old(self, scalar: np.ndarray) -> float:
        s=np.asarray(scalar,dtype=complex)
        if s.shape!=(self.dim,):raise ValueError('Incorrect scalar component count')
        # mu2 (Sdag)^T C Sdag + h.c. = 2 Re(mu2 S*^T C S*)
        return float(self.diagonal_mass_squared*np.vdot(s,s).real+
                     2*np.real(self.mu_squared*(s.conjugate().T@
                                               invariant_metric(self.dim)@s.conjugate())))

    def potential_mass_basis(self, real: Sequence[float], imaginary: Sequence[float]) -> float:
        R=np.asarray(real,dtype=float);I=np.asarray(imaginary,dtype=float)
        if R.shape!=(self.dim,) or I.shape!=(self.dim,):
            raise ValueError('Real multiplet dimensions differ')
        a,b=self.eigen_masses_squared
        return float(0.5*(a*(R@R)+b*(I@I)))

    def propagators(self, euclidean_p_squared: float) -> tuple[np.ndarray,np.ndarray]:
        """Return <S_i S_j*> and <S_i S_j> at Euclidean momentum p.

        Normal G_N=I/2 (1/(p²+m_+²)+1/(p²+m_-²));
        anomalous G_A=e^{i arg(mu)} C/2 (1/(p²+m_+²)-1/(p²+m_-²)).
        """
        p=float(euclidean_p_squared)
        if not np.isfinite(p) or p<0:
            raise ValueError('Euclidean momentum squared must be nonnegative and finite')
        a,b=self.eigen_masses_squared
        if p+a<=0 or p+b<=0:
            raise ValueError('Non-positive scalar Euclidean propagator pole denominator')
        ga,gb=1/(p+a),1/(p+b)
        normal=0.5*(ga+gb)*np.eye(self.dim,dtype=complex)
        anomalous=0.5*(ga-gb)*self.phase**2*invariant_metric(self.dim)
        return normal,anomalous

    def field_replacements(self, dagger: bool=False) -> dict[str,np.ndarray]:
        """Source spherical scalar = map_R R + map_I I, indexed by gauge slot."""
        common=(self.phase.conjugate()*self.intertwiner.conjugate() if dagger
                else self.phase*self.intertwiner)/np.sqrt(2)
        return {f'{self.species}_R':common,
                f'{self.species}_I':(-1j if dagger else 1j)*common}


def rotate_component_tensor(tensor: np.ndarray, fields: Sequence[str],
                            basis: SelfBilinearMassBasis) -> dict[tuple[str,...],np.ndarray]:
    """Push forward a supplied source CG/vertex tensor, retaining every index.

    Original tensors must be explicitly supplied. This function does not invent
    native Matchete or RGBeta CG coefficients. All input axes are of dimension
    1 or 3 for the selected self-bilinear field; other axes remain untouched.
    """
    fields=tuple(fields)
    t=np.asarray(tensor,dtype=complex)
    if t.ndim!=len(fields) or not fields or len(fields)>4:
        raise ValueError('Source tensor axes must match 1-4 supplied fields')
    opts=[]
    found=False
    for i,f in enumerate(fields):
        if f in (basis.species,basis.species+'dag'):
            if t.shape[i]!=basis.dim:
                raise ValueError('Selected scalar tensor dimension mismatch')
            opts.append(list(basis.field_replacements(f.endswith('dag')).items()))
            found=True
        else:
            opts.append([(f,np.eye(t.shape[i],dtype=complex))])
    if not found:raise ValueError('No selected self-bilinear field in tensor')
    out={}
    for combo in product(*opts):
        names=tuple(name for name,_ in combo)
        value=t
        for axis,(_name,M) in enumerate(combo):
            value=np.tensordot(value,M,axes=([axis],[0]))
            value=np.moveaxis(value,-1,axis)
        out[names]=out.get(names,0)+value
    return out


def evaluate_tensor(tensor: np.ndarray, vectors: Sequence[np.ndarray]) -> complex:
    value=np.asarray(tensor,dtype=complex)
    for vector in vectors:
        value=np.tensordot(value,np.asarray(vector,dtype=complex),axes=(0,0))
    return complex(value)


def parse_matchete_constant(raw: str) -> complex:
    """Read only explicit numeric Mathematica InputForm constants from Stage22.

    This intentionally is NOT a general Mathematica expression interpreter.
    """
    import re
    import sympy as sp
    if not isinstance(raw,str) or not re.fullmatch(r'[0-9ISqrt\s\+\-\*\/\^\(\)\[\]]+',raw):
        raise ValueError('Unsupported Matchete tensor component: '+repr(raw))
    expression=raw.replace('Sqrt[','sqrt(').replace('] ', ') ').replace(']',')').replace('^','**')
    try:
        expr=sp.sympify(expression,locals={'I':sp.I,'sqrt':sp.sqrt})
    except (sp.SympifyError,ValueError,TypeError,SyntaxError) as exc:
        raise ValueError('Invalid numeric Matchete tensor component: '+repr(raw)) from exc
    if expr.free_symbols or expr.is_finite is not True:
        raise ValueError('Nonnumeric Matchete component: '+repr(raw))
    value=complex(sp.N(expr,17))
    return _finite_complex(value,'Matchete tensor component')


def native_tensors_for_model(path: Any, model: str,
                             basis: SelfBilinearMassBasis) -> list[dict[str,Any]]:
    """Read saved Stage22 *extra* quartic source tensors, not ordinary topology CG.

    Source component-order conventions are kept as-is. Identification of their
    complex native Matchete basis with the spherical C convention used here
    is a DECLARED HYPOTHESIS, not an established cross-package map.
    """
    import json
    from pathlib import Path
    obj=json.loads(Path(path).read_text(encoding='utf-8-sig'))
    if (obj.get('format')!='stage22-exact-tensors-v1' or
            obj.get('source')!='MatcheteInvariantTensors' or
            obj.get('model_count')!=16 or obj.get('quartic_slot_count')!=50):
        raise ValueError('Unexpected saved Stage22 Matchete tensor catalogue')
    record=obj.get('models',{}).get(model)
    if not isinstance(record,dict):
        raise ValueError('Missing self-bilinear model from Matchete catalogue')
    data=record.get('tensors')
    expected=6 if model.startswith('E_') else 5
    if not isinstance(data,list) or len(data)!=expected:
        raise ValueError('Wrong number of extra quartics for self-bilinear model')
    observed=set()
    result=[]
    for item in data:
        symbol=item['symbol']
        if not isinstance(symbol,str) or not symbol.startswith('lambdaT3ExtraQ') or symbol in observed:
            raise ValueError('Duplicate/unrecognised extra Matchete quartic')
        observed.add(symbol)
        species=item['species']
        dims=item['dimensions']
        if (not isinstance(species,list) or len(species)!=4 or
            not isinstance(dims,list) or len(dims)!=4 or
            item.get('potential_prefactor')!='1'):
            raise ValueError('Malformed native quartic tensor dimensions/prefactor')
        for s,d in zip(species,dims):
            if not isinstance(d,int) or d not in (1,2,3):
                raise ValueError('Malformed Matchete SU(2) component dimension')
            if s in (basis.species,basis.species+'dag') and d!=basis.dim:
                raise ValueError('Matchete selected field has inconsistent SU(2) dimension')
        raw=item['components']
        if not isinstance(raw,list) or len(raw)!=int(np.prod(dims)):
            raise ValueError('Matchete tensor flattened component count differs')
        tensor=np.array([parse_matchete_constant(x) for x in raw],dtype=complex).reshape(dims)
        result.append({'symbol':symbol,'species':tuple(species),'tensor':tensor,
                       'rotated':rotate_component_tensor(tensor,species,basis)})
    return result

if __name__=='__main__':raise SystemExit(run())

