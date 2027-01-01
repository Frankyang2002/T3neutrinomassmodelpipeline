"""Source-native mixed and split-real scalar basis transport.

These maps retain the original source hypotheses; this is not a new
cross-package coupling certification.
"""
from __future__ import annotations
from dataclasses import dataclass
from itertools import product
from typing import Any, Sequence
import numpy as np
SPECIES = ('H', 'Hdag', 'S1', 'S1dag', 'S2', 'S2dag')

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

