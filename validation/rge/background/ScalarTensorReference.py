"""Independent native scalar generators and real quartic tensor assembly for all T3 models.
The historical reduced-potential trial is archived. No physical CG dictionary is certified.
"""
from __future__ import annotations
from math import sqrt
from itertools import permutations
from typing import Any, Mapping
import numpy as np
from validation.matching.scalar.adapter import CLASS_DIMS, normalize_model
from validation.rge.wilson import basis as reference_basis

class All16TrialBlocked(ValueError):
    pass

def require(ok: Any, why: str) -> None:
    if not bool(ok):
        raise All16TrialBlocked(why)

def decode_3(obj: Mapping[str,Any]) -> np.ndarray:
    require(isinstance(obj,dict) and 'real' in obj and 'imag' in obj,
            'missing complex 3x3 matrix real/imag parts')
    z=np.asarray(obj['real'],float)+1j*np.asarray(obj['imag'],float)
    require(z.shape==(3,3) and np.isfinite(z).all(), 'not a finite complex 3x3 matrix')
    return z

def native_triplet_su2_generators() -> tuple[np.ndarray, ...]:
    """SU(2) spin-one matrices in the Matchete LLSS source component basis.

    The release's Cartesian triplet components differ from the ordered
    m=+1,0,-1 spherical basis of reference_basis.spin_generators(3). The intertwiner
    was determined from the A(-4) Matchete matched LL-triplet CG, and
    independently checked here against actual A/D/E LLSS Ward identities.

      S_weight = N S_native;  T_native = N^dagger T_weight N.

    N is unitary. Its matrix also explains why the native triplet gauge
    generators are pure-imaginary antisymmetric (a real representation).
    Applying the spherical generators directly to the Matchete source was
    the A/D/E 2.3--2.6% false Weinberg-projection failure in trial v1.
    """
    z = 1.0 / sqrt(2.0)
    N = np.array([[-z, 0, 1j*z],
                  [ 0, 1, 0],
                  [ z, 0, 1j*z]], dtype=complex)
    require(np.max(np.abs(N.conj().T@N-np.eye(3))) < 1e-14,
            'Matchete-to-weight triplet map is not unitary')
    result=tuple(N.conj().T@t@N for t in reference_basis.spin_generators(3))
    for t in result:
        require(np.max(abs(t-t.conj().T)) < 1e-14 and
                np.max(abs(t+t.T)) < 1e-14,
                'native Cartesian triplet generator not Hermitian/pure imaginary')
    return result

def original_scalar_generators(model: str) -> dict[str,tuple[np.ndarray,...]]:
    """H+S1+S2 SU2/U1/SU3 in the current native complex-component order."""
    model=normalize_model(model)
    d1,d2,_=CLASS_DIMS[model[0]]
    alpha=int(model.split('_')[1])
    n=4+2*(d1+d2)
    generators={}
    for group in ('SU2','U1','SU3'):
        if group=='SU2':
            g=np.zeros((3,n,n),complex)
            blocks=((2,.5,0),(d1,alpha/2,4),(d2,(alpha+2)/2,4+2*d1))
            for dim,hyper,off in blocks:
                native_t = (native_triplet_su2_generators() if dim == 3
                            else reference_basis.spin_generators(dim))
                for k,t in enumerate(native_t):
                    dim2=2*dim
                    g[k,off:off+dim2,off:off+dim2]=reference_basis.real_scalar_generator(t)
        elif group=='U1':
            g=np.zeros((1,n,n),complex)
            for dim,hyper,off in ((2,.5,0),(d1,alpha/2,4),(d2,(alpha+2)/2,4+2*d1)):
                dim2=2*dim
                g[0,off:off+dim2,off:off+dim2]=reference_basis.real_scalar_generator(hyper*np.eye(dim))
        else:
            g=np.zeros((8,n,n),complex)
        generators[group]=tuple(g)
    return generators

def higgs_quartic(n: int) -> np.ndarray:
    """Fourth derivative of (1/2)(Hdag H)^2, lambdaH=1."""
    out=np.zeros((n,n,n,n),float)
    for a in range(4):
        for b in range(4):
            for c in range(4):
                for d in range(4):
                    out[a,b,c,d]=int(a==b and c==d)+int(a==c and b==d)+int(a==d and b==c)
    return out

def hhss_full_quartic(hhss: np.ndarray) -> np.ndarray:
    """Fill all permutations of exactly two Higgs and two heavy scalar legs."""
    q=np.asarray(hhss,float)
    require(q.ndim==4 and q.shape[:2]==(4,4) and q.shape[2]==q.shape[3]
            and np.isfinite(q).all(), 'invalid source-derived real HHSS quartic')
    n=4+q.shape[2]
    full=np.zeros((n,n,n,n),float)
    for a in range(4):
        for b in range(4):
            for s in range(n-4):
                for t in range(n-4):
                    v=q[a,b,s,t]
                    inds=(a,b,s+4,t+4)
                    # Every index placement with exactly 2 Higgs and 2 heavy slots.
                    for perm in set(permutations(inds)):
                        full[perm]=v
    require(np.max(abs(full-full.swapaxes(0,1)))<1e-13 and
            np.max(abs(full-full.swapaxes(1,2)))<1e-13 and
            np.max(abs(full-full.swapaxes(2,3)))<1e-13,
            'quartic symmetry reconstruction failed')
    return full

# Native scalar generator and independently assembled scalar background references
import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

from dataclasses import dataclass
from typing import Any
from typing import Callable
from typing import Mapping
import numpy as np
from pathlib import Path
import json
import math

# T3GeneralScalarBackground reference
MODEL_DIMS = {f'{f}_{a:+d}': dims for f, alphas, dims in (
    ('A', (-4, -2, 0), (1, 3)),
    ('B', (-3, -1, 1), (2, 2)),
    ('C', (-3, -1, 1), (2, 2)),
    ('D', (-2, 0, 2), (3, 1)),
    ('E', (-4, -2, 0, 2), (3, 3)),
) for a in alphas}


def _complex(x: Any) -> complex:
    if isinstance(x, Mapping):
        if set(x) != {'real', 'imag'}:
            raise ValueError('complex mapping needs exactly real,imag')
        x = complex(float(x['real']), float(x['imag']))
    z = complex(x)
    if not np.isfinite([z.real, z.imag]).all():
        raise ValueError('nonfinite coupling')
    return z


def _real_array(x: Any, shape: tuple[int, ...], label: str) -> np.ndarray:
    z = np.asarray(x, dtype=complex)
    if z.shape != shape or not np.isfinite(z).all():
        raise ValueError(f'{label}: expected finite shape {shape}')
    if np.max(np.abs(z.imag)) > 1e-11 * max(1.0, float(np.max(np.abs(z.real)))):
        raise ValueError(f'{label}: expected real tensor')
    return np.array(z.real, dtype=float, copy=True)


def _check_symmetric(q: np.ndarray, rank: int, tol: float = 1e-9) -> None:
    if rank == 2:
        checks = [q.T]
    elif rank == 4:
        checks = [q.transpose(1, 0, 2, 3), q.transpose(0, 2, 1, 3),
                  q.transpose(0, 1, 3, 2)]
    else:
        raise ValueError('unsupported rank')
    scale = max(float(np.linalg.norm(q)), 1e-100)
    if max(float(np.linalg.norm(q - x)) / scale for x in checks) > tol:
        raise ValueError('bosonic tensor symmetry violated')


def replace_source_hhss(q: np.ndarray, h: np.ndarray) -> np.ndarray:
    """Replace the six H,H,S,S index placements; never accumulate or average."""
    q = _real_array(q, (12,)*4, 'Q')
    h = _real_array(h, (4, 4, 8, 8), 'HHSS')
    if not np.allclose(h, h.swapaxes(0, 1), rtol=1e-9, atol=1e-12) or not np.allclose(
            h, h.swapaxes(2, 3), rtol=1e-9, atol=1e-12):
        raise ValueError('HHSS exchange symmetry violated')
    q[:4,:4,4:,4:] = h
    q[:4,4:,:4,4:] = h.transpose(0,2,1,3)
    q[:4,4:,4:,:4] = h.transpose(0,2,3,1)
    q[4:,:4,:4,4:] = h.transpose(2,0,1,3)
    q[4:,:4,4:,:4] = h.transpose(2,0,3,1)
    q[4:,4:,:4,:4] = h.transpose(2,3,0,1)
    _check_symmetric(q, 4)
    return q


def _deltas(reference: Mapping[str, Any], state: Mapping[str, Any],
            directions: tuple[tuple[str, str], ...]) -> np.ndarray:
    out = []
    for name, axis in directions:
        if name not in reference or name not in state:
            raise ValueError(f'missing running coupling {name}')
        if axis not in ('real', 'imag'):
            raise ValueError(f'invalid coordinate {axis}')
        d = _complex(state[name]) - _complex(reference[name])
        out.append(d.real if axis == 'real' else d.imag)
    return np.asarray(out, float)


@dataclass(frozen=True)
class t3_general_scalar_background_AffineTensor:
    """Validated cached basis; coefficients are differences from reference state."""
    reference: Mapping[str, Any]
    directions: tuple[tuple[str, str], ...]
    value_at_reference: np.ndarray
    columns: np.ndarray
    rank: int

    def __post_init__(self):
        shape = (12,) * self.rank
        if self.rank not in (2,4):
            raise ValueError('rank must be 2 or 4')
        base = _real_array(self.value_at_reference, shape, 'base')
        cols = _real_array(self.columns, (len(self.directions),) + shape, 'columns')
        _check_symmetric(base, self.rank)
        for col in cols: _check_symmetric(col, self.rank)
        for name, axis in self.directions:
            if name not in self.reference or axis not in ('real', 'imag'):
                raise ValueError('invalid response direction')
        if len(set(self.directions)) != len(self.directions):
            raise ValueError('duplicate response direction')
        object.__setattr__(self, 'value_at_reference', base)
        object.__setattr__(self, 'columns', cols)

    def evaluate(self, state: Mapping[str, Any]) -> np.ndarray:
        delta = _deltas(self.reference, state, self.directions)
        result = self.value_at_reference + np.tensordot(delta, self.columns, axes=(0,0))
        _check_symmetric(result, self.rank)
        return result


def construct_affine(reference: Mapping[str, Any], names: tuple[str, ...],
                     complex_names: frozenset[str], direct: Callable[[Mapping[str,Any]], Any],
                     rank: int, *, tolerance: float = 2e-9) -> t3_general_scalar_background_AffineTensor:
    """Probe an explicitly complete direct evaluator; verify a multi-coupling point.

    A passing affine test establishes interpolation of supplied source only,
    NOT whether that source contains every invariant or correct normalization.
    """
    if len(names) != len(set(names)) or not set(complex_names) <= set(names):
        raise ValueError('invalid inventory')
    shape = (12,)*rank
    r = dict(reference)
    base = _real_array(direct(r), shape, 'direct reference')
    dirs, cols = [], []
    for name in names:
        if name not in r: raise ValueError(f'missing reference {name}')
        z = _complex(r[name])
        if name not in complex_names and abs(z.imag)>1e-12:
            raise ValueError(f'{name}: real coupling has imaginary part')
        for axis in (('real','imag') if name in complex_names else ('real',)):
            trial = dict(r)
            zz = z + (1j if axis == 'imag' else 1.)
            trial[name] = {'real':zz.real,'imag':zz.imag} if name in complex_names else zz.real
            cols.append(_real_array(direct(trial), shape, name) - base)
            dirs.append((name,axis))
    obj = t3_general_scalar_background_AffineTensor(r, tuple(dirs), base, np.stack(cols) if cols else
                       np.zeros((0,)+shape), rank)
    trial = dict(r)
    for j,name in enumerate(names):
        z = _complex(r[name]) + 0.137*np.sin(j+1) + (0.083j*np.cos(j+1) if name in complex_names else 0)
        trial[name] = {'real':z.real,'imag':z.imag} if name in complex_names else z.real
    exact = _real_array(direct(trial), shape, 'multicoupling test')
    err = np.linalg.norm(exact - obj.evaluate(trial)) / max(np.linalg.norm(exact), 1e-100)
    if err > tolerance: raise ValueError(f'nonlinear/incomplete affine reconstruction {err:g}')
    return obj


@dataclass(frozen=True)
class t3_general_scalar_background_ScalarBackground:
    model: str
    scale_gev: float
    q_fixed: np.ndarray
    m2_fixed: np.ndarray
    rotation_original_from_mass: np.ndarray
    eigenvalues_gev2: np.ndarray
    q_mass: np.ndarray
    assumptions: tuple[str, ...]

    @property
    def scalar_mass_matrix(self) -> np.ndarray:
        return self.m2_fixed[4:,4:]

    @property
    def scalar_rotation(self) -> np.ndarray:
        return self.rotation_original_from_mass[4:,4:]


def t3_general_scalar_background_build_scalar_background(model: str, scale_gev: float, state: Mapping[str, Any],
                            quartic: t3_general_scalar_background_AffineTensor, quadratic: t3_general_scalar_background_AffineTensor, *,
                            hhss_source: np.ndarray | None = None,
                            expected_quartic_names: set[str] | None = None,
                            expected_quadratic_names: set[str] | None = None,
                            basis_rotation: np.ndarray | None = None,
                            certificate: str = 'candidate') -> t3_general_scalar_background_ScalarBackground:
    """Build both scalar multiplets' joint 8x8 mass basis at the specified EFT1 scale.

    For B_-1/C_-1 require a supplied dedicated physical 8x8 basis transformation;
    its provenance must come from the LOCAL mixed-scalar implementation.
    `quadratic` must include all model-specific bilinears (including D_-2).
    """
    if model not in MODEL_DIMS: raise ValueError('unknown T3 model')
    if not np.isfinite(scale_gev) or scale_gev <= 0: raise ValueError('invalid scale')
    if quartic.rank != 4 or quadratic.rank != 2: raise ValueError('tensor ranks')
    qnames = {name for name,_ in quartic.directions}
    mnames = {name for name,_ in quadratic.directions}
    if expected_quartic_names is None or expected_quadratic_names is None:
        raise ValueError('explicit complete inventories are required for both tensors')
    if qnames != set(expected_quartic_names) or mnames != set(expected_quadratic_names):
        raise ValueError(f'inventory mismatch: quartic missing {set(expected_quartic_names)-qnames}, '
                         f'quadratic missing {set(expected_quadratic_names)-mnames}')
    q = quartic.evaluate(state)
    if hhss_source is not None: q = replace_source_hhss(q, hhss_source)
    m2 = quadratic.evaluate(state)
    if not np.allclose(m2[:4,4:],0,atol=1e-10,rtol=1e-10):
        raise ValueError('Higgs/BSM mixing incompatible with requested EFT1 basis')
    heavy = m2[4:,4:]
    # Orthogonal input transformation from source component basis to dedicated
    # mixed-model coordinates, followed by an exact diagonalization.
    if model in ('B_-1','C_-1') and basis_rotation is None:
        raise ValueError('B/C mixed scalar convention requires dedicated basis_rotation')
    v = np.eye(8) if basis_rotation is None else _real_array(basis_rotation,(8,8),'basis')
    if not np.allclose(v.T@v,np.eye(8),atol=1e-9): raise ValueError('nonorthogonal basis')
    vals, u = np.linalg.eigh(v.T@heavy@v)
    R = np.eye(12)
    R[4:,4:] = v@u
    if not np.allclose(R.T@m2@R, np.diag(np.diag(R.T@m2@R)), atol=1e-7,
                       rtol=1e-10):
        # Higgs block need not be diagonal in the unbroken-field convention.
        if not np.allclose(R[4:,4:].T@heavy@R[4:,4:],np.diag(vals),atol=1e-7,rtol=1e-10):
            raise ValueError('heavy scalar diagonalization failed')
    q_mass = np.einsum('abcd,aA,bB,cC,dD->ABCD',q,R,R,R,R,optimize=True)
    assumptions = (
        'All 8 BSM real scalar components retained and diagonalized jointly.',
        'Input EFT1 running state and complete invariant inventories are caller-supplied.',
        'Affine tests verify interpolation, not independent physical normalization.',
        'HHSS source replacement' if hhss_source is not None else 'HHSS from candidate input; not source-certified',
        'Mixed B/C rotation is caller-supplied' if model in ('B_-1','C_-1') else 'No dedicated B/C rotation required',
        'Negative eigenvalues are returned, not silently repaired.',
        f'Provenance status: {certificate}',
    )
    return t3_general_scalar_background_ScalarBackground(model, float(scale_gev), q, m2, R, vals, q_mass, assumptions)

# T3ScalarRunningSourceBridge reference
t3_scalar_running_source_bridge_AffineTensor = t3_general_scalar_background_AffineTensor
t3_scalar_running_source_bridge_ScalarBackground = t3_general_scalar_background_ScalarBackground
t3_scalar_running_source_bridge_build_scalar_background = t3_general_scalar_background_build_scalar_background

SUPPORTED = ('A_-4', 'D_-2')
MASS_KEYS = ('mS1Sq', 'mS2Sq')


def _number(value: Any, name: str, *, real: bool = False) -> complex:
    if isinstance(value, Mapping):
        if set(value) != {'real', 'imag'}:
            raise ValueError(f'{name}: expected real,imag mapping')
        z = complex(float(value['real']), float(value['imag']))
    else:
        z = complex(value)
    if not math.isfinite(z.real) or not math.isfinite(z.imag):
        raise ValueError(f'{name}: nonfinite')
    if real and abs(z.imag) > 1e-12:
        raise ValueError(f'{name}: expected real')
    return z


def source_quadratic_tensor(model: str, state: Mapping[str, Any]) -> np.ndarray:
    """Unbroken real-scalar Hessian; Higgs block is unspecified (zero)."""
    if model not in SUPPORTED:
        raise ValueError('Source mass convention only established here for A_-4/D_-2')
    for key in MASS_KEYS:
        if key not in state:
            raise ValueError(f'missing running mass {key}')
    a, b = (_number(state[k], k, real=True).real for k in MASS_KEYS)
    m = np.zeros((12, 12), float)
    d1 = 1 if model == 'A_-4' else 3
    m[4:4+2*d1,4:4+2*d1] = a*np.eye(2*d1)
    m[4+2*d1:,4+2*d1:] = b*np.eye(8-2*d1)
    if model == 'D_-2':
        name = 'muT3GeneralS2Sq'
        if name not in state:
            raise ValueError(f'D_-2: additional quadratic direction {name} missing')
        mu = _number(state[name], name)
        # Native Matchete S2 complex component is one SU2 singlet, r,i.
        i = 4+2*d1
        m[i:i+2,i:i+2] = [[b-2*mu.real, -2*mu.imag],
                         [-2*mu.imag, b+2*mu.real]]
    return m


def mass_affine(model: str, reference: Mapping[str, Any]) -> t3_scalar_running_source_bridge_AffineTensor:
    """Exact mass response; no native scalar parameter is silently omitted."""
    names = MASS_KEYS + (('muT3GeneralS2Sq',) if model == 'D_-2' else ())
    for name in names:
        if name not in reference:
            raise ValueError(f'reference missing quadratic {name}')
    base = source_quadratic_tensor(model, reference)
    cols = []
    dirs = []
    for name in names:
        z = _number(reference[name], name)
        for axis in (('real','imag') if name.startswith('mu') else ('real',)):
            sample = dict(reference)
            dz = 1j if axis == 'imag' else 1
            new = z + dz
            sample[name] = {'real':new.real,'imag':new.imag} if name.startswith('mu') else new.real
            cols.append(source_quadratic_tensor(model,sample)-base)
            dirs.append((name,axis))
    return t3_scalar_running_source_bridge_AffineTensor(dict(reference), tuple(dirs), base, np.stack(cols), 2)


def cached_quartic_affine(context: Any) -> t3_scalar_running_source_bridge_AffineTensor:
    """Adapt checked Batch3B response WITHOUT asserting physical normalization."""
    q = np.asarray(context.reference_tensor, float)
    cols = np.asarray(context.columns, float)
    return t3_scalar_running_source_bridge_AffineTensor(dict(context.reference), tuple(map(tuple, context.directions)), q, cols, 4)


def build_from_cached_context(model: str, scale_gev: float,
                              state: Mapping[str, Any], context: Any,
                              *, hhss_source: np.ndarray) -> t3_scalar_running_source_bridge_ScalarBackground:
    """Build at a supplied running EFT1 scale with source HHSS injection.

    A context is an existing CandidateQuarticContext loaded with its source
    provenance checks; the caller must supply independently built source HHSS
    at the *same* scale and in the same fixed 12-real-coordinate basis.
    """
    if model not in SUPPORTED or context.model != model:
        raise ValueError('model/context mismatch or unsupported scalar source')
    if hhss_source is None:
        raise ValueError('source HHSS mandatory for this conditional bridge')
    q = cached_quartic_affine(context)
    m = mass_affine(model, context.reference)
    return t3_scalar_running_source_bridge_build_scalar_background(
        model, scale_gev, state, q, m,
        hhss_source=np.asarray(hhss_source),
        expected_quartic_names={name for name, _ in q.directions},
        expected_quadratic_names=set(MASS_KEYS) |
          ({'muT3GeneralS2Sq'} if model == 'D_-2' else set()),
        certificate='Batch3B candidate non-HHSS + source HHSS; unbroken masses; not certified physical potential',
    )


def load_saved_running_state(project: Path, model: str) -> tuple[float, dict]:
    """Read existing renormalisable EFT1@S benchmark without modifying it."""
    if model not in SUPPORTED:
        raise ValueError('model not supported')
    from validation.matching.scalar.benchmark_inputs import load_running_snapshot
    filename = Path(project)/'output/general_observable/all16_v1'/model/'running.json'
    snapshot = load_running_snapshot(filename, model)
    return float(snapshot.mu_s), dict(snapshot.couplings)


def compare_masses(mass: np.ndarray, expected: Any) -> dict:
    """Numerical endpoint comparison against supplied historical eigenvalues."""
    computed = np.sort(np.linalg.eigvalsh(np.asarray(mass, float)[4:,4:]))
    reference = np.sort(np.asarray(expected, float))
    if reference.shape != (8,) or not np.isfinite(reference).all():
        raise ValueError('expected eight real scalar mass-squared eigenvalues')
    return {'eigenvalues_gev2': computed.tolist(),
            'reference_gev2': reference.tolist(),
            'maximum_absolute_difference_gev2': float(np.max(abs(computed-reference))),
            'maximum_relative_difference': float(np.max(abs(computed-reference))/max(float(np.max(abs(reference))),1e-100))}

