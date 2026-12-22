"""Representation-dependent coupling layout, numerical states and vector packing."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping

import numpy as np

SM_MATRIX = frozenset(("yu", "yd", "ye"))
BSM_MATRIX = frozenset(("y1", "y2", "MF", "y1Conj", "y2Conj"))
REAL_BASE = frozenset((
    "gY", "g2", "g3", "lambdaH", "mS1Sq", "mS2Sq",
    "lambdaS1", "lambdaS2", "lambdaH1", "lambdaH2", "lambda12",
    "lambdaH1Adj", "lambdaH2Adj", "lambdaS1Adj", "lambdaS2Adj",
    "lambda12Adj", "lambda12Cross",
))
COMPLEX_BASE = frozenset((
    "lambdaT3", "lambdaHHdagS2S2", "lambdaHHdagS1barS1bar",
    "lambdaS1bar2S2bar2", "lambdaS1barS2S2bar2",
    "lambdaS1S1bar2S2bar", "lambdaHHdagS1barS2barCross",
    "muT3GeneralS1Sq", "muT3GeneralS2Sq", "muT3GeneralS1S2",
))


@dataclass(frozen=True)
class GeneralCouplingSpec:
    name: str
    kind: str  # real, complex, matrix
    shape: tuple[int, ...] = ()

    def validate(self, value: Any, *, majorana: bool = False) -> float | complex | np.ndarray:
        """Return a validated independent numerical parameter; never discard Im parts."""
        if self.kind == "real":
            arr = np.asarray(value)
            if arr.shape != () or not np.isfinite(arr).all() or abs(complex(arr).imag) > 0:
                raise ValueError(f"{self.name}: expected finite real scalar")
            return float(arr.real)
        if self.kind == "complex":
            arr = np.asarray(value, dtype=complex)
            if arr.shape != () or not np.isfinite(arr).all():
                raise ValueError(f"{self.name}: expected finite complex scalar")
            return complex(arr)
        if self.kind == "matrix":
            arr = np.asarray(value, dtype=complex)
            if arr.shape != self.shape or not np.isfinite(arr).all():
                raise ValueError(f"{self.name}: expected finite matrix {self.shape}")
            if majorana and self.name == "MF" and not np.allclose(
                arr, arr.T, rtol=1e-10, atol=1e-14
            ):
                raise ValueError("MF must be symmetric for Majorana fermions")
            return arr.copy()
        raise ValueError(f"Unknown type for {self.name}: {self.kind}")


def spec_for(name: str) -> GeneralCouplingSpec:
    """Map actual RGBeta names to numerical storage types.

    Extra `lambdaT3GeneralQ...` tensors are registered by the source generator
    as complex non-self-conjugate families. The native export's real
    self-conjugate structural quartics keep their existing real types.
    """
    if name in SM_MATRIX or name in BSM_MATRIX:
        return GeneralCouplingSpec(name, "matrix", (3, 3))
    if name in REAL_BASE:
        return GeneralCouplingSpec(name, "real")
    if name in COMPLEX_BASE or name.startswith("lambdaT3GeneralQ"):
        return GeneralCouplingSpec(name, "complex")
    raise ValueError(f"Unrecognised general T3 RGBeta parameter: {name}")


def layout_from_rgbeta(payload: Mapping[str, Any]) -> tuple[GeneralCouplingSpec, ...]:
    """Use the native export as the *only* inventory of running couplings."""
    betas = payload.get("report_betas")
    if not isinstance(betas, Mapping) or not betas:
        raise ValueError("RGBeta payload missing non-empty report_betas")
    names = list(betas)
    if not all(isinstance(n, str) and n for n in names):
        raise ValueError("RGBeta beta names must be non-empty strings")
    if not all(isinstance(b, str) and b.strip() for b in betas.values()):
        raise ValueError("RGBeta beta expressions must be non-empty strings")
    return tuple(spec_for(n) for n in names)


def validate_general_values(
    payload: Mapping[str, Any],
    values: Mapping[str, Any],
    *,
    majorana: bool = False,
) -> dict[str, float | complex | np.ndarray]:
    """Require exact UV/EFT1 state coverage before an existing ODE run."""
    specs = layout_from_rgbeta(payload)
    expected = {s.name for s in specs}
    actual = set(values)
    if actual != expected:
        raise ValueError(
            f"General T3 state mismatch; missing={sorted(expected - actual)}, "
            f"extra={sorted(actual - expected)}"
        )
    return {s.name: s.validate(values[s.name], majorana=majorana) for s in specs}


def fermion_first_projection(
    eft1_payload: Mapping[str, Any],
    uv_values: Mapping[str, Any],
    *,
    overrides: Mapping[str, Any] | None = None,
) -> dict[str, float | complex | np.ndarray]:
    """Select exact EFT1 renormalizable parameters; no matching implied.

    Matching corrections are not constructed here. Reject an unknown EFT1
    coupling rather than setting it to zero without a physical boundary.
    """
    source = dict(uv_values)
    if overrides:
        source.update(overrides)
    names = [s.name for s in layout_from_rgbeta(eft1_payload)]
    missing = set(names) - set(source)
    if missing:
        raise ValueError(f"EFT1 threshold values missing: {sorted(missing)}")
    return validate_general_values(eft1_payload, {n: source[n] for n in names})

from dataclasses import dataclass, field
from typing import Any, Mapping
import numpy as np
from common.T3Model import valid_shared_scalar_dimensions, valid_t3_dimensions

N_SM_FLAVOR = N_HEAVY_FLAVOR = 3

def _finite_real(name: str, value: Any) -> float:
    result = float(value)
    if not np.isfinite(result):
        raise ValueError(f"{name} must be finite.")
    return result

def _finite_complex(name: str, value: Any) -> complex:
    result = complex(value)
    if not (np.isfinite(result.real) and np.isfinite(result.imag)):
        raise ValueError(f"{name} must be finite.")
    return result

def _positive_scale(value: Any) -> float:
    result = _finite_real('mu_gev', value)
    if result <= 0:
        raise ValueError('mu_gev must be positive.')
    return result

def _complex_matrix(name: str, value: Any, shape: tuple[int, int]) -> np.ndarray:
    matrix = np.asarray(value, dtype=complex)
    if matrix.shape != shape or not (np.isfinite(matrix.real).all() and np.isfinite(matrix.imag).all()):
        raise ValueError(f'{name} must contain finite entries with shape {shape}.')
    return matrix.copy()

def _require_optional_real(name: str, value: float | None, *, required: bool) -> float | None:
    if required:
        if value is None:
            raise ValueError(f'{name} is required for this SU(2) representation.')
        return _finite_real(name, value)
    if value is not None:
        raise ValueError(f'{name} is not present for this SU(2) representation.')
    return None

def _require_optional_complex(name: str, value: complex | None, *, required: bool) -> complex | None:
    if required:
        if value is None:
            raise ValueError(f'{name} is required for this SU(2)/hypercharge assignment.')
        return _finite_complex(name, value)
    if value is not None:
        raise ValueError(f'{name} is not present for this SU(2)/hypercharge assignment.')
    return None

@dataclass(frozen=True)
class T3Representation:
    d_s1: int
    d_s2: int
    d_f: int
    alpha: int
    shared_scalar: bool = False

    def validated(self) -> 'T3Representation':
        d1, d2, df, a = map(int, (self.d_s1, self.d_s2, self.d_f, self.alpha))
        if self.shared_scalar:
            if d1 != d2 or a != -1 or not valid_shared_scalar_dimensions(d1, df):
                raise ValueError('Unsupported shared-scalar representation.')
        elif not valid_t3_dimensions(d1, d2, df):
            raise ValueError(f'Unsupported ordinary T3 dimensions (dS1,dS2,dF)=({d1},{d2},{df}).')
        return T3Representation(d1, d2, df, a, bool(self.shared_scalar))

    @property
    def y_s1(self) -> float: return self.alpha / 2.0
    @property
    def y_s2(self) -> float: return (self.alpha + 2) / 2.0
    @property
    def y_f(self) -> float: return (self.alpha + 1) / 2.0
    @property
    def majorana_fermion(self) -> bool: return self.y_f == 0.0

@dataclass(frozen=True)
class SMNumericalState:
    gY: float
    g2: float
    g3: float
    lambdaH: float
    yu: np.ndarray
    yd: np.ndarray
    ye: np.ndarray

    def validated(self) -> 'SMNumericalState':
        return SMNumericalState(
            gY=_finite_real('gY', self.gY), g2=_finite_real('g2', self.g2),
            g3=_finite_real('g3', self.g3), lambdaH=_finite_real('lambdaH', self.lambdaH),
            yu=_complex_matrix('yu', self.yu, (3, 3)),
            yd=_complex_matrix('yd', self.yd, (3, 3)),
            ye=_complex_matrix('ye', self.ye, (3, 3)))

_OPTIONAL_REAL = ('lambdaH1Adj','lambdaH2Adj','lambdaS1Adj','lambdaS2Adj','lambda12Adj','lambda12Cross')
_OPTIONAL_COMPLEX = ('lambdaHHdagS2S2','lambdaHHdagS1barS1bar','lambdaS1bar2S2bar2',
                     'lambdaS1barS2S2bar2','lambdaS1S1bar2S2bar','lambdaHHdagS1barS2barCross')

@dataclass(frozen=True)
class T3UVState:
    mu_gev: float
    representation: T3Representation
    sm: SMNumericalState
    y1: np.ndarray
    y2: np.ndarray
    MF: np.ndarray
    mS1Sq: float
    mS2Sq: float
    lambdaS1: float
    lambdaS2: float
    lambdaH1: float
    lambdaH2: float
    lambda12: float
    lambdaT3: complex
    lambdaH1Adj: float | None = None
    lambdaH2Adj: float | None = None
    lambdaS1Adj: float | None = None
    lambdaS2Adj: float | None = None
    lambda12Adj: float | None = None
    lambda12Cross: float | None = None
    lambdaHHdagS2S2: complex | None = None
    lambdaHHdagS1barS1bar: complex | None = None
    lambdaS1bar2S2bar2: complex | None = None
    lambdaS1barS2S2bar2: complex | None = None
    lambdaS1S1bar2S2bar: complex | None = None
    lambdaHHdagS1barS2barCross: complex | None = None
    # Additional couplings are present only when general RGBeta mode is selected.
    # Mapping entries are copied and validated, never silently filtered.
    general_couplings: Mapping[str, Any] = field(default_factory=dict)

    def validated(self) -> 'T3UVState':
        rep = self.representation.validated()
        if rep.shared_scalar:
            raise ValueError('T3UVState is for split scalars; use SharedT3UVState instead.')
        mf = _complex_matrix('MF', self.MF, (3, 3))
        if rep.majorana_fermion and not np.allclose(mf, mf.T, rtol=1e-10, atol=1e-14):
            raise ValueError('MF must be complex symmetric when the heavy fermion is Majorana.')
        special = rep.d_s1 == 2 and rep.d_s2 == 2 and rep.alpha == -1
        rflags = (rep.d_s1 > 1, rep.d_s2 > 1, rep.d_s1 == 3,
                  rep.d_s2 == 3, rep.d_s1 > 1 and rep.d_s2 > 1,
                  rep.d_s1 == 3 and rep.d_s2 == 3)
        optional_real = {name: _require_optional_real(name, getattr(self,name), required=req)
                         for name,req in zip(_OPTIONAL_REAL, rflags)}
        optional_complex = {name: _require_optional_complex(name, getattr(self,name), required=special)
                            for name in _OPTIONAL_COMPLEX}
        base = set(self.__dataclass_fields__) | {'gY','g2','g3','lambdaH','yu','yd','ye'}
        extras = {}
        for name,value in self.general_couplings.items():
            if not isinstance(name,str) or name in base:
                raise ValueError(f'General coupling collides with baseline or has invalid name: {name!r}')
            extras[name] = spec_for(name).validate(value)
        return T3UVState(
            mu_gev=_positive_scale(self.mu_gev), representation=rep, sm=self.sm.validated(),
            y1=_complex_matrix('y1',self.y1,(3,3)), y2=_complex_matrix('y2',self.y2,(3,3)), MF=mf,
            mS1Sq=_finite_real('mS1Sq',self.mS1Sq), mS2Sq=_finite_real('mS2Sq',self.mS2Sq),
            lambdaS1=_finite_real('lambdaS1',self.lambdaS1),lambdaS2=_finite_real('lambdaS2',self.lambdaS2),
            lambdaH1=_finite_real('lambdaH1',self.lambdaH1),lambdaH2=_finite_real('lambdaH2',self.lambdaH2),
            lambda12=_finite_real('lambda12',self.lambda12),lambdaT3=_finite_complex('lambdaT3',self.lambdaT3),
            **optional_real, **optional_complex, general_couplings=extras)

@dataclass(frozen=True)
class SharedT3UVState:
    mu_gev: float
    representation: T3Representation
    sm: SMNumericalState
    h: np.ndarray
    MF: np.ndarray
    mSSq: float
    lambdaS: float
    lambda3: float
    lambda4: float
    lambda5: float

    def validated(self) -> 'SharedT3UVState':
        rep = self.representation.validated()
        if not rep.shared_scalar:
            raise ValueError('SharedT3UVState requires representation.shared_scalar=True.')
        mf = _complex_matrix('MF',self.MF,(3,3))
        if not np.allclose(mf,mf.T,rtol=1e-10,atol=1e-14):
            raise ValueError('MF must be complex symmetric in the supported shared-scalar models.')
        return SharedT3UVState(
            mu_gev=_positive_scale(self.mu_gev),representation=rep,sm=self.sm.validated(),
            h=_complex_matrix('h',self.h,(3,3)),MF=mf,mSSq=_finite_real('mSSq',self.mSSq),
            lambdaS=_finite_real('lambdaS',self.lambdaS),lambda3=_finite_real('lambda3',self.lambda3),
            lambda4=_finite_real('lambda4',self.lambda4),lambda5=_finite_real('lambda5',self.lambda5))


# Scalar-only EFT1 state (all heavy fermions removed).
@dataclass(frozen=True)
class T3IntermediateScalarState:
    mu_gev: float
    representation: T3Representation
    sm: SMNumericalState
    mS1Sq: float
    mS2Sq: float
    lambdaS1: float
    lambdaS2: float
    lambdaH1: float
    lambdaH2: float
    lambda12: float
    lambdaT3: complex
    lambdaH1Adj: float | None = None
    lambdaH2Adj: float | None = None
    lambdaS1Adj: float | None = None
    lambdaS2Adj: float | None = None
    lambda12Adj: float | None = None
    lambda12Cross: float | None = None
    lambdaHHdagS2S2: complex | None = None
    lambdaHHdagS1barS1bar: complex | None = None
    lambdaS1bar2S2bar2: complex | None = None
    lambdaS1barS2S2bar2: complex | None = None
    lambdaS1S1bar2S2bar: complex | None = None
    lambdaHHdagS1barS2barCross: complex | None = None
    general_couplings: Mapping[str, Any] = field(default_factory=dict)

    def validated(self) -> "T3IntermediateScalarState":
        rep = self.representation.validated()
        if rep.shared_scalar:
            raise ValueError("Use SharedT3IntermediateScalarState for shared scalars")
        is_doublet = rep.d_s1 == rep.d_s2 == 2 and rep.alpha == -1
        real_required = {'lambdaH1Adj':rep.d_s1>1,'lambdaH2Adj':rep.d_s2>1,
            'lambdaS1Adj':rep.d_s1==3,'lambdaS2Adj':rep.d_s2==3,
            'lambda12Adj':rep.d_s1>1 and rep.d_s2>1,
            'lambda12Cross':rep.d_s1==3 and rep.d_s2==3}
        complex_required = ('lambdaHHdagS2S2','lambdaHHdagS1barS1bar',
            'lambdaS1bar2S2bar2','lambdaS1barS2S2bar2','lambdaS1S1bar2S2bar',
            'lambdaHHdagS1barS2barCross')
        real_optionals = {k:_require_optional_real(k,getattr(self,k),required=req)
            for k,req in real_required.items()}
        complex_optionals = {k:_require_optional_complex(k,getattr(self,k),required=is_doublet)
            for k in complex_required}
        extras = {}
        for key,value in self.general_couplings.items():
            if not isinstance(key,str) or not (key.startswith('lambdaT3GeneralQ') or
                key in ('muT3GeneralS1Sq','muT3GeneralS2Sq','muT3GeneralS1S2')):
                raise ValueError(f"Not an EFT1 general scalar coupling: {key!r}")
            extras[key] = spec_for(key).validate(value)
        return T3IntermediateScalarState(
            mu_gev=_positive_scale(self.mu_gev), representation=rep, sm=self.sm.validated(),
            mS1Sq=_finite_real('mS1Sq',self.mS1Sq),mS2Sq=_finite_real('mS2Sq',self.mS2Sq),
            lambdaS1=_finite_real('lambdaS1',self.lambdaS1),
            lambdaS2=_finite_real('lambdaS2',self.lambdaS2),
            lambdaH1=_finite_real('lambdaH1',self.lambdaH1),
            lambdaH2=_finite_real('lambdaH2',self.lambdaH2),
            lambda12=_finite_real('lambda12',self.lambda12),
            lambdaT3=_finite_complex('lambdaT3',self.lambdaT3),
            **real_optionals,**complex_optionals,general_couplings=extras)

@dataclass(frozen=True)
class SharedT3IntermediateScalarState:
    mu_gev: float
    representation: T3Representation
    sm: SMNumericalState
    mSSq: float
    lambdaS: float
    lambda3: float
    lambda4: float
    lambda5: float
    def validated(self) -> "SharedT3IntermediateScalarState":
        rep=self.representation.validated()
        if not rep.shared_scalar: raise ValueError('Shared scalar representation required')
        return SharedT3IntermediateScalarState(
            mu_gev=_positive_scale(self.mu_gev),representation=rep,sm=self.sm.validated(),
            mSSq=_finite_real('mSSq',self.mSSq),lambdaS=_finite_real('lambdaS',self.lambdaS),
            lambda3=_finite_real('lambda3',self.lambda3),lambda4=_finite_real('lambda4',self.lambda4),
            lambda5=_finite_real('lambda5',self.lambda5))
T3EFT1State=T3IntermediateScalarState
SharedT3EFT1State=SharedT3IntermediateScalarState

from dataclasses import dataclass
from typing import Literal, Any, Mapping
import numpy as np

BlockKind = Literal['real_scalar','complex_scalar','complex_matrix']
@dataclass(frozen=True)
class VectorBlock:
    name: str
    kind: BlockKind
    start: int
    stop: int
    shape: tuple[int,...] = ()
    @property
    def size(self) -> int: return self.stop-self.start

@dataclass(frozen=True)
class StateVectorLayout:
    representation: T3Representation
    reference_mu_gev: float
    shared_scalar: bool
    blocks: tuple[VectorBlock,...]
    @property
    def size(self) -> int: return self.blocks[-1].stop if self.blocks else 0
    def block(self, name: str) -> VectorBlock:
        matching = [b for b in self.blocks if b.name == name]
        if len(matching) != 1:
            raise KeyError(f'Expected exactly one vector block named {name!r}, found {len(matching)}.')
        return matching[0]
    @property
    def names(self) -> tuple[str,...]: return tuple(b.name for b in self.blocks)

class _VectorBuilder:
    def __init__(self) -> None:
        self.values: list[np.ndarray] = []
        self.blocks: list[VectorBlock] = []
        self.offset = 0
    def _append(self,name: str,kind: BlockKind,data: np.ndarray,shape: tuple[int,...]) -> None:
        if any(b.name == name for b in self.blocks):
            raise ValueError(f'Duplicate ODE state name: {name}')
        stop=self.offset+int(data.size)
        self.values.append(data)
        self.blocks.append(VectorBlock(name,kind,self.offset,stop,shape))
        self.offset=stop
    def add_real_scalar(self,name: str,value: float) -> None:
        self._append(name,'real_scalar',np.asarray([float(value)]),())
    def add_complex_scalar(self,name: str,value: complex) -> None:
        z=complex(value)
        self._append(name,'complex_scalar',np.asarray([z.real,z.imag]),())
    def add_complex_matrix(self,name: str,value: np.ndarray) -> None:
        m=np.asarray(value,dtype=complex)
        self._append(name,'complex_matrix',np.concatenate([m.real.reshape(-1),m.imag.reshape(-1)]),m.shape)
    def finish(self,*,representation: T3Representation,reference_mu_gev: float,shared_scalar: bool) -> tuple[np.ndarray,StateVectorLayout]:
        vector=np.concatenate(self.values) if self.values else np.empty(0,dtype=float)
        return vector,StateVectorLayout(representation,float(reference_mu_gev),shared_scalar,tuple(self.blocks))

def _pack_sm(builder: _VectorBuilder, sm: SMNumericalState) -> None:
    for name in ('gY','g2','g3'): builder.add_real_scalar(name,getattr(sm,name))
    for name in ('yu','yd','ye'): builder.add_complex_matrix(name,getattr(sm,name))
    builder.add_real_scalar('lambdaH',sm.lambdaH)

def pack_uv_state(state: T3UVState | SharedT3UVState) -> tuple[np.ndarray,StateVectorLayout]:
    validated=state.validated()
    b=_VectorBuilder()
    _pack_sm(b,validated.sm)
    if isinstance(validated,T3UVState):
        for name in ('y1','y2','MF'): b.add_complex_matrix(name,getattr(validated,name))
        for name in ('mS1Sq','mS2Sq','lambdaS1','lambdaS2','lambdaH1','lambdaH2','lambda12'):
            b.add_real_scalar(name,getattr(validated,name))
        b.add_complex_scalar('lambdaT3',validated.lambdaT3)
        for name in ('lambdaH1Adj','lambdaH2Adj','lambdaS1Adj','lambdaS2Adj','lambda12Adj','lambda12Cross'):
            value=getattr(validated,name)
            if value is not None: b.add_real_scalar(name,value)
        for name in ('lambdaHHdagS2S2','lambdaHHdagS1barS1bar','lambdaS1bar2S2bar2',
                     'lambdaS1barS2S2bar2','lambdaS1S1bar2S2bar','lambdaHHdagS1barS2barCross'):
            value=getattr(validated,name)
            if value is not None: b.add_complex_scalar(name,value)
        for name,value in sorted(validated.general_couplings.items()):
            kind=spec_for(name).kind
            if kind=='real': b.add_real_scalar(name,value)
            elif kind=='complex': b.add_complex_scalar(name,value)
            elif kind=='matrix': b.add_complex_matrix(name,value)
            else: raise ValueError(f'Unrecognised general coupling type: {name}')
        return b.finish(representation=validated.representation,reference_mu_gev=validated.mu_gev,shared_scalar=False)
    b.add_complex_matrix('h',validated.h)
    b.add_complex_matrix('MF',validated.MF)
    for name in ('mSSq','lambdaS','lambda3','lambda4','lambda5'):
        b.add_real_scalar(name,getattr(validated,name))
    return b.finish(representation=validated.representation,reference_mu_gev=validated.mu_gev,shared_scalar=True)

def _read_real_scalar(vector: np.ndarray,block: VectorBlock) -> float:
    d=vector[block.start:block.stop]
    if block.kind!='real_scalar' or d.size!=1: raise ValueError(f'Invalid real-scalar block for {block.name}.')
    return float(d[0])

def _read_complex_scalar(vector: np.ndarray,block: VectorBlock) -> complex:
    d=vector[block.start:block.stop]
    if block.kind!='complex_scalar' or d.size!=2: raise ValueError(f'Invalid complex-scalar block for {block.name}.')
    return complex(float(d[0]),float(d[1]))

def _read_complex_matrix(vector: np.ndarray,block: VectorBlock) -> np.ndarray:
    if block.kind!='complex_matrix' or len(block.shape)!=2:
        raise ValueError(f'Invalid complex-matrix block for {block.name}.')
    n=int(np.prod(block.shape));d=vector[block.start:block.stop]
    if d.size!=2*n: raise ValueError(f'Block {block.name} has {d.size} entries; expected {2*n}.')
    return d[:n].reshape(block.shape)+1j*d[n:].reshape(block.shape)

def _check_vector(vector: np.ndarray,layout: StateVectorLayout) -> np.ndarray:
    v=np.asarray(vector,dtype=float)
    if v.ndim!=1: raise ValueError('State vector must be one-dimensional.')
    if v.size!=layout.size: raise ValueError(f'State vector has length {v.size}; layout expects {layout.size}.')
    if not np.all(np.isfinite(v)): raise ValueError('State vector contains non-finite entries.')
    return v

def unpack_uv_state(vector: np.ndarray,layout: StateVectorLayout,*,mu_gev: float | None=None) -> T3UVState | SharedT3UVState:
    v=_check_vector(vector,layout)
    blocks={b.name:b for b in layout.blocks}
    def real(name: str) -> float: return _read_real_scalar(v,blocks[name])
    def cscalar(name: str) -> complex: return _read_complex_scalar(v,blocks[name])
    def cmatrix(name: str) -> np.ndarray: return _read_complex_matrix(v,blocks[name])
    sm=SMNumericalState(gY=real('gY'),g2=real('g2'),g3=real('g3'),lambdaH=real('lambdaH'),
                        yu=cmatrix('yu'),yd=cmatrix('yd'),ye=cmatrix('ye'))
    scale=layout.reference_mu_gev if mu_gev is None else float(mu_gev)
    if layout.shared_scalar:
        return SharedT3UVState(mu_gev=scale,representation=layout.representation,sm=sm,
            h=cmatrix('h'),MF=cmatrix('MF'),mSSq=real('mSSq'),lambdaS=real('lambdaS'),
            lambda3=real('lambda3'),lambda4=real('lambda4'),lambda5=real('lambda5')).validated()
    optional_real_names=('lambdaH1Adj','lambdaH2Adj','lambdaS1Adj','lambdaS2Adj','lambda12Adj','lambda12Cross')
    optional_complex_names=('lambdaHHdagS2S2','lambdaHHdagS1barS1bar','lambdaS1bar2S2bar2',
                            'lambdaS1barS2S2bar2','lambdaS1S1bar2S2bar','lambdaHHdagS1barS2barCross')
    optional_real={name:real(name) if name in blocks else None for name in optional_real_names}
    optional_complex={name:cscalar(name) if name in blocks else None for name in optional_complex_names}
    base_names={'gY','g2','g3','yu','yd','ye','lambdaH','y1','y2','MF','mS1Sq','mS2Sq',
                'lambdaS1','lambdaS2','lambdaH1','lambdaH2','lambda12','lambdaT3'}
    base_names.update(optional_real_names);base_names.update(optional_complex_names)
    extra={}
    for name,block in blocks.items():
        if name not in base_names:
            if block.kind=='real_scalar':extra[name]=real(name)
            elif block.kind=='complex_scalar':extra[name]=cscalar(name)
            elif block.kind=='complex_matrix':extra[name]=cmatrix(name)
            else:raise ValueError(f'Unknown ODE block kind for {name}')
    return T3UVState(mu_gev=scale,representation=layout.representation,sm=sm,
        y1=cmatrix('y1'),y2=cmatrix('y2'),MF=cmatrix('MF'),mS1Sq=real('mS1Sq'),mS2Sq=real('mS2Sq'),
        lambdaS1=real('lambdaS1'),lambdaS2=real('lambdaS2'),lambdaH1=real('lambdaH1'),
        lambdaH2=real('lambdaH2'),lambda12=real('lambda12'),lambdaT3=cscalar('lambdaT3'),
        **optional_real,**optional_complex,general_couplings=extra).validated()


# Scalar-only EFT1 vector layout.
IntermediateScalarState=T3IntermediateScalarState|SharedT3IntermediateScalarState
_REAL_OPTIONALS=('lambdaH1Adj','lambdaH2Adj','lambdaS1Adj','lambdaS2Adj','lambda12Adj','lambda12Cross')
_COMPLEX_OPTIONALS=('lambdaHHdagS2S2','lambdaHHdagS1barS1bar','lambdaS1bar2S2bar2',
    'lambdaS1barS2S2bar2','lambdaS1S1bar2S2bar','lambdaHHdagS1barS2barCross')

def pack_intermediate_scalar_state(state:IntermediateScalarState)->tuple[np.ndarray,StateVectorLayout]:
    state=state.validated();b=_VectorBuilder();_pack_sm(b,state.sm)
    if isinstance(state,SharedT3IntermediateScalarState):
        for n in ('mSSq','lambdaS','lambda3','lambda4','lambda5'):
            b.add_real_scalar(n,getattr(state,n))
    else:
        for n in ('mS1Sq','mS2Sq','lambdaS1','lambdaS2','lambdaH1','lambdaH2','lambda12'):
            b.add_real_scalar(n,getattr(state,n))
        b.add_complex_scalar('lambdaT3',state.lambdaT3)
        for n in _REAL_OPTIONALS:
            v=getattr(state,n)
            if v is not None:b.add_real_scalar(n,v)
        for n in _COMPLEX_OPTIONALS:
            v=getattr(state,n)
            if v is not None:b.add_complex_scalar(n,v)
        for n,v in sorted(state.general_couplings.items()):
            b.add_complex_scalar(n,v)
    return b.finish(representation=state.representation,reference_mu_gev=state.mu_gev,
        shared_scalar=state.representation.shared_scalar)

def unpack_intermediate_scalar_state(vector:np.ndarray,layout:StateVectorLayout,*,mu_gev:float|None=None)->IntermediateScalarState:
    vector=_check_vector(vector,layout); blocks={b.name:b for b in layout.blocks}
    def real(n):return _read_real_scalar(vector,blocks[n])
    def comp(n):return _read_complex_scalar(vector,blocks[n])
    def mat(n):return _read_complex_matrix(vector,blocks[n])
    sm=SMNumericalState(gY=real('gY'),g2=real('g2'),g3=real('g3'),lambdaH=real('lambdaH'),
        yu=mat('yu'),yd=mat('yd'),ye=mat('ye'))
    scale=layout.reference_mu_gev if mu_gev is None else float(mu_gev)
    if layout.shared_scalar:
        return SharedT3IntermediateScalarState(mu_gev=scale,representation=layout.representation,
            sm=sm,**{n:real(n) for n in ('mSSq','lambdaS','lambda3','lambda4','lambda5')}).validated()
    extra={}
    for n in blocks:
        if n.startswith('lambdaT3GeneralQ') or n in ('muT3GeneralS1Sq','muT3GeneralS2Sq','muT3GeneralS1S2'):
            extra[n]=comp(n)
    return T3IntermediateScalarState(mu_gev=scale,representation=layout.representation,sm=sm,
        **{n:real(n) for n in ('mS1Sq','mS2Sq','lambdaS1','lambdaS2','lambdaH1','lambdaH2','lambda12')},
        lambdaT3=comp('lambdaT3'),
        **{n:real(n) if n in blocks else None for n in _REAL_OPTIONALS},
        **{n:comp(n) if n in blocks else None for n in _COMPLEX_OPTIONALS},
        general_couplings=extra).validated()
EFT1State=IntermediateScalarState
pack_eft1_state=pack_intermediate_scalar_state
unpack_eft1_state=unpack_intermediate_scalar_state


# Map validated one-loop beta values to any state-vector layout.
LOOP_FACTOR = 16.0 * np.pi**2

# Numerical cancellation in complex-valued intermediate expressions can leave
# a tiny imaginary residue in a beta for a mathematically real parameter.
# Accept only residues negligible relative to the beta's real magnitude.
REAL_BETA_IMAG_ATOL = 1.0e-11
REAL_BETA_IMAG_RTOL = 1.0e-12


def _finite_real_scalar(name: str, value: Any) -> float:
    """Return one finite real beta value, rejecting genuine complex betas."""
    if np.ndim(value) != 0:
        raise ValueError(f"Beta {name} must be a scalar.")

    result = complex(value)

    if not (np.isfinite(result.real) and np.isfinite(result.imag)):
        raise ValueError(f"Beta {name} must be finite.")

    tolerance = REAL_BETA_IMAG_ATOL + REAL_BETA_IMAG_RTOL * abs(result.real)
    if abs(result.imag) > tolerance:
        raise ValueError(
            f"Beta {name} must be real for a real state variable; "
            f"got imaginary part {result.imag} "
            f"(allowed roundoff {tolerance})."
        )

    return float(result.real)


def _finite_complex_scalar(name: str, value: Any) -> complex:
    """Return one finite complex beta value."""
    if np.ndim(value) != 0:
        raise ValueError(f"Beta {name} must be a scalar.")

    result = complex(value)

    if not (np.isfinite(result.real) and np.isfinite(result.imag)):
        raise ValueError(f"Beta {name} must be finite.")

    return result


def _finite_complex_matrix(
    name: str,
    value: Any,
    shape: tuple[int, ...],
) -> np.ndarray:
    """Return one finite matrix-valued beta with exactly the layout shape."""
    matrix = np.asarray(value, dtype=complex)

    if matrix.shape != shape:
        raise ValueError(
            f"Beta {name} must have shape {shape}, got {matrix.shape}."
        )

    if not np.all(np.isfinite(matrix.real)) or not np.all(
        np.isfinite(matrix.imag)
    ):
        raise ValueError("Beta {name} must contain only finite entries.".format(name=name))

    return matrix


def _pack_beta_block(
    block: VectorBlock,
    value: Any,
) -> np.ndarray:
    """Pack one evaluated beta into the matching real-vector block."""

    if block.kind == "real_scalar":
        return np.asarray(
            [_finite_real_scalar(block.name, value)],
            dtype=float,
        )

    if block.kind == "complex_scalar":
        z = _finite_complex_scalar(block.name, value)
        return np.asarray([z.real, z.imag], dtype=float)

    if block.kind == "complex_matrix":
        matrix = _finite_complex_matrix(
            block.name,
            value,
            block.shape,
        )
        return np.concatenate(
            [
                matrix.real.reshape(-1),
                matrix.imag.reshape(-1),
            ]
        )

    raise ValueError(
        f"Unsupported vector block kind {block.kind!r} for {block.name}."
    )


def validate_beta_keys(
    beta_values: Mapping[str, Any],
    layout: StateVectorLayout,
    *,
    allow_extra: bool = False,
) -> None:
    """Require complete beta coverage of the numerical state layout.

    The current UV ODE state is defined by ``StateVectorLayout``. Every block
    must therefore have exactly one evaluated beta before an ODE derivative can
    be built. Extra keys are rejected by default so a mismatch between RGBeta
    export and numerical state cannot be silently ignored.
    """

    expected = set(layout.names)
    supplied = set(beta_values)

    missing = sorted(expected.difference(supplied))
    extra = sorted(supplied.difference(expected))

    if missing:
        raise ValueError(
            "Evaluated beta dictionary is missing state variables: "
            + ", ".join(missing)
        )

    if extra and not allow_extra:
        raise ValueError(
            "Evaluated beta dictionary contains variables absent from the "
            "state layout: "
            + ", ".join(extra)
        )


def beta_values_to_derivative(
    beta_values: Mapping[str, Any],
    layout: StateVectorLayout,
    *,
    divide_by_loop_factor: bool = True,
    allow_extra: bool = False,
) -> np.ndarray:
    """Return ``dy/dln(mu)`` in the exact layout used by ``pack_uv_state``.

    Parameters
    ----------
    beta_values:
        Evaluated one-loop beta functions keyed by RGBeta coupling name.

        By default these are assumed to obey

            16*pi^2 dX/dln(mu) = beta_X^(1).

    layout:
        State-vector layout returned by ``pack_uv_state``.

    divide_by_loop_factor:
        If True (default), divide the packed one-loop beta vector by
        ``16*pi^2``. Set False only for an evaluator that already returns the
        physical derivative ``dX/dln(mu)``.

    allow_extra:
        Whether keys not present in the current state layout may be ignored.

    Returns
    -------
    numpy.ndarray
        A finite one-dimensional real derivative vector with length
        ``layout.size``.
    """

    validate_beta_keys(
        beta_values,
        layout,
        allow_extra=allow_extra,
    )

    derivative = np.empty(layout.size, dtype=float)

    for block in layout.blocks:
        packed = _pack_beta_block(
            block,
            beta_values[block.name],
        )

        if packed.size != block.size:
            raise RuntimeError(
                f"Internal beta packing error for {block.name}: "
                f"packed {packed.size} entries, expected {block.size}."
            )

        derivative[block.start:block.stop] = packed

    if divide_by_loop_factor:
        derivative = derivative / LOOP_FACTOR

    if not np.all(np.isfinite(derivative)):
        raise ValueError("Packed ODE derivative contains non-finite entries.")

    return derivative
