"""Conditional evaluation of exported full-general and mixed scalar coefficient sources; source-specific conventions retained."""
from __future__ import annotations
import sys as _v59_sys

from Numerical.matching.mass_basis.FermionMassBasis import _heavy_mass_basis_data
from common.T3Model import MIXED

# GeneralT3MultiModelNeutrinos
# Provisional model-independent numerical evaluation of exported full-general T3 C5.
#
# The symbolic expression determines Yukawa monomials and non-Yukawa couplings.
# Only diagonal real fermion masses and the current Matchete/RGBeta mapping
# assumptions are supported. No claim of certified full-EFT1 matching is made.
import argparse
import ast
import json
import math
import re
import subprocess
import tempfile
from pathlib import Path
import numpy as np
from Numerical.running.SMEFT import SMWeinbergInitialConditions, evolve_sm_weinberg
from Numerical.observables.Neutrinos import numerical_neutrino_mass_matrix
from Numerical.observables.Neutrinos import calculate_neutrino_observables

# Ordered B/C Matchete coefficient compiler (shared with direct reference studies).
ALLOWED_COUPLINGS = {'MF','MSX','MSY','T3MEU11','T3MEU12','T3MEU21','T3MEU22',
                     'lambdaT3','lambdaT3ExtraQ020020I1','lambdaT3ExtraQ020200I1','y1','y2'}


def fail(msg: str) -> None:
    raise ValueError('T3 numerical Matchete C5 fail-closed: '+msg)


def _interpolate_couplings(source: str) -> str:
    """Translate a tiny, checked subset of Mathematica InputForm to Python.

    No eval of the source string or user code. Unknown heads, indices or
    couplings fail closed.  d$$1/d$$2 are external lepton labels; the one
    internal NFlavor index is summed explicitly in evaluate_ordered().
    """
    s=source.strip()
    if not s or len(s)>2_000_000:fail('empty or oversize ordered coefficient')
    for field in ('y1','y2'):
        for external,tag in [('d$$1','a'),('d$$2','b')]:
            key=f'Coupling[{field}, {{Index[{external}, Flavor], Index[d$$1, NFlavor]}}, 0]'
            s=s.replace(f'Bar[{key}]',f'conj({field}{tag})').replace(key,f'{field}{tag}')
    for key in sorted(ALLOWED_COUPLINGS-{'y1','y2'},key=len,reverse=True):
        literal=f'Coupling[{key}, {{}}, 0]'
        s=s.replace('Bar['+literal+']','conj('+key+')').replace(literal,key)
    for head in ('Sqrt','Log'):
        s=s.replace(head+'[',head.lower()+'(')
    s=s.replace(']',')')
    if '[' in s or ']' in s or 'Coupling' in s or 'Bar' in s or 'Index' in s or '$' in s:
        fail('unrecognized Matchete expression/index/coupling; refusing evaluation')
    if any(ch not in '0123456789.+-*/()^ _abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ\n\r\t' for ch in s):
        fail('unsupported characters in Matchete expression')
    s=s.replace('^','**')
    try:
        tree=ast.parse(s,mode='eval')
    except (SyntaxError,MemoryError,RecursionError) as exc:
        raise ValueError('T3 numerical Matchete C5 fail-closed: expression parse failed') from exc
    allowed_vars=ALLOWED_COUPLINGS|{'y1a','y1b','y2a','y2b','hbar'}
    # Explicit safety gate: prohibit source from executing arbitrary Python.
    for node in ast.walk(tree):
        if isinstance(node,(ast.Expression,ast.Load,ast.Add,ast.Sub,ast.Mult,
                            ast.Div,ast.Pow,ast.UAdd,ast.USub,ast.BinOp,
                            ast.UnaryOp,ast.Constant,ast.Call,ast.Name)):
            pass
        else:fail(f'unsupported AST node {type(node).__name__}')
        if isinstance(node,ast.Constant) and (not isinstance(node.value,(int,float)) or isinstance(node.value,bool)):
            fail('unsupported literal')
        if isinstance(node,ast.Name) and node.id not in allowed_vars|{'conj','sqrt','log'}:
            fail('unknown Matchete name: '+node.id)
        if isinstance(node,ast.Call) and (not isinstance(node.func,ast.Name) or
                                          node.func.id not in {'conj','sqrt','log'} or
                                          len(node.args)!=1 or node.keywords):
            fail('unrecognized Mathematica function')
    return s


def compile_coefficient(expr: str):
    checked=_interpolate_couplings(expr)
    return compile(checked,'<checked-Matchete-C5>', 'eval')



YUK = {'y1', 'y2', 'y1Conj', 'y2Conj'}
COUPLING_PATTERN = re.compile(r'Coupling\[([A-Za-z][A-Za-z0-9]*)')

def c(v):
    if isinstance(v, dict) and set(v) == {'real','imag'}:
        return complex(float(v['real']), float(v['imag']))
    return complex(v)

def encoded(v):
    z = c(v)
    return {'real':float(z.real), 'imag':float(z.imag)}

def matrix(v):
    a = np.array([[c(z) for z in row] for row in v], dtype=complex)
    if a.shape != (3,3):
        raise ValueError(f'Expected 3x3 matrix; got {a.shape}')
    return a

def matrix_json(a):
    return [[encoded(z) for z in row] for row in a]

def mass_params(model, eft, kappa):
    m1sq, m2sq = float(eft['mS1Sq']), float(eft['mS2Sq'])
    if min(m1sq,m2sq) <= 0: raise ValueError('Nonpositive scalar mass square')
    vals = {'MS1':math.sqrt(m1sq),'MS2':math.sqrt(m2sq)}
    if model in MIXED: raise ValueError('Mixed scalar S1/S2 mass basis not implemented')
    if kappa is not None:
        if abs(kappa) == 0: raise ValueError('Zero splitting requires analytic degenerate limit')
        if model.split('_')[1] == '-2':
            sq, species = m2sq, '2'
        elif model.split('_')[1] == '+0':
            sq, species = m1sq, '1'
        else:
            raise ValueError('Self-bilinear supplied for model without neutral scalar')
        if sq - 2*abs(kappa) <= 0: raise ValueError('Tachyonic split scalar')
        vals.update({f'T3{species}PlusMass':math.sqrt(sq+2*abs(kappa)),
                     f'T3{species}MinusMass':math.sqrt(sq-2*abs(kappa)),
                     'T3NeutralPhase':encoded(np.exp(-0.5j*np.angle(kappa)))})
    return vals

def kernel_parameters(symbols, model, uv, eft, fmass, *, quartic_override=None,
                      kappa_override=None, strict_mapping=False):
    scalar = mass_params(model, eft, kappa_override)
    result = {'MF':float(fmass), **scalar}
    mapping_assumptions = []
    for name in sorted(symbols-YUK):
        if name in result: continue
        if name in ('MS1','MS2','T3NeutralPhase','T31PlusMass','T31MinusMass',
                    'T32PlusMass','T32MinusMass'):
            raise ValueError(f'Unprovided scalar mass-basis variable {name}')
        if name == 'lambdaT3':
            val = eft.get('lambdaT3',uv.get('lambdaT3'))
        elif name.startswith('lambdaT3ExtraQ'):
            candidate = name.replace('ExtraQ','GeneralQ',1)
            if quartic_override is not None:
                val = quartic_override
                mapping_assumptions.append(f'{name}: explicit benchmark override')
            elif candidate in eft:
                if strict_mapping: raise ValueError(f'Uncertified map {name} -> {candidate}')
                val = eft[candidate]
                mapping_assumptions.append(f'UNCERTIFIED {name} -> {candidate}')
            else: raise ValueError(f'Missing extra quartic {name}: tried {candidate}')
        elif name in eft and not isinstance(eft[name],list):
            val = eft[name]
        elif name in uv and not isinstance(uv[name],list):
            val = uv[name]
        else: raise ValueError(f'Unmapped Matchete parameter {name}')
        if val is None: raise ValueError(f'Missing {name}')
        result[name] = encoded(val) if c(val).imag else float(c(val).real)
    return result, mapping_assumptions

def run(args):
    data = json.loads(args.running_json.read_text(encoding='utf-8-sig'))
    model = data['model']
    if model in MIXED: raise ValueError(f'{model} requires mixed-scalar mass diagonalization')
    coefficient_text = args.coefficient.read_text(encoding='utf-8-sig')
    symbols = set(COUPLING_PATTERN.findall(coefficient_text))
    if not ({'y1','y2'} <= symbols):
        raise ValueError('Coefficient lacks required y1/y2 flavour factors; inspect expression')
    uv,eft = data['uv_at_fermion_threshold'],data['eft1_at_scalar_threshold']
    fmass_matrix = matrix(uv['MF'])
    if not np.allclose(fmass_matrix,np.diag(np.diag(fmass_matrix)),rtol=1e-10,atol=1e-7):
        raise ValueError('Only diagonal fermion masses supported')
    fmass = np.diag(fmass_matrix)
    if np.any(abs(fmass.imag)>1e-7) or np.any(fmass.real<=0):
        raise ValueError('Heavy fermion masses must be positive real')
    missing_y = (symbols & YUK)-set(uv)
    if missing_y: raise ValueError(f'Missing Yukawa arrays: {missing_y}')
    # Only models with an actual matching phase or split-mass variable need kappa.
    has_split = any(s.startswith(('T31PlusMass','T32PlusMass')) for s in symbols)
    kappa = complex(args.kappa_real,args.kappa_imag) if args.kappa_real is not None else None
    if has_split and kappa is None:
        # The proposed naming relation is not yet certified.
        if not args.use_running_bilinear:
            raise ValueError('Split-mass coefficient: provide --use-running-bilinear or --kappa-real')
        val = eft.get('muT3GeneralS2Sq' if model.endswith('-2') else 'muT3GeneralS1Sq')
        if val is None: raise ValueError('No running scalar bilinear available')
        kappa = c(val)
    quartic_override = (complex(args.quartic_real,args.quartic_imag)
                        if args.quartic_real is not None else None)
    points = []
    assumptions = []
    for i,m in enumerate(fmass.real):
        params, note = kernel_parameters(symbols,model,uv,eft,m,
                     quartic_override=quartic_override,kappa_override=kappa,
                     strict_mapping=args.strict_mapping)
        points.append({'index':i,'couplings':params})
        assumptions.extend(note)
    with tempfile.TemporaryDirectory() as td:
        inp,out = Path(td)/'points.json',Path(td)/'kernels.json'
        inp.write_text(json.dumps({'points':points,'hbar_value':args.hbar_value,'evaluation_mode':'all'}),encoding='utf-8')
        command = [args.wolframscript,'-file',str(args.evaluator_wl),
                   str(args.coefficient),str(inp),str(out)]
        p = subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        if p.returncode:
            raise RuntimeError(f'Wolfram return code {p.returncode}:\n{p.stdout[-7000:]}')
        result = json.loads(out.read_text(encoding='utf-8'))
    kernels = result['results']
    ys = {y:matrix(uv[y]) for y in symbols & YUK}
    c5 = np.zeros((3,3),dtype=complex)
    channel_info = {}
    for item in kernels:
        if not item['ok']: raise RuntimeError(f'Unresolved kernel: {item}')
        factors = item['factors']
        if len(factors) != 2: raise RuntimeError(f'Unexpected Yukawa factors: {factors}')
        def yvector(factor, idx):
            match = re.fullmatch(r'T3YUK(y1Conj|y2Conj|y1|y2)(Bar|Plain)',factor)
            if not match: raise ValueError(f'Unknown Yukawa marker {factor}')
            arr = ys[match[1]][:,idx]
            return np.conjugate(arr) if match[2]=='Bar' else arr
        i = int(item['index'])
        kernel = complex(item['real'],item['imag'])
        c5 += kernel*np.outer(yvector(factors[0],i),yvector(factors[1],i))
        channel_info.setdefault(item['channel'],[]).append(encoded(kernel))
    asym = float(np.linalg.norm(c5-c5.T)/max(np.linalg.norm(c5),1e-60))
    c5 = (c5+c5.T)/2
    sm = SMWeinbergInitialConditions(gY=float(eft['gY']),g2=float(eft['g2']),
           g3=float(eft['g3']),lambdaH=float(eft['lambdaH']),
           ye=matrix(eft['ye']),yu=matrix(eft['yu']),yd=matrix(eft['yd']),K=c5)
    mu_s=float(data['scales_gev']['S'])
    status='Success'
    errors=[]
    try:
        evolved=evolve_sm_weinberg(sm,mu_s,args.mu_low).K
    except (RuntimeError,ValueError,FloatingPointError) as exc:
        errors.append(str(exc)); evolved=c5
        status='LowEnergyRGEFailed_ThresholdOnly'
    nu=numerical_neutrino_mass_matrix(evolved)
    obs=calculate_neutrino_observables(nu,ordering=args.ordering)
    outdata={'model':model,'status':'ProvisionalDirectMatching_NotFullEFT1',
             'running_input':str(args.running_json),'coefficient':str(args.coefficient),
             'low_energy_rge_status':status,'low_energy_rge_errors':errors,
             'observables_scale_gev':args.mu_low if status=='Success' else mu_s,
             'neutrino_masses_ev':obs.masses_ev.tolist(),
             'delta_m21_sq_ev2':obs.delta_m21_sq_ev2,
             'delta_m31_sq_ev2':obs.delta_m31_sq_ev2,
             'pmns_abs':obs.pmns_abs.tolist(),'takagi_residual':obs.takagi_residual,
             'flavour_unsymmetrized_relative_asymmetry':asym,
             'C5_at_scalar_threshold':matrix_json(c5),
             'C5_at_low_scale':matrix_json(evolved) if status=='Success' else None,
             'numeric_kernels':channel_info,'coupling_mapping_assumptions':sorted(set(assumptions)),
             'mass_basis_kappa':encoded(kappa) if kappa is not None else None,
             'not_certified':['Matchete-RGBeta coupling dictionary','scalar mass basis normalization',
             'EFT1 higher-dimensional Wilson running','flavour-index normalization']}
    args.output_json.parent.mkdir(parents=True,exist_ok=True)
    args.output_json.write_text(json.dumps(outdata,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(model,':',status,'masses [eV]:',obs.masses_ev.tolist(),flush=True)
    return outdata

def parser():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--running-json',type=Path,required=True)
    p.add_argument('--coefficient',type=Path,required=True)
    p.add_argument('--output-json',type=Path,required=True)
    p.add_argument('--evaluator-wl',type=Path,default=Path(__file__).resolve().parents[1] / 'native/matchete/EvaluateC5.wl')
    p.add_argument('--wolframscript',default='wolframscript')
    p.add_argument('--kappa-real',type=float)
    p.add_argument('--kappa-imag',type=float,default=0.)
    p.add_argument('--use-running-bilinear',action='store_true')
    p.add_argument('--quartic-real',type=float)
    p.add_argument('--quartic-imag',type=float,default=0.)
    p.add_argument('--strict-mapping',action='store_true')
    p.add_argument('--hbar-value',type=float,default=1.)
    p.add_argument('--mu-low',type=float,default=91.1876)
    p.add_argument('--ordering',default='AUTO',choices=['AUTO','NO','IO'])
    return p

def main():
    run(parser().parse_args());return 0


# GeneralT3FlavourC5
# Exploratory full-general Matchete C5 flavour assembly for NON-mixed T3 models.
#
# Uses the existing validation/native/matchete/EvaluateC5.wl to evaluate every
# quadratic Yukawa monomial of the *full-general* one-generation Matchete C5.
# It does not infer missing matching terms or substitute restricted C5 kernels.
# The UV Yukawa matrices are transformed into the existing heavy-fermion mass
# basis; channel flavour tensors are summed before final Majorana symmetrisation.
#
# This is one-scale provisional C5, not fermion-first sequential EFT matching.
from dataclasses import dataclass
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile
from typing import Any, Mapping

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
EVALUATOR_WL = Path(__file__).resolve().parents[1] / 'native/matchete/EvaluateC5.wl'
SELF = frozenset(('A_-2', 'A_+0', 'D_-2', 'D_+0', 'E_-2', 'E_+0'))
MARKER = re.compile(r'^T3YUK(y1Conj|y2Conj|y1|y2)(Bar|Plain)$')


def _require(condition: bool, reason: str) -> None:
    if not condition:
        raise ValueError('Full-general flavour C5: ' + reason)


def _raw_matrix(raw: Any, name: str) -> np.ndarray:
    value = np.asarray(raw, dtype=complex)
    _require(value.shape == (3, 3) and np.isfinite(value.real).all()
             and np.isfinite(value.imag).all(), name + ' must be finite 3x3')
    return value


def _diagonal_positive_identity_right_rotation(uv_state: Any,
                                              basis: Any) -> np.ndarray:
    """Fill an absent vectorlike right SVD matrix only in the verified identity case.

    FinalC5TrajectoryAdapter._heavy_mass_basis_data has a fast path for already
    diagonal, positive, real MF. That path returns the identity left rotation
    but right_rotation=None for both Majorana and vectorlike representations.
    The vectorlike right rotation is also the identity in precisely that basis.
    Never silently replace a missing nontrivial SVD rotation with the identity.
    """
    mf = _raw_matrix(uv_state.MF, 'MF')
    diagonal = np.diag(mf)
    _require(np.allclose(mf, np.diag(diagonal), rtol=0.0, atol=1e-7),
             'missing vectorlike right rotation for non-diagonal MF')
    _require(np.allclose(diagonal.imag, 0.0, rtol=0.0, atol=1e-9)
             and bool(np.all(diagonal.real > 0.0)),
             'missing vectorlike right rotation for non-positive-real MF')
    identity = np.eye(3, dtype=complex)
    _require(np.allclose(np.asarray(basis.rotation), identity,
                         rtol=0.0, atol=1e-12),
             'missing vectorlike right rotation with non-identity left rotation')
    _require(np.allclose(np.asarray(basis.masses_gev, dtype=float), diagonal.real,
                         rtol=1e-10, atol=1e-7),
             'missing vectorlike right rotation with nontrivial mass ordering')
    return identity


def prepare_heavy_flavour(uv_state: Any, required: set[str]):
    """Reuse original Takagi/SVD transformations for all allowed channels.

    For an extra conjugate-scalar Yukawa the same heavy chiral leg as its
    parent y1 or y2 is assumed. This extra-vertex assignment is provisional.
    """

    _require({'y1', 'y2'} <= required, 'source must contain both topology Yukawas')
    basis = _heavy_mass_basis_data(
        uv_state, offdiagonal_atol=1e-7, imaginary_atol=1e-9,
        takagi_residual_rtol=1e-8, takagi_residual_atol=1e-7,
    )
    masses = np.asarray(basis.masses_gev, dtype=float)
    _require(masses.shape == (3,) and np.isfinite(masses).all() and (masses > 0).all(),
             'invalid heavy-fermion eigenmasses')
    yukawas = {'y1': _raw_matrix(basis.y1, 'y1'),
               'y2': _raw_matrix(basis.y2, 'y2')}
    extra = uv_state.general_couplings
    right_identity_fallback = False
    for key in sorted(required - {'y1', 'y2'}):
        _require(key in extra, 'matching requires missing UV Yukawa ' + key)
        raw = _raw_matrix(extra[key], key)
        if uv_state.representation.majorana_fermion:
            rotation = basis.rotation
        elif key == 'y1Conj':
            rotation = basis.rotation.conj()
        else:
            if basis.right_rotation is None:
                rotation = _diagonal_positive_identity_right_rotation(uv_state, basis)
                right_identity_fallback = True
            else:
                rotation = basis.right_rotation
        yukawas[key] = raw @ rotation
    return masses, yukawas, {
        'heavy_basis_residual': float(max(basis.takagi_residual, basis.basis_residual)),
        'extra_yukawa_rotation': 'same-heavy-leg-as-parent-assumption'
        if required - {'y1', 'y2'} else 'not-applicable',
        'vectorlike_right_rotation_identity_fast_path': right_identity_fallback,
    }


def flavour_c5_from_channels(rows: list[dict], yukawas: Mapping[str, np.ndarray],
                             channels: list[str] | None = None) -> np.ndarray:
    """Keep different Yukawa pairings and complex conjugations independent."""
    _require(isinstance(rows, list) and len(rows) > 0, 'no Matchete channels')
    result = np.zeros((3, 3), dtype=complex)
    seen: set[tuple[int, str]] = set()
    present = set()
    for row in rows:
        _require(isinstance(row, dict) and row.get('ok') is True,
                 'unevaluated or malformed Matchete channel')
        idx = int(row['index'])
        _require(idx in (0, 1, 2), 'heavy flavour index out of range')
        channel = str(row['channel'])
        _require((idx, channel) not in seen, 'duplicated heavy-flavour channel')
        seen.add((idx, channel)); present.add(channel)
        factors = row.get('factors')
        _require(isinstance(factors, list) and len(factors) == 2,
                 'channel does not contain exactly two Yukawa factors')
        vectors = []
        for factor in factors:
            match = MARKER.fullmatch(str(factor))
            _require(match is not None, 'unrecognised Yukawa marker ' + str(factor))
            name, conjugation = match.groups()
            _require(name in yukawas, 'missing Yukawa matrix ' + name)
            matrix = _raw_matrix(yukawas[name], name)
            v = matrix[:, idx]
            vectors.append(np.conjugate(v) if conjugation == 'Bar' else v)
        coefficient = complex(float(row['real']), float(row['imag']))
        _require(math.isfinite(coefficient.real) and math.isfinite(coefficient.imag),
                 'non-finite numeric kernel')
        result += coefficient * np.outer(*vectors)
    if channels is not None:
        _require(set(channels) == present, 'Matchete channel inventory not fully evaluated')
        expected = {(r, channel) for r in range(3) for channel in channels}
        _require(seen == expected, 'Matchete channel/heavy-flavour grid incomplete')
    result = (result + result.T) / 2  # Majorana, NOT Hermitian conjugation.
    _require(np.isfinite(result.real).all() and np.isfinite(result.imag).all(),
             'nonfinite assembled C5')
    return result


def validate_real_self_bilinear(model: str, value: complex) -> complex:
    """Accept a signed REAL self-bilinear, never an unimplemented complex phase.

    The fixed Matchete mass basis is S=(S_minus+i S_plus)/sqrt(2), with
    m_minus^2=m_S^2-2 Re(mu^2) and m_plus^2=m_S^2+2 Re(mu^2).
    Tiny imaginary floating-point noise may be discarded at the same relative
    tolerance as the original positive-real-only implementation.
    """
    _require(model in SELF, 'self-bilinear model not supported: ' + str(model))
    kappa = complex(value)
    _require(math.isfinite(kappa.real) and math.isfinite(kappa.imag),
             'nonfinite self-bilinear at scalar threshold')
    tol = 1e-10 * max(1.0, abs(kappa))
    _require(abs(kappa.imag) <= tol,
             f'{model}: complex self-bilinear phase unsupported; '
             f'evolved mu2={kappa.real:.17g}{kappa.imag:+.17g}j GeV^2 '
             f'(imaginary tolerance {tol:.3g} GeV^2)')
    _require(kappa.real != 0.0,
             f'{model}: zero self-bilinear requires the degenerate-mass limit')
    return complex(kappa.real, 0.0)


def signed_real_mass_basis_parameters(model: str, parameters: dict,
                                       kappa: complex, *,
                                       coefficient_symbols: set[str] | None = None) -> dict:
    """Map |mu2|-ordered mass parameters to the FIXED real-field convention.

    GeneralT3MultiModelNeutrinos.mass_params() returns masses ordered by
    absolute kappa, while Lagrangian/matching/MassBasis.wl fixes the *fields*, not
    mass ordering. For negative real kappa, exchange the numerical masses of
    the + and - labelled Matchete fields. Yukawas and quartics are untouched.
    """
    kappa = validate_real_self_bilinear(model, kappa)
    result = dict(parameters)
    if kappa.real < 0:
        _require(not coefficient_symbols or 'T3NeutralPhase' not in coefficient_symbols,
                 f'{model}: coefficient contains T3NeutralPhase; negative-real '
                 'basis change requires an explicit phase derivation')
        species = '2' if model.endswith('-2') else '1'
        plus = f'T3{species}PlusMass'
        minus = f'T3{species}MinusMass'
        _require(plus in result and minus in result,
                 f'{model}: split scalar mass symbols are missing')
        result[plus], result[minus] = result[minus], result[plus]
        # The matching source is a fixed real-field basis; a phase imported
        # from mass_params' *positive-kappa* ordering is not used here.
        if 'T3NeutralPhase' in result:
            result['T3NeutralPhase'] = 1.0
    return result


@dataclass
class GeneralT3FlavourC5:
    """Callable with the same evaluate(uv_state, eft_state) API as old C5 kernels."""

    model: str
    coefficient_path: Path
    wolframscript: str = 'wolframscript'
    hbar_value: float = 1 / (16 * math.pi**2)
    timeout_sec: int = 240

    def __post_init__(self):
        self.coefficient_path = Path(self.coefficient_path)
        _require(self.model not in MIXED, 'mixed B/C requires its mass-eigenstate matching')
        _require(self.coefficient_path.is_file(), 'missing full-general Matchete expression ' +
                 str(self.coefficient_path))
        _require(EVALUATOR_WL.is_file(), 'missing Wolfram channel evaluator')
        _require(self.hbar_value > 0 and math.isfinite(self.hbar_value), 'invalid hbar')
        source = self.coefficient_path.read_text(encoding='utf-8-sig')
        self.symbols = set(COUPLING_PATTERN.findall(source))
        self.required_yukawas = self.symbols & YUK
        _require({'y1', 'y2'} <= self.required_yukawas,
                 'full-general matched coefficient lacks y1 or y2')
        self.last_diagnostics: dict = {}

    def evaluate(self, uv_state: Any, eft_state: Any) -> np.ndarray:
        from Numerical.Pipeline import _state_values

        masses, yukawas, basis_diagnostics = prepare_heavy_flavour(
            uv_state, self.required_yukawas)
        uv = _state_values(uv_state)
        eft = _state_values(eft_state)
        needed_splitting = any(s in self.symbols for s in
                               ('T31PlusMass','T31MinusMass',
                                'T32PlusMass','T32MinusMass','T3NeutralPhase'))
        kappa = None
        if needed_splitting:
            source = ('muT3GeneralS2Sq' if self.model.endswith('-2')
                      else 'muT3GeneralS1Sq')
            _require(source in eft, 'no running scalar splitting for ' + source)
            kappa = complex(eft[source]['real'], eft[source]['imag']) if isinstance(
                eft[source], dict) else complex(eft[source])
            if self.model in SELF:
                kappa = validate_real_self_bilinear(self.model, kappa)
        points = []
        mappings: list[str] = []
        for i, mf in enumerate(masses):
            scalars, notes = kernel_parameters(
                self.symbols, self.model, uv, eft, mf,
                kappa_override=kappa, strict_mapping=False)
            if needed_splitting and self.model in SELF:
                scalars = signed_real_mass_basis_parameters(
                    self.model, scalars, kappa, coefficient_symbols=self.symbols)
            points.append({'index': i, 'couplings': scalars})
            mappings.extend(notes)
        with tempfile.TemporaryDirectory(prefix='t3_general_c5_') as temp:
            inputs = Path(temp) / 'points.json'
            outputs = Path(temp) / 'channels.json'
            inputs.write_text(json.dumps({'points': points, 'evaluation_mode': 'all',
                                          'hbar_value': self.hbar_value}),
                              encoding='utf-8')
            command = [self.wolframscript, '-file', str(EVALUATOR_WL),
                       str(self.coefficient_path), str(inputs), str(outputs)]
            proc = subprocess.run(command, cwd=ROOT, capture_output=True,
                                  text=True, timeout=self.timeout_sec, check=False)
            if proc.returncode or not outputs.is_file():
                raise RuntimeError('Full-general Matchete C5 channel evaluation failed '
                                   f'({proc.returncode}): ' +
                                   (proc.stdout + proc.stderr)[-3000:])
            payload = json.loads(outputs.read_text(encoding='utf-8-sig'))
        raw_rows = payload.get('results')
        channels = payload.get('channels')
        _require(isinstance(channels, list) and bool(channels),
                 'no channel inventory from Wolfram')
        c5 = flavour_c5_from_channels(raw_rows, yukawas, channels)
        self.last_diagnostics = {
            'matching_kind': 'full-general-Matchete-one-scale-Yukawa-channels',
            'self_bilinear_real_mass_basis_candidate': self.model in SELF,
            'self_bilinear_signed_real_mass_labels': self.model in SELF,
            'self_bilinear_negative_real_mu2': bool(
                kappa is not None and self.model in SELF and kappa.real < 0),
            'self_bilinear_mu2_at_scalar_threshold_gev2': (
                {'real': float(kappa.real), 'imag': float(kappa.imag)}
                if kappa is not None and self.model in SELF else None),
            'matched_yukawas': sorted(self.required_yukawas),
            'n_yukawa_channels': len(channels),
            'channels': channels,
            'quartic_basis_mapping_assumptions': sorted(set(mappings)),
            'hbar_value': self.hbar_value,
            **basis_diagnostics,
            'sequential_eft_wilson_matching_performed': False,
            'physical_general_c5_certified': False,
        }
        return c5


# GeneralT3MixedFlavourC5
# Provisional one-scale mass-eigenstate C5 for ordinary T3 B(-1)/C(-1).
#
# Uses the EXISTING saved Matchete ordered coefficient and its existing checked
# InputForm compiler, RGBeta running parameters and mixed-doublet diagonaliser.
# The Stage23/26 conditional map Matchete quartic = -RGBeta quartic is a
# DECLARED ASSUMPTION, not an established physical field-basis dictionary.
#
# Nothing in this module implements fermion-first EFT1 Wilson matching, EFT1
# Wilson anomalous dimensions, scalar-threshold subtraction/counterterms or
# full sequential EFT matching. Outputs must not be labelled physical predictions.
from dataclasses import dataclass, field
from hashlib import sha256
import json
import math
from pathlib import Path
import re
from typing import Any

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SOURCE = ROOT / "output/general_t3_mass_eigen_matchete/one_loop_probe"
STEMS = {"B_-1": "B_m1_final", "C_-1": "C_m1_final"}
DIRECT_RGBETA_TO_MAT = {
    "lambdaHHdagS2S2": "lambdaT3ExtraQ020020I1",
    "lambdaHHdagS1barS1bar": "lambdaT3ExtraQ020200I1",
}
SIGNED_MAP = -1


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError("General B/C mixed C5: " + message)


def _complex(value: Any, name: str) -> complex:
    z = complex(value)
    require(math.isfinite(z.real) and math.isfinite(z.imag), name + " is nonfinite")
    return z


def _mp(z: Any) -> mp.mpc:
    z = _complex(z, "numeric coefficient")
    return mp.mpc(str(z.real), str(z.imag))


def _source_files(model: str, directory: Path) -> tuple[Path, Path]:
    require(model in STEMS, "only B_-1 and C_-1 are supported")
    stem = STEMS[model]
    return (directory / (stem + "_one_loop_probe_weinberg_ordered_coefficient.inputform.txt"),
            directory / (stem + "_one_loop_probe.json"))


def validate_source(model: str, coefficient: Path, probe: Path) -> dict[str, Any]:
    """Check archived source metadata; do not promote its certificate to a physical map."""
    require(coefficient.is_file() and coefficient.stat().st_size > 0,
            "missing archived ordered Matchete C5: " + str(coefficient))
    require(probe.is_file(), "missing matching provenance: " + str(probe))
    report = json.loads(probe.read_text(encoding="utf-8-sig"))
    expected = {
        "model": model,
        "format": "t3-matchete-native-heavy-mass-eigenbasis-v1",
        "status": "OneLoopDirectSymbolicWeinbergProbePassedNumericalC5Pending",
        "one_loop_match_stage_completed": True,
        "weinberg_extraction_status": "Success",
        "weinberg_holomorphic_term_count": 118,
        "ordered_coefficient_is_canonical_flavour_symmetric_c5": False,
        "physical_matching_performed": False,
        "production_sequential_matching_performed": False,
        "component_basis_map_certified": False,
        "matchete_rgbeta_quartic_normalization_certified": False,
    }
    for key, value in expected.items():
        require(report.get(key) == value and type(report.get(key)) is type(value),
                f"archived probe mismatch for {key}: {report.get(key)!r}")
    require(report.get("weinberg_ordered_coefficient_inputform_file") == coefficient.name,
            "probe does not identify the selected coefficient file")
    require(report.get("mass_basis_ordinary_check_passed") is True and
            report.get("heavy_mass_basis_detailed_check_passed") is True,
            "archived mass-basis check not passed")
    return {"coefficient_sha256": sha256(coefficient.read_bytes()).hexdigest(),
            "probe_sha256": sha256(probe.read_bytes()).hexdigest()}


def map_direct_quartics(eft_state: Any) -> dict[str, complex]:
    """Stage23/26 CONJECTURAL signed map. No identity/renormalization claim."""
    values = {}
    for rgbeta, matchete in DIRECT_RGBETA_TO_MAT.items():
        raw = getattr(eft_state, rgbeta, None)
        require(raw is not None, "EFT1 lacks running quartic " + rgbeta)
        values[matchete] = SIGNED_MAP * _complex(raw, rgbeta)
    return values


def evaluate_ordered_coefficient(code: Any, masses: np.ndarray,
                                 y1: np.ndarray, y2: np.ndarray,
                                 scalar_basis: Any, lambda_t3: complex,
                                 quartics: dict[str, complex]) -> np.ndarray:
    """Sum archived Matchete A5_ij over heavy indices, then C5=A5+A5^T."""
    require(masses.shape == (3,) and np.all(np.isfinite(masses)) and np.all(masses > 0),
            "invalid three-generation heavy masses")
    require(y1.shape == (3, 3) and y2.shape == (3, 3),
            "Yukawas must both be complex 3x3")
    require(np.isfinite(y1).all() and np.isfinite(y2).all(), "nonfinite Yukawas")
    require(not scalar_basis.tachyonic and not scalar_basis.degenerate and
            np.all(np.asarray(scalar_basis.eigenvalues_sq) > 0),
            "nonpositive/degenerate scalar mass eigenvalues")
    require(set(quartics) == set(DIRECT_RGBETA_TO_MAT.values()),
            "missing/unexpected direct quartic keys")
    mp.mp.dps = 45
    U = np.asarray(scalar_basis.U, dtype=complex)
    require(U.shape == (2, 2), "mixed scalar rotation must be 2x2")
    env = {f"T3MEU{i+1}{j+1}": _mp(U[i, j])
           for i in range(2) for j in range(2)}
    env.update({"MSX": mp.mpf(str(math.sqrt(float(scalar_basis.eigenvalues_sq[0])))),
                "MSY": mp.mpf(str(math.sqrt(float(scalar_basis.eigenvalues_sq[1])))),
                "lambdaT3": _mp(lambda_t3),
                "hbar": mp.mpf(1) / (16 * mp.pi**2),
                "conj": mp.conj, "sqrt": mp.sqrt, "log": mp.log})
    env.update({name: _mp(value) for name, value in quartics.items()})
    ordered = np.zeros((3, 3), dtype=complex)
    for i in range(3):
        for j in range(3):
            total = mp.mpc(0)
            for k in range(3):
                local = dict(env, MF=mp.mpf(str(float(masses[k]))),
                             y1a=_mp(y1[i, k]), y1b=_mp(y1[j, k]),
                             y2a=_mp(y2[i, k]), y2b=_mp(y2[j, k]))
                val = eval(code, {"__builtins__": {}}, local)
                require(bool(mp.isfinite(mp.re(val)) and mp.isfinite(mp.im(val))),
                        "nonfinite ordered Matchete kernel")
                total += val
            ordered[i, j] = complex(total)
    result = ordered + ordered.T  # NOT ordered + ordered.conj().T
    require(np.isfinite(result.real).all() and np.isfinite(result.imag).all(),
            "nonfinite final complex C5")
    return result


@dataclass
class GeneralT3MixedFlavourC5:
    model: str
    source_dir: Path = DEFAULT_SOURCE
    hbar_value: float = 1 / (16 * math.pi**2)
    coefficient_path: Path = field(init=False)
    probe_path: Path = field(init=False)
    provenance: dict[str, Any] = field(init=False)
    last_diagnostics: dict[str, Any] = field(init=False, default_factory=dict)

    def __post_init__(self) -> None:
        require(math.isfinite(self.hbar_value) and self.hbar_value > 0,
                "hbar_value must be finite positive")
        require(math.isclose(self.hbar_value, 1 / (16 * math.pi**2),
                             rel_tol=1e-14, abs_tol=0),
                "B/C archived source uses the fixed one-loop factor 1/(16*pi^2)")
        directory = Path(self.source_dir)
        self.coefficient_path, self.probe_path = _source_files(self.model, directory)
        self.provenance = validate_source(self.model, self.coefficient_path, self.probe_path)

    def evaluate(self, uv_state: Any, eft_state: Any) -> np.ndarray:
        from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis

        require(uv_state.representation.majorana_fermion,
                "B/C(-1) requires the neutral Majorana heavy mass basis")
        require(eft_state.representation.alpha == -1,
                "EFT1 representation does not match B/C(-1)")
        mu_sq = eft_state.general_couplings.get("muT3GeneralS1S2")
        require(mu_sq is not None, "missing running general mixed bilinear")
        basis = MixedDoubletMassBasis.build(
            self.model, float(eft_state.mS1Sq), float(eft_state.mS2Sq),
            _complex(mu_sq, "muT3GeneralS1S2"),
        )
        basis.verify()
        require(not basis.tachyonic and not basis.degenerate and
                np.min(basis.eigenvalues_sq) > 0, "invalid scalar eigenmass spectrum")
        heavy = _heavy_mass_basis_data(
            uv_state, offdiagonal_atol=1e-7, imaginary_atol=1e-9,
            takagi_residual_rtol=1e-8, takagi_residual_atol=1e-7,
        )
        source = self.coefficient_path.read_text(encoding="utf-8-sig")
        symbols = set(re.findall(r"Coupling\[([A-Za-z][A-Za-z0-9]*)", source))
        require(symbols == ALLOWED_COUPLINGS,
                "archived Matchete coupling inventory does not match checked evaluator: "
                + repr(sorted(symbols ^ ALLOWED_COUPLINGS)))
        compiled = compile_coefficient(source)
        quartics = map_direct_quartics(eft_state)
        result = evaluate_ordered_coefficient(
            compiled, np.asarray(heavy.masses_gev, dtype=float),
            np.asarray(heavy.y1, dtype=complex), np.asarray(heavy.y2, dtype=complex),
            basis, _complex(eft_state.lambdaT3, "lambdaT3"), quartics,
        )
        self.last_diagnostics = {
            "matching_kind": "B/C mixed-doublet mass-eigenstate-Matchete-one-scale-conditional-signed-map",
            "model": self.model,
            "archived_source": str(self.coefficient_path),
            "source_provenance": self.provenance,
            "heavy_basis_residual": float(max(heavy.takagi_residual, heavy.basis_residual)),
            "heavy_masses_at_F_gev": np.asarray(heavy.masses_gev, dtype=float).tolist(),
            "mixed_scalar_basis": basis.info(),
            "quartic_basis_mapping_assumptions": [
                f"UNCERTIFIED {mat} = -{rgb} (Stage23/26 conditional sign)"
                for rgb, mat in DIRECT_RGBETA_TO_MAT.items()],
            "matchete_rgbeta_quartic_map_certified": False,
            "matchete_rgbeta_mixed_bilinear_map_certified": False,
            "complex_mixed_scalar_bilinear_supported_in_candidate_basis": True,
            "sequential_eft_wilson_matching_performed": False,
            "eft1_wilson_running_performed": False,
            "physical_general_c5_certified": False,
        }
        return result




# RunGeneralT3NumericalC5 independent reference
rungeneralt3numericalc5__doc = 'Numerically evaluate the EXACT uploaded Matchete ordered Weinberg expressions.\n\nExperimental simultaneous all-heavy one-scale result only.  No sequential\nEFT1 matching, parameter fit, or Matchete/RGBeta quartic map certification.\n\nFrom the repository root:\n  python -m validation.matching.NativeCoefficients --all\n  python -m validation.matching.NativeCoefficients --model B_-1 --config tests/fixtures/c5_illustrative.json\n'



import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np

from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis
from Numerical.matching.mass_basis.ScalarMassBasis import matrix_json as rungeneralt3numericalc5__matrix_json


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SOURCE = ROOT / 'output/general_t3_mass_eigen_matchete/one_loop_probe'
DEFAULT_PARAMETERS = ROOT / 'output/general_t3_mass_eigen_matchete'
DEFAULT_OUTPUT = ROOT / 'output/general_t3_numerical_c5_exploratory'
DEFAULT_CONFIG = ROOT / 'tests/fixtures/c5_illustrative.json'
MODELS = {'B_-1': 'B_m1', 'C_-1': 'C_m1'}
STATUS = 'IllustrativeDirectOneScaleC5NumericallyEvaluatedNotPhysicalEFT1'
REFERENCE_FORMAT = 't3-frozen-reference-yukawa-transfer-one-scale-v1'
REFERENCE_STATUS = 'FrozenReferenceYukawaTransferToExperimentalScalarBasisNotPhysicalPrediction'
ALIGNED_FORMAT = 't3-frozen-scalar-diagonal-direct-C5-input-v1'
ALIGNED_STATUS = 'FrozenScalarDiagonalDirectOneScaleC5NotPhysicalEFT1'




def read_json(path: Path) -> dict:
    if not path.is_file():
        fail(f'missing input file {path}')
    data=json.loads(path.read_text(encoding='utf-8'))
    if not isinstance(data,dict):fail(f'not a JSON object: {path}')
    return data


def complex_value(obj: Any, name: str) -> mp.mpc:
    if not isinstance(obj,dict) or set(obj) != {'real','imag'}:fail(f'{name}: complex value requires real and imag')
    try:
        z=mp.mpc(str(obj['real']),str(obj['imag']))
    except (TypeError,ValueError) as exc:raise ValueError(f'{name}: invalid complex number') from exc
    if not(mp.isfinite(z.real) and mp.isfinite(z.imag)):fail(f'{name}: nonfinite')
    return z


def matrix_values(obj: Any, name: str, *, rows: int | None = None):
    if not isinstance(obj,list) or not obj or not all(isinstance(row,list) and row for row in obj):fail(f'{name}: invalid matrix')
    width=len(obj[0]);
    if any(len(row)!=width for row in obj) or (rows is not None and len(obj)!=rows):fail(f'{name}: invalid matrix shape')
    return [[complex_value(x,f'{name}[{i},{j}]') for j,x in enumerate(row)] for i,row in enumerate(obj)]






def _as_array(values):
    return np.array([[complex(z) for z in row] for row in values],dtype=np.complex128)


def _spec_json(z: complex):
    return {'real':float(z.real),'imag':float(z.imag)}


def numerical_model(model: str,config: dict,source_dir: Path,parameters_dir: Path,output_dir: Path,
                    *, scalar_basis_override: MixedDoubletMassBasis | None = None):
    if model not in MODELS:fail('unsupported model')
    stem=MODELS[model]+'_final'
    probe_path=source_dir/(stem+'_one_loop_probe.json')
    coef_path=source_dir/(stem+'_one_loop_probe_weinberg_ordered_coefficient.inputform.txt')
    params_path=parameters_dir/(stem+'_parameters.json')
    report=read_json(probe_path);params=read_json(params_path)
    if (report.get('status')!='OneLoopDirectSymbolicWeinbergProbePassedNumericalC5Pending' or
        report.get('model')!=model or report.get('one_loop_match_stage_completed') is not True or
        report.get('weinberg_extraction_status')!='Success' or
        report.get('weinberg_holomorphic_term_count')!=118 or
        report.get('ordered_coefficient_is_canonical_flavour_symmetric_c5') is not False or
        report.get('physical_matching_performed') is not False or
        report.get('production_sequential_matching_performed') is not False):
        fail(model+': missing/unexpected one-loop source certification')
    if (params.get('model')!=model or params.get('verified_eight_real_mode_hessian') is not True or
        params.get('verified_17_tensor_rotation') is not True):
        fail(model+': mass input certification missing')
    if not coef_path.is_file():fail('missing ordered coefficient '+str(coef_path))
    text=coef_path.read_text(encoding='utf-8')
    used=set(__import__('re').findall(r'Coupling\[([A-Za-z0-9]+)',text))
    if used != ALLOWED_COUPLINGS:fail(f'{model}: unexpected or incomplete symbol set: {sorted(used)}')
    code=compile_coefficient(text)
    if (config.get('format') not in {'t3-illustrative-direct-C5-input-v1', REFERENCE_FORMAT, ALIGNED_FORMAT} or
        config.get('physical_input_certified') is not False or
        config.get('sequential_EFT1') is not False):
        fail('direct one-scale input cannot claim physical certification')
    if config['format']==REFERENCE_FORMAT and (config.get('reference_transfer_only') is not True or
                                              config.get('mass_basis_compatible_with_frozen_reference') is not False):
        fail('reference transfer must explicitly record mass mismatch')
    aligned=config.get('format')==ALIGNED_FORMAT
    if aligned != (scalar_basis_override is not None):
        fail('aligned direct C5 format requires explicit validated scalar mass-basis override')
    if aligned:
        if (config.get('frozen_reference_scalar_diagonals') is not True or
            config.get('quadratic_mixing_is_explicit_scenario') is not True or
            config.get('mass_basis_compatible_with_frozen_reference') is not True or
            config.get('reference_transfer_only') is not False):
            fail('frozen scalar-aligned benchmark missing explicit scenario guard')
        if not isinstance(scalar_basis_override,MixedDoubletMassBasis) or scalar_basis_override.model != model:
            fail('scalar-basis override is not a validated mass basis for the selected model')
        scalar_basis_override.verify()
        if scalar_basis_override.degenerate or scalar_basis_override.tachyonic or np.min(scalar_basis_override.eigenvalues_sq)<=0:
            fail('singular or tachyonic scalar mass basis in frozen benchmark')
        reference= config.get('reference_provenance',{})
        diagonals=reference.get('frozen_scalar_diagonal_masses_squared_gev2')
        if (not isinstance(diagonals,list) or len(diagonals)!=2 or
            not np.allclose(np.diag(scalar_basis_override.A).real,np.asarray(diagonals,dtype=float),rtol=0,atol=1e-8)):
            fail('scalar basis does not reproduce the frozen reference diagonal squared masses')
        mu=reference.get('quadratic_mixing_mu2_gev2')
        if (not isinstance(mu,dict) or set(mu)!={'real','imag'} or
            abs(complex(float(mu['real']),float(mu['imag']))-scalar_basis_override.mu_sq)>1e-8):
            fail('quadratic mixing not equal to explicitly recorded scenario')
    mp.mp.dps=60
    if aligned:
        masses=[float(np.sqrt(x)) for x in scalar_basis_override.eigenvalues_sq]
        u=rungeneralt3numericalc5__matrix_json(scalar_basis_override.U)
    else:
        masses=params.get('heavy_masses_gev',[])
        u=params['unitary_U']
    if not isinstance(masses,list) or len(masses)!=2 or any(float(x)<=0 for x in masses):fail('invalid scalar masses')
    re=u['real'];im=u['imag']
    if len(re)!=2 or any(len(x)!=2 for x in re):fail('invalid mixing U shape')
    u_vars={f'T3MEU{i+1}{j+1}':mp.mpc(str(re[i][j]),str(im[i][j])) for i in range(2) for j in range(2)}
    y1=matrix_values(config.get('y1'), 'y1',rows=3)
    y2=matrix_values(config.get('y2'), 'y2',rows=3)
    if len(y1[0])!=len(y2[0]) or len(y1[0])<1:fail('Yukawa flavour dimensions incompatible')
    if 'fermion_masses_gev' in config:
        raw_masses=config['fermion_masses_gev']
        if not isinstance(raw_masses,list) or len(raw_masses)!=len(y1[0]):
            fail('fermion mass eigenvalue count does not match Yukawa columns')
        try:
            fermion_masses=[mp.mpf(str(v)) for v in raw_masses]
        except (ValueError, TypeError):
            fail('invalid fermion mass eigenvalues')
    else:
        try: common_mass=mp.mpf(str(config['fermion_mass_gev']))
        except (KeyError, ValueError, TypeError): fail('invalid common fermion mass')
        fermion_masses=[common_mass]*len(y1[0])
    if any(not mp.isfinite(m) or m<=0 for m in fermion_masses):
        fail('fermion masses must be finite and strictly positive')
    couplings={x:complex_value(config['quartics'][x],x)
               for x in ('lambdaT3','lambdaT3ExtraQ020020I1','lambdaT3ExtraQ020200I1')}
    env={'MSX':mp.mpf(str(masses[0])),'MSY':mp.mpf(str(masses[1])),
         'hbar':mp.mpf(1)/(16*mp.pi*mp.pi),
         'conj':mp.conj,'sqrt':mp.sqrt,'log':mp.log,**u_vars,**couplings}
    ordered=[[mp.mpc(0) for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            for k in range(len(y1[0])):
                local=dict(env,MF=fermion_masses[k],y1a=y1[i][k],y1b=y1[j][k],y2a=y2[i][k],y2b=y2[j][k])
                try:
                    val=eval(code,{'__builtins__':{}},local)
                except (ZeroDivisionError,OverflowError,ValueError) as exc:
                    raise ValueError(model+': numerical coefficient evaluation failed') from exc
                if not (mp.isfinite(mp.re(val)) and mp.isfinite(mp.im(val))):fail('nonfinite coefficient')
                ordered[i][j]+=val
    # Production RunMatching.wl: C5_ij = A5_ij + A5_ji; do not double-count loop factor.
    canonical=[[ordered[i][j]+ordered[j][i] for j in range(3)] for i in range(3)]
    v=mp.mpf(str(config.get('vev_gev',246.0)))
    if v<=0:fail('vev must be positive')
    mnu=[[-v*v*canonical[i][j]/2 for j in range(3)] for i in range(3)]
    mnu_np=_as_array(mnu)
    takagi=np.linalg.svd(mnu_np,compute_uv=False) * 1.e9
    if any(not np.isfinite(x) for x in takagi):fail('nonfinite Takagi masses')
    max_abs=max(abs(complex(z)) for row in mnu for z in row)
    sym_err=float(max(abs(complex(canonical[i][j]-canonical[j][i])) for i in range(3) for j in range(3)))
    payload={
        'format':'t3-direct-one-scale-numerical-c5-v1',
        'status':(ALIGNED_STATUS if aligned else REFERENCE_STATUS if config['format']==REFERENCE_FORMAT else STATUS),
        'model':model,
        'reference_yukawa_transfer_only':config['format']==REFERENCE_FORMAT,
        'frozen_scalar_aligned_one_scale_scenario':aligned,
        'reproduces_frozen_fitted_result':False if aligned or config['format']==REFERENCE_FORMAT else None,
        'mass_basis_compatible_with_frozen_reference':(True if aligned else False if config['format']==REFERENCE_FORMAT else None),
        'input_semantics':('Frozen fitted-reference Yukawas and scalar mass DIAGONALS; additional quadratic mixing is explicit scenario input; not EFT1 evolved or fitted'
                           if aligned else 'Frozen fitted-reference Yukawas transferred to a DIFFERENT experimental scalar mass benchmark; '
                           'not original frozen fit or EFT1 evolved'
                           if config['format']==REFERENCE_FORMAT else
                           'Illustrative couplings supplied by user or labelled default; not EFT1 evolved'),
        'physical_c5_certified':False,'sequential_EFT1_performed':False,
        'matching_approach':'SimultaneousAllHeavyOneScaleExploratory',
        'weinberg_conversion':'C5_ij=A5_ij+A5_ji; mnu=-v^2*C5/2',
        'loop_factor':'hbar=1/(16*pi^2)',
        'source_coefficient_sha256':sha256(coef_path.read_bytes()).hexdigest(),
        'source_probe_report_sha256':sha256(probe_path.read_bytes()).hexdigest(),
        'source_mass_parameters_sha256':sha256(params_path.read_bytes()).hexdigest(),
        'source_mass_parameters_used_as_numeric_scalar_input':not aligned,
        'effective_scalar_basis_A_gev2':rungeneralt3numericalc5__matrix_json(scalar_basis_override.A) if aligned else params.get('original_mass_squared_A_gev2'),
        'effective_scalar_basis_U':u,
        'effective_scalar_basis_source':('Frozen reference scalar diagonals with explicit quadratic mixing scenario'
                                         if aligned else 'Original experimentally prepared scalar mass parameters'),
        'source_coupling_names':sorted(used),'benchmark_config':config,
        'fermion_mass_gev':(float(fermion_masses[0]) if len(set(fermion_masses))==1 else None),
        'fermion_masses_gev':[float(m) for m in fermion_masses],
        'scalar_masses_gev':masses,'n_fermion_flavours':len(y1[0]),
        'ordered_A5_gev_inv':[[_spec_json(complex(z)) for z in row] for row in ordered],
        'symmetrized_C5_gev_inv':[[_spec_json(complex(z)) for z in row] for row in canonical],
        'mnu_gev':[[_spec_json(complex(z)) for z in row] for row in mnu],
        'takagi_singular_values_eV_descending':takagi.tolist(),
        'max_abs_mnu_eV':float(max_abs*1.e9),
        'largest_takagi_mass_eV':float(takagi[0]),
        'mass_matrix_entry_max_vs_takagi_different_quantities':True,
        'symmetry_max_abs_C5_gev_inv':sym_err,
        'note':'Numbers evaluate the original one-loop Matchete InputForm, not a postulated neutrino-mass loop formula.'
    }
    output_dir.mkdir(parents=True,exist_ok=True)
    dest=output_dir/(stem+'_numerical_c5.json')
    dest.write_text(json.dumps(payload,indent=2)+'\n',encoding='utf-8')
    mass_csv=output_dir/(stem+'_mnu_eV.csv')
    with mass_csv.open('w',newline='',encoding='utf-8') as handle:
        writer=csv.writer(handle)
        writer.writerow(['flavour_i','flavour_j','mnu_real_eV','mnu_imag_eV'])
        for i in range(3):
            for j in range(3):
                z=complex(mnu[i][j])*1e9
                writer.writerow([i+1,j+1,format(z.real,'.15g'),format(z.imag,'.15g')])
    return payload,dest


def rungeneralt3numericalc5__main():
    parser=argparse.ArgumentParser(description=rungeneralt3numericalc5__doc)
    sel=parser.add_mutually_exclusive_group(required=True)
    sel.add_argument('--model',choices=tuple(MODELS));sel.add_argument('--all',action='store_true')
    parser.add_argument('--config',type=Path,default=DEFAULT_CONFIG)
    parser.add_argument('--source-dir',type=Path,default=DEFAULT_SOURCE)
    parser.add_argument('--parameters-dir',type=Path,default=DEFAULT_PARAMETERS)
    parser.add_argument('--output-dir',type=Path,default=DEFAULT_OUTPUT)
    args=parser.parse_args()
    config=read_json(args.config)
    summary=[]
    for model in (tuple(MODELS) if args.all else (args.model,)):
        result,path=numerical_model(model,config,args.source_dir,args.parameters_dir,args.output_dir)
        summary.append({'model':model,'file':(str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)),'max_abs_mnu_eV':result['max_abs_mnu_eV'],
                        'masses_eV':result['takagi_singular_values_eV_descending']})
        print(f'{model}: illustrative direct one-scale max|mnu_ij|={result["max_abs_mnu_eV"]:.6g} eV; '
              f'largest Takagi mass={result["largest_takagi_mass_eV"]:.6g} eV; '
              f'singular masses={result["takagi_singular_values_eV_descending"]} eV; '
              'physical EFT1 NOT performed',flush=True)
    args.output_dir.mkdir(parents=True,exist_ok=True)
    path=args.output_dir/'summary_final.json'
    path.write_text(json.dumps({'status':STATUS,'models':summary,'physical_c5_certified':False,
                    'sequential_EFT1_performed':False},indent=2)+'\n',encoding='utf-8')
    with (args.output_dir/'summary_final.csv').open('w',newline='',encoding='utf-8') as handle:
        writer=csv.writer(handle)
        writer.writerow(['model','max_abs_mnu_eV','m1_eV_desc','m2_eV_desc','m3_eV_desc','physical_EFT1'])
        for item in summary:
            writer.writerow([item['model'],item['max_abs_mnu_eV'],*item['masses_eV'],False])
    print('Summary:',path)


def _v59_entry_RunGeneralT3NumericalC5():
    rungeneralt3numericalc5__main()


if __name__ == "__main__":
    raise SystemExit(main())

