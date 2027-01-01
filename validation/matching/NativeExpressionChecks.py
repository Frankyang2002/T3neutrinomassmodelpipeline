"""Generic native InputForm lexical checks and independent UV radial integral."""
from __future__ import annotations
import sys as _v59_sys
import ast
from dataclasses import dataclass
from functools import lru_cache
from typing import Any, Mapping
import sympy as sp
import re
import math
from hashlib import sha256
from pathlib import Path
import numpy as np
from scipy.integrate import quad

class DirectBridgeError(ValueError):
    """Input does not obey the explicitly verified source contraction."""

def _require(ok: bool, message: str) -> None:
    if not ok:
        raise DirectBridgeError(message)

def digest_file(path: Path) -> str:
    return sha256(Path(path).read_bytes()).hexdigest()

def split_matchete_sum(expression: str) -> list[str]:
    """Split only top-level + and - in Mathematica InputForm.

    Retains leading signs and never splits nested coupling, CG or NCM tensors.
    This is a bounded lexical splitter, *not* a general Mathematica evaluator.
    """
    s = expression.strip().lstrip('\ufeff')
    _require(bool(s), 'Empty Matchete expression')
    levels = {'(': 0, '[': 0, '{': 0}
    opens = '([{'
    closes = {')': '(', ']': '[', '}': '{'}
    quoted = escaped = False
    start = 0
    terms: list[str] = []
    for i, ch in enumerate(s):
        if quoted:
            if escaped:
                escaped = False
            elif ch == '\\':
                escaped = True
            elif ch == '"':
                quoted = False
            continue
        if ch == '"':
            quoted = True
            continue
        if ch in opens:
            levels[ch] += 1
        elif ch in closes:
            other = closes[ch]
            levels[other] -= 1
            _require(levels[other] >= 0, 'Unbalanced Matchete bracket')
        elif (ch in '+-' and i > 0 and s[i-1].isspace() and
              i+1 < len(s) and s[i+1].isspace() and
              all(depth == 0 for depth in levels.values())):
            term = s[start:i].strip()
            _require(bool(term), 'Empty Matchete summand')
            terms.append(term)
            start = i
    _require(not quoted and not any(levels.values()), 'Unbalanced input')
    last = s[start:].strip()
    _require(bool(last), 'Empty trailing Matchete summand')
    terms.append(last)
    return terms

def _direct_uv_integrals(a: float, b: float, heavy: float) -> tuple[float, float]:
    """Exact topology and its leading-power expansion from UV radial quadrature."""
    r1, r2 = a/heavy**2, b/heavy**2

    def integrate(leading_power: bool) -> float:
        def integrand(x: float) -> float:
            # The expanded integrand is x/[(x+r1)(x+r2)] - 1/(1+x).
            numerator = x*(1 - r1 - r2) - r1*r2 if leading_power else x
            return numerator/((x + r1)*(x + r2)*(1 + x))

        breaks = (0.0, min(r1, r2), max(r1, r2), 1.0, np.inf)
        pieces = [quad(integrand, lo, hi, epsabs=1e-11, epsrel=1e-11)
                  for lo, hi in zip(breaks, breaks[1:]) if lo < hi]
        _require(sum(error for _, error in pieces) < 1e-8, 'UV radial quadrature did not converge')
        return sum(integral for integral, _ in pieces)/heavy

    return integrate(False), integrate(True)


# Source-ordered native LLSS arithmetic grammar and finite radial factor.
HBAR = 1 / (16 * math.pi**2)

INDEX = re.compile(r"Index\[d\$\$([123]), (NFlavor|Flavor)\]")

COUPLING = re.compile(
    r"(Bar\[)?Coupling\[([A-Za-z0-9]+), "
    r"\{((?:Index\[d\$\$[123], (?:NFlavor|Flavor)\](?:, )?){0,2})\}, 0\](?(1)\])"
)

def native_lf111(m1, m2):
    """Matchete LF[{m1,m2},{1,1,1}], with its coincident-mass limit."""
    a, b = np.broadcast_arrays(m1**2, m2**2)
    diff = a - b
    relative = diff / b
    log_ratio = np.empty_like(diff)
    nearby = abs(relative) < 0.5
    log_ratio[nearby] = -np.log1p(relative[nearby])
    log_ratio[~nearby] = np.log(b[~nearby] / a[~nearby])
    return np.divide(log_ratio, diff, out=-1 / b, where=diff != 0)


def arithmetic(node, values, functions):
    """Evaluate only the scalar arithmetic emitted by parse_term."""
    match node:
        case ast.Constant(value=int(value)):
            return value
        case ast.Name(id=name) if name in values:
            return values[name]
        case ast.UnaryOp(op=ast.USub(), operand=operand):
            return -arithmetic(operand, values, functions)
        case ast.UnaryOp(op=ast.UAdd(), operand=operand):
            return arithmetic(operand, values, functions)
        case ast.BinOp(left=left, op=operator, right=right):
            a = arithmetic(left, values, functions)
            b = arithmetic(right, values, functions)
            match operator:
                case ast.Mult():
                    return a * b
                case ast.Div():
                    return a / b
                case ast.Pow():
                    return a**b
        case ast.Call(func=ast.Name(id=name), args=args, keywords=[]) if name in functions:
            return functions[name](*(arithmetic(arg, values, functions) for arg in args))
    raise ValueError(f"Unsupported native LLSS arithmetic: {ast.dump(node)}")


def relative(first, second):
    scale = max(np.linalg.norm(first), np.linalg.norm(second), 1e-300)
    return float(np.linalg.norm(first - second) / scale)

# Conditional A(-4)/D(-2) native scalar-soft Laurent grammar.
SOFT_LAURENT_MODELS = ('A_-4', 'D_-2')

def _soft_laurent_require(ok, message):
    # Keep the original exception type; no eager dependency on benchmark loaders.
    from validation.matching.scalar.joint_scalar_source import two_model_joint_scalar_batch9_insist
    two_model_joint_scalar_batch9_insist(ok, message)

ONELOOP = 1.0/(16.0*math.pi**2)
EPS, MUBAR2 = sp.symbols('EPS MUBAR2', positive=True)
NAMES = {
    'T3EFT1W12': ('W12', True),
    'T3EFT1WExtra': ('WExtra', True),
    'lambdaT3': ('lam', False),
    'lambdaT3ExtraQ020101I1': ('extra', False),
    'MS1': ('m1', False),
    'MS2': ('m2', False),
    'T32MinusMass': ('mminus', False),
    'T32PlusMass': ('mplus', False),
}
ALL_SYMBOLS = {
    k:sp.Symbol(k) for k in (
        'W12', 'W12bar', 'WExtra', 'WExtrabar', 'lam', 'lambar',
        'extra', 'extrabar', 'm1', 'm2', 'mminus', 'mplus', 'hbar',
    )
}
ALL_SYMBOLS.update({'EPS':EPS, 'MUBAR2':MUBAR2})


def _canonical_soft(text:str,model:str)->str:
    """Replace only documented native coupling objects; no guessed CG factors.

    Both native soft sources have already projected all SU2/Dirac structures
    to ordered holomorphic LLHH, and the only flavour labels are d$$1,d$$2.
    """
    _soft_laurent_require(model in SOFT_LAURENT_MODELS, 'Unknown model')
    s = re.sub(r'\s+', '', text)
    _soft_laurent_require(40 < len(s) < 60000 and 'ϵ' in s and 'μbar2' in s and
           'T3EFT1W12' in s and 'hbar' in s,
           'Native soft source lacks regulator, scale, tree Wilson, or loop marker')
    allowed = set(('T3EFT1W12','lambdaT3','MS1','MS2')) if model=='A_-4' else set(
        ('T3EFT1W12','T3EFT1WExtra','lambdaT3',
         'lambdaT3ExtraQ020101I1','MS1','T32MinusMass','T32PlusMass'))
    for name,(symbol,has_flavour) in NAMES.items():
        suffix = '{Index[d$$1,Flavor],Index[d$$2,Flavor]}' if has_flavour else '{}'
        token = f'Coupling[{name},{suffix},0]'
        if name not in allowed:
            _soft_laurent_require(token not in s, 'Unexpected coupling in '+model+': '+name)
            continue
        # Replace conjugate first to retain complex phases, without guessing
        # a second ordering/factor for the scalar or flavour indices.
        s = s.replace('Bar['+token+']', symbol+'bar')
        s = s.replace(token, symbol)
    _soft_laurent_require('Coupling[' not in s and 'Bar[' not in s and
           'Index[' not in s and 'Field[' not in s and 'CG[' not in s,
           'Native soft source has unrecognised operator/coupling; block')
    s = (s.replace('μbar2','MUBAR2').replace('ϵ','EPS')
           .replace('Sqrt[','sqrt(').replace('Log[','log(')
           .replace('^','**').replace('[','(').replace(']',')'))
    _soft_laurent_require(re.fullmatch(r'[0-9A-Za-z_+*/().-]+',s) is not None,
           'Unrecognised symbols/characters in native Laurent source')
    return s


@lru_cache(maxsize=4)
def parse_laurent(text:str, model:str)->tuple[sp.Expr,sp.Expr]:
    """Exact coefficient extraction: E = R + P/epsilon, no other powers."""
    source=_canonical_soft(text,model)
    from sympy.parsing.sympy_parser import parse_expr
    local={**ALL_SYMBOLS,'sqrt':sp.sqrt,'log':sp.log}
    # No file execution, arbitrary function evaluation or free variables.
    whole=parse_expr(source,local_dict=local,
        global_dict={'Integer':sp.Integer,'Rational':sp.Rational,'Float':sp.Float,
                     'Mul':sp.Mul,'Add':sp.Add,'Pow':sp.Pow},evaluate=True)
    _soft_laurent_require(set(whole.free_symbols) <= set(ALL_SYMBOLS.values()),
           'Native soft expression uses an unknown symbolic parameter')
    # Extract Laurent coefficients as rational-function limits. Matchete
    # writes 1/(EPS*(m1^2-m2^2)*...) so expand().coeff(EPS,-1)
    # is WRONG: it expands the EPS-containing denominator into a sum.
    pole=sp.cancel(EPS*whole).subs(EPS,0)
    regular=sp.cancel(whole-pole/EPS).subs(EPS,0)
    _soft_laurent_require(not (EPS in pole.free_symbols or EPS in regular.free_symbols),
           'Unsupported higher-dimensional-regulator Laurent order')
    # The unexpanded formula has no O(epsilon) remainder in either saved source.
    remainder=sp.cancel(whole - regular - pole/EPS)
    _soft_laurent_require(remainder==0,
           'Native scalar soft expression has unrecognized epsilon dependence')
    _soft_laurent_require(pole != 0 and regular != 0,
           'Native Laurent pole/regular coefficient vanished unexpectedly')
    return regular,pole


def _numeric_entry(expr:sp.Expr, symbols:dict[str,Any])->complex:
    mapping={ALL_SYMBOLS[k]:v for k,v in symbols.items() if k in ALL_SYMBOLS}
    mapping[MUBAR2]=symbols['MUBAR2']
    out=complex(sp.N(expr.subs(mapping),18))
    _soft_laurent_require(np.isfinite([out.real,out.imag]).all(),
           'Nonfinite numeric native scalar Laurent coefficient')
    return out


def evaluate_soft(regular:sp.Expr,pole:sp.Expr, *,
                  w12:np.ndarray,wextra:np.ndarray,lam:complex,
                  extra:complex,m1:float,m2:float,
                  mminus:float,mplus:float,mu_bar:float)->tuple[np.ndarray,np.ndarray]:
    """All nine ordered flavour entries, no artificial flavour symmetrisation."""
    W=np.asarray(w12,complex);X=np.asarray(wextra,complex)
    _soft_laurent_require(W.shape==X.shape==(3,3) and np.isfinite(W).all() and
           np.isfinite(X).all(), 'Expected two full 3x3 flavour Wilson matrices')
    masses=[m1,m2,mminus,mplus,mu_bar]
    _soft_laurent_require(all(math.isfinite(float(x)) and x>0 for x in masses),
           'Nonpositive/nonfinite native matching scale or scalar masses')
    vals={'lam':complex(lam),'lambar':complex(lam).conjugate(),
          'extra':complex(extra),'extrabar':complex(extra).conjugate(),
          'm1':m1,'m2':m2,'mminus':mminus,'mplus':mplus,
          'MUBAR2':mu_bar**2,'hbar':ONELOOP}
    R=np.zeros((3,3),complex); P=np.zeros_like(R)
    for p in range(3):
        for q in range(3):
            args={**vals,'W12':W[p,q],'W12bar':W[p,q].conjugate(),
                  'WExtra':X[p,q],'WExtrabar':X[p,q].conjugate()}
            R[p,q]=_numeric_entry(regular,args)
            P[p,q]=_numeric_entry(pole,args)
    return R,P


def hard_from_pole_at_scale(h_regular:np.ndarray,h_pole:np.ndarray,
                            mu_f:float,new_mu_f:float)->np.ndarray:
    """Native hard log L=log(muF^2/MF^2) has derivative 2*hard_pole."""
    _soft_laurent_require(mu_f>0 and new_mu_f>0,'F scales must be positive')
    return np.asarray(h_regular,complex)+2*math.log(new_mu_f/mu_f)*np.asarray(h_pole,complex)


def combine_native(h_regular:np.ndarray,h_pole:np.ndarray,
                   s_regular:np.ndarray,s_pole:np.ndarray,
                   mu_f:float,mu_s:float)->dict[str,np.ndarray|float]:
    """Strict-O(hbar) source algebra, no separately inserted B9 scalar log.

    From d soft-regular / d log(mu_bar)=2 soft-pole, the source-sector
    EFT1 log ensuring independence from the arbitrary split matching scales
    is -2 soft-pole log(muS/muF). This is not a certified full ADM.
    """
    _soft_laurent_require(0<mu_s<mu_f,'Integrate F then both scalars, not reverse')
    hreg,hpol,sreg,spol=(np.asarray(z,complex) for z in
                        (h_regular,h_pole,s_regular,s_pole))
    _soft_laurent_require(all(z.shape==(3,3) and np.isfinite(z).all() for z in
               (hreg,hpol,sreg,spol)),'Bad native 3x3 coefficient')
    pole_total=hpol+spol
    source_scale_log=-2*spol*math.log(mu_s/mu_f)
    finite=hreg+sreg+source_scale_log
    relative=float(np.linalg.norm(pole_total)/max(np.linalg.norm(hpol),
                                                  np.linalg.norm(spol),1e-100))
    return {'native_total_pole':pole_total,
            'source_pole_closure_relative':relative,
            'source_derived_eft1_scale_log':source_scale_log,
            'native_finite_source_sector':finite}

# Native conditional PL kernel grammar (declared, not certified, spinor factor).
NATIVE_REFERENCE_MF = 100_000.0
_SOURCE=re.compile(r'^([+-])\s+\((.*?)hbar\*(.*)\)/(\(.*\)|Coupling\[MF.*\])$', re.DOTALL)
_COUPLING=re.compile(r'(?P<bar>Bar\[)?Coupling\[(?P<name>[a-zA-Z][a-zA-Z0-9]*),')
_YUK={'y1','y2','y1Conj','y2Conj'}
_MIX=re.compile(r'^T3MEU([12])([12])$')
_EXTRA=re.compile(r'^lambdaT3ExtraQ\d+I\d+$')


def native_finite_batch4_relative(x:np.ndarray,y:np.ndarray)->float:
    return float(np.linalg.norm(np.asarray(x)-np.asarray(y))/max(np.linalg.norm(y),1e-100))


def _balanced_close(text:str,opening:int)->int:
    """Find closing ] for one nested Matchete head (no eval/exec)."""
    depth=0
    for i in range(opening,len(text)):
        if text[i]=='[':depth+=1
        elif text[i]==']':
            depth-=1
            if depth==0:return i
    raise ValueError('Unbalanced native Matchete coupling head')


def parse_scalar_number(s:str)->float:
    """Only exact numeric syntax present in the tracked Laurent kernels."""
    v=s.strip().rstrip('*')
    if not v:return 1.0
    pieces=v.split('*')
    out=1.0
    for part in pieces:
        if re.fullmatch(r'\d+(?:/\d+)?',part):
            a,*b=part.split('/')
            y=float(a)/(float(b[0]) if b else 1.0)
        elif re.fullmatch(r'Sqrt\[\d+(?:/\d+)?\]',part):
            y=math.sqrt(parse_scalar_number(part[5:-1]))
        else:raise ValueError('Unsupported native scalar prefactor: '+repr(part))
        out*=y
    if not math.isfinite(out) or out<=0:raise ValueError('Invalid source prefactor')
    return out


@dataclass(frozen=True)
class ParsedKernel:
    overall:float
    yukawas:tuple[tuple[str,bool],...]
    scalars:tuple[tuple[str,bool,int],...]
    source:str


def parse_native_kernel(s:str)->ParsedKernel:
    """Narrow lossless evaluator for the *actual* 88 PL finite kernels.

    Source H/L/epsilon/spinor structures are checked as a unique invariant,
    NOT silently parsed into a different operator. Only scalar prefactors,
    coupling monomials, and flavour labels enter the numerical evaluation.
    """
    if not isinstance(s,str):raise ValueError('Kernel must be InputForm text')
    m=_SOURCE.fullmatch(s.strip())
    if not m:raise ValueError('Unexpected native finite kernel syntax')
    sign, pref, body, den=m.groups()
    if not body.endswith(']') or 'DiracProduct[GammaCC, Proj[-1]]' not in body:
        raise ValueError('Not the native PL GammaCC Weinberg structure')
    if body.count('Field[H, Scalar,')!=2 or body.count('Field[l, Fermion,')!=2:
        raise ValueError('Not exactly two Higgs and two lepton fields')
    if body.count('CG[Bar[eps[SU2L]]')!=2 or 'CG[eps[SU2L]' in body:
        raise ValueError('Noncanonical native PL epsilon invariant')
    if body.count('hbar') or 'Log[' in body or 'ϵ' in body or 'ε' in body:
        raise ValueError('Kernel was not separated into constant/pole/log')
    # Exactly one heavy MF denominator with optional native numerical factor.
    if den.startswith('(') and den.endswith(')'):den=den[1:-1]
    md=re.fullmatch(r'(?:(Sqrt\[3\]|3)\*)?Coupling\[MF, (?:\{\}|\{Index\[d\$\$1, NFlavor\]\}), 0\]',den)
    if not md:raise ValueError('Unexpected heavy mass factor or index in native kernel')
    normal=parse_scalar_number(pref)/parse_scalar_number(md.group(1) or '')
    if sign=='-':normal=-normal
    result=[]
    spans=[]
    for x in _COUPLING.finditer(body):
        opening=body.index('[',x.start()+len(x.group('bar') or ''))
        last=_balanced_close(body,opening)
        barred=bool(x.group('bar'))
        end=last+1
        if barred:
            if end>=len(body) or body[end]!=']':raise ValueError('Unbalanced Bar[Coupling]')
            end+=1
        power_match=re.match(r'\^(\d+)',body[end:])
        power=int(power_match.group(1)) if power_match else 1
        if not 1<=power<=8:raise ValueError('Unsupported coupling multiplicity')
        end+=len(power_match.group(0)) if power_match else 0
        name=x.group('name')
        if name in _YUK:
            actual=body[opening+1:last]
            required=re.fullmatch(
                r'\w+, \{Index\[d\$\$([12]), Flavor\], Index\[d\$\$1, NFlavor\]\}, 0',
                actual)
            if required is None:
                raise ValueError('Unexpected Yukawa source heavy/external flavour indices')
        if name not in _YUK and name!='lambdaT3' and not _EXTRA.fullmatch(name) and not _MIX.fullmatch(name):
            raise ValueError('Unmapped native coupling '+name)
        result.append((name,barred,power))
        spans.append((x.start(),end))
    if not spans or any(b>c for (_,b),(c,_) in zip(spans,spans[1:])):
        raise ValueError('Overlapping or missing native couplings')
    # Enforce a fixed source polynomial grammar: only the other recognized
    # factor heads remain. Unsupported extra numerators must not be dropped.
    rest=body
    for start,end in reversed(spans):rest=rest[:start]+rest[end:]
    atoms=[part for part in rest.split('*') if part.strip()]
    if len(atoms)!=5:
        raise ValueError('Unexpected native numerator factor inventory: '+str(len(atoms)))
    if sum(x.startswith('CG[Bar[eps[SU2L]]') for x in atoms)!=2 or \
       sum(x.startswith('Field[H, Scalar,') for x in atoms)!=2 or \
       sum(x.startswith('NCM[Transp[Field[l, Fermion,') for x in atoms)!=1:
        raise ValueError('Unknown native external tensor/CG factor')
    for atom in atoms:
        if atom.startswith('CG[') and not re.fullmatch(
           r'CG\[Bar\[eps\[SU2L\]\], \{Bar\[Index\[d\$\$\d+, SU2L\[fund\]\]\], Bar\[Index\[d\$\$\d+, SU2L\[fund\]\]\]\}\]',atom):
            raise ValueError('Unexpected native epsilon CG')
        if atom.startswith('Field[') and not re.fullmatch(
           r'Field\[H, Scalar, \{Index\[d\$\$\d+, SU2L\[fund\]\]\}, \{\}\]',atom):
            raise ValueError('Unexpected native Higgs field factor')
        if atom.startswith('NCM['):
            if not atom.endswith(']') or atom.count('Field[l, Fermion,')!=2 or \
               atom.count('DiracProduct[GammaCC, Proj[-1]]')!=1 or \
               not atom.startswith('NCM[Transp[Field[l, Fermion,'):
                raise ValueError('Unexpected native PL fermion/spinor structure')
    yuk=[];scalar=[]
    for name,barred,power in result:
        if name in _YUK:
            yuk.extend([(name,barred)]*power)
        else:scalar.append((name,barred,power))
    if len(yuk)!=2 or len([x for x in scalar if x[0].startswith('lambda')])!=1:
        raise ValueError('Source must have precisely two Yukawas and one quartic')
    return ParsedKernel(normal,tuple(yuk),tuple(scalar),s)


def matchete_quartics(entry:Mapping, native_state:Mapping[str,np.ndarray])->tuple[dict,dict]:
    """Read full V3 conditional linear map r=A m and solve it, no zipped aliases."""
    mats=list(entry.get('matchete_symbols',[]));rgbs=list(entry.get('rgbeta_symbols',[]))
    if len(mats)!=len(set(mats)) or len(rgbs)!=len(set(rgbs)):
        raise ValueError('Duplicated quartic dictionary symbols')
    if not mats:return {},{'mapped_extra_count':0,'matrix_condition':None}
    raw=entry['map_rgbeta_from_matchete']
    A=np.asarray(raw['real'],float)+1j*np.asarray(raw['imag'],float)
    if A.shape!=(len(rgbs),len(mats)) or len(rgbs)!=len(mats):
        raise ValueError('V3 conditional quartic dictionary not square')
    if any(x not in native_state for x in rgbs):
        raise ValueError('Running RGBeta lacks extra native quartic coordinate: '+str(sorted(set(rgbs)-set(native_state))))
    rhs=np.asarray([complex(np.asarray(native_state[x]).item()) for x in rgbs])
    if not np.isfinite(rhs).all():raise ValueError('Nonfinite native quartic input')
    cond=float(np.linalg.cond(A))
    if not math.isfinite(cond) or cond>1e10:raise ValueError('Singular conditional quartic map')
    m=np.linalg.solve(A,rhs)
    if native_finite_batch4_relative(A@m,rhs)>1e-9:raise ValueError('Conditional Matchete/RGBeta quartic reconstruction failure')
    return dict(zip(mats,m)),{'mapped_extra_count':len(mats),'matrix_condition':cond,
        'basis':'V3 source-conditioned polynomial mapping; physical coupling normalization not independently fixed'}


def evaluate_kernels(kernels:list[ParsedKernel], masses:np.ndarray,
                     yukawas:Mapping[str,np.ndarray],quartics:Mapping[str,complex],
                     mixing_U:np.ndarray|None, *,mu_f:float=NATIVE_REFERENCE_MF,
                     native_spinor_factor:float=1.0) -> tuple[np.ndarray,np.ndarray,list[dict]]:
    """Return [all-kernel,flavour], [kernel,heavy-index,flavour], audit rows.

    Multiplying by native_spinor_factor explicitly selects an UNVERIFIED
    GammaCC-to-canonical-Weyl overall factor; default 1 reproduces the
    existing conditional convention, not an independent amplitude derivation.
    """
    mf=np.asarray(masses,float)
    if mf.shape!=(3,) or not np.isfinite(mf).all() or np.any(mf<=0):
        raise ValueError('Need three positive same-scale heavy eigenmasses')
    if mu_f<=0 or not np.isfinite(native_spinor_factor):
        raise ValueError('Invalid matching scale or declared spinor factor')
    U=None if mixing_U is None else np.asarray(mixing_U,complex)
    if U is not None and (U.shape!=(2,2) or not np.allclose(U.conj().T@U,np.eye(2),atol=1e-9)):
        raise ValueError('Invalid source native X/Y U matrix')
    per=np.zeros((len(kernels),3,3,3),complex)
    rows=[]
    for n,kernel in enumerate(kernels):
        scalar=complex(kernel.overall)
        channel=[]
        for name,barred,power in kernel.scalars:
            if name.startswith('lambda'):
                if name not in quartics:raise ValueError('Unmapped named quartic '+name)
                val=complex(quartics[name])
                channel.append(name)
            else:
                match=_MIX.fullmatch(name)
                if match is None or U is None:raise ValueError('Native mixing spurion not available: '+name)
                val=complex(U[int(match[1])-1,int(match[2])-1])
            if barred:val=val.conjugate()
            scalar*=val**power
        y=[]
        for name,barred in kernel.yukawas:
            if name not in yukawas:raise ValueError('Missing heavy-basis Yukawa '+name)
            value=np.asarray(yukawas[name],complex)
            if value.shape!=(3,3) or not np.isfinite(value).all():
                raise ValueError('Invalid heavy-basis Yukawa '+name)
            y.append(value.conj() if barred else value)
        for mass_index,heavy_mass in enumerate(mf):
            pref=native_spinor_factor*HBAR*scalar/float(heavy_mass)
            pref*=1+math.log(float(mu_f)**2/float(heavy_mass)**2)
            w=pref*np.outer(y[0][:,mass_index],y[1][:,mass_index])
            per[n,mass_index]=(w+w.T)/2
        rows.append({'source_kernel_sha256':sha256(kernel.source.encode()).hexdigest(),
                     'yukawa_pair':[[name,bool(bar)] for name,bar in kernel.yukawas],
                     'native_quartic':channel[0],
                     'native_scalar_prefactor_re':float(scalar.real),
                     'native_scalar_prefactor_im':float(scalar.imag),
                     'by_fermion_norm':[float(np.linalg.norm(x)) for x in per[n]]})
    total=per.sum(axis=(0,1))
    if not np.isfinite(total).all() or not np.allclose(total,total.T,rtol=1e-10,atol=1e-25):
        raise ValueError('Nonfinite or nonsymmetric native finite C5')
    return total,per,rows


# T3ExtendedC5ExpressionReduction independent reference
t3extendedc5expressionreduction__doc = 'Read-only, source-exact reduction of six native Matchete extended C5 exports.\n\nThe long InputForm expressions contain an *unindexed* MF introduced by\nCanonicalWeinbergCoefficient as display metadata and an *indexed* MF[r].\nTheir equality is an EXPLICIT assumption made generation by generation.\nIt is not an independently certified cross-package mass dictionary.\n\nNo RGBeta -> Matchete coupling map, physical threshold matching, or full\nscalar mass mixing is inferred by this module. Never use the result as a\ncertified neutrino-mass prediction.\n'
import sys as _v59_sys

import ast
import hashlib
import json
import re
from pathlib import Path
from typing import Any, Mapping
import zipfile

import numpy as np
import sympy as sp
from scipy.integrate import quad

MODELS = {
    "A_p0": ("y1Conj", "lambdaT3ExtraQ021010I1", -2 / np.sqrt(3)),
    "A_m2": ("y2Conj", "lambdaT3ExtraQ020101I1", -2 / np.sqrt(3)),
    "D_p0": ("y1Conj", "lambdaT3ExtraQ021010I1", -2 / np.sqrt(3)),
    "D_m2": ("y2Conj", "lambdaT3ExtraQ020101I1", -2 / np.sqrt(3)),
    "E_p0": ("y1Conj", "lambdaT3ExtraQ021010I1", 2 * np.sqrt(2 / 3)),
    "E_m2": ("y2Conj", "lambdaT3ExtraQ020101I1", 2 * np.sqrt(2 / 3)),
}
MODEL_COEFFICIENT = {k: (-2 / sp.sqrt(3) if k[0] in 'AD' else 2 * sp.sqrt(sp.Rational(2, 3))) for k in MODELS}
SECTORS = ("full_C5", "zero_extra_C5", "extra_difference_C5")
M0, MR, MS1, MS2 = sp.symbols("M0 MR MS1 MS2", positive=True)
SYMBOLIC_HBAR, K, L0, LE, YA, YB = sp.symbols("HBAR K L0 LE YA YB")
SYMBOLS = {str(v): v for v in (M0, MR, MS1, MS2, SYMBOLIC_HBAR, K, L0, LE, YA, YB)}
YUKAWA_PATTERN = re.compile(r"Bar\[Coupling\[(y1|y2|y1Conj|y2Conj), \{Index\[d\$\$([12]), Flavor\], Index\[d\$\$1, NFlavor\]\}, 0\]\]")
QUARTIC_PATTERN = re.compile(r"Bar\[Coupling\[(lambdaT3ExtraQ[A-Za-z0-9]+), \{\}, 0\]\]")
INDEXED_MF = "Coupling[MF, {Index[d$$1, NFlavor]}, 0]"
GLOBAL_MF = "Coupling[MF, {}, 0]"


class C5SourceError(ValueError):
    pass


def require(ok: bool, reason: str) -> None:
    if not ok:
        raise C5SourceError(reason)


def _safe_tree(node: ast.AST) -> sp.Expr:
    """Evaluate the restricted arithmetic grammar, NEVER exec/eval/sympify text."""
    if isinstance(node, ast.Expression):
        return _safe_tree(node.body)
    if isinstance(node, ast.Constant) and type(node.value) in (int, float):
        return sp.Rational(str(node.value))
    if isinstance(node, ast.Name) and node.id in SYMBOLS:
        return SYMBOLS[node.id]
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
        value = _safe_tree(node.operand)
        return -value if isinstance(node.op, ast.USub) else value
    if isinstance(node, ast.BinOp):
        left, right = _safe_tree(node.left), _safe_tree(node.right)
        if isinstance(node.op, ast.Add): return left + right
        if isinstance(node.op, ast.Sub): return left - right
        if isinstance(node.op, ast.Mult): return left * right
        if isinstance(node.op, ast.Div): return left / right
        if isinstance(node.op, ast.Pow):
            require(right.is_number and abs(float(right)) <= 16 and right.is_integer,
                    "Unexpected exponent in native expression")
            return left ** right
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and not node.keywords:
        args = [_safe_tree(a) for a in node.args]
        if node.func.id == 'Sqrt' and len(args) == 1:
            return sp.sqrt(args[0])
        if node.func.id == 'Log' and len(args) == 1:
            return sp.log(args[0])
        if node.func.id == 'T3LoopI' and len(args) == 3:
            require(all(sp.simplify(a-b) == 0 for a, b in zip(args, (M0**2, MS1**2, MS2**2))),
                    "Canonical loop arguments have changed")
            return K
    raise C5SourceError("Unsupported native InputForm node: " + ast.dump(node)[:200])


def parse_native(text: str, model: str, sector: str) -> sp.Expr:
    """Strictly map the exact six-model InputForm vocabulary into symbols."""
    require(model in MODELS and sector in SECTORS, "Unsupported model/sector")
    extra, quartic, _ = MODELS[model]
    require(len(text) < 150000 and 1000 < len(text), "Unexpected native C5 expression length")
    seen = YUKAWA_PATTERN.findall(text)
    expected = (("y1", "1"), ("y2", "2")) if sector == 'zero_extra_C5' else (
        (extra, "1"), ("y2", "2")) if extra == 'y1Conj' else (("y1", "1"), (extra, "2"))
    if sector == 'full_C5':
        expected_counts = ({("y1", "1"):16,("y2", "2"):32,(extra, "1"):16}
                           if extra=='y1Conj' else {("y1", "1"):32,("y2", "2"):16,(extra, "2"):16})
    else:
        expected_counts = {expected[0]:16,expected[1]:16}
    from collections import Counter
    require(Counter(seen)==expected_counts, f"{model}/{sector}: Yukawa names/flavour slots changed: {Counter(seen)}")
    # All generic flavour products have the same ordered external (p,q) index structure.
    text = YUKAWA_PATTERN.sub(lambda m: 'YA' if m.group(2) == '1' else 'YB', text)
    text = QUARTIC_PATTERN.sub(lambda m: 'LE' if m.group(1) == quartic else 'INVALID_EXTRA_QUARTIC', text)
    if sector == 'zero_extra_C5':
        require('LE' not in text, "Zero sector contains extra quartic")
    else:
        require('LE' in text, "Missing requested extra quartic")
    text = text.replace('Coupling[lambdaT3, {}, 0]', 'L0')
    text = text.replace(INDEXED_MF, 'MR').replace(GLOBAL_MF, 'M0')
    text = text.replace('Coupling[MS1, {}, 0]', 'MS1').replace('Coupling[MS2, {}, 0]', 'MS2')
    text = re.sub(r'\bhbar\b', 'HBAR', text)
    text = text.replace('^','**').replace('[','(').replace(']',')')
    try:
        tree=ast.parse(text, mode='eval')
    except SyntaxError as exc:
        raise C5SourceError("Malformed native expression") from exc
    return _safe_tree(tree)


def _read_source(container: Path, name: str) -> bytes:
    if container.is_file() and container.suffix.lower() == '.zip':
        with zipfile.ZipFile(container) as z:
            require(name in z.namelist(), f"Missing archive entry: {name}")
            return z.read(name)
    path = container / name
    require(path.is_file(), f"Missing native export: {path}")
    return path.read_bytes()


def verify_model(container: Path, model: str) -> dict[str,Any]:
    require(model in MODELS, "Unsupported model")
    meta_name = f'{model}_h3.json'
    meta = json.loads(_read_source(container, meta_name).decode('utf-8-sig'))
    extra, quartic, _ = MODELS[model]
    require(isinstance(meta, dict) and meta.get('status')=='NativeOneStepExtendedWeinbergExtracted'
            and meta.get('model')==model and meta.get('heavy_flavours')==3
            and meta.get('additional_yukawa')==extra
            and meta.get('extraction_status')=='Success'
            and meta.get('matching_kind')=='full-one-step-one-loop-EFTOrder5'
            and meta.get('native_matchete_lagrangian_check_passed') is True
            and meta.get('extra_dependent_sector_diagnostic')=='ExplicitExtraYukawaDependence',
            f"{model}: native extraction provenance or status invalid")
    for flag in ('absolute_matchete_rgbeta_dictionary_certified','hierarchical_matching_certified',
                 'all_allowed_scalar_quadratics_included','physical_neutrino_mass_prediction',
                 'full_coefficient_flavor_index_structure_independently_verified',
                 'cross_package_numeric_substitution_authorized'):
        require(meta.get(flag) is False, f"{model}: unexpected certification field {flag}")
    require(meta.get('quartic_extensions_included') == (6 if model.startswith('E') else 5),
            f'{model}: changed native quartic inventory')
    coeff = MODEL_COEFFICIENT[model]
    expr = {}
    digests = {}
    for sector in SECTORS:
        name=f'{model}_h3.{sector}.inputform.txt'
        payload=_read_source(container,name)
        expr[sector]=parse_native(payload.decode('utf-8-sig'), model, sector)
        digests[sector]=hashlib.sha256(payload).hexdigest()
    # Compare all three independently exported expressions, BEFORE assigning M0=MR.
    require(sp.simplify(expr['full_C5']-expr['zero_extra_C5']-expr['extra_difference_C5'])==0,
            f'{model}: native full != zero + extra')
    base=coeff*SYMBOLIC_HBAR*L0*YA*YB*MR*K
    extra_formula=coeff*SYMBOLIC_HBAR*LE*YA*YB*MR*K
    require(sp.simplify(expr['zero_extra_C5'].subs(M0,MR) - base)==0,
            f'{model}: baseline kernel reduction failed')
    require(sp.simplify(expr['extra_difference_C5'].subs(M0,MR) - extra_formula)==0,
            f'{model}: extra kernel reduction failed')
    require(sp.simplify(expr['full_C5'].subs(M0,MR) - base-extra_formula)==0,
            f'{model}: full kernel reduction failed')
    return {
        'model':model, 'status':'ExactNativeOneStepOrderedCoefficientReduced',
        'extra_yukawa':extra,'extra_quartic_matchete':quartic,
        'common_group_prefactor_exact':str(coeff),
        'baseline_quartic_factor':'lambdaT3',
        'extra_quartic_factor':f'conjugate({quartic})',
        'baseline_flavour_product':'conj(y1[p,r])*conj(y2[q,r])',
        'extra_flavour_product':('conj(y1Conj[p,r])*conj(y2[q,r])' if extra=='y1Conj' else 'conj(y1[p,r])*conj(y2Conj[q,r])'),
        'loop_kernel':'T3LoopI(MF[r]^2,MS1^2,MS2^2)',
        'unindexed_MF_equal_generation_MF_assumed':True,
        'exported_coefficient_is_ordered_pq_not_independently_symmetric':True,
        'symmetric_C5_convention':'C5[p,q]=A5[p,q]+A5[q,p]',
        'exact_full_equals_zero_plus_extra_before_MF_identification':True,
        'exact_reduction_of_all_three_sectors_after_identification':True,
        'source_sha256':digests,
        'physical_rgbeta_matchete_dictionary_certified':False,
        'hierarchical_threshold_matching_certified':False,
        'physical_neutrino_mass_prediction_certified':False,
    }


def three_mass_loop(a: float,b: float,c: float) -> float:
    """The project's T3ThreeMassLoopExpanded(a,b,c), with squared GeV masses.

    Stable near degeneracies using a positive one-dimensional integral.
    I = integral_0^infinity t/((t+a)(t+b)(t+c)) dt.
    """
    vals=np.array([a,b,c],float)
    require(bool(np.isfinite(vals).all() and (vals>0).all()), 'Squared masses must be finite positive')
    scale=float(max(vals))
    x,y,z=vals/scale
    val,_=quad(lambda t:t/((t+x)*(t+y)*(t+z)),0,np.inf,epsabs=1e-12,epsrel=1e-11,limit=200)
    return float(val/scale)


def _scalar(value: Any,name: str) -> complex:
    require(isinstance(value,dict) and set(value)=={'real','imag'}, f'{name}: expected real/imag')
    z=complex(float(value['real']), float(value['imag']))
    require(np.isfinite(z.real) and np.isfinite(z.imag),f'{name}: nonfinite')
    return z


def _matrix(value: Any,name: str) -> np.ndarray:
    require(isinstance(value,dict) and set(value)=={'real','imag'},f'{name}: expected real/imag matrices')
    ar=np.asarray(value['real'],dtype=float);ai=np.asarray(value['imag'],dtype=float)
    require(ar.shape==(3,3) and ai.shape==(3,3) and np.isfinite(ar).all() and np.isfinite(ai).all(),
            f'{name}: expected finite complex 3x3 matrix')
    return ar+1j*ai


def _matrix_json(a: np.ndarray) -> dict[str,Any]:
    return {'real':np.asarray(a.real,dtype=float).tolist(),'imag':np.asarray(a.imag,dtype=float).tolist()}


def evaluate_conditional_c5(model: str, input_data: Mapping[str,Any]) -> dict[str,Any]:
    """Only explicitly Matchete-coordinate numerical inputs are accepted.

    Computes a one-step symmetric C5, NOT hierarchical matching or complete
    physical neutrino masses. Does not read RGBeta benchmark configurations.
    """
    require(model in MODELS, 'Unsupported model')
    require(input_data.get('model')==model and
            input_data.get('basis_declaration')=='explicit-matchete-source-couplings-no-rgbeta-transport',
            'Model/basis mismatch or Matchete coordinate declaration missing')
    p=input_data.get('parameters')
    require(isinstance(p,dict), 'Missing parameters')
    extra_name,quartic,_=MODELS[model]
    masses=np.asarray(p['MF_gev'],dtype=float)
    require(masses.shape==(3,) and np.isfinite(masses).all() and (masses>0).all(),
            'MF_gev must be three positive finite heavy masses')
    ms1=float(p['MS1_gev']);ms2=float(p['MS2_gev']);
    require(np.isfinite([ms1,ms2]).all() and min(ms1,ms2)>0,'Invalid scalar masses')
    y1=_matrix(p['y1'],'y1');y2=_matrix(p['y2'],'y2');yextra=_matrix(p[extra_name],extra_name)
    lam=_scalar(p['lambdaT3'],'lambdaT3');lam_extra=_scalar(p[quartic],quartic)
    loops=np.array([float(m)*three_mass_loop(float(m*m),ms1*ms1,ms2*ms2) for m in masses])
    pref=complex(MODEL_COEFFICIENT[model].evalf())/(16*np.pi**2)
    # Corresponding native expressions contain bar(y1), bar(y2), and bar(extra).
    def ordered(a:np.ndarray,b:np.ndarray, quartic_z:complex) -> np.ndarray:
        return pref*quartic_z*(np.conjugate(a)*loops[np.newaxis,:])@np.conjugate(b).T
    baseline_ordered=ordered(y1,y2,lam)
    extra_ordered=ordered(yextra if extra_name=='y1Conj' else y1,
                          y2 if extra_name=='y1Conj' else yextra,np.conjugate(lam_extra))
    base=baseline_ordered+baseline_ordered.T
    delta=extra_ordered+extra_ordered.T
    total=base+delta
    require(np.allclose(total,total.T,rtol=1e-14,atol=1e-25),'C5 symmetry failure')
    vev=float(p.get('vev_gev',246.22))
    require(np.isfinite(vev) and vev>0,'Invalid Higgs vev')
    mnu=-0.5*vev**2*total
    result={
        'status':'IllustrativeMatcheteCoordinateOneStepC5_NotPhysicalPrediction',
        'model':model,'basis_declaration':input_data['basis_declaration'],
        'masses_input_gev':masses.tolist(),'scalar_masses_input_gev':[ms1,ms2],
        'loop_weights_gev_inverse':loops.tolist(),
        'C5_baseline_gev_inverse':_matrix_json(base),'C5_extra_gev_inverse':_matrix_json(delta),
        'C5_total_gev_inverse':_matrix_json(total),
        'mnu_total_gev':_matrix_json(mnu),
        'max_abs_deltaC5_over_max_abs_baselineC5':float(np.max(np.abs(delta))/max(float(np.max(np.abs(base))),1e-300)),
        'absolute_matchete_rgbeta_dictionary_certified':False,
        'hierarchical_threshold_matching_certified':False,
        'complete_scalar_mass_mixing_included':False,
        'neutrino_mass_physical_prediction_certified':False,
    }
    # PMNS is basis-dependent. Only compute observables after supplying Ye.
    if 'ye' in p:
        from Numerical.observables.Neutrinos import charged_lepton_mass_basis_matrix
        from Numerical.observables.Neutrinos import calculate_neutrino_observables
        ye=_matrix(p['ye'],'ye')
        rotated=charged_lepton_mass_basis_matrix(mnu,ye)
        obs=calculate_neutrino_observables(rotated,ordering=str(p.get('ordering','NO')))
        require(obs.takagi_residual<1e-6,'Failed Takagi residual')
        result['conditional_observables']={
            'masses_ev':obs.masses_ev.tolist(),
            'delta_m21_sq_ev2':obs.delta_m21_sq_ev2,
            'delta_m31_sq_ev2':obs.delta_m31_sq_ev2,
            'pmns_abs':obs.pmns_abs.tolist(),
            'takagi_residual':obs.takagi_residual,
            'ordering':obs.ordering,
        }
    return result


def self_test():
    assert abs(three_mass_loop(2.,2.,2.)-0.25)<2e-13
    assert abs(three_mass_loop(4.,1.,9.)-0.1246970336020119)<2e-13
    try: _safe_tree(ast.parse("__import__('os').system('echo wrong')",mode='eval'))
    except C5SourceError: pass
    else: raise AssertionError('Unsafe AST accepted')
    for model in MODELS:
        rng=np.random.default_rng(100)
        vals={n:{'real':(rng.random((3,3))*0.003).tolist(),'imag':np.zeros((3,3)).tolist()}
              for n in ('y1','y2',MODELS[model][0])}
        vals.update({'lambdaT3':{'real':0.12,'imag':0.01},MODELS[model][1]:{'real':0.05,'imag':0.008},
                     'MF_gev':[2000,2400,3100],'MS1_gev':600,'MS2_gev':900})
        data={'model':model,'basis_declaration':'explicit-matchete-source-couplings-no-rgbeta-transport','parameters':vals}
        out=evaluate_conditional_c5(model,data)
        assert 'conditional_observables' not in out
        assert not out['neutrino_mass_physical_prediction_certified']
        total=np.array(out['C5_total_gev_inverse']['real'])+1j*np.array(out['C5_total_gev_inverse']['imag'])
        assert np.allclose(total,total.T)
        vals[MODELS[model][0]]={'real':np.zeros((3,3)).tolist(),'imag':np.zeros((3,3)).tolist()}
        zero=evaluate_conditional_c5(model,data)
        assert np.max(np.abs(np.array(zero['C5_extra_gev_inverse']['real'])))==0
    print('PASS: all six conditional 3x3 C5 models; zero-extra controls; stable loop integral; malicious AST rejected')


# T3RGAssistedExtendedC5 independent reference
t3rgassistedextendedc5__doc = 'Six-model UV-to-extended-C5 numerical bridge with explicit, UNCERTIFIED coupling maps.\n\nThe exported RGBeta UV theory is integrated only above all massive thresholds.\nIts one-step Matchete C5 is evaluated at the UV endpoint under declared\ncomplex-linear coupling and heavy-mass-basis hypotheses. No EFT1 evolution,\nsequential matching, or certified RGBeta/Matchete vertex map is implied.\n\nThis is independent of the successful 16-model ODE implementation: it reuses\nthat solver and the exact source-checked six-model C5 evaluator unchanged.\n'

from RGE.running.rgbeta.GenerateQuarticRegistry import quartic_declaration_source

from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from typing import Any, Mapping
import copy
import json
import math
import re

import numpy as np

from validation.rge.background import GeneralT3CoupledUV as UV
C5 = _v59_sys.modules[__name__]

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'Reports/output/workstream_a/rg_assisted_extended_c5'
EXTRA_QUARTIC = {
    'A_p0':('lambdaT3ExtraQ021010I1','lambdaT3GeneralQ021010I1'),
    'A_m2':('lambdaT3ExtraQ020101I1','lambdaT3GeneralQ020101I1'),
    'D_p0':('lambdaT3ExtraQ021010I1','lambdaT3GeneralQ021010I1'),
    'D_m2':('lambdaT3ExtraQ020101I1','lambdaT3GeneralQ020101I1'),
    'E_p0':('lambdaT3ExtraQ021010I1','lambdaT3GeneralQ021010I1'),
    'E_m2':('lambdaT3ExtraQ020101I1','lambdaT3GeneralQ020101I1'),
}
SCHEMA='t3-conditional-rgbeta-matchete-bridge-scenario-v1'
STATUS='ConditionalUVEndpointOneStepExtendedC5_NotPhysicalPrediction'


def check(condition: bool, msg: str) -> None:
    if not condition:
        raise ValueError(msg)


def zvalue(v:Any, label:str)->complex:
    check(isinstance(v,dict) and set(v)=={'real','imag'},label+' must have real,imag')
    z=complex(float(v['real']),float(v['imag']))
    check(bool(np.isfinite([z.real,z.imag]).all()),label+' is not finite')
    return z


def encode(z:complex)->dict[str,float]:
    z=complex(z)
    return {'real':float(z.real),'imag':float(z.imag)}


def mat_json(a:np.ndarray)->dict[str,Any]:
    x=np.asarray(a,dtype=complex)
    check(x.shape==(3,3) and bool(np.isfinite(x).all()),'Invalid 3x3 matrix')
    return {'real':x.real.tolist(),'imag':x.imag.tolist()}


def from_json(a:Mapping[str,Any])->np.ndarray:
    check(isinstance(a,Mapping) and set(a)=={'real','imag'},'Missing complex matrix real/imag')
    r=np.asarray(a['real'],float); i=np.asarray(a['imag'],float)
    check(r.shape==(3,3) and i.shape==r.shape and bool(np.isfinite(r).all())
          and bool(np.isfinite(i).all()),'Invalid complex matrix components')
    return r+1j*i


def read_scenario(config:Mapping[str,Any])->dict[str,Any]:
    check(isinstance(config,Mapping) and config.get('format')==SCHEMA,'Wrong bridge scenario format')
    check(config.get('physical_coupling_dictionary_certified') is False
          and config.get('hierarchical_threshold_matching_certified') is False,
          'Scenario MUST explicitly declare both physical gates false')
    check(config.get('basis_hypothesis')=='complex-linear-unverified-source-components',
          'Only declared complex-linear unverified maps are implemented')
    m=config.get('matchete_from_rgbeta')
    required={'y1','y2','extra_yukawa','lambdaT3','extra_quartic'}
    check(isinstance(m,dict) and set(m)==required,'Five conversion multipliers required')
    scales={k:zvalue(v,k) for k,v in m.items()}
    check(all(abs(z)>1e-14 for z in scales.values()),'Conversion cannot have zero magnitude')
    phase=config.get('extra_quartic_relative_phase_radians')
    check(isinstance(phase,list) and 1<=len(phase)<=24,'Require 1-24 phases')
    phases=[float(t) for t in phase]
    check(all(math.isfinite(t) and abs(t)<=2*math.pi for t in phases),'Invalid scan phase')
    buffer=float(config.get('endpoint_buffer',1.5))
    check(math.isfinite(buffer) and 1.05<=buffer<=5.,'Endpoint buffer must be between 1.05 and 5')
    n_save=int(config.get('n_save',7))
    check(2<=n_save<=100,'Save count out of range')
    seed_factor=float(config.get('seed_factor',0.3))
    check(math.isfinite(seed_factor) and 0<=seed_factor<=5,'Invalid seed_factor')
    ordering=config.get('ordering','AUTO')
    check(ordering in ('AUTO','NO','IO'),'Unknown neutrino mass ordering')
    vev=float(config.get('vev_gev',246.22))
    check(math.isfinite(vev) and vev>0,'Invalid Higgs vev')
    return {'scales':scales,'phases':phases,'endpoint_buffer':buffer,
            'n_save':n_save,'seed_factor':seed_factor,'ordering':ordering,'vev_gev':vev,'raw':config}


def check_rgbeta_quartic(model:str, root:Path, payload:Mapping[str,Any])->dict[str,Any]:
    check(model in EXTRA_QUARTIC,'Unsupported model')
    mat_name,rg_name=EXTRA_QUARTIC[model]
    extra=UV.EXTRAS[model]
    betas=payload.get('report_betas',{})
    for key in ('y1','y2',extra,'MF','mS1Sq','mS2Sq','lambdaT3',rg_name):
        check(key in betas,f'{model}: missing required RGBeta beta {key}')
    alpha=UV.SPECS[model][3]
    source,content,source_hashes=quartic_declaration_source(root,f'{model[0]}_{alpha:+d}',allow_legacy_archive=True)
    # This proves field-content identification, NOT cross-package tensor orientation.
    body=re.escape('{Bar @ H, Bar @ H, S1, S2}' if alpha==0 else
                   '{Bar @ H, Bar @ H, Bar @ S1, Bar @ S2}')
    pattern=r'AddQuartic\[\s*'+re.escape(rg_name)+r'\s*,\s*'+body+r'\s*,\s*GroupInvariant\s*->'
    check(re.search(pattern,content,re.S) is not None,
          f'{model}: RGBeta extra quartic field content/source changed')
    return {'matchete_name':mat_name,'rgbeta_name':rg_name,
            'rgbeta_extension_source':str(source.relative_to(root)),
            'source_sha256':sha256(source.read_bytes()).hexdigest(),
            'registration_source_sha256':source_hashes,
            'field_monomial':('Hdag Hdag S1 S2' if alpha==0 else 'Hdag Hdag S1dag S2dag'),
            'field_content_same_coupling_not_certified':True}


@dataclass(frozen=True)
class DiracBasis:
    masses:np.ndarray
    left:np.ndarray
    right:np.ndarray
    residual:float


def vectorlike_basis(mf:np.ndarray)->DiracBasis:
    """Biunitary mass decomposition as in existing FinalC5TrajectoryAdapter.

    Assumes y1/y1Conj contract with the same left heavy slot and
    y2/y2Conj with the right heavy slot. This action-level slot map is not
    independently certified here, so all numerical predictions remain conditional.
    """
    mf=UV.matrix(mf)
    u,m,vh=np.linalg.svd(mf)
    order=np.argsort(m)
    left=u[:,order];right=vh.conj().T[:,order];m=m[order]
    check(bool(np.all(m>0)), 'Non-positive heavy Dirac singular value')
    delta=left.conj().T@mf@right-np.diag(m)
    residual=float(np.linalg.norm(delta)/max(float(np.linalg.norm(mf)),1e-300))
    check(residual<=5e-11,'Dirac SVD mass-basis residual too large')
    return DiracBasis(m,left,right,residual)


def to_matchete_inputs(model:str,uv:Mapping[str,Any], scenario:Mapping[str,Any],
                       *,extra_phase:float=0.,include_extra:bool=True)->dict[str,Any]:
    check(model in EXTRA_QUARTIC,'Model not supported by extra-C5 calculation')
    mat_name,rgb_name=EXTRA_QUARTIC[model]
    extra=UV.EXTRAS[model]
    s=scenario['scales']
    basis=vectorlike_basis(uv['MF'])
    # Both C-conjugate Yukawas share the F-side (left) heavy rotation,
    # while the un-conjugated-side Yukawas use the right rotation.
    def heavy_rotate(name:str)->np.ndarray:
        m=UV.matrix(uv[name])
        return m@ (basis.left.conj() if name in ('y1','y1Conj') else basis.right)
    lambdas={
        'lambdaT3':s['lambdaT3']*complex(uv['lambdaT3']),
        mat_name:s['extra_quartic']*np.exp(1j*extra_phase)*complex(uv[rgb_name]),
    }
    p={'MF_gev':basis.masses.tolist(),
       'MS1_gev':math.sqrt(float(uv['mS1Sq'])),
       'MS2_gev':math.sqrt(float(uv['mS2Sq'])),
       'y1':mat_json(s['y1']*heavy_rotate('y1')),
       'y2':mat_json(s['y2']*heavy_rotate('y2')),
       extra:mat_json(s['extra_yukawa']*heavy_rotate(extra) if include_extra
                      else np.zeros((3,3),complex)),
       'lambdaT3':encode(lambdas['lambdaT3']),
       mat_name:encode(lambdas[mat_name]),
       'vev_gev':scenario['vev_gev'],
       'ye':mat_json(UV.matrix(uv['ye'])),
       'ordering':scenario['ordering'],
    }
    check(p['MS1_gev']>0 and p['MS2_gev']>0,'Nonpositive scalar mass')
    result={'model':model,
            'basis_declaration':'unverified-rgbeta-to-matchete-transport-hypothesis',
            'parameters':p}
    return result


def evaluate_hypothetically_transported_c5(model:str, input_data:Mapping[str,Any])->dict[str,Any]:
    """Evaluate verified one-step kernel WITHOUT bypassing the existing gate.

    The old Matchete-only evaluator intentionally refuses RGBeta transport;
    this separate evaluator takes the unverified provenance explicitly.
    It uses the exact kernel/formula established by C5.verify_model.
    """
    check(input_data.get('model')==model and
          input_data.get('basis_declaration')=='unverified-rgbeta-to-matchete-transport-hypothesis',
          'Hypothetical transport provenance missing')
    p=input_data['parameters'];extra=C5.MODELS[model][0];quartic=C5.MODELS[model][1]
    masses=np.asarray(p['MF_gev'],float)
    check(masses.shape==(3,) and bool(np.isfinite(masses).all()) and
          bool(np.all(masses>0)),'Invalid mass eigenvalues')
    m1=float(p['MS1_gev']);m2=float(p['MS2_gev'])
    check(min(m1,m2)>0 and bool(np.isfinite([m1,m2]).all()),'Invalid scalar masses')
    loops=np.array([m*C5.three_mass_loop(m*m,m1*m1,m2*m2) for m in masses])
    coeff=complex(C5.MODEL_COEFFICIENT[model].evalf())/(16*math.pi**2)
    y1=from_json(p['y1']);y2=from_json(p['y2']);ye=from_json(p['ye']);yx=from_json(p[extra])
    lam=zvalue(p['lambdaT3'],'lambdaT3');lex=zvalue(p[quartic],quartic)
    def pair(a:np.ndarray,b:np.ndarray,scalar:complex)->np.ndarray:
        z=coeff*scalar*(np.conjugate(a)*loops[np.newaxis,:])@np.conjugate(b).T
        return z+z.T
    base=pair(y1,y2,lam)
    direct=pair(yx if extra=='y1Conj' else y1,
                y2 if extra=='y1Conj' else yx,np.conjugate(lex))
    total=base+direct
    check(bool(np.isfinite(total).all()) and
          bool(np.allclose(total,total.T,rtol=1e-12,atol=1e-30)),
          'Extended one-step C5 failed symmetry/finite guard')
    from Numerical.observables.Neutrinos import charged_lepton_mass_basis_matrix
    from Numerical.observables.Neutrinos import calculate_neutrino_observables
    v=float(p['vev_gev'])
    mnu=-.5*v*v*total
    obs=calculate_neutrino_observables(charged_lepton_mass_basis_matrix(mnu,ye),
                                      ordering=p['ordering'])
    check(float(obs.takagi_residual)<1e-6,'Takagi factorization failed')
    return {
        'status':'HypotheticallyTransportedOneStepC5_NotPhysicalPrediction',
        'basis_declaration':input_data['basis_declaration'],
        'C5_baseline_gev_inverse':mat_json(base),
        'C5_extra_gev_inverse':mat_json(direct),
        'C5_total_gev_inverse':mat_json(total),
        'conditional_observables':{
            'masses_ev':obs.masses_ev.tolist(),
            'delta_m21_sq_ev2':float(obs.delta_m21_sq_ev2),
            'delta_m31_sq_ev2':float(obs.delta_m31_sq_ev2),
            'pmns_abs':obs.pmns_abs.tolist(),
            'takagi_residual':float(obs.takagi_residual),
            'ordering':str(obs.ordering),
        },
        'absolute_coupling_dictionary_certified':False,
        'physical_neutrino_mass_prediction_certified':False,
    }


def _matrix_from_result(c5:Mapping[str,Any],name:str)->np.ndarray:
    return from_json(c5[name])


def _obs(c5:Mapping[str,Any])->dict[str,Any]:
    # The conditional evaluator computes observables only after Ye is provided.
    return c5['conditional_observables']


def validate_endpoint(model:str,env:Mapping[str,Any],mu:float)->dict[str,float]:
    heavy=float(max(np.linalg.svd(UV.matrix(env['MF']),compute_uv=False)))
    a=float(env['mS1Sq']);b=float(env['mS2Sq'])
    check(a>0 and b>0,'Tachyonic/zero bare scalar square mass')
    ms1,ms2=math.sqrt(a),math.sqrt(b)
    largest=max(heavy,ms1,ms2)
    check(mu>1.02*largest,f'{model}: endpoint {mu:g} GeV already crosses heavy mass threshold {largest:g} GeV')
    return {'max_fermion_singular_gev':heavy,'scalar1_bare_gev':ms1,
            'scalar2_bare_gev':ms2,'max_heavy_mass_gev':largest,
            'first_threshold_is_not_crossed':True}


def compare_solution(model:str,endpoint:Mapping[str,Any],control:Mapping[str,Any],
                     scenario:Mapping[str,Any],mu:float)->dict[str,Any]:
    validate_endpoint(model,endpoint,mu)
    validate_endpoint(model,control,mu)
    results=[]
    for phase in scenario['phases']:
        a=to_matchete_inputs(model,endpoint,scenario,extra_phase=phase)
        b=to_matchete_inputs(model,control,scenario,extra_phase=phase)
        full=evaluate_hypothetically_transported_c5(model,a)
        baseline=evaluate_hypothetically_transported_c5(model,b)
        ct=_matrix_from_result(full,'C5_total_gev_inverse')
        c0=_matrix_from_result(baseline,'C5_total_gev_inverse')
        direct=_matrix_from_result(full,'C5_extra_gev_inverse')
        total_change=ct-c0
        check(bool(np.isfinite(ct).all()) and bool(np.isfinite(total_change).all()),'Nonfinite C5')
        # Baseline/extra separation must reproduce the sum numerically.
        check(np.allclose(ct,_matrix_from_result(full,'C5_baseline_gev_inverse')+direct,
                          rtol=2e-12,atol=1e-32),'C5 decomposition broken')
        results.append({
            'extra_relative_phase_radians':phase,
            'C5_total_gev_inverse':mat_json(ct),
            'C5_direct_extra_gev_inverse':mat_json(direct),
            'C5_seeded_minus_zero_seed_gev_inverse':mat_json(total_change),
            'frobenius_C5_total_gev_inverse':float(np.linalg.norm(ct)),
            'frobenius_C5_extra_gev_inverse':float(np.linalg.norm(direct)),
            'frobenius_seeded_minus_zero_seed_gev_inverse':float(np.linalg.norm(total_change)),
            'fractional_extra_direct_to_total':float(np.linalg.norm(direct)/max(float(np.linalg.norm(ct)),1e-300)),
            'conditional_observables':_obs(full),
            'zero_seed_conditional_observables':_obs(baseline),
        })
    mass_points=np.array([r['conditional_observables']['masses_ev'] for r in results],float)
    return {'scenarios':results,'masses_ev_min_by_order':mass_points.min(axis=0).tolist(),
            'masses_ev_max_by_order':mass_points.max(axis=0).tolist(),
            'n_phases':len(results),
            'all_predictions_are_hypothesis_dependent':True}


def run_model(model:str, scenario:Mapping[str,Any], *, root:Path=ROOT,
              native_source:Path|None=None)->dict[str,Any]:
    check(model in EXTRA_QUARTIC,'Unsupported model')
    source=Path(native_source) if native_source else root/'Reports/output/workstream_a/extended_c5_native/native'
    native=C5.verify_model(source,model)
    check(native['exact_reduction_of_all_three_sectors_after_identification'] is True,
          'Native one-step coefficient not reduced')
    payload,config=UV.load_case(model,root/'Reports/output/workstream_a/integrated_general_yukawa_uv/native',
                                root/'configs/benchmarks')
    mapping=check_rgbeta_quartic(model,root,payload)
    settings=scenario
    initial=UV.prepare_state(model,payload,config,settings['seed_factor'])
    uv_mu,endpoint_mu=UV.endpoint_for(config,initial,factor=settings['endpoint_buffer'])
    # Avoid a retrospective lower-scale prediction: the endpoint must be UV-only.
    validate_endpoint(model,initial,uv_mu)
    layout,solution,_=UV.integrate(payload,initial,uv_mu,endpoint_mu,n_save=settings['n_save'])
    final=layout.unpack(solution.y[:,-1])
    gate=validate_endpoint(model,final,endpoint_mu)
    extra=UV.EXTRAS[model]
    zero={key:(value.copy() if isinstance(value,np.ndarray) else value)
          for key,value in initial.items()}
    zero[extra]=np.zeros((3,3),complex)
    _,control,_=UV.integrate(payload,zero,uv_mu,endpoint_mu,n_save=settings['n_save'])
    ctrl=layout.unpack(control.y[:,-1])
    compared=compare_solution(model,final,ctrl,settings,endpoint_mu)
    report={
        'status':STATUS,'model':model,'extra_yukawa':extra,
        'uv_start_gev':uv_mu,'uv_endpoint_gev':endpoint_mu,
        'uv_rhs_evaluations':int(solution.nfev),'uv_control_rhs_evaluations':int(control.nfev),
        'uv_full_n_coupling_blocks':len(layout.blocks),
        'one_step_native_evidence':{'status':native['status'],
                                    'coefficient_source_sha256':native['source_sha256']},
        'source_quartic_field_content':mapping,
        'threshold_ordering':gate,
        'coupling_map_hypotheses':{k:encode(v) for k,v in settings['scales'].items()},
        'heavy_slot_rotation_hypothesis':'Dirac biunitary SVD, y1/y1Conj via conjugate left rotation, y2/y2Conj via right rotation',
        'complex_linear_source_map_verified':False,
        'absolute_physical_matchete_rgbeta_dictionary_certified':False,
        'scalar_bare_mass_is_physical_eigenmass_certified':False,
        'sequential_threshold_matching_performed':False,
        'EFT1_running_performed':False,
        'one_step_matchete_expression_evaluated_with_hypothetical_transport':True,
        'physical_neutrino_mass_prediction_certified':False,
        'status_explanation':'UV RGE endpoint is above all heavy masses; one-step Matchete C5 formula evaluated using declared unverified coupling conversions and bare scalar masses; neither sequential matching nor low energy running is included.',
        'phase_scan':compared,
    }
    return report


def t3rgassistedextendedc5__self_test()->None:
    check(len(EXTRA_QUARTIC)==6 and set(EXTRA_QUARTIC)==set(C5.MODELS)==set(UV.EXTRAS),
          'Six-model inventory mismatched')
    a=np.array([[4,1,0],[0,7,0],[0,0,12]],complex)
    bb=vectorlike_basis(a)
    check(abs(bb.residual)<1e-12 and len(bb.masses)==3,'SVD mass basis failed')
    for name in EXTRA_QUARTIC:
        check(EXTRA_QUARTIC[name][0]==C5.MODELS[name][1],
              'Matchete quartic/source model mismatch')
        check(EXTRA_QUARTIC[name][1].replace('General','Extra')==EXTRA_QUARTIC[name][0],
              'RG quartic suffix mismatch')
    payload={'report_betas':{key:'x' for key in ('y1','y2','y1Conj','MF','mS1Sq','mS2Sq','lambdaT3',
                                               'lambdaT3GeneralQ021010I1')}}
    # Self-test doesn't require native Wolfram package: sources gate tested separately.
    try:validate_endpoint('A_p0',{'MF':np.eye(3)*10,'mS1Sq':100.,'mS2Sq':16.},10.)
    except ValueError:pass
    else:raise AssertionError('Threshold crossing was accepted')
    z=1.2+0.5j; check(abs(zvalue(encode(z),'test')-z)<1e-14,'Complex scalar JSON broken')
    try:read_scenario({'format':SCHEMA,'physical_coupling_dictionary_certified':True,
                       'hierarchical_threshold_matching_certified':False})
    except ValueError:pass
    else:raise AssertionError('Physical overclaim accepted')
    print('PASS: six native-to-RGBeta names, Dirac SVD, threshold gate, complex JSON and no-certification controls')
