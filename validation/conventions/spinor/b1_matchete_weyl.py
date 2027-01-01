"""B1 restricted T3 Matchete -> conditional Weyl rule algebra.

No claim of installed-Matchete GammaCC, RGBeta epsilon axes, or physical
cross-package normalisation. This is new isolated code, not a production adapter.
"""
from __future__ import annotations
import sys as _v59_sys

import math
from typing import Any

from dataclasses import dataclass
from itertools import product
from typing import Mapping
import numpy as np
import sympy as sp

CLASSES = {
    'A': (1, 3, 2, (-4, -2, 0)),
    'B': (2, 2, 1, (-3, -1, 1)),
    'C': (2, 2, 3, (-3, -1, 1)),
    'D': (3, 1, 2, (-2, 0, 2)),
    'E': (3, 3, 2, (-4, -2, 0, 2)),
}
FLAGS = {'T3Y1CG': (True, True, False),
         'T3Y2CG': (True, False, True)}

class B1Error(ValueError):
    pass


def require(condition: bool, message: str) -> None:
    if not condition:
        raise B1Error(message)


def model_specs():
    for label, (d1, d2, df, alphas) in CLASSES.items():
        for alpha in alphas:
            yield f'{label}_{alpha:+d}', (d1, d2, df, alpha)


def is_majorana(df: int, alpha: int) -> bool:
    return (df % 2 == 1) and alpha == -1


def charge(d: int, hypercharge: float, index: int) -> float:
    return (d-1)/2 - index + hypercharge


def complex_array(raw):
    if isinstance(raw, Mapping):
        require(set(raw) == {'real', 'imag'}, 'Unsupported complex encoding')
        z = np.asarray(raw['real'], dtype=float) + 1j*np.asarray(raw['imag'], dtype=float)
    else:
        z = np.asarray(raw, dtype=complex)
    require(np.isfinite(z).all(), 'Nonfinite input tensor')
    return z


def encode(z):
    a = np.asarray(z, complex)
    return {'real': a.real.tolist(), 'imag': a.imag.tolist()}


# Exterior/Grassmann algebra, independent of the production numerical engine.
_N = ('l0','l1','c0','c1','x0','x1','lb0','lb1','cb0','cb1','xb0','xb1')
_P = {name: i for i, name in enumerate(_N)}
_D = dict(zip(_N[:6],_N[6:]))
_D.update(dict(zip(_N[6:],_N[:6])))

def var(label):
    require(label in _P, 'Unknown Grassmann symbol')
    return {(label,): sp.Integer(1)}


def add(*polys):
    out = {}
    for p in polys:
        for m, c in p.items():
            out[m] = sp.expand(out.get(m, 0)+c)
    return {m:c for m,c in out.items() if sp.simplify(c)!=0}


def scale(p, factor):
    return {m:sp.expand(c*factor) for m,c in p.items() if sp.simplify(c*factor)!=0}


def wedge(a,b):
    out = {}
    for ma,ca in a.items():
        for mb,cb in b.items():
            seq = ma+mb
            if len(set(seq))<len(seq):
                continue
            sign = (-1)**sum(_P[seq[i]]>_P[seq[j]] for i in range(len(seq)) for j in range(i+1,len(seq)))
            key = tuple(sorted(seq,key=_P.__getitem__))
            out[key] = sp.expand(out.get(key,0)+sign*ca*cb)
    return {m:c for m,c in out.items() if sp.simplify(c)!=0}


def dagger(poly):
    pieces=[]
    for mon, coefficient in poly.items():
        q={():sp.conjugate(coefficient)}
        for label in reversed(mon):
            q=wedge(q,var(_D[label]))
        pieces.append(q)
    return add(*pieces)


def dot(left,right):
    return add(*[wedge(a,b) for a,b in zip(left,right)])


def mv(mat,vec):
    return [add(*[scale(vec[j],mat[i,j]) for j in range(mat.cols)]) for i in range(mat.rows)]


def bilinear(a,b):
    return add(wedge(a[0],b[1]),scale(wedge(a[1],b[0]),-1))


def _gamma():
    eye=sp.eye(2);zero=sp.zeros(2)
    sigmas=(sp.Matrix([[0,1],[1,0]]),sp.Matrix([[0,-sp.I],[sp.I,0]]),sp.diag(1,-1))
    def block(a,b,c,d):return sp.BlockMatrix([[a,b],[c,d]]).as_explicit()
    g=(block(zero,eye,eye,zero),)+tuple(block(zero,s,-s,zero) for s in sigmas)
    C=sp.simplify(sp.I*g[2]*g[0])
    eps=sp.Matrix([[0,1],[-1,0]])
    require(C==block(eps,zero,zero,-eps), 'Unexpected C')
    for a in range(4):
        for b in range(4):
            require(g[a]*g[b]+g[b]*g[a]==(2 if a==b==0 else -2 if a==b else 0)*sp.eye(4),'Clifford')
    require(C.T==-C and C*C==-sp.eye(4),'C symmetry')
    require(all(C*gmu.T*C.inv()==-gmu for gmu in g),'C intertwiner')
    return g,C


def four_spinor_witness():
    """Exact chosen-basis proof, NOT native Matchete measurement."""
    g,C=_gamma();zero={}
    L=[var('l0'),var('l1'),zero,zero]
    bL=mv(g[0],[dagger(v) for v in L])
    # F=(chi_alpha,-epsilon bar(xi)), barF=(-xi1,xi0,bar(chi)0,bar(chi)1)
    F=[var('c0'),var('c1'),scale(var('xb1'),-1),var('xb0')]
    bF=mv(g[0],[dagger(v) for v in F])
    expected_bF=[scale(var('x1'),-1),var('x0'),var('cb0'),var('cb1')]
    require(bF==expected_bF,'Dirac adjoint')
    CC=mv(C,bF)
    cc_expected=[var('x0'),var('x1'),scale(var('cb1'),-1),var('cb0')]
    require(CC==cc_expected,'CConj field')
    chi=[var('c0'),var('c1')];xi=[var('x0'),var('x1')];l=L[:2]
    w1=bilinear(l,chi);w2=bilinear(l,xi);md=bilinear(chi,xi)
    require(dot(bL,CC)==dagger(w1),'y1 identity')
    require(dot(bL,F)==dagger(w2),'y2 identity')
    require(dot(bF,F)==add(md,dagger(md)),'Dirac mass identity')
    require(dot(bL,mv(-C,bF))!=dagger(w1),'C negative control')
    # Algebraic Majorana substitution xi=chi, with no factorial convention hidden.
    subst={'x0':'c0','x1':'c1','xb0':'cb0','xb1':'cb1'}
    def replace(p):
        out={}
        for mon,coeff in p.items():
            q={():coeff}
            for label in mon:q=wedge(q,var(subst.get(label,label)))
            out=add(out,q)
        return out
    majorana_mass=replace(dot(bF,F))
    majorana_ww=bilinear(chi,chi)
    require(majorana_mass==add(majorana_ww,dagger(majorana_ww)), 'Majorana bilinear')
    require(majorana_ww==scale(wedge(chi[0],chi[1]),2), 'Majorana spinor factor')
    require(replace(dot(bL,CC))==replace(dot(bL,F)), 'Majorana chiral identity')
    return {'chosen_C':'+i gamma^2 gamma^0','epsilon_12':1,
            'original_y1':'Bar[L] CConj[F] = (l epsilon chi)^dagger',
            'original_y2':'Bar[L] F = (l epsilon xi)^dagger',
            'dirac_mass':'Bar[F] F = chi epsilon xi + h.c.',
            'majorana_mass':'Bar[F] F = chi epsilon chi + h.c.',
            'majorana_free_mass_multiplier':'1/2',
            'canonical_YZ':'Z1=-conjugate(y1 * native_CG1); Y2=-conjugate(y2 * native_CG2)',
            'exact_chosen_basis_checked':True,
            'absolute_native_GammaCC_phase_measured':False}


def triplet_metric(U, t3=None):
    U=np.asarray(U,complex)
    require(U.shape==(3,3) and np.linalg.norm(U.conj().T@U-np.eye(3))<1.e-11,'U not unitary triplet')
    G=U.T@U
    require(np.linalg.norm(G-G.T)<1.e-11 and np.linalg.norm(G.conj().T@G-np.eye(3))<1.e-11,'Invalid triplet pairing')
    # Cartesian spin-1 generator T3=-i epsilon_{3bc}, weights ordered +1,0,-1.
    weights=np.array([1.,0.,-1.])
    if t3 is not None:
        require(np.linalg.norm(np.asarray(t3,complex)@U-U@np.diag(weights))<1.e-9,'Incorrect triplet weight ordering')
    for i,j in product(range(3),repeat=2):
        if abs(weights[i]+weights[j])>1.e-10:
            require(abs(G[i,j])<1.e-9,'Triplet charge pairing violated')
    return G


def spurion_charge(majorana=False):
    # Charges under old field rephasings (F,Fc,S1,S2); external neutrino held fixed.
    charges = ({'y1':(1,0,1,0),'y2':(1,0,0,-1),'M':(2,0,0,0),'lam':(0,0,1,-1)}
               if majorana else {'y1':(0,1,1,0),'y2':(1,0,0,-1),'M':(1,1,0,0),'lam':(0,0,1,-1)})
    ans=tuple(charges['y1'][i]+charges['y2'][i]-charges['M'][i]-charges['lam'][i] for i in range(4))
    require(ans==(0,0,0,0),'Incorrect invariant source spurion')
    wrong=tuple(charges['y1'][i]+charges['y2'][i]-charges['M'][i]+charges['lam'][i] for i in range(4))
    require(wrong!=(0,0,0,0),'Incorrect lambda conjugation not detected')
    return {'invariant':'y1*y2*conjugate(MF)*conjugate(lambdaT3)','charge':list(ans),'wrong_lambda_charge':list(wrong)}


def rotate_tensor(vertex,flags,Us):
    dims=tuple(int(d) for d in vertex['dimensions'])
    require(len(dims)==len(flags),'Bad CG tensor rank')
    old=np.zeros(dims,complex)
    for entry in vertex['components']:
        ix=tuple(int(i)-1 for i in entry['indices'])
        require(len(ix)==len(dims) and all(0<=i<d for i,d in zip(ix,dims)),'Bad CG index')
        old[ix]+=complex(sp.N(sp.sympify(entry['cg'],locals={'I':sp.I}),17))
    for axis,(d,conj) in enumerate(zip(dims,flags)):
        U=np.asarray(Us[d],complex)
        require(U.shape==(d,d),'Wrong U size')
        require(np.linalg.norm(U.conj().T@U-np.eye(d))<1.e-10,'Nonunitary generator rotation')
        transformation=U.conj() if conj else U
        old=np.moveaxis(np.tensordot(old,transformation,axes=([axis],[0])),-1,axis)
    return old


def construct_components(case,benchmark,Us,short,*,eta1=1.+0.j,eta2=1.+0.j,mass_factor=1.):
    """Independent candidate construction at fixed B1 chosen Weyl basis.

    eta1/eta2 are the still-unverified Matchete/GammaCC and B2 SU2
    relative map coefficients; they are NOT fitted or silently set to physical.
    mass_factor=1 is the canonical Majorana 1/2 interpretation.
    """
    allowed=dict(model_specs())
    require(short in allowed, 'Unknown restricted T3 model')
    d1,d2,df,a=allowed[short]
    require(tuple(int(case['model'][n]) for n in ('dS1','dS2','dF','alpha')) == (d1,d2,df,a),'CG case/model mismatch')
    rep=benchmark['representation']
    require(tuple(int(rep[n]) for n in ('d_s1','d_s2','d_f','alpha'))==(d1,d2,df,a),'Benchmark/model mismatch')
    o=benchmark['base_state']['ordinary']
    y1,y2,mf=(complex_array(o[name]) for name in ('y1','y2','MF'))
    require(all(v.shape==(3,3) for v in (y1,y2,mf)),'Expected 3x3 flavour tensors')
    majorana=is_majorana(df,a)
    if majorana:require(np.linalg.norm(mf-mf.T)<1.e-10*max(np.linalg.norm(mf),1.),'Majorana MF not symmetric')
    nf=3*df if majorana else 6*df; ns=d1+d2; nc=3*df
    G=np.asarray(Us[df].T@Us[df],complex)
    if df==3:triplet_metric(Us[df])
    if df==1:require(np.linalg.norm(G-1)<1.e-10,'Bad singlet metric')
    M=np.zeros((nf,nf),complex)
    if majorana:
        M=(mass_factor*np.kron(mf,G)).astype(complex)
    else:
        # psi=(xi,chi), M_{xi_r,chi_t}=mf[r,t], M_{chi_t,xi_r}=mf[r,t]
        M[:nc,nc:]=np.kron(mf,np.eye(df));M[nc:,:nc]=M[:nc,nc:].T
    require(np.linalg.norm(M-M.T)<1.e-10*max(1.,np.linalg.norm(M)),'Weyl M not symmetric')
    cg1=rotate_tensor(case['vertices']['T3Y1CG'],FLAGS['T3Y1CG'],Us)
    cg2=rotate_tensor(case['vertices']['T3Y2CG'],FLAGS['T3Y2CG'],Us)
    require(cg1.shape==(2,df,d1) and cg2.shape==(2,df,d2),'Unexpected native CG dimensions')
    Y=np.zeros((3,nf,ns),complex); Z=np.zeros_like(Y)
    for r,k in product(range(3),range(df)):
        q=charge(df,(a+1)/2,k)
        for s in range(d1):
            factor=np.conj(cg1[0,k,s]);
            if abs(factor)<1.e-13:continue
            require(abs(q-charge(d1,a/2,s))<1.e-10, 'y1 charge mismatch')
            column=r*df+k if majorana else nc+r*df+k
            Z[:,column,s]-=eta1*np.conj(y1[:,r])*factor
        for s in range(d2):
            factor=np.conj(cg2[0,k,s]);
            if abs(factor)<1.e-13:continue
            require(abs(q-charge(d2,(a+2)/2,s))<1.e-10,'y2 charge mismatch')
            if majorana:
                Y[:,r*df:(r+1)*df,d1+s]-=eta2*np.conj(y2[:,r])[:,None]*factor*G[k,:][None,:]
            else:
                Y[:,r*df+k,d1+s]-=eta2*np.conj(y2[:,r])*factor
    return {'M':M,'Y':Y,'Z':Z,'fermion_type':'Majorana' if majorana else 'Dirac',
            'metric':G,'eta1':complex(eta1),'eta2':complex(eta2)}


def relative(a,b):
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(a),np.linalg.norm(b),1.e-100))


def congruence(M,Y,Z,D,S):
    """psi_old=D psi_new, phi_old=S phi_new; D,S unitary diagonal."""
    return (D.T@M@D, np.einsum('ais,ij,st->ajt',Y,D,S),
            np.einsum('ais,ij,st->ajt',Z,D,S.conj()))


def effective_tree_kernel(M,V):
    """External-neutrino pair Green coefficient V M^-1 V^T, no 1/2.

    V has (flavour,heavy) axes. Not a T3 one-loop neutrino mass.
    """
    M=np.asarray(M,complex);V=np.asarray(V,complex)
    return V @ np.linalg.solve(M,V.T)


def b0_finite_independent(mf2,ms2,mu2):
    """Dim-reg MSbar B0(0) finite part, independent analytic expression."""
    require(mf2>0 and ms2>0 and mu2>0,'Positive squared masses required')
    if abs(ms2-mf2)<1e-7*mf2:
        # B0(0;m2,m2) = -ln(m2/mu2)
        return -np.log(mf2/mu2)
    return 1. - (mf2*np.log(mf2/mu2)-ms2*np.log(ms2/mu2))/(mf2-ms2)


def diagonal_toy_self_energy(g,fermion_masses,scalar_masses_sq,mu2):
    """Two-component p=0 chirality-flipping Majorana self-energy.

    g[a,k,t] already includes any 1/sqrt(2) from phi=(R+iI)/sqrt(2).
    No Majorana factor 2 or 1/2 is inserted into the loop amplitude.
    """
    g=np.asarray(g,complex)
    masses=np.asarray(fermion_masses,float)
    scalars=np.asarray(scalar_masses_sq,float)
    require(g.ndim==3 and g.shape[1:]==(len(masses),len(scalars)),'Bad toy dimensions')
    out=np.zeros((g.shape[0],g.shape[0]),complex)
    for k,mf in enumerate(masses):
        for t,ms2 in enumerate(scalars):
            out+=np.outer(g[:,k,t],g[:,k,t])*mf*b0_finite_independent(mf*mf,ms2,mu2)/(16*np.pi**2)
    return out

# Independent internal-field rephasing and flavour covariance witness
# B1 conditional internal-field phase transport, independent of loop engine.
# 
# A symbolic source-action check, NOT a physical Matchete/RGBeta dictionary.
# 
# Chosen left-handed source monomials (external Higgs convention held fixed):
#  y1 * nu chi S1, y2 * nu xi S2^*, M[xi,chi] xi chi,
#  lambda * H H S1 S2^*; Majorana imposes xi=chi.
# 
# All basis changes use OLD field = U * NEW field. Coefficients therefore
# transform with U (not U^dagger). The reverse active field convention reverses
# all phase exponents; the invariant statements are unchanged.

class PhaseAuditError(ValueError):
    pass


def _phase_require(condition: bool, msg: str) -> None:
    if not condition:
        raise PhaseAuditError(msg)


OPERATORS = ('y1', 'y2', 'MF', 'lambdaT3')
FIELDS_DIRAC = ('nu', 'chi', 'xi', 'S1', 'S2')
FIELDS_MAJORANA = ('nu', 'chi', 'S1', 'S2')


def exponent_matrix(majorana: bool) -> sp.Matrix:
    """Rows are monomial field charges; conjugate scalar has charge -1."""
    if majorana:
        return sp.Matrix([[1, 1, 1, 0],
                          [1, 1, 0, -1],
                          [0, 2, 0, 0],
                          [0, 0, 1, -1]])
    return sp.Matrix([[1, 1, 0, 1, 0],
                      [1, 0, 1, 0, -1],
                      [0, 1, 1, 0, 0],
                      [0, 0, 0, 1, -1]])


def exact_invariant_witness(majorana: bool) -> dict[str, Any]:
    q = exponent_matrix(majorana)
    internal = q[:, 1:]
    invariant = sp.Matrix([1, 1, -1, -1])
    _phase_require(internal.T * invariant == sp.zeros(internal.cols, 1),
            'Source spurion not invariant under internal fields')
    _phase_require(q.T * invariant == sp.Matrix([2] + [0] * internal.cols),
            'External nu-nu covariance is incorrect')
    ns = internal.T.nullspace()
    _phase_require(len(ns) == 1 and ns[0] / ns[0][0] == invariant,
            'Expected unique invariant exponent up to scalar multiplication')
    for wrong in (sp.Matrix([1, 1, -1, 1]),
                  sp.Matrix([1, 1, 1, -1]),
                  sp.Matrix([1, -1, -1, -1]),
                  sp.Matrix([1, 0, 0, 0])):
        _phase_require(internal.T * wrong != sp.zeros(internal.cols, 1),
                'Incorrect alternative spurion accepted')
    return {
        'fermion_case': 'Majorana' if majorana else 'Dirac',
        'field_order': list(FIELDS_MAJORANA if majorana else FIELDS_DIRAC),
        'operator_order': list(OPERATORS),
        'field_exponent_matrix': [list(map(int, row)) for row in q.tolist()],
        'unique_internal_invariant_exponents': [1, 1, -1, -1],
        'invariant_source_spurion': 'y1*y2*conjugate(MF)*conjugate(lambdaT3)',
        'external_neutrino_charge': 2,
        'internal_invariant_witness_exact': True,
        'external_nu_pair_covariance_exact': True,
    }


def complex_matrix(raw: Any, name: str, shape=(3, 3)) -> np.ndarray:
    if isinstance(raw, dict):
        _phase_require(set(raw) == {'real', 'imag'}, name + ' unsupported complex encoding')
        z = np.asarray(raw['real'], dtype=float) + 1j * np.asarray(raw['imag'], dtype=float)
    else:
        z = np.asarray(raw, dtype=complex)
    _phase_require(z.shape == shape and np.all(np.isfinite(z)), name + ' must be finite '+str(shape))
    return z


def complex_scalar(raw: Any, name: str) -> complex:
    if isinstance(raw, dict):
        _phase_require(set(raw) == {'real', 'imag'}, name + ' unsupported complex encoding')
        z = complex(float(raw['real']), float(raw['imag']))
    else:
        _phase_require(not isinstance(raw, (list, tuple, np.ndarray)), name+' is not scalar')
        z = complex(raw)
    _phase_require(math.isfinite(z.real) and math.isfinite(z.imag), name+' nonfinite')
    return z


def unitary(z: Any, name: str, dimension=3) -> np.ndarray:
    z = complex_matrix(z, name, (dimension, dimension))
    _phase_require(np.linalg.norm(z.conj().T @ z - np.eye(dimension)) < 1e-11,
            name+' must be unitary')
    return z


def source_flavour_numerator(y1: Any, y2: Any, mf: Any, lam: complex) -> np.ndarray:
    """Source-coupling phase numerator, NOT the complete one-loop self-energy.

    MF is indexed [xi,chi] in the Dirac case, so the correct contraction is
    y1[nu,chi] @ MF.conj().T[chi,xi] @ y2[nu,xi].T.
    For Majorana, MF is symmetric and the same contraction applies.
    """
    a = complex_matrix(y1, 'y1')
    b = complex_matrix(y2, 'y2')
    m = complex_matrix(mf, 'MF')
    l = complex_scalar(lam, 'lambdaT3')
    return a @ m.conj().T @ b.T * l.conjugate()


def change_basis(y1: Any, y2: Any, mf: Any, lam: complex,
                 u_chi: Any, u_xi: Any | None, u_nu: Any,
                 s1_phase: float, s2_phase: float,
                 majorana: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray, complex]:
    """Field basis: old chi=Uchi new chi; old xi=Uxi new xi.

    old nu=Unu new nu, old S1=e^(i c) new S1, old S2=e^(i d) new S2.
    For a Majorana field, Uxi is absent and identically Uchi.
    """
    a = complex_matrix(y1, 'y1'); b = complex_matrix(y2, 'y2')
    m = complex_matrix(mf, 'MF'); l = complex_scalar(lam, 'lambdaT3')
    uc = unitary(u_chi, 'Uchi'); un = unitary(u_nu, 'Unu')
    if majorana:
        _phase_require(u_xi is None, 'Majorana must use the same heavy flavour basis')
        _phase_require(np.linalg.norm(m-m.T) < 1e-11*max(1.0,np.linalg.norm(m)),
                'Majorana mass tensor must be symmetric')
        ux = uc
    else:
        _phase_require(u_xi is not None, 'Dirac xi rotation missing')
        ux = unitary(u_xi, 'Uxi')
    _phase_require(math.isfinite(s1_phase) and math.isfinite(s2_phase), 'Invalid scalar rephase')
    a2 = np.exp(1j*s1_phase) * un.T @ a @ uc
    b2 = np.exp(-1j*s2_phase) * un.T @ b @ ux
    m2 = ux.T @ m @ uc
    l2 = np.exp(1j*(s1_phase-s2_phase))*l
    if majorana:
        _phase_require(np.linalg.norm(m2-m2.T) < 1e-9*max(np.linalg.norm(m2),1.0),
                'Majorana flavour rotation destroyed symmetry')
    return a2,b2,m2,l2


def phase_relative(a: Any, b: Any) -> float:
    x=np.asarray(a,complex);y=np.asarray(b,complex)
    return float(np.linalg.norm(x-y)/max(np.linalg.norm(x),np.linalg.norm(y),1e-30))


def deterministic_unitary(rng: np.random.Generator, n=3) -> np.ndarray:
    z = rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n))
    q, r = np.linalg.qr(z)
    diag = np.diag(r)
    return q @ np.diag(diag / np.abs(diag))


def test_flavour_covariance(y1: Any, y2: Any, mf: Any, lam: complex,
                            majorana: bool, seed=1234) -> dict[str, Any]:
    """Independent U(3) heavy and external rotations plus U(1) scalar phases."""
    rng = np.random.default_rng(seed)
    uc = deterministic_unitary(rng)
    ux = None if majorana else deterministic_unitary(rng)
    un = deterministic_unitary(rng)
    s1 = float(rng.uniform(-np.pi, np.pi))
    s2 = float(rng.uniform(-np.pi, np.pi))
    t = change_basis(y1,y2,mf,lam,uc,ux,un,s1,s2,majorana)
    before = source_flavour_numerator(y1,y2,mf,lam)
    after = source_flavour_numerator(*t)
    expected = un.T @ before @ un
    r = phase_relative(after, expected)
    s1old = (before+before.T)/2
    s1new = (after+after.T)/2
    r_sym = phase_relative(s1new, un.T @ s1old @ un)
    _phase_require(r < 1e-10 and r_sym < 1e-10,
            'Source spurion flavour rotation covariance failed')
    return {'seed': seed, 'majorana':majorana,
            'U3_flavour_covariance_residual':r,
            'symmetric_nu_pair_covariance_residual':r_sym,
            'source_spurion_numerator_frobenius':float(np.linalg.norm(before)),
            'conditional_only':True}


def sign_orbit_witness() -> dict[str, Any]:
    """Exact sign orbits from internal field rephasings by fourth roots of unity."""
    import itertools
    rows=[]
    for majorana in (False,True):
        q=exponent_matrix(majorana)[:,1:]
        allowed=set()
        for phases in itertools.product(range(4),repeat=q.cols):
            v=q*sp.Matrix(phases)
            mod4=tuple(int(z)%4 for z in v)
            if all(k in (0,2) for k in mod4):
                allowed.add(tuple(k//2 for k in mod4))
        # sign of conjugated coupling is the same -1 in Z2.
        _phase_require(len(allowed)==8, 'Internal rephasing orbit should contain 8 of 16 sign patterns')
        parity=lambda x: sum(x)%2
        _phase_require(all(parity(x)==0 for x in allowed), 'Odd spurion flip in field orbit')
        _phase_require(all(x in allowed for x in itertools.product((0,1),repeat=4)
                    if parity(x)==0), 'Not all even sign flips generated')
        rows.append({'fermion_case':'Majorana' if majorana else 'Dirac',
                     'allowed_internal_rephase_sign_patterns':len(allowed),
                     'even_sign_patterns_are_internal_rephasings':True,
                     'fourth_root_field_phases_sufficient':True,
                     'single_yukawa_flip_in_internal_orbit':(1,0,0,0) in allowed,
                     'both_yukawas_flip_in_internal_orbit':(1,1,0,0) in allowed,
                     'Yukawa_plus_MF_flip_in_internal_orbit':(1,0,1,0) in allowed,
                     'Yukawa_plus_lambda_flip_in_internal_orbit':(1,0,0,1) in allowed})
    return {'cases':rows, 'external_nu_convention_fixed':True}


# b1_native_action_contract independent reference
b1nativeactioncontract__doc = "B1: structural audit of Matchete's already-exported native InputForm action.\n\nThis is deliberately a small *parser*, not a loose token/regex grep, and it\nnever evaluates Mathematica. It accepts a tightly restricted multiplicative\nlanguage of symbolic action terms; unfamiliar syntax fails closed.\n\nNative source factors / chirality / conjugation are verified separately from\nan unmeasured concrete GammaCC phase and the B2 tensor basis.\n"

from dataclasses import dataclass
from fractions import Fraction
import re
from typing import Any


class ActionContractError(ValueError):
    """Native input disagrees with the asserted B1 operator contract."""


def b1nativeactioncontract__require(cond: bool, reason: str) -> None:
    if not cond:
        raise ActionContractError(reason)


@dataclass(frozen=True)
class Atom:
    name: str


@dataclass(frozen=True)
class Call:
    name: str
    args: tuple[Any, ...]


@dataclass(frozen=True)
class Sequence:
    items: tuple[Any, ...]


@dataclass(frozen=True)
class Operator:
    name: str
    args: tuple[Any, ...]


_TOKEN = re.compile(r"\s*([A-Za-z$`_][A-Za-z0-9$`_]*|\d+|[\[\]{}(),+*/^-])")


class Parser:
    def __init__(self, source: str):
        b1nativeactioncontract__require(isinstance(source, str) and len(source) < 200_000, 'Invalid InputForm text')
        self.tokens = []
        offset = 0
        while offset < len(source):
            match = _TOKEN.match(source, offset)
            b1nativeactioncontract__require(match is not None, 'Unrecognised InputForm token at position ' + str(offset))
            self.tokens.append(match.group(1))
            offset = match.end()
        b1nativeactioncontract__require(len(self.tokens) < 30_000, 'InputForm token limit exceeded')
        self.i = 0

    def peek(self) -> str | None:
        return self.tokens[self.i] if self.i < len(self.tokens) else None

    def take(self, expected: str | None = None) -> str:
        current = self.peek()
        b1nativeactioncontract__require(current is not None and (expected is None or current == expected),
                f'Expected {expected!r}, got {current!r}')
        self.i += 1
        return current

    def parse(self) -> Any:
        value = self.sum()
        b1nativeactioncontract__require(self.peek() is None, 'Trailing InputForm tokens')
        return value

    def sum(self) -> Any:
        value = self.multiply()
        while self.peek() in ('+', '-'):
            op = self.take()
            value = Operator('add' if op == '+' else 'subtract', (value, self.multiply()))
        return value

    def multiply(self) -> Any:
        value = self.unary()
        while self.peek() in ('*', '/'):
            op = self.take()
            value = Operator('multiply' if op == '*' else 'divide', (value, self.unary()))
        return value

    def unary(self) -> Any:
        if self.peek() == '-':
            self.take('-')
            value = self.unary()
            return -value if isinstance(value, Fraction) else Operator('negate', (value,))
        if self.peek() == '+':
            self.take('+')
            return self.unary()
        value = self.primary()
        if self.peek() == '^':
            self.take('^')
            value = Operator('power', (value, self.unary()))
        return value

    def arguments(self, closer: str) -> tuple[Any, ...]:
        out = []
        if self.peek() != closer:
            while True:
                out.append(self.sum())
                if self.peek() != ',':
                    break
                self.take(',')
        self.take(closer)
        return tuple(out)

    def primary(self) -> Any:
        tok = self.take()
        if tok == '(':
            value = self.sum()
            self.take(')')
            return value
        if tok == '{':
            return Sequence(self.arguments('}'))
        if tok.isdigit():
            return Fraction(int(tok))
        b1nativeactioncontract__require(bool(re.fullmatch(r'[A-Za-z$`_][A-Za-z0-9$`_]*', tok)),
                'Unexpected InputForm primary ' + tok)
        if self.peek() == '[':
            self.take('[')
            return Call(tok, self.arguments(']'))
        return Atom(tok)


def parse(source: str) -> Any:
    return Parser(source).parse()


def multiplicative(value: Any) -> tuple[Fraction, list[Call]]:
    """Exact rational numeric factor and unordered symbolic action factors.

    Deliberately reject every symbolic denominator/addition/power, which would
    require a different interpretation of the native action coefficient.
    """
    if isinstance(value, Fraction):
        return value, []
    if isinstance(value, Call):
        return Fraction(1), [value]
    if isinstance(value, Operator):
        if value.name == 'negate':
            coeff, factors = multiplicative(value.args[0])
            return -coeff, factors
        if value.name == 'multiply':
            a, af = multiplicative(value.args[0]); b, bf = multiplicative(value.args[1])
            return a*b, af+bf
        if value.name == 'divide':
            a, af = multiplicative(value.args[0]); b, bf = multiplicative(value.args[1])
            b1nativeactioncontract__require(not bf and b, 'Symbolic or zero denominator in action coefficient')
            return a/b, af
    raise ActionContractError('Unsupported additive/power/atomic native operator')


def iscall(node: Any, name: str, count: int | None = None) -> bool:
    return isinstance(node, Call) and node.name == name and (count is None or len(node.args) == count)


def named(node: Any, name: str) -> bool:
    return isinstance(node, Atom) and node.name == name


def wrapped(node: Any, wrapper: str, inner: Any = None) -> bool:
    return iscall(node, wrapper, 1) and (inner is None or node.args[0] == inner)


def field(node: Any, name: str) -> bool:
    return iscall(node, 'Field', 4) and named(node.args[0], name) and named(node.args[1],
             'Fermion' if name in ('NewFermion', 'l') else 'Scalar')


def field_form(node: Any, name: str, modifiers: tuple[str, ...] = ()) -> bool:
    while modifiers:
        b1nativeactioncontract__require(modifiers[0] in ('Bar', 'Transp'), 'Invalid expected wrapper')
        if not iscall(node, modifiers[0], 1):
            return False
        node = node.args[0]
        modifiers = modifiers[1:]
    return field(node, name)


def coupling(node: Any, name: str, conjugated: bool = False) -> bool:
    if conjugated:
        if not iscall(node, 'Bar', 1):
            return False
        node = node.args[0]
    return (iscall(node, 'Coupling', 3) and named(node.args[0], name)
            and isinstance(node.args[1], Sequence) and node.args[2] == 0)


def cg(node: Any, name: str, conjugated: bool = False) -> bool:
    if not iscall(node, 'CG', 2) or not isinstance(node.args[1], Sequence):
        return False
    first = node.args[0]
    return wrapped(first, 'Bar', Atom(name)) if conjugated else named(first, name)


def projectors(node: Any, gamma_cc: bool, proj: int | None) -> bool:
    if not iscall(node, 'DiracProduct'):
        return False
    actual = node.args
    if proj is None:
        return gamma_cc and actual == (Atom('GammaCC'),)
    required = ((Atom('GammaCC'),) if gamma_cc else ()) + (Call('Proj', (Fraction(proj),)),)
    return actual == required


def ncm(factors: list[Call]) -> Call:
    items = [f for f in factors if f.name == 'NCM']
    b1nativeactioncontract__require(len(items) == 1, 'Expected exactly one NCM bilinear')
    return items[0]


def verify_spinor(node: Call, model: str, vertex: str, hc: bool) -> dict:
    b1nativeactioncontract__require(len(node.args) in (2, 3), 'Unexpected NCM arity')
    majorana = model in ('B_m1','C_m1')
    expected = None
    # For an anticommuting Weyl field, the HC is not interchangeable with
    # the original: charge conjugation and projector must be transported.
    if vertex == 'mass':
        if majorana:
            expected = (('NewFermion', ('Transp',)), (True, None), ('NewFermion', ()))
        else:
            expected = (('NewFermion', ('Bar',)), None, ('NewFermion', ()))
    elif vertex == 'y1' and not majorana:
        expected = ((('l', ('Transp',)), (True, -1), ('NewFermion', ())) if hc
                    else (('l', ('Bar',)), (True, 1), ('NewFermion', ('Transp', 'Bar'))))
    elif vertex == 'y2' and not majorana:
        expected = ((('NewFermion', ('Bar',)), (False, -1), ('l', ())) if hc
                    else (('l', ('Bar',)), (False, 1), ('NewFermion', ())))
    else:
        expected = ((('NewFermion', ('Transp',)), (True, -1), ('l', ())) if hc
                    else (('l', ('Bar',)), (False, 1), ('NewFermion', ())))
    left, middle, right = expected
    if middle is None:
        b1nativeactioncontract__require(len(node.args) == 2, f'{model} {vertex}: Dirac mass NCM arity')
        actual_left, actual_right = node.args
    else:
        b1nativeactioncontract__require(len(node.args) == 3 and projectors(node.args[1], *middle),
                f'{model} {vertex}: wrong GammaCC/projector')
        actual_left, actual_right = node.args[0], node.args[2]
    b1nativeactioncontract__require(field_form(actual_left, *left) and field_form(actual_right, *right),
            f'{model} {vertex}: wrong NCM field ordering/conjugation')
    return {'kind': vertex, 'hc': hc, 'gamma_cc': bool(middle and middle[0]),
            'projector': middle[1] if middle else None, 'field_order_verified': True}


def verify_term(source: str, model: str, vertex: str, hc: bool = False) -> dict:
    coeff, factors = multiplicative(parse(source))
    majorana = model in ('B_m1','C_m1')
    if vertex == 'mass':
        b1nativeactioncontract__require(not hc, 'Mass HC is not separately enumerated by this native witness')
        b1nativeactioncontract__require(coeff == (Fraction(-1, 2) if majorana else Fraction(-1)),
                f'{model}: wrong fermion mass prefactor {coeff}')
        b1nativeactioncontract__require(len(factors) == 2 and sum(coupling(f, 'MF') for f in factors) == 1,
                f'{model}: mass operator factors are not exactly MF*NCM')
    else:
        b1nativeactioncontract__require(vertex in ('y1', 'y2'), 'Unsupported Yukawa')
        b1nativeactioncontract__require(coeff == Fraction(1), f'{model} {vertex}: wrong Yukawa prefactor {coeff}')
        expected_scalar = 'NewScalar1' if vertex == 'y1' else 'NewScalar2'
        scalar_bar = (hc == (vertex == 'y1'))
        wanted = [
            lambda f: coupling(f, vertex, hc),
            lambda f: cg(f, 'T3Y1CG' if vertex == 'y1' else 'T3Y2CG', hc),
            lambda f: field_form(f, expected_scalar, ('Bar',) if scalar_bar else ())]
        b1nativeactioncontract__require(len(factors) == 4 and all(sum(bool(test(f)) for f in factors) == 1 for test in wanted),
                f'{model} {vertex}: incorrect coupling/CG/scalar orientation or extra factors')
    spin = verify_spinor(ncm(factors), model, vertex, hc)
    return {'coefficient': f'{coeff.numerator}/{coeff.denominator}',
            **spin}


def verify_record(record: dict, model: str) -> dict:
    b1nativeactioncontract__require(model in ('A_p0','B_m1','C_m1'), 'Unknown representative model')
    b1nativeactioncontract__require(isinstance(record, dict) and record.get('model') == model,
            'Wrong model in native evidence')
    b1nativeactioncontract__require(record.get('format') == 't3-b1-native-restricted-action-v1' and
            record.get('status') == 'NativeActionTermsIsolated_PhysicalDictionaryPending',
            'Wrong native format or status')
    b1nativeactioncontract__require(record.get('physical_source_certified') is False and
            record.get('source_gammaCC_concrete_matrix_measured') is False and
            record.get('cg_component_coefficients_measured_here') is False,
            'Incorrect source certificate or scope claim')
    tests = record.get('tests')
    b1nativeactioncontract__require(isinstance(tests, dict) and tests and all(v is True for v in tests.values()),
            'Native Matchete checks not successful')
    flag_names = {'T3_EXPERIMENTAL_GENERAL_FERMIONS',
                  'T3_EXPERIMENTAL_GENERAL_QUADRATICS',
                  'T3_EXPERIMENTAL_GENERAL_QUARTICS',
                  'T3_EXPERIMENTAL_FLAVOR_MASSES'}
    flags = record.get('effective_flags')
    b1nativeactioncontract__require(isinstance(flags, dict) and set(flags) == flag_names and
            all(v == '0' for v in flags.values()),
            'Native run not restricted to original model flags')
    masses = record.get('mass_terms_inputform')
    b1nativeactioncontract__require(isinstance(masses, list) and len(masses) == 1 and record.get('mass_term_count') == 1,
            'Expected exactly one mass operator')
    result = {'mass': verify_term(masses[0], model, 'mass')}
    for vertex in ('y1', 'y2'):
        row = record.get('yukawas', {}).get(vertex)
        b1nativeactioncontract__require(isinstance(row, dict) and row.get('original_term_count') == 1 and
                row.get('hc_term_count') == 1, 'Native Yukawa original/HC count changed')
        orig, hc = row.get('original_terms_inputform'), row.get('hc_terms_inputform')
        b1nativeactioncontract__require(isinstance(orig, list) and len(orig) == 1 and isinstance(hc, list) and len(hc) == 1,
                'Native Yukawa term lists changed')
        result[vertex] = {'original': verify_term(orig[0], model, vertex),
                          'hc': verify_term(hc[0], model, vertex, True)}
    b1nativeactioncontract__require(record.get('source_action_LInt_inputform') and record.get('source_action_LFree_inputform'),
            'Full native action not recorded')
    # The native probe already performed symbolic term extraction from LInt/LFree.
    # Here ensure exact terms are present in the separately exported full actions.
    lint, lfree = record['source_action_LInt_inputform'], record['source_action_LFree_inputform']
    b1nativeactioncontract__require(all(term in lint for row in record['yukawas'].values()
                for key in ('original_terms_inputform', 'hc_terms_inputform')
                for term in row[key]), 'Extracted Yukawa term missing from full LInt text')
    # LFree's top-level mass may be printed without the same outer parentheses;
    # verify its MF symbol, while term-extraction provenance is native-verified.
    b1nativeactioncontract__require('Coupling[MF,' in lfree, 'Extracted MF missing from full LFree')
    return {'model': model, 'native_structure_verified': True,
            'couplings_and_chiral_projectors': result,
            'absolute_GammaCC_matrix_orientation_measured': False,
            'B2_relative_CG_phases_measured_here': False,
            'physical_source_certified': False}
