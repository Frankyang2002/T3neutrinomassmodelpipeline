"""Restricted T3 tree boundary and restricted EFT1 transport.
Cartesian SU(2) convention. Optional leading-power T3 hard term. No UV running.
"""
import json
from pathlib import Path
import numpy as np
from t3.eft1 import (
    TensorBasis, Couplings, evolve, c5_projection)
from t3.catalogue import MIXED, SPECIAL, SELF_S1, SELF_S2, ALL_MODELS
from .models import _mixed_rotation, EPS, from_parameters, scalar_labels, dimensions, normalize_model
from .fixtures import _assign_hhss_full, _write_npz
from .pipeline import W_FORMAT, B_FORMAT, W_CONVENTION, Q_CONVENTION, digest


def matrix(raw, shape):
    a = np.asarray(raw['real'], float)
    b = np.asarray(raw['imag'], float)
    if a.shape != shape or b.shape != shape or not np.isfinite([a,b]).all():
        raise ValueError(f'Expected finite real and imaginary arrays of shape {shape}')
    return a + 1j*b


PAULI = np.array([[[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]])
H = np.kron(np.eye(2),np.array([1,1j]))/np.sqrt(2)


def scalar_maps(d1,d2):
    """Maps from canonical interleaved coordinates to D1 and D2."""
    s = np.kron(np.eye(d1+d2),np.array([1,1j]))/np.sqrt(2)
    left = s[:d1].conj()
    return (EPS @ left if d1 == 2 else left), s[d1:]


def vertex(d, df):
    """L index, fermion component, real heavy scalar index."""
    if df == 1:
        return (EPS @ d)[:,None,:]
    triplet = (EPS @ PAULI)/np.sqrt(2)
    if df == 3:
        return np.einsum('tij,ja->ita',triplet,d)
    if len(d) == 1:
        return EPS[:,:,None]*d[0]
    return np.einsum('tij,ta->ija',triplet,d)


def portal(d1,d2,lam):
    """Fourth derivative of the selected HHSS potential in real components."""
    if len(d1) == 2:
        B = np.einsum('iA,ria->rAa',H.conj(),np.stack([d1,d2]))
        q = np.einsum('rs,rAa,sBb->ABab',lam,B,B)
        return 2*(q+q.swapaxes(2,3)).real
    h = np.einsum('iA,tij,jB->tAB',H.conj(),PAULI @ EPS,H.conj())
    if len(d1)==1:
        x = np.einsum('a,tb->tab',d1[0],d2)
    elif len(d2)==1:
        x = np.einsum('ta,b->tab',d1,d2[0])
    else:
        x = 1j*np.cross(d1.T[:,None,:],d2.T[None,:,:]).transpose(2,0,1)
    q = lam*np.einsum('tAB,tab->ABab',h,x)
    return 2*(q+q.swapaxes(2,3)).real


def tensors(y, masses, lam, model='B_-1'):
    """Eliminate all heavy mass eigenstates together in the given CG frame."""
    a,b,df = dimensions(model)
    n = 2*(a+b)
    d = scalar_maps(a,b)
    v = [np.einsum('pk,ita->pikta',yr,vertex(dr,df)).reshape(6,len(masses),df,n)
         for yr,dr in zip(y,d)]
    if model in MIXED:
        raw = np.einsum('ikta,jktb,k->ijab',v[0]+v[1],v[0]+v[1],1/masses)
    else:
        # Mass term -M F^T G Fc. The inverse off-diagonal block is G/M.
        metric = EPS if df == 2 else np.eye(df)
        one = np.einsum('ikta,tu,jkub,k->ijab',v[0],metric,v[1],1/masses,optimize=True)
        raw = one + one.transpose(1,0,3,2)
    tree = np.zeros((6,6,n+4,n+4),complex)
    tree[:,:,4:,4:] = (raw+raw.swapaxes(2,3))/4
    quartic = np.zeros((n+4,)*4)
    _assign_hhss_full(quartic,portal(*d,lam))
    return tree, quartic


NATIVE_TREE = 'T3-native-PL-cartesian-portal-v1'


def native_tree_factor(model):
    """Native PL coefficient in Cartesian coordinates per conjugated-Y tree."""
    if model not in ALL_MODELS:
        raise ValueError('Unknown T3 model')
    if model == 'B_-1':
        return 1.
    t = np.sqrt(2/np.sqrt(3))
    return dict(A=-t, B=-1., C=t*t, D=t, E=-t*t)[model[0]]


def native_to_cartesian(tree, model, U=None):
    """Rotate native LLSS axes from named real fields or mixed X,Y doublets."""
    native_tree_factor(model)
    if model in MIXED:
        U = np.asarray(U)
        if U.shape != (2,2) or not np.allclose(U.conj().T@U,np.eye(2),rtol=0,atol=1e-12):
            raise ValueError('Expected unitary 2x2 mixed rotation')
        R = _mixed_rotation(U)
    else:
        if U is not None:
            raise ValueError('Mixing matrix only applies to mixed doublets')
        p = []
        for d,sector in zip(dimensions(model)[:2],(SELF_S1,SELF_S2)):
            offset = len(p)
            for i in ([0,2,1] if d == 3 else range(d)):
                pair = (i,i+d) if model in sector else (2*i,2*i+1)
                p.extend(offset+j for j in pair)
        R = np.eye(len(p))[p]
    if tree.shape != (6,6,len(R),len(R)):
        raise ValueError('Unexpected native LLSS shape')
    return R@tree@R.T


def boundary(y, masses, lam, model, native=False, extra=None):
    """The potential stays Cartesian. Extra denotes the independent self vertex."""
    if extra is not None and (model not in SELF_S1|SELF_S2 or extra.shape != y.shape[1:]):
        raise ValueError('YConj requires a self sector and shape (3,K)')
    vertices = y.conj() if native else y
    if native and model == 'B_-1':
        # Relative sign from the mixed PL y1*y2 terms. Leave input untouched.
        vertices = vertices.copy()
        vertices[1] *= -1
    tree,q = tensors(vertices,masses,lam,model)
    if extra is not None:
        index = 0 if model in SELF_S1 else 1
        alt = vertices.copy()
        alt[index] = extra.conj() if native else extra
        term = tensors(alt,masses,lam,model)[0]
        # Conjugate only the self scalar by reversing its imaginary coordinates.
        split = 4+2*dimensions(model)[0]
        signs = np.ones(tree.shape[-1])
        signs[5:split:2] = -1 if index == 0 else 1
        signs[split+1::2] = -1 if index == 1 else 1
        tree += term*signs[:,None]*signs
    return (native_tree_factor(model)*tree if native else tree),q


NATIVE_HHSS = 'T3-native-PL-HHSS-v1'


def portal_names(model):
    """Original-field full16_symbolic HHSS inventory, excluding lambdaT3."""
    return tuple(f'lambdaH{i}Inv{j}' for i,d in enumerate(dimensions(model)[:2],1)
                 for j in ((1,2) if d==2 else (1,) if d==1 else (2,)))


def native_portal(model, values):
    """Fourth derivative of V in canonical real coordinates, axes H,H,S,S."""
    names = portal_names(model)
    if not isinstance(values,dict) or set(values) != {'lambdaT3',*names}:
        raise ValueError(f'Expected lambdaT3 and {names} in native_portal')
    def real(x):
        if type(x) not in (int,float) or not np.isfinite(float(x)):
            raise ValueError('Expected finite real portal component')
        return float(x)
    pair = values['lambdaT3']
    if not isinstance(pair,list) or len(pair)!=2:
        raise ValueError('Native lambdaT3 requires [real,imag]')
    z = complex(*map(real,pair)).conjugate()
    a,b,_ = dimensions(model)
    if a==2:
        lam = (-2/np.sqrt(3))*z*np.array([[0,1],[1,0]])
    else:
        lam = (-np.sqrt(2) if a==b else 2/3**.25)*z
    q = portal(*scalar_maps(a,b),lam)
    # Hessians of H^dagger sigma_i H / 2 in interleaved real fields.
    generators = (np.kron(PAULI.real,np.eye(2))-np.kron(PAULI.imag,EPS.real))/2
    for i,d,offset in [(1,a,0),(2,b,2*a)]:
        name = f'lambdaH{i}Inv'
        if d==2:
            u,v = real(values[name+'1']),real(values[name+'2'])
            singlet = -(u+np.sqrt(3)*v)/2
            adjoint = -2*u+2*v/np.sqrt(3)
        else:
            singlet = -real(values[name+('1' if d==1 else '2')])
            adjoint = 0.
        sl = slice(offset,offset+2*d)
        q[:,:,sl,sl] += singlet*np.einsum('ij,ab->ijab',np.eye(4),np.eye(2*d))
        if adjoint:
            q[:,:,sl,sl] += adjoint*np.einsum('kij,kab->ijab',generators,generators)
    return q


def triangle_reference(r, s):
    """Dimensionless Euclidean UV loop and leading-power limit, r,s=m²/M²."""
    from scipy.integrate import quad
    from scipy.special import expit
    lo,hi = sorted((np.log(r),np.log(s)))
    # u=log(k_E²/M²). Split at each propagator scale, retaining both tails.
    def integrand(u):
        return -expit(-u)*expit(u-lo)*expit(u-hi)
    edges = [-np.inf,lo,hi,0.,np.inf]
    exact = sum(quad(integrand,l,h,epsabs=2e-13,epsrel=2e-13)[0]
                for l,h in zip(edges,edges[1:]) if h>l)
    gap = hi-lo
    leading = hi + (1. if gap==0 else gap*np.exp(-gap)/(-np.expm1(-gap)))
    return exact,leading


def match_triangle(y,masses,model,native,extra,q,mass2,mf,*,hard_only=False):
    """One-loop LLHH hard region and separate direct-loop diagnostics."""
    from functools import lru_cache
    kernel = lru_cache(None)(triangle_reference)
    d,u = np.linalg.eigh(mass2)
    n = len(d)
    hard = np.zeros((6,6,4,4),complex)
    uv = np.zeros((2,3,3),complex)
    vertex = q[:4,:4,4:,4:]
    neutral = u.T@vertex[2,2]@u
    zero = np.zeros((2,2)) if dimensions(model)[0]==2 else 0.
    for k,m in enumerate(masses):
        col = slice(k,k+1)
        alt = None if extra is None else extra[:,col]
        c = boundary(y[:,:,col],masses[col],zero,model,native,alt)[0][:,:,4:,4:]
        hard += (1+2*np.log(mf/m))*np.einsum('ijab,ABab->ijAB',c,vertex)/(32*np.pi**2)
        if hard_only:
            continue
        # Independent radial integration using the same tree vertices and portal.
        weights = np.empty((2,n,n))
        for i in range(n):
            for j in range(i+1):
                weights[:,i,j] = weights[:,j,i] = kernel(d[i]/m**2,d[j]/m**2)
        ll = u.T@c[::2,::2]@u
        uv += np.einsum('ijab,ab,kab->kij',ll,neutral,weights)/(8*np.pi**2)
    return hard,uv


def scalar_indices(model):
    """Complex scalar dimensions and SM-normalised hypercharges."""
    a,b,_ = dimensions(model)
    y = int(model[2:])/2
    return ((a,y),(b,y+1))


def eft1_gauge_shifts(model):
    fields = scalar_indices(model)
    return (sum(d*y*y/3 for d,y in fields),
            sum(d*(d*d-1)/36 for d,y in fields))


def light_beta(c,q,model,gy,g2,lh,ye,yu,yd):
    """16 pi² beta restricted to invariant LLHH and LLSS with inert scalars."""
    out = np.einsum('ijab,ABab->ijAB',c,q,optimize=True)
    e = ye@ye.conj().T
    trace = np.trace(e).real+3*(np.vdot(yu,yu).real+np.vdot(yd,yd).real)
    left = np.kron(e.T,np.eye(2))
    leg = (left@c.reshape(6,-1)).reshape(c.shape)
    both = leg+leg.swapaxes(0,1)
    hh = np.s_[:,:,:4,:4]
    out[hh] += (2*lh-3*g2*g2+2*trace)*c[hh]-1.5*both[hh]
    ss = np.s_[:,:,4:,4:]
    heavy = c[ss]
    # On singlet operators the LL pair Casimir equals the scalar pair Casimir.
    # SU(2) gives 2 on symmetric weak indices and 0 on antisymmetric ones.
    swap = heavy.reshape(3,2,3,2,*heavy.shape[2:]).swapaxes(1,3).reshape(heavy.shape)
    cas = np.concatenate([np.full(2*d,gy**2*y**2+g2**2*(d*d-1)/4)
                          for d,y in scalar_indices(model)])
    gauge = gy**2*.5-1.5*g2**2-cas[:,None]-cas[None,:]
    out[ss] += .5*both[ss]+3*(gauge*heavy+g2**2*(heavy+swap))
    return out


def scalar_gauge_data(model):
    """Hermitian generators on real fields, and gauge-box coefficients."""
    from scipy.linalg import block_diag
    reps = ((2,.5),)+scalar_indices(model)
    generators = []
    for k in range(4):
        def rep(d,y):
            if k==3:
                return y*np.eye(d)
            if d==3:
                return 1j*np.cross(np.eye(3)[k],np.eye(3)).T
            return PAULI[k]/2 if d==2 else np.zeros((1,1))
        t = block_diag(*(rep(d,y) for d,y in reps))
        generators.append(1j*(np.kron(t.real,EPS.real)+np.kron(t.imag,np.eye(2))))
    g = np.array(generators)
    boxes = np.zeros((3,)+(g.shape[-1],)*4)
    for i,x in enumerate(g):
        for j,y in enumerate(g):
            a = (x@y+y@x).real
            boxes[int(i==3)+int(j==3)] += 3*np.einsum('ij,kl->ijkl',a,a)
    return g,boxes


def scalar_legs(model,gy,g2,trace):
    return np.repeat([trace-3*(gy**2/4+3*g2**2/4)]+[
        -3*(gy**2*y*y+g2**2*(d*d-1)/4) for d,y in scalar_indices(model)],
        [4]+[2*d for d,_ in scalar_indices(model)])


def quartic_beta(q,legs,boxes,gy,g2,h4):
    """Real V=m_ab phi_a phi_b/2+q_abcd phi_a phi_b phi_c phi_d/24."""
    n = len(q)
    flat = q.reshape(n*n,n*n)
    pair = (flat@flat.T).reshape(q.shape)
    pair += g2**4*boxes[0]+g2**2*gy**2*boxes[1]+gy**4*boxes[2]
    dq = pair+pair.swapaxes(1,2)+pair.swapaxes(1,3)
    two = legs[:,None]+legs
    dq += q*(two[:,:,None,None]+two)
    dq[:4,:4,:4,:4] -= 4*h4*O4
    return dq


def mass_beta(q,m,legs):
    return np.einsum('ijkl,kl->ij',q,m)+(legs[:,None]+legs)*m


def radial_tensor(d):
    pair = np.einsum('ij,kl->ijkl',np.eye(d),np.eye(d))
    return pair+pair.swapaxes(1,2)+pair.swapaxes(1,3)


O4 = radial_tensor(4)


def scalar_boundary(model,q,lh,values):
    from itertools import combinations
    n = len(q)
    q = q.copy()
    q[:4,:4,:4,:4] = lh*O4
    values = np.asarray(values,float)
    if values.shape!=(3,) or not np.isfinite(values).all():
        raise ValueError('Need three finite scalar self couplings')
    split = 4+2*dimensions(model)[0]
    a,b = slice(4,split),slice(split,n)
    q[a,a,a,a] = values[0]*radial_tensor(split-4)
    q[b,b,b,b] = values[1]*radial_tensor(n-split)
    cross = values[2]*np.einsum('ij,kl->ijkl',np.eye(split-4),np.eye(n-split))
    for axes in combinations(range(4),2):
        dst = tuple(a if k in axes else b for k in range(4))
        q[dst] = np.moveaxis(cross,(0,1),axes)
    return q


def scalar_coordinates(n):
    from itertools import combinations_with_replacement
    # Keep one coordinate per symmetric quartic, excluding H^4 (stored in lambdaH).
    keys = np.array([p for p in combinations_with_replacement(range(n),4)
                     if p[-1]>=4 and sum(i<4 for i in p)%2==0])
    ix = tuple(keys.T)
    ids = np.zeros((n,)*4,int)
    ids[ix] = np.arange(1,len(keys)+1)
    lookup = ids[tuple(np.sort(np.indices((n,)*4),axis=0))]
    return ix,lookup


def scalar_flow(model,q,mass,cfg,mf,ms):
    """Quartics and light parameters anchored at MS, quadratic terms at MF."""
    from scipy.integrate import solve_ivp
    from t3.smeft import (
        SMWeinbergInitialConditions, _pack, _unpack, _beta)
    sm = cfg['sm_at_ms']
    light = _pack(SMWeinbergInitialConditions(
        *(float(sm[k]) for k in ('gY','g2','g3','lambdaH')),
        *(matrix(cfg[k],(3,3)) for k in ('ye','yu','yd')),np.zeros((3,3),complex)))
    n = len(q)
    g,boxes = scalar_gauge_data(model)
    by,b2 = eft1_gauge_shifts(model)
    q = scalar_boundary(model,q,light[3],cfg['scalar_self_ms'])
    mh = float(cfg['higgs_mass2_mf_gev2'])
    if not np.isfinite(mh):
        raise ValueError('Expected finite Higgs mass squared')
    ix,lookup = scalar_coordinates(n)
    def unpack(z):
        gy,g2,_,lh,ye,yu,yd,_ = _unpack(z[:len(light)])
        qt = np.r_[0.,z[len(light):]][lookup]
        qt[:4,:4,:4,:4] = lh*O4
        grams = [x@x.conj().T for x in (ye,yu,yd)]
        trace,h4 = [sum(w*f(x) for w,x in zip((1,3,3),grams))
                    for f in (lambda x:np.trace(x).real,lambda x:np.vdot(x,x).real)]
        return qt,scalar_legs(model,gy,g2,trace),h4
    loop = 16*np.pi**2
    def up(t,z):
        qt,legs,h4 = unpack(z)
        dq = quartic_beta(qt,legs,boxes,z[0],z[1],h4)
        dz = _beta(t,z[:len(light)])
        dz[0] += by*z[0]**3/loop
        dz[1] += b2*z[1]**3/loop
        dz[3] = dq[0,0,0,0]/(3*loop)
        return np.r_[dz,dq[ix]/loop]
    low,high = np.log([ms,mf])
    bg = solve_ivp(up,(low,high),np.r_[light,q[ix]],method='DOP853',
                   dense_output=True,rtol=2e-10,atol=1e-13)
    if not bg.success:
        raise RuntimeError(bg.message)
    def down(t,z):
        qt,legs,_ = unpack(bg.sol(t))
        m = z.reshape(n,n)
        return mass_beta(qt,m,legs).ravel()/loop
    m0 = np.zeros((n,n))
    m0[:4,:4] = mh*np.eye(4)
    m0[4:,4:] = mass
    sol = solve_ivp(down,(high,low),m0.ravel(),method='DOP853',rtol=1e-10,atol=1e-9)
    if not sol.success:
        raise RuntimeError(sol.message)
    m1 = sol.y[:,-1].reshape(n,n)
    m1 = (m1+m1.T)/2
    def at(t):
        z = bg.sol(t)
        qt = unpack(z)[0]
        qt[:4,:4,:4,:4] = 0.  # light_beta already includes 2 lambdaH C5
        return z[:len(light)],qt
    snapshots = dict(quartic_real_full_mf=unpack(bg.y[:,-1])[0],
                     mass_squared_full_mf=m0,mass_squared_full_ms=m1,
                     scalar_gauge_generators_full=g)
    return q,m1[4:,4:],at,snapshots


def light_flow(model,tree,initial,q,cfg,mf,ms,at=None,strict_initial=None):
    """Run light inputs up from MS, then transport Wilson coefficients down."""
    from scipy.integrate import solve_ivp
    from t3.smeft import (
        SMWeinbergInitialConditions, _pack, _unpack, _beta)
    sm = cfg['sm_at_ms']
    state = SMWeinbergInitialConditions(
        *(float(sm[k]) for k in ('gY','g2','g3','lambdaH')),
        *(matrix(cfg[k],(3,3)) for k in ('ye','yu','yd')),np.zeros((3,3),complex))
    by,b2 = eft1_gauge_shifts(model)
    loop = 16*np.pi**2
    # V = lambdaH (H†H)^2/2. Three heavy-pair channels in beta_0000.
    portal_sq = np.sum(q[0,0,4:,4:]**2)
    def background(t,z):
        dz = _beta(t,z)
        dz[0] += by*z[0]**3/loop
        dz[1] += b2*z[1]**3/loop
        dz[3] += portal_sq/loop
        return dz
    low,high = np.log([ms,mf])
    if at is None:
        bg = solve_ivp(background,(low,high),_pack(state),method='DOP853',
                       dense_output=True,rtol=1e-10,atol=1e-14)
        if not bg.success:
            raise RuntimeError(bg.message)
        at = lambda t: (bg.sol(t),q)
    top = at(high)[0]
    def rhs(t,z):
        zsm,qt = at(t)
        gy,g2,_,lh,ye,yu,yd,_ = _unpack(zsm)
        return light_beta(z.reshape(tree.shape),qt,model,gy,g2,lh,ye,yu,yd).ravel()/loop
    sol = solve_ivp(rhs,(high,low),initial.ravel(),method='DOP853',rtol=1e-10,
                    atol=max(1e-100,np.max(abs(initial))*1e-17))
    if not sol.success:
        raise RuntimeError(sol.message)
    # At strict order evaluate all couplings at the common MS reference point.
    strict = (initial if strict_initial is None else strict_initial)+(low-high)*rhs(
        high if strict_initial is None else low,tree.ravel()).reshape(tree.shape)
    return dict(final=sol.y[:,-1].reshape(tree.shape),fixed_order_full=strict,
                solver=dict(method='DOP853',nfev=sol.nfev,delta_bY=by,delta_b2=b2,
                            gY_MF=float(top[0]),g2_MF=float(top[1]),
                            lambdaH_MF=float(top[3])))


def prepare(config, directory):
    config = Path(config)
    cfg = json.loads(config.read_text(encoding='utf-8-sig'))
    model = normalize_model(cfg['model'])
    from .uv import FORMAT, evolve_uv
    high = cfg['format']==FORMAT
    if high:
        if any(k in cfg for k in ('scalar_self_ms','higgs_mass2_mf_gev2','sm_at_ms')):
            raise ValueError('UV inputs must use a single UV boundary')
        if cfg.get('eft1_flow','dynamic_scalar')!='dynamic_scalar':
            raise ValueError('UV mode requires dynamic_scalar')
        cfg['eft1_flow'] = 'dynamic_scalar'
    elif any(k in cfg for k in ('mu_uv_gev','sm_at_uv','scalar_self_uv',
                                 'additional_quartics_uv','higgs_mass2_uv_gev2')):
        raise ValueError('UV inputs require the Cartesian UV format')
    legacy = cfg['format']=='B_-1-quartic-only-v1' and model=='B_-1'
    native_hhss = cfg['format'] == NATIVE_HHSS
    native = native_hhss or cfg['format'] == NATIVE_TREE
    if native:
        native_tree_factor(model)
    if not high and not legacy and not native and cfg['format'] != 'T3-cartesian-quartic-v1':
        raise ValueError('Expected T3-cartesian-quartic-v1')
    majorana = model in MIXED
    key_mass = 'majorana_masses_gev' if majorana else 'dirac_masses_gev'
    if 'heavy_mass_matrix_gev' in cfg:
        if not high or any(k in cfg for k in ('majorana_masses_gev','dirac_masses_gev')):
            raise ValueError('Use one heavy mass representation at the UV scale')
        raw = cfg['heavy_mass_matrix_gev']
        k = len(raw['real'])
        matrix_uv = matrix(raw,(k,k))
        if not k:
            raise ValueError('Empty heavy mass matrix')
        # Singular values here check the hierarchy. The full matrix runs to MF.
        cfg[key_mass] = np.linalg.svd(matrix_uv,compute_uv=False).tolist()
    if key_mass not in cfg or ('dirac_masses_gev' if majorana else 'majorana_masses_gev') in cfg:
        raise ValueError(f'{model} requires {key_mass}')
    mf, ms = float(cfg['mu_f_gev']), float(cfg['mu_s_gev'])
    masses = np.asarray(cfg[key_mass],float)
    if (not np.isfinite([mf,ms]).all() or not mf>ms>0 or masses.ndim!=1 or
            not masses.size or not np.isfinite(masses).all() or np.min(masses)<=ms):
        raise ValueError('Require MF > MS > 0 and all fermion masses above MS')
    y = matrix(cfg['Y'],(2,3,len(masses)))
    if native_hhss != ('native_portal' in cfg):
        raise ValueError('native_portal requires T3-native-PL-HHSS-v1 and vice versa')
    if native_hhss:
        if 'lambda5' in cfg or 'lambdaT3' in cfg:
            raise ValueError('Do not combine native and Cartesian portals')
        hhss = native_portal(model,cfg['native_portal'])
        lam = np.zeros((2,2)) if dimensions(model)[0]==2 else 0.
    elif dimensions(model)[0] == 2:
        lam = matrix(cfg['lambda5'],(2,2))
        if 'lambdaT3' in cfg or not np.array_equal(lam,lam.T):
            raise ValueError('Expected only a complex symmetric lambda5')
        if not majorana and np.any(lam.diagonal()):
            raise ValueError('Charged fermion models require zero diagonal lambda5')
    else:
        lam = complex(*cfg['lambdaT3'])
        if 'lambda5' in cfg or not np.isfinite(lam):
            raise ValueError('Expected only a finite complex lambdaT3')
    mu = complex(*cfg['scalar_mixing_gev2'])
    if model not in SPECIAL and mu != 0:
        raise ValueError('Forbidden scalar bilinear')
    mass = from_parameters(model,*cfg['scalar_diagonal_gev2'],
                           mu_sq=mu if model in SPECIAL else None)
    m2 = np.linalg.eigvalsh(mass.mass2_canonical_gev2)
    if m2[0]<=0 or m2[-1]>=min(masses)**2:
        raise ValueError('Scalar masses must be positive and below every heavy fermion')
    extra = matrix(cfg['YConj'],(3,len(masses))) if 'YConj' in cfg else None
    tree,q = boundary(y,masses,lam,model,native,extra)
    if native_hhss:
        _assign_hhss_full(q,hhss)
    ns = tree.shape[-1]
    basis = TensorBasis(6,ns,((0,1),(2,3),(4,5)),(0,1,2,3))
    point = Couplings(np.zeros((6,6,ns),complex),q,())
    # The legacy quartic-only path uses a zero light background.
    scale = float(np.max(abs(tree)))
    matching = cfg.get('fermion_matching','t3_triangle' if high else 'tree')
    if matching not in ('tree','t3_triangle'):
        raise ValueError('Unknown fermion_matching')
    initial = tree.copy()
    diagnostic = {}
    origin = 'C_tree + log(MS/MF)*beta_tree/(16*pi^2)'
    flow = cfg.get('eft1_flow','quartic_only')
    m_ms = mass.mass2_canonical_gev2
    snapshots = {}
    if flow!='dynamic_scalar' and ('scalar_self_ms' in cfg or 'higgs_mass2_mf_gev2' in cfg):
        raise ValueError('Scalar running inputs require dynamic_scalar')
    audit = None
    if high:
        cfg,rotated,masses,q,m_ms,at,snapshots,audit = evolve_uv(
            cfg,model,q,m_ms,y,extra,masses,mf,ms)
        y,extra = rotated[:2],rotated[2] if len(rotated)==3 else None
        tree,_ = boundary(y,masses,lam,model,False,extra)
        initial = tree.copy()
    elif flow=='dynamic_scalar':
        q,m_ms,at,snapshots = scalar_flow(model,q,m_ms,cfg,mf,ms)
        ev = np.linalg.eigvalsh(m_ms)
        if ev[0]<=0 or ev[-1]>=min(masses)**2:
            raise ValueError('Evolved scalar masses violate the required hierarchy')
    if matching == 't3_triangle':
        hard,uv = match_triangle(y,masses,model,native,extra,q,m_ms,mf)
        initial[:,:,:4,:4] = hard
        diagnostic = dict(C5_hard_MF=c5_projection(initial,basis),
                          C5_UV_exact=uv[0],C5_UV_leading=uv[1])
        origin += ' + C_hard_T3(MF)'
    if flow=='dynamic_scalar':
        strict_initial = initial.copy()
        if matching=='t3_triangle':
            hard,_ = match_triangle(y,masses,model,native,extra,at(np.log(mf))[1],m_ms,mf,hard_only=True)
            initial[:,:,:4,:4] = hard
            diagnostic['C5_hard_strict_reference'] = diagnostic['C5_hard_MF']
            diagnostic['C5_hard_MF'] = c5_projection(initial,basis)
        origin += ' (MS couplings, evolved MS masses)'
        result = light_flow(model,tree,initial,q,cfg,mf,ms,at,strict_initial)
    elif flow == 'light_sm':
        result = light_flow(model,tree,initial,q,cfg,mf,ms)
    elif flow == 'quartic_only':
        result = evolve(basis,initial,mf,ms,[ms,mf],[point,point],points=2,
                        rtol=1e-10,atol=max(scale*1e-17,1e-100))
        if diagnostic:
            # Strict order excludes beta acting on the one-loop boundary.
            beta_tree = np.einsum('ijab,ABab->ijAB',tree,q,optimize=True)
            result['fixed_order_full'] = initial + np.log(ms/mf)*beta_tree/(16*np.pi**2)
    else:
        raise ValueError('Expected eft1_flow dynamic_scalar, light_sm or quartic_only')
    key = model+'-'+flow.replace('_','-')+':'+digest(config)
    common = dict(model=model, matching_context_id=key, matched_seed_id=key,
                  lagrangian_source_id=key, scheme='MSbar', units='GeV',
                  mu_f_gev=mf,mu_s_gev=ms,synthetic_fixture=True)
    labels = scalar_labels(model)
    frame = model+':canonical_interleaved'
    w = dict(common,format=W_FORMAT,tensor_npz='wilson_at_MS.npz',
             canonical_wilson_convention=W_CONVENTION,scalar_basis_id=frame,
             scalar_source_real_labels=labels,lepton_indices=[[0,1],[2,3],[4,5]],
             higgs_source_indices=list(range(4)),heavy_source_indices=list(range(4,ns)),
             wilson_evolved_to_ms=True,includes_eft1_weinberg=True,
             legacy_direct_llss_to_c5_log_added=False,strict_1loop_endpoint_at_ms=True,
             strict_1loop_origin=origin,fermion_matching=matching,
             independent_conjugate_vertex=extra is not None,
             relative_y2_sign=-1 if native and model=='B_-1' else 1,
             fermion_input_format=cfg['format'], native_PL_factor=native_tree_factor(model) if native else None,
             eft1_flow=flow,eft1_solver=result['solver'])
    if audit:
        w['uv_running'] = audit
    b = dict(common,format=B_FORMAT,tensor_npz='background.npz',
             quartic_potential_convention=Q_CONVENTION,quartic_inventory_status='full_tensor',
             wilson_scalar_basis_id=frame,background_scalar_basis_id=frame,
             scalar_background_real_labels=labels,single_common_scalar_threshold=True,
             scalar_mass_origin='synthetic_algebra_only',sm_couplings_at_ms=cfg['sm_at_ms'])
    arrays = dict(mass_squared_gev2_ms=m_ms,**snapshots,
                  R_wilson_from_background=np.eye(ns-4),quartic_real_full_ms=q)
    for k in ('ye','yu','yd'):
        arrays[k] = matrix(cfg[k],(3,3))
    wp = _write_npz(directory/'wilson.json',w,dict(C_psi2phi2_ms=result['final'],
        C_psi2phi2_tree_mf=tree,C_psi2phi2_ms_strict_1loop=result['fixed_order_full'],
        C5_EFT1_ms=c5_projection(result['final'],basis),**diagnostic))
    return wp,_write_npz(directory/'background.json',b,arrays)


def example(model, directory, native=False, matched=False, light=False, dynamic=False, uv=False):
    """Generate one reproducible diagnostic from the shared mass/flavour point."""
    from importlib.resources import files
    cfg = json.loads(files('t3').joinpath('example.json').read_text(encoding='utf8'))
    cfg.update(model=model, format='T3-cartesian-quartic-v1')
    if model not in SPECIAL:
        cfg['scalar_mixing_gev2'] = [0,0]
    if model not in MIXED:
        cfg['dirac_masses_gev'] = cfg.pop('majorana_masses_gev')
        if dimensions(model)[0] == 2:
            cfg['lambda5'] = dict(real=[[0,.08],[.08,0]],imag=[[0,.01],[.01,0]])
        else:
            del cfg['lambda5']
            cfg['lambdaT3'] = [.08,.01]
    if native:
        cfg.pop('lambda5',None)
        cfg.pop('lambdaT3',None)
        values = {k:0.01*i for i,k in enumerate(portal_names(model),1)}
        cfg.update(format=NATIVE_HHSS,native_portal=dict(values,lambdaT3=[.08,.01]))
    if light:
        cfg['eft1_flow'] = 'light_sm'
    if dynamic:
        cfg.update(eft1_flow='dynamic_scalar',scalar_self_ms=[.12,.10,.03],
                   higgs_mass2_mf_gev2=-7800.)
    if matched:
        cfg['fermion_matching'] = 't3_triangle'
    if uv:
        from .uv import FORMAT
        cfg.update(format=FORMAT,mu_uv_gev=1e6,sm_at_uv=cfg.pop('sm_at_ms'),
                   scalar_self_uv=cfg.pop('scalar_self_ms'),
                   higgs_mass2_uv_gev2=cfg.pop('higgs_mass2_mf_gev2'))
        key = 'majorana_masses_gev' if model in MIXED else 'dirac_masses_gev'
        cfg[key] = [8e4,1e5,1.2e5]
        if model in SELF_S1|SELF_S2:
            cfg['YConj'] = {k:(.25*np.array(v[0])).tolist() for k,v in cfg['Y'].items()}
    directory.mkdir(parents=True,exist_ok=True)
    path = directory/'fermion.json'
    path.write_text(json.dumps(cfg,indent=2)+'\n')
    return prepare(path,directory)
