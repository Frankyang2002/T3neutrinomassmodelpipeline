"""Restricted real-Cartesian beta functions and renormalisable background transport; not the general RGBeta source."""
from __future__ import annotations

import numpy as np
from Numerical.running.IVP import integrate_log_ivp

# Restricted Cartesian real components
from Numerical.matching.mass_basis.ScalarMassBasis import dimensions, EPS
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


# Restricted renormalisable scalar background
def scalar_indices(model):
    """Complex scalar dimensions and SM-normalised hypercharges."""
    a,b,_ = dimensions(model)
    y = int(model[2:])/2
    return ((a,y),(b,y+1))


def eft1_gauge_shifts(model):
    fields = scalar_indices(model)
    return (sum(d*y*y/3 for d,y in fields),
            sum(d*(d*d-1)/36 for d,y in fields))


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


# General Z2-even renormalisable quartic potential in canonical real coordinates.
QUARTIC_BASIS_VERSION = "T3-real-Cartesian-invariant-quartics-v1"


def quartic_singlet_count(model, higgs_count):
    """Independent weight-character count in Sym^h(H) x Sym^(4-h)(S).

    Complexification of each real scalar representation contains both the
    original complex representation and its conjugate. Twice hypercharge
    and twice isospin are integers. Singlets are N(T3=0,Y=0)-N(T3=1,Y=0).
    """
    from itertools import combinations_with_replacement, product
    if higgs_count not in (0,2,4):
        raise ValueError('Quartics must be Z2 even')
    def weights(d,y):
        return [(q,m) for q in (int(round(2*y)),-int(round(2*y)))
                for m in range(-(d-1),d,2)]
    h=weights(2,.5)
    b=[w for d,y in scalar_indices(model) for w in weights(d,y)]
    def totals(w,p):
        return [(sum(x[0] for x in v),sum(x[1] for x in v))
                for v in combinations_with_replacement(w,p)]
    count=[0,0]
    for a,c in product(totals(h,higgs_count),totals(b,4-higgs_count)):
        if a[0]+c[0]==0 and a[1]+c[1] in (0,2):
            count[(a[1]+c[1])//2]+=1
    return count[0]-count[1]


from functools import lru_cache
@lru_cache(maxsize=48)
def invariant_quartic_basis(model,higgs_count):
    """Orthonormal real quartic tensors spanning the full invariant subspace.

    Construct the exact representation of each generator on the normalized
    symmetric four-field occupation states, then find the common kernel.
    Deterministic projected-coordinate Gram-Schmidt removes arbitrary
    eigenvector choices from degenerate null spaces. No native CG phase is
    assumed. Output basis convention is full derivative Q=d^4V/dphi^4.
    """
    from itertools import combinations_with_replacement, permutations
    from math import factorial, sqrt
    from scipy.sparse import coo_matrix, vstack
    from scipy.linalg import eigh
    if higgs_count not in (0,2,4):
        raise ValueError('Quartics must be Z2 even')
    g,_=scalar_gauge_data(model)
    n=g.shape[-1]
    keys=[k for k in combinations_with_replacement(range(n),4) if sum(a<4 for a in k)==higgs_count]
    lookup={k:i for i,k in enumerate(keys)}
    dim=len(keys)
    ops=[]
    occupation=[np.bincount(k,minlength=n) for k in keys]
    for gen in (1j*g).real:
        irow,jcol,data=[],[],[]
        for j,occ in enumerate(occupation):
            for a in np.flatnonzero(occ):
                for b in np.flatnonzero(abs(gen[:,a])>1e-14):
                    if b==a:
                        i=j; value=occ[a]*gen[b,a]
                    else:
                        new=occ.copy();new[a]-=1;new[b]+=1
                        i=lookup[tuple(np.repeat(np.arange(n),new))]
                        value=sqrt(occ[a]*(occ[b]+1))*gen[b,a]
                    irow.append(i);jcol.append(j);data.append(value)
        ops.append(coo_matrix((data,(irow,jcol)),shape=(dim,dim)).tocsr())
    operator=vstack(ops,format='csr')
    gram=(operator.T@operator).toarray()
    expected=quartic_singlet_count(model,higgs_count)
    vals,vecs=eigh(gram,driver="evd")
    if expected<1 or max(abs(vals[:expected]))>1e-9 or (expected<dim and vals[expected]<1e-7):
        raise RuntimeError('Gauge-kernel rank disagrees with independent character count')
    u=vecs[:,:expected]
    vectors=[];pivots=[]
    for j in range(dim):
        # Gram-Schmidt in the small null-space coordinate space.
        v=u[j].copy()
        for _ in range(2):
            for w in vectors: v-=np.dot(v,w)*w
        norm=float(np.linalg.norm(v))
        if norm>1e-8:
            vectors.append(v/norm);pivots.append(keys[j])
        if len(vectors)==expected: break
    if len(vectors)!=expected: raise RuntimeError('Failed to generate canonical invariant coordinates')
    coordinates=u@np.stack(vectors,axis=1)
    if np.linalg.norm(operator@coordinates)>1e-8:
        raise RuntimeError(f'Generated quartic tensors are not gauge invariant: {np.linalg.norm(operator@coordinates)}')
    basis=np.zeros((expected,)+(n,)*4)
    for j,key in enumerate(keys):
        orbit=sorted(set(permutations(key)))
        for idx in orbit: basis[(slice(None),)+idx]=coordinates[j]/sqrt(len(orbit))
    # Cached immutable tensors prevent accidental modification of the basis.
    basis.setflags(write=False)
    return tuple(pivots),basis


def general_quartic_tensor(model,coefficients):
    """Construct arbitrary HHSS and SSSS sectors, not native named couplings."""
    if not isinstance(coefficients,dict) or set(coefficients)!={'version','HHSS','SSSS'}:
        raise ValueError('Require version, HHSS and SSSS invariant coordinates')
    if coefficients['version']!=QUARTIC_BASIS_VERSION:
        raise ValueError('Unexpected invariant quartic coordinate convention')
    q=None
    for key,h in (('HHSS',2),('SSSS',0)):
        pivots,basis=invariant_quartic_basis(model,h)
        values=np.asarray(coefficients[key],float)
        if values.shape!=(len(pivots),) or not np.isfinite(values).all():
            raise ValueError(f'{model} {key}: expected {len(pivots)} finite real coefficients')
        term=np.einsum('k,kabcd->abcd',values,basis,optimize=True)
        q=term if q is None else q+term
    return q


def quartic_basis_catalogue(model):
    """Portable sparse tensor inventory with explicit zero-based component labels."""
    from Numerical.matching.mass_basis.ScalarMassBasis import scalar_labels
    data={'version':QUARTIC_BASIS_VERSION,'model':model,
          'coordinates':['H[1,R]','H[1,I]','H[2,R]','H[2,I]']+list(scalar_labels(model)),
          'normalization':'V=Q_abcd phi_a phi_b phi_c phi_d/24; basis tensors Frobenius-orthonormal'}
    from itertools import combinations_with_replacement
    for name,h in (('HHSS',2),('SSSS',0)):
        pivots,basis=invariant_quartic_basis(model,h)
        keys=list(combinations_with_replacement(range(basis.shape[1]),4))
        data[name]=[{'pivot':list(p),'derivatives':[
            [*k,float(t[k])] for k in keys if abs(t[k])>1e-10]}
            for p,t in zip(pivots,basis)]
    return data


def _scalar_input_boundary(model,q,lh,cfg,scale):
    if 'quartic_basis_coefficients' in cfg:
        if 'scalar_self_'+scale.lower() in cfg:
            raise ValueError('General invariant quartics replace the legacy radial scalar couplings')
        result=q.copy()
        result[:4,:4,:4,:4]=lh*O4
        return result
    return scalar_boundary(model,q,lh,cfg['scalar_self_'+scale.lower()])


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
    solve_ivp = integrate_log_ivp
    from Numerical.running.SMEFT import (
        SMWeinbergInitialConditions, _pack, _unpack, _beta)
    sm = cfg['sm_at_ms']
    light = _pack(SMWeinbergInitialConditions(
        *(float(sm[k]) for k in ('gY','g2','g3','lambdaH')),
        *(matrix(cfg[k],(3,3)) for k in ('ye','yu','yd')),np.zeros((3,3),complex)))
    n = len(q)
    g,boxes = scalar_gauge_data(model)
    by,b2 = eft1_gauge_shifts(model)
    q = _scalar_input_boundary(model,q,light[3],cfg,'MS')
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


# Restricted Cartesian UV beta and common F threshold
# One-loop Cartesian T3 background, with a common heavy-fermion threshold.
#
# Odd heavy scalars and fermions, no scalar cubics. Use canonical Weyl
# vertices, never infer individual UV couplings from a PL product.
import numpy as np
solve_ivp = integrate_log_ivp
from common.T3Model import MIXED, SELF_S1, SELF_S2
from Numerical.matching.mass_basis.ScalarMassBasis import dimensions, EPS
from Numerical.matching.mass_basis.FermionMassBasis import diagonalize
from Numerical.matching.ScalarMatching import scalar_gauge_ward_residuals

FORMAT = 'T3-cartesian-UV-v1'
LOOP = 16*np.pi**2


def heavy_gauge(model,k):
    d = dimensions(model)[2]
    y = (int(model[2:])+1)/2
    count = k*(1 if model in MIXED else 2)
    return count*2*d*y*y/3, count*d*(d*d-1)/18


class Vertices:
    """Real scalar index, lepton weak index, heavy partner and weak index."""
    def __init__(self,model,k):
        a,b,d = dimensions(model)
        self.model,self.k,self.d = model,k,d
        self.copies = 1 if model in MIXED else 2
        self.metric = EPS if d==2 else np.eye(d)
        self.n = 2*(a+b)
        maps = scalar_maps(a,b)
        legs = [(0,maps[0]),(1,maps[1])]
        if model in SELF_S1|SELF_S2:
            j = int(model in SELF_S2)
            legs.append((j,maps[j].conj()))
        basis = np.zeros((len(legs),self.n,2,self.copies,d),complex)
        for i,(j,dr) in enumerate(legs):
            basis[i,:,:,j%self.copies,:] = vertex(dr,d).transpose(2,0,1)
        self.basis = basis
        self.norm = np.sum(abs(basis)**2,axis=(1,2,3,4))
        self.yf = (int(model[2:])+1)/2

    def expand(self,y):
        return np.einsum('xaicd,xpk->apickd',self.basis,y).reshape(self.n,6,-1)

    def project(self,a):
        z = a.reshape(self.n,3,2,self.copies,self.k,self.d)
        return np.einsum('xaicd,apickd->xpk',self.basis.conj(),z)/self.norm[:,None,None]

    def mass(self,m):
        block = np.kron(m,self.metric)
        if self.copies==1:
            return block
        zero = np.zeros_like(block)
        return np.block([[zero,block],[block.T,zero]])

    def mass_project(self,w):
        size = self.k*self.d
        block = w[:size,-size:].reshape(self.k,self.d,self.k,self.d)
        return np.einsum('iajb,ab->ij',block,self.metric.conj())/self.d


def fermion_beta(v,y,m,ye,gy,g2,q,m2):
    """Additional UV terms in 16 pi² beta. SM lepton terms already in _beta."""
    a = v.expand(y)
    adj = a.conj().swapaxes(1,2)
    left = (a@adj).sum(axis=0)
    right = (adj@a).sum(axis=0)
    lepton = np.kron((ye@ye.conj().T).T,np.eye(2))
    cf = gy**2*v.yf**2+g2**2*(v.d**2-1)/4
    cl = (gy**2+3*g2**2)/4
    ar = a.reshape(v.n,-1)
    gamma = 2*(ar@ar.conj().T).real
    da = .5*((left+lepton)@a+a@right)-3*(cf+cl)*a
    da += (gamma@ar).reshape(a.shape)
    # 2 sum_b A_b A_a^dag A_b for symmetric Weyl Yukawa matrices.
    da += 2*np.sum((a[None]@adj[:,None])@a[None],axis=1)
    dy = v.project(da)
    if np.linalg.norm(da-v.expand(dy))>1e-9*max(np.linalg.norm(da),1e-20):
        raise ValueError('UV Yukawa flow leaves selected invariant basis')
    mass = v.mass(m)
    dm = v.mass_project(.5*(right.T@mass+mass@right)-6*cf*mass)
    if v.copies==1:
        dm = (dm+dm.T)/2
    left3 = left.reshape(3,2,3,2).trace(axis1=1,axis2=3)/2
    dye = .5*left3.conj()@ye

    # Wave functions and the fermion determinant -Tr[(M(phi)^dag M(phi))^2].
    n = len(q)
    g = np.zeros((n,n))
    g[4:,4:] = gamma
    first = (g@q.reshape(n,-1)).reshape(q.shape)
    dq = first+first.swapaxes(0,1)+first.swapaxes(0,2)+first.swapaxes(0,3)
    ds = g@m2+m2@g
    am = (a@mass.conj().T).reshape(v.n,-1)
    ds[4:,4:] -= 8*(am@am.conj().T).real
    # Left block of Y(phi)Y(phi)^dag. H and S use disjoint right fields.
    h = np.einsum('pr,ia->apir',ye.conj(),H.conj()).reshape(4,6,3)
    pair = np.zeros((n,n,6,6),complex)
    pair[:4,:4] = h[:,None]@h.conj().transpose(0,2,1)[None]
    pair[4:,4:] = a[:,None]@adj[None]
    pair = ((pair+pair.swapaxes(0,1))/2).reshape(n*n,36)
    box = -16*(pair@pair.conj().T).real.reshape(q.shape)
    box[:4,:4,:4,:4] = 0.  # SM H^4 already included
    dq += box+box.swapaxes(1,2)+box.swapaxes(1,3)
    return dy,dm,dye,dq,ds


def evolve_uv(cfg,model,q,mass,y,extra,masses,mf,ms):
    """One high-scale input. Run to MF, remove F, run the scalar EFT to MS."""
    from Numerical.running.SMEFT import (SMWeinbergInitialConditions, _pack, _unpack, _beta, _pack_complex_matrix)
    from Numerical.matching.FermionMatching import direct_triangle
    start = float(cfg['mu_uv_gev'])
    if not np.isfinite(start) or not start>mf:
        raise ValueError('Require mu_uv_gev > mu_f_gev')
    k = len(masses)
    v = Vertices(model,k)
    if len(v.norm)==3:
        y = np.concatenate([y,(np.zeros_like(y[0]) if extra is None else extra)[None]])
    elif extra is not None:
        raise ValueError('YConj outside self sector')
    m = (matrix(cfg['heavy_mass_matrix_gev'],(k,k)) if 'heavy_mass_matrix_gev' in cfg
         else np.diag(masses).astype(complex))
    if model in MIXED and not np.allclose(m,m.T,rtol=1e-11,atol=1e-12):
        raise ValueError('Majorana mass matrix must be symmetric')
    sm = cfg['sm_at_uv']
    light = _pack(SMWeinbergInitialConditions(
        *(float(sm[key]) for key in ('gY','g2','g3','lambdaH')),
        *(matrix(cfg[key],(3,3)) for key in ('ye','yu','yd')),np.zeros((3,3),complex)))
    n = len(q)
    m0 = np.zeros((n,n))
    m0[:4,:4] = float(cfg['higgs_mass2_uv_gev2'])*np.eye(4)
    m0[4:,4:] = mass
    q = _scalar_input_boundary(model,q,light[3],cfg,'UV')
    # Additional fully symmetric derivatives in the real Cartesian basis.
    from itertools import permutations
    seen = set()
    for row in cfg.get('additional_quartics_uv',[]):
        if not isinstance(row,list) or len(row)!=5:
            raise ValueError('Expected [a,b,c,d,value] in additional_quartics_uv')
        idx,value = tuple(row[:4]),row[4]
        if (not all(type(i) is int and 0<=i<n for i in idx) or
                tuple(sorted(idx))!=idx or idx in seen or sum(i>=4 for i in idx) not in (2,4)
                or type(value) not in (int,float) or not np.isfinite(value)):
            raise ValueError('Invalid, repeated or noncanonical UV quartic')
        seen.add(idx)
        for perm in set(permutations(idx)):
            q[perm] += value
    generators,boxes = scalar_gauge_data(model)
    ix,lookup = scalar_coordinates(n)
    offset = len(light)+len(ix[0])
    end = offset+n*n
    shift = np.array(eft1_gauge_shifts(model))
    full_shift = shift+heavy_gauge(model,k)

    def pack_heavy(y,m):
        z = np.concatenate([y.ravel(),m.ravel()])
        return np.r_[z.real,z.imag]

    def heavy(z):
        re,im = np.split(z[end:],2)
        u = re+1j*im
        return u[:y.size].reshape(y.shape),u[y.size:].reshape(k,k)

    def background(z):
        qt = np.r_[0.,z[len(light):offset]][lookup]
        qt[:4,:4,:4,:4] = z[3]*O4
        return qt,z[offset:end].reshape(n,n)

    def rhs(t,z):
        active = len(z)>end
        smz = z[:len(light)]
        gy,g2,_,_,ye,yu,yd,_ = _unpack(smz)
        qt,m2 = background(z)
        grams = [x@x.conj().T for x in (ye,yu,yd)]
        trace,h4 = [sum(w*f(x) for w,x in zip((1,3,3),grams))
                    for f in (lambda x:np.trace(x).real,lambda x:np.vdot(x,x).real)]
        legs = scalar_legs(model,gy,g2,trace)
        dq = quartic_beta(qt,legs,boxes,gy,g2,h4)
        ds = mass_beta(qt,m2,legs)
        dz = _beta(t,smz)*LOOP
        dz[:2] += (full_shift if active else shift)*z[:2]**3
        tail = np.empty(0)
        if active:
            dy,dm,dye,extra_q,extra_s = fermion_beta(v,*heavy(z),ye,gy,g2,qt,m2)
            dz[4:22] += _pack_complex_matrix(dye)
            dq += extra_q
            ds += extra_s
            tail = pack_heavy(dy,dm)
        dz[3] = dq[0,0,0,0]/3
        return np.r_[dz,dq[ix],ds.ravel(),tail]/LOOP

    def check(qt,mt):
        report = scalar_gauge_ward_residuals(qt,mt[4:,4:],generators)
        if not report['passed']:
            raise ValueError(f'Gauge invariance lost in scalar transport {report}')
        return report

    def run(start,end,z,dense):
        sol = solve_ivp(rhs,np.log([start,end]),z,method='DOP853',rtol=2e-10,
                        atol=1e-13,dense_output=dense)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol

    check(q,m0)
    z0 = np.r_[light,q[ix],m0.ravel(),pack_heavy(y,m)]
    from Numerical.Pipeline import run_fermion_first

    def match_at_f(uv, scale):
        zf = uv.y[:,-1]
        yf,mat = heavy(zf)
        mf_diag,rotated,residual = diagonalize(model,mat,yf)
        qf,mf2 = background(zf)
        ward = check(qf,mf2)
        return zf[:end], (zf,yf,mat,mf_diag,rotated,residual,qf,mf2,ward)

    stages = run_fermion_first(z0, mu_uv=start, mu_f=mf, mu_s=ms,
        run_uv=lambda z,a,b:run(a,b,z,False), match_at_f=match_at_f,
        run_eft1=lambda z,a,b:run(a,b,z,True))
    uv,eft = stages.uv,stages.eft1
    zf,yf,mat,mf_diag,rotated,residual,qf,mf2,ward = stages.boundary
    zs = eft.y[:,-1]
    qs,ms2 = background(zs)
    check(qs,ms2)
    for point in (mf2,ms2):
        ev = np.linalg.eigvalsh(point[4:,4:])
        if ev[0]<=0 or ev[-1]>=min(mf_diag)**2 or min(mf_diag)<=ms:
            raise ValueError('UV trajectory violates positive fermion-first hierarchy')

    def at(t):
        z = eft.sol(t)
        qt,_ = background(z)
        qt[:4,:4,:4,:4] = 0.
        return z[:len(light)],qt

    gy,g2,g3,lh,ye,yu,yd,_ = _unpack(zs[:len(light)])
    low = dict(cfg,sm_at_ms=dict(gY=gy,g2=g2,g3=g3,lambdaH=lh))
    for key,val in zip(('ye','yu','yd'),(ye,yu,yd)):
        low[key] = dict(real=val.real.tolist(),imag=val.imag.tolist())
    snapshots = dict(quartic_real_full_mf=qf,mass_squared_full_mf=mf2,
                     mass_squared_full_ms=ms2,scalar_gauge_generators_full=generators,
                     heavy_mass_matrix_mf=mat,heavy_masses_mf=mf_diag,
                     yukawa_mass_basis_mf=rotated,quartic_real_full_uv=q,
                     mass_squared_full_uv=m0,sm_mf=zf[:len(light)])
    audit = dict(mu_uv_gev=start,masses_mf_gev=mf_diag.tolist(),
                 mass_rotation_residual=residual,scalar_ward_mf=ward,
                 gauge_mf=zf[:3].tolist(),gauge_ms=zs[:3].tolist(),
                 gauge_beta_uv=(np.array([41/6,-19/6])+full_shift).tolist(),
                 nfev_uv=uv.nfev,nfev_eft1=eft.nfev)
    if cfg.get('fermion_matching','t3_triangle')=='t3_triangle':
        direct,error = direct_triangle(v,yf,mat,qs,ms2[4:,4:])
        snapshots['C5_direct_propagators'] = direct
        audit['quadrature_absolute_error_estimate'] = error
    return low,rotated,mf_diag,qs,ms2[4:,4:],at,snapshots,audit

if __name__ == '__main__':
    import argparse,json
    from pathlib import Path
    from common.T3Model import ALL_MODELS
    parser=argparse.ArgumentParser(description='Export general real invariant quartic basis')
    parser.add_argument('--quartic-basis',required=True,choices=(*ALL_MODELS,'all'))
    parser.add_argument('--out',required=True,type=Path)
    args=parser.parse_args()
    models=ALL_MODELS if args.quartic_basis=='all' else [args.quartic_basis]
    data=[quartic_basis_catalogue(model) for model in models]
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with args.out.open('x',encoding='utf-8') as f: json.dump(data,f,indent=2)
