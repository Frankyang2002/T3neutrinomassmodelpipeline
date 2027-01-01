"""Canonical real scalar/Yukawa representation tensors and independent quartic invariants."""
from __future__ import annotations
import numpy as np
from Numerical.matching.mass_basis.ScalarMassBasis import dimensions, EPS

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


