"""One-loop Cartesian T3 background, with a common heavy-fermion threshold.

Odd heavy scalars and fermions, no scalar cubics. Use canonical Weyl
vertices, never infer individual UV couplings from a PL product.
"""
import numpy as np
from scipy.integrate import solve_ivp
from t3.smeft import (
    SMWeinbergInitialConditions, _pack, _unpack, _beta, _pack_complex_matrix)
from t3.catalogue import MIXED, SELF_S1, SELF_S2
from .models import dimensions, EPS
from .matching import scalar_gauge_ward_residuals
from .fermion_start import (
    H, O4, matrix, vertex, scalar_maps, eft1_gauge_shifts, scalar_gauge_data,
    scalar_legs, quartic_beta, mass_beta, scalar_coordinates, scalar_boundary)

FORMAT = 'T3-cartesian-UV-v1'
LOOP = 16*np.pi**2


def heavy_gauge(model,k):
    d = dimensions(model)[2]
    y = (int(model[2:])+1)/2
    count = k*(1 if model in MIXED else 2)
    return count*2*d*y*y/3, count*d*(d*d-1)/18


def diagonalize(model,m,y):
    """M multiplies F^T G Fc, or F^T F/2. Rotate each attached vertex."""
    if model in MIXED:
        if not np.allclose(m,m.T,rtol=1e-11,atol=1e-12):
            raise ValueError('Majorana mass matrix must be symmetric')
        k = len(m)
        block = np.block([[m.real,-m.imag],[-m.imag,-m.real]])
        _,v = np.linalg.eigh(block)
        left = right = v[:k,-k:]+1j*v[k:,-k:]
    else:
        u,_,vh = np.linalg.svd(m)
        left,right = u.conj(),vh.conj().T
    diag = left.T@m@right
    masses = diag.diagonal().real.copy()
    residual = np.linalg.norm(diag-np.diag(masses))/max(np.linalg.norm(m),1.e-100)
    if (np.min(masses)<=0 or residual>1e-10 or
            np.linalg.norm(left.conj().T@left-np.eye(len(m)))>1e-9):
        raise ValueError('Heavy mass diagonalisation failed or singular')
    rotations = [left,right]
    if len(y)==3:
        rotations.append(left if model in SELF_S1 else right)
    return masses,np.stack([a@r for a,r in zip(y,rotations)]),float(residual)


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


def direct_triangle(v,y,m,q,ms2):
    """Numerical UV propagators in the original heavy flavour and scalar bases.

    No tree Wilson coefficient, heavy diagonalization, eigenvalue kernel or
    EFT running is used inside this integral. External vertices are shared.
    """
    from scipy.integrate import quad_vec
    mass = v.mass(m)
    dagger = mass.conj().T
    square = dagger@mass
    n = len(mass)
    vertex_nu = v.expand(y)[:,::2,:].transpose(1,0,2)
    neutral = q[2,2,4:,4:]
    eye_f,eye_s = np.eye(n),np.eye(len(ms2))
    def integrand(u):
        # t = Euclidean k². The two scaled scalar propagators absorb t².
        t = np.exp(u)
        fermion = np.linalg.solve(t*eye_f+square,dagger)
        scalar = np.linalg.solve(eye_s+ms2/t,eye_s)
        left = scalar@vertex_nu
        a = (left@fermion).reshape(3,-1)
        b = (neutral@left).reshape(3,-1)
        return -(a@b.T)/LOOP
    lo = np.log(np.min(np.linalg.eigvalsh(ms2)))
    hi = np.log(np.linalg.norm(square))
    value,error = quad_vec(integrand,lo-40,hi+40,points=[lo,hi],
                           epsrel=2e-10,epsabs=1e-35,limit=100)
    if not np.isfinite(value).all() or not np.isfinite(error):
        raise ValueError('Nonfinite UV propagator integral')
    return value,float(error)


def evolve_uv(cfg,model,q,mass,y,extra,masses,mf,ms):
    """One high-scale input. Run to MF, remove F, run the scalar EFT to MS."""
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
    q = scalar_boundary(model,q,light[3],cfg['scalar_self_uv'])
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
    uv = run(start,mf,z0,False)
    zf = uv.y[:,-1]
    yf,mat = heavy(zf)
    mf_diag,rotated,residual = diagonalize(model,mat,yf)
    qf,mf2 = background(zf)
    ward = check(qf,mf2)
    eft = run(mf,ms,zf[:end],True)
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
