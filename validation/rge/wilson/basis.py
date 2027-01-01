"""Canonical left Weyl + interleaved real scalar RGBeta reference coordinates.

Reproduces label/generator conventions inspected in Aminus4EFT1Couplings.py,
SHA-1 GitHub blob e1797b35446e7d98cbf18ce2b47b4bc86c28603d.
The representation is a *reference*, not a certified Matchete change of basis.
"""
from __future__ import annotations
from dataclasses import dataclass
import math
from itertools import product
import numpy as np

DIMENSIONS = {"A": (1, 3, 2), "B": (2, 2, 1), "C": (2, 2, 3),
              "D": (3, 1, 2), "E": (3, 3, 2)}
ALPHAS = {"A": (-4, -2, 0), "B": (-3, -1, 1),
          "C": (-3, -1, 1), "D": (-2, 0, 2), "E": (-4, -2, 0, 2)}
ALL_MODELS = tuple(f"{k}_{a:+d}" for k, aa in ALPHAS.items() for a in aa)


def spin_generators(n: int) -> tuple[np.ndarray, ...]:
    s = (n - 1) / 2
    m = [s - i for i in range(n)]
    raising = np.zeros((n, n), complex)
    for j, mm in enumerate(m):
        if mm+1 in m:
            raising[m.index(mm+1), j] = math.sqrt((s-mm)*(s+mm+1))
    lowering = raising.conj().T
    return ((raising+lowering)/2, (raising-lowering)/(2j),
            np.diag(m).astype(complex))


def su3_generators() -> tuple[np.ndarray, ...]:
    s = math.sqrt(3)
    return tuple(np.asarray(g, complex)/2 for g in (
        [[0,1,0],[1,0,0],[0,0,0]], [[0,-1j,0],[1j,0,0],[0,0,0]],
        [[1,0,0],[0,-1,0],[0,0,0]], [[0,0,1],[0,0,0],[1,0,0]],
        [[0,0,-1j],[0,0,0],[1j,0,0]], [[0,0,0],[0,0,1],[0,1,0]],
        [[0,0,0],[0,0,-1j],[0,1j,0]], [[1/s,0,0],[0,1/s,0],[0,0,-2/s]]))


def real_scalar_generator(t: np.ndarray) -> np.ndarray:
    """Interleaved (R,I) generator on real scalars; Hermitian, imaginary/antisymmetric."""
    n = t.shape[0]
    out = np.zeros((2*n, 2*n), complex)
    for i in range(n):
        for j in range(n):
            a, b = t[i,j].real, t[i,j].imag
            out[2*i:2*i+2, 2*j:2*j+2] = 1j*np.array([[b,a],[-a,b]])
    return out


def _fermions() -> tuple[str, ...]:
    labels = []
    for sp in ('Q', 'uc', 'dc', 'L', 'ec'):
        for p in (1,2,3):
            if sp == 'Q':
                labels.extend(f'Q[{p},{c},{w}]' for c in (1,2,3) for w in (1,2))
            elif sp in ('uc','dc'):
                labels.extend(f'{sp}[{p},{c}]' for c in (1,2,3))
            elif sp == 'L':
                labels.extend(f'L[{p},{w}]' for w in (1,2))
            else:
                labels.append(f'ec[{p}]')
    return tuple(labels)

F_LABELS = _fermions()
assert len(F_LABELS) == 45
FI = {label: i for i, label in enumerate(F_LABELS)}

def fermion_gauge_generators(fermion_labels: tuple[str, ...] = F_LABELS) -> dict[str, tuple[np.ndarray, ...]]:
    """SM Weyl generators independent of which T3 scalars remain active."""
    fi = {name:i for i,name in enumerate(fermion_labels)}
    ff = {'SU2': np.zeros((3,len(fermion_labels),len(fermion_labels)),complex),
          'U1':np.zeros((1,len(fermion_labels),len(fermion_labels)),complex),
          'SU3':np.zeros((8,len(fermion_labels),len(fermion_labels)),complex)}
    q = {'Q':1/6,'uc':-2/3,'dc':1/3,'L':-.5,'ec':1}
    weak2, color3 = spin_generators(2), su3_generators()
    for sp in ('Q','uc','dc','L','ec'):
        for p in (1,2,3):
            if sp in ('Q','L'):
                for color in ((1,2,3) if sp=='Q' else (None,)):
                    idx = [fi[f'Q[{p},{color},{w}]' if sp=='Q' else f'L[{p},{w}]'] for w in (1,2)]
                    for k in range(3): ff['SU2'][k][np.ix_(idx,idx)] = weak2[k]
            if sp in ('Q','uc','dc'):
                for w in ((1,2) if sp=='Q' else (None,)):
                    idx = [fi[f'Q[{p},{col},{w}]' if sp=='Q' else f'{sp}[{p},{col}]'] for col in (1,2,3)]
                    for k in range(8):
                        ff['SU3'][k][np.ix_(idx,idx)] = color3[k] if sp=='Q' else -color3[k].conj()
    for i, lab in enumerate(fermion_labels):
        ff['U1'][0,i,i] = q[lab.split('[')[0]]
    return {group: tuple(matrices) for group, matrices in ff.items()}


@dataclass(frozen=True)
class ModelBasis:
    model: str
    dims: tuple[int, int, int]
    alpha: int
    hypercharges: tuple[float, float, float]
    fermion_labels: tuple[str, ...]
    scalar_labels: tuple[str, ...]

    @property
    def nf(self): return len(self.fermion_labels)
    @property
    def ns(self): return len(self.scalar_labels)
    @property
    def leptons(self):
        lookup = {x:i for i,x in enumerate(self.fermion_labels)}
        return tuple((lookup[f'L[{p},1]'],lookup[f'L[{p},2]']) for p in (1,2,3))
    @property
    def higgs(self): return (0,1,2,3)

    def to_json(self) -> dict:
        return {"basis_id": "T3_RGBeta_reference_Weyl45_real_interleaved_v1",
                "model": self.model, "dims_S1_S2_F": list(self.dims),
                "alpha":self.alpha, "hypercharges_S1_S2_F": list(self.hypercharges),
                "fermion_labels": list(self.fermion_labels),
                "scalar_labels": list(self.scalar_labels),
                "fermion_axis": ["i","j"],"scalar_axis": ["a","b"],
                "wilson_axes": ["weyl_i","weyl_j","real_scalar_a","real_scalar_b"],
                "all_fermions_are_left_handed_Weyl":True,
                "fermion_reps": {"Q": [3,2,1/6],"uc":["anti3",1,-2/3],
                                  "dc":["anti3",1,1/3],"L":[1,2,-.5],"ec":[1,1,1]},
                "heavy_scalars_Z2":-1, "SM_fields_Z2":1,
                "complex_scalar_definition":"z=(R+iI)/sqrt(2)",
                "H_index_weak1":"charged", "H_index_weak2":"neutral",
                "all_heavy_scalars_present_in_EFT1":True,
                "Matchete_RGBeta_change_of_basis_certified":False}

    def generators(self) -> dict[str, tuple[tuple[np.ndarray,np.ndarray], ...]]:
        ff = fermion_gauge_generators(self.fermion_labels)
        ss = {'SU2':np.zeros((3,self.ns,self.ns),complex),
              'U1':np.zeros((1,self.ns,self.ns),complex),
              'SU3':np.zeros((8,self.ns,self.ns),complex)}
        off = 0
        for d,y in ((2,.5),(self.dims[0],self.hypercharges[0]),
                    (self.dims[1],self.hypercharges[1])):
            ids = list(range(off,off+2*d)); off += 2*d
            for k,t in enumerate(spin_generators(d)):
                ss['SU2'][k][np.ix_(ids,ids)] = real_scalar_generator(t)
            ss['U1'][0][np.ix_(ids,ids)] = real_scalar_generator(y*np.eye(d))
        return {group:tuple((ff[group][k],ss[group][k]) for k in range(len(ff[group])))
                for group in ('SU2','U1','SU3')}


def build_basis(model: str) -> ModelBasis:
    try:
        k, a = model.split('_', 1); alpha = int(a)
    except (ValueError,AttributeError) as e:
        raise ValueError('Expected model A_-4, B_-1, etc') from e
    if k not in ALPHAS or alpha not in ALPHAS[k]:
        raise ValueError(f'Unsupported ordinary T3 model {model}')
    dims = DIMENSIONS[k]
    species = (('H',2),('S1',dims[0]),('S2',dims[1]))
    scalars = tuple(f'{name}[{m},{ri}]' for name,d in species
                    for m in range(1,d+1) for ri in ('R','I'))
    return ModelBasis(model,dims,alpha,(alpha/2,(alpha+2)/2,(alpha+1)/2),
                      F_LABELS,scalars)


def reference_gauge_generators(model: str) -> dict[str, dict[str, tuple[np.ndarray, ...]]]:
    """Return the named reference sectors in the historical RGBeta layout."""
    groups = build_basis(model).generators()
    return {group: {"fermion": tuple(f for f, _ in groups[group]),
                    "scalar": tuple(sc for _, sc in groups[group])}
            for group in ("SU3", "SU2", "U1")}


def sm_yukawa_tensor(yu: np.ndarray, yd: np.ndarray, ye: np.ndarray, *,
                     nscalar: int, fermion_labels: tuple[str, ...] = F_LABELS) -> np.ndarray:
    """Reference SM left-Weyl Yukawa tensor; no heavy-fermion Yukawas survive."""
    yu, yd, ye = (np.asarray(x, complex) for x in (yu, yd, ye))
    if nscalar < 4 or any(x.shape != (3, 3) or not np.isfinite(x).all() for x in (yu, yd, ye)):
        raise ValueError("Need finite 3x3 SM Yukawas and at least four real Higgs components")
    fi = {label: i for i, label in enumerate(fermion_labels)}
    Y = np.zeros((len(fi), len(fi), nscalar), complex)
    def add(i,j,weak,hcomponent,v,conjugated):
        k=2*hcomponent
        Y[i,j,k]+=v/math.sqrt(2)
        Y[i,j,k+1]+=(-1j if conjugated else 1j)*v/math.sqrt(2)
        Y[j,i,k]=Y[i,j,k]
        Y[j,i,k+1]=Y[i,j,k+1]
    for g,h in product(range(1,4),repeat=2):
        for c in range(1,4):
            for w in range(1,3):
                for hcomp in range(1,3):
                    eps=(1 if (w,hcomp)==(1,2) else
                         -1 if (w,hcomp)==(2,1) else 0)
                    if eps:
                        add(fi[f'Q[{g},{c},{w}]'],fi[f'uc[{h},{c}]'],w,
                            hcomp-1,eps*yu[g-1,h-1],False)
                    if w==hcomp:
                        add(fi[f'Q[{g},{c},{w}]'],fi[f'dc[{h},{c}]'],w,
                            hcomp-1,yd[g-1,h-1],True)
        for w in range(1,3):
            add(fi[f'L[{g},{w}]'],fi[f'ec[{h}]'],w,w-1,
                ye[g-1,h-1],True)
    return Y


def decode_reference_array(value) -> np.ndarray:
    """Decode numeric reference states (plain arrays, or JSON real/imag data)."""
    if isinstance(value, dict) and set(value) == {"real", "imag"}:
        real, imag = np.asarray(value["real"], float), np.asarray(value["imag"], float)
        if real.shape != imag.shape:
            raise ValueError("Mismatched real/imag reference data")
        result = real + 1j * imag
    elif isinstance(value, (list, tuple)):
        result = np.asarray([decode_reference_array(item) for item in value], complex)
    else:
        result = np.asarray(value, complex)
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite reference data")
    return result

# No-factorial Wilson coordinates and Weinberg embedding (C5 = 4 C[nu,nu,h0R,h0R]).

def symmetrize(c: np.ndarray) -> np.ndarray:
    c = np.asarray(c,dtype=np.complex128)
    return (c+c.swapaxes(0,1)+c.swapaxes(2,3)+c.transpose(1,0,3,2))/4


def symmetry_residual(c: np.ndarray) -> float:
    return float(max(np.max(np.abs(c-c.swapaxes(0,1))),
                     np.max(np.abs(c-c.swapaxes(2,3)))))


def embed_c5(c5: np.ndarray, basis: ModelBasis) -> np.ndarray:
    """Embed the *whole* gauge invariant Weinberg polynomial, not only nu-nu-H0-H0."""
    c5 = np.asarray(c5,np.complex128)
    if c5.shape != (3,3) or not np.isfinite(c5).all() or not np.allclose(c5,c5.T,atol=1e-23,rtol=1e-12):
        raise ValueError('C5 must be finite complex symmetric 3x3')
    out = np.zeros((basis.nf,basis.nf,basis.ns,basis.ns),complex)
    # H^j = sum_a u[j,a] real_phi[a]; U only for first four H coordinates.
    U = np.array([[1,1j,0,0],[0,0,1,1j]],complex)/np.sqrt(2)
    eps = np.array([[0,1],[-1,0]],int)
    for p in range(3):
        for q in range(3):
            for i in range(2):
                for k in range(2):
                    f,g=basis.leptons[p][i],basis.leptons[q][k]
                    x = np.einsum('j,l,ja,lb->ab',eps[i],eps[k],U,U,optimize=True)
                    # (1/2) prefactor of Weinberg and H=(R+iI)/sqrt(2).
                    out[f,g,:4,:4] += 0.5*c5[p,q]*x
    return symmetrize(out)


def project_c5(c: np.ndarray, basis: ModelBasis) -> tuple[np.ndarray,float]:
    """Extract C5=4*C[nu,nu,h0R,h0R]; residual of full LLHH polynomial."""
    c=np.asarray(c,np.complex128)
    if c.shape != (basis.nf,basis.nf,basis.ns,basis.ns):
        raise ValueError('Incorrect Wilson tensor geometry')
    nu=[pair[0] for pair in basis.leptons]
    h = basis.higgs[2]
    proj=4*c[np.ix_(nu,nu,[h],[h])][:,:,0,0]
    proj=(proj+proj.T)/2
    reconstructed=embed_c5(proj,basis)
    inds = [i for pair in basis.leptons for i in pair]
    a=c[np.ix_(inds,inds,range(4),range(4))]
    b=reconstructed[np.ix_(inds,inds,range(4),range(4))]
    residual=float(np.max(np.abs(a-b)))
    return proj,residual


def embed_formal_llss(raw: np.ndarray, basis: ModelBasis,
                      source_from_canonical: np.ndarray, signed_factor: complex) -> np.ndarray:
    """raw[p,q,weak_i,weak_j,heavy_source_a,heavy_source_b].

    phi_source[a] = sum_A R[a,A] phi_canonical_heavy[A]. The spinor
    factor is an EXTERNAL unproved assertion; never inferred here.
    """
    raw=np.asarray(raw,np.complex128)
    nh=basis.ns-4
    R=np.asarray(source_from_canonical,float)
    if raw.shape != (3,3,2,2,nh,nh):
        raise ValueError(f'Formal LLSS has unexpected axes: {raw.shape}')
    if R.shape != (nh,nh) or not np.isfinite(R).all() or not np.allclose(R@R.T,np.eye(nh),atol=1e-10):
        raise ValueError('Require explicit real orthogonal heavy-source-from-canonical map')
    if not np.isfinite(raw).all() or not np.isfinite(signed_factor):
        raise ValueError('Nonfinite formal tensor/spinor factor')
    if not np.allclose(raw,raw.transpose(1,0,3,2,4,5),atol=1e-22,rtol=1e-10):
        raise ValueError('Formal lepton-field interchange fails')
    if not np.allclose(raw,raw.swapaxes(-1,-2),atol=1e-22,rtol=1e-10):
        raise ValueError('Formal scalar exchange fails')
    transformed=np.einsum('pqijab,aA,bB->pqijAB',raw,R,R,optimize=True)
    out=np.zeros((basis.nf,basis.nf,basis.ns,basis.ns),complex)
    for p in range(3):
        for q in range(3):
            for i in range(2):
                for j in range(2):
                    f,g=basis.leptons[p][i],basis.leptons[q][j]
                    out[f,g,4:,4:] += signed_factor*transformed[p,q,i,j]
    return symmetrize(out)


def quartic_product(A:np.ndarray,B:np.ndarray) -> np.ndarray:
    """Exact fourth derivative of (phi.A.phi)(phi.B.phi)/4."""
    if A.ndim != 2 or A.shape[0] != A.shape[1] or A.shape != B.shape:
        raise ValueError("Quartic product requires matching square Hessians")
    result=np.zeros((A.shape[0],)*4,float)
    for perm in ((0,1,2,3),(0,2,1,3),(0,2,3,1)):
        x=np.einsum('ij,kl->ijkl',A,B,optimize=True)
        x=x.transpose(perm)
        y=np.einsum('ij,kl->ijkl',B,A,optimize=True)
        y=y.transpose(perm)
        result+=x+y
    return result
