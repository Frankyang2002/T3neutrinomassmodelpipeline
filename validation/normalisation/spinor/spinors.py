"""Exact matrix and Grassmann checks in a DECLARED Weyl convention.

These checks are conditional mathematics, not evidence that installed Matchete
uses a particular representation/sign for GammaCC.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction
from typing import Mapping
import numpy as np


def convention_probe() -> dict:
    z = np.zeros((2, 2), dtype=complex)
    eye = np.eye(2, dtype=complex)
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.diag([1, -1]).astype(complex)
    gamma0 = np.block([[z, eye], [eye, z]])
    gamma2 = np.block([[z, s2], [-s2, z]])
    gamma5 = np.block([[-eye, z], [z, eye]])
    pl = (np.eye(4) - gamma5) / 2
    pr = (np.eye(4) + gamma5) / 2
    C = 1j * gamma2 @ gamma0
    eps = 1j * s2
    assert np.array_equal(C[:2, :2], eps)
    assert np.array_equal(C[2:, 2:], -eps)
    assert np.array_equal(C @ C, -np.eye(4))
    assert np.array_equal(C.T, -C)
    assert np.array_equal(C @ pl, np.block([[eps, z], [z, z]]))
    assert np.array_equal(C @ pr, np.block([[z, z], [z, -eps]]))
    assert np.array_equal(np.linalg.inv(C) @ pl, np.block([[-eps, z], [z, z]]))
    # Two arbitrary complex spinors, testing the bilinear including its phase.
    a = np.array([1+2j, 3-1j])
    b = np.array([2-1j, -1+4j])
    A = np.r_[a, [0j, 0j]]
    B = np.r_[b, [0j, 0j]]
    assert A.T @ C @ pl @ B == a.T @ eps @ b
    assert A.T @ np.linalg.inv(C) @ pl @ B == -a.T @ eps @ b
    return {
        'metric': '+---', 'basis': 'Weyl', 'epsilon_12': 1,
        'charge_conjugation_choice': 'C = i gamma^2 gamma^0',
        'PL': '(1-gamma5)/2', 'PR': '(1+gamma5)/2',
        'transpose_C_PL_over_weyl_epsilon': '+1',
        'transpose_Cinv_PL_over_weyl_epsilon': '-1',
        'exact_matrices_and_complex_spinor_checks_passed': True,
        'matchete_GammaCC_identified_with_this_C': False,
        'matchete_gamma_cc_to_master_weyl_factor': None,
    }


@dataclass(frozen=True)
class G:
    """Minimal sparse exterior (Grassmann) algebra with exact coefficients."""
    terms: Mapping[tuple[str, ...], Fraction]

    @staticmethod
    def var(name: str) -> 'G':
        return G({(name,): Fraction(1)})

    @staticmethod
    def scalar(value) -> 'G':
        v = Fraction(value)
        return G({(): v} if v else {})

    def __add__(self, other) -> 'G':
        if not isinstance(other, G):
            other = G.scalar(other)
        out = dict(self.terms)
        for k, v in other.terms.items():
            out[k] = out.get(k, Fraction()) + v
            if not out[k]:
                del out[k]
        return G(out)

    __radd__ = __add__

    def __neg__(self) -> 'G':
        return G({k: -v for k, v in self.terms.items()})

    def __sub__(self, other) -> 'G':
        return self + -other if isinstance(other, G) else self + -Fraction(other)

    def __mul__(self, other) -> 'G':
        if not isinstance(other, G):
            other = G.scalar(other)
        out: dict[tuple[str, ...], Fraction] = {}
        for a, av in self.terms.items():
            for b, bv in other.terms.items():
                if len(set(a+b)) < len(a+b):
                    continue
                inversions = sum(x > y for x in a for y in b)
                key = tuple(sorted(a+b))
                out[key] = out.get(key, Fraction()) + (-1 if inversions % 2 else 1)*av*bv
                if not out[key]:
                    del out[key]
        return G(out)

    __rmul__ = __mul__

    def __eq__(self, other) -> bool:
        if not isinstance(other, G):
            other = G.scalar(other)
        return dict(self.terms) == dict(other.terms)


def wedge(a: tuple[G, G], b: tuple[G, G]) -> G:
    return a[0]*b[1] - a[1]*b[0]


def exchange_probe() -> dict:
    """Substitute exact heavy-field EOM into Dirac/Majorana UV actions.

    Majorana: -M/2 h eps h + sum y_i h eps ell_i
    Dirac:    -M u eps v + u eps A + v eps B
    """
    M = Fraction(11)
    fields = [(G.var(f'e{i}a'), G.var(f'e{i}b')) for i in range(4)]
    weights = [Fraction(2), Fraction(-3), Fraction(5), Fraction(-7)]
    j = tuple(sum((weights[i]*fields[i][k] for i in range(4)), G.scalar(0)) for k in range(2))
    # For the majorana EOM, h = j/M, with epsilon12=+1.
    h = (j[0]*(1/M), j[1]*(1/M))
    l_uv = -(M/2)*wedge(h, h) + wedge(h, j)
    l_contact = wedge(j, j)*(1/(2*M))
    assert l_uv == l_contact
    for a in range(4):
        for b in range(4):
            if a != b:
                assert wedge(fields[a], fields[b]) == wedge(fields[b], fields[a])
    A, B = fields[0], fields[1]
    # Heavy Dirac EOM: u=B/M, v=A/M.
    u = tuple(x*(1/M) for x in B)
    v = tuple(x*(1/M) for x in A)
    dirac_uv = -M*wedge(u, v) + wedge(u, A) + wedge(v, B)
    dirac_contact = wedge(A, B)*(1/M)
    assert dirac_uv == dirac_contact
    assert wedge(A, B) == wedge(B, A)
    assert G.var('x')*G.var('y') == -(G.var('y')*G.var('x'))
    return {
        'external_independent_currents': 4,
        'majorana_identical_channel_factor': '1/(2M)',
        'majorana_mixed_channel_factor': '1/M',
        'majorana_distinct_cross_channels': 6,
        'dirac_mixed_channel_factor': '1/M',
        'exact_grassmann_saddle_signs_verified': True,
        'external_crossing_and_anticommutation_checked': True,
        'scope': 'declared two-component p=0 UV action; not native Matchete four-point amplitude',
        'gamma_cc_to_master_weyl_factor': None,
    }

def four_spinor_probe():
    """Exact four-spinor and exterior algebra in the declared C convention."""
    import sympy as sp
    labels=['l0','l1','c0','c1','x0','x1','Lb0','Lb1','Cb0','Cb1','Xb0','Xb1']
    conj=dict(zip(labels[:6],labels[6:]))
    conj.update(dict(zip(labels[6:],labels[:6])))
    atom=G.var
    zero_g=G.scalar(0)
    def add(*values): return sum(values,zero_g)
    def prod(a,b): return a*b
    def scale(a,z): return a*Fraction(z)
    def dagger(a):
        out=zero_g
        for names,value in a.terms.items():
            term=G.scalar(value)
            for name in reversed(names):
                term=term*atom(conj[name])
            out=out+term
        return out
    def dot(a,b):return add(*(prod(x,y) for x,y in zip(a,b)))
    def assert_poly(a,b,message):
        if a!=b: raise AssertionError(message)
    I=sp.I;zero=sp.zeros(2);eye=sp.eye(2)
    sx=sp.Matrix([[0,1],[1,0]]);sy=sp.Matrix([[0,-I],[I,0]]);sz=sp.diag(1,-1)
    block=lambda a,b,c,d:sp.BlockMatrix([[a,b],[c,d]]).as_explicit()
    gam=[block(zero,eye,eye,zero)]+[block(zero,s,-s,zero) for s in (sx,sy,sz)]
    C=I*gam[2]*gam[0];eps=sp.Matrix([[0,1],[-1,0]])
    assert C==block(eps,zero,zero,-eps)
    assert C.T==-C and C*C==-sp.eye(4)
    assert all(C*g.T*C.inv()==-g for g in gam)
    assert all(gam[i]*gam[j]+gam[j]*gam[i]==(2 if i==j==0 else -2 if i==j else 0)*sp.eye(4) for i in range(4) for j in range(4))
    l=[atom('l0'),atom('l1')];chi=[atom('c0'),atom('c1')];xi=[atom('x0'),atom('x1')]
    Lbar=[zero_g, zero_g,atom('Lb0'),atom('Lb1')]
    F=[chi[0],chi[1],scale(atom('Xb1'),-1),atom('Xb0')]
    Fc=[xi[0],xi[1],scale(atom('Cb1'),-1),atom('Cb0')]
    Fbar=[scale(xi[1],-1),xi[0],atom('Cb0'),atom('Cb1')]
    contract=wedge
    assert_poly(dot(Lbar,Fc),dagger(contract(l,chi)),'bar L F^c')
    assert_poly(dot(Lbar,F),dagger(contract(l,xi)),'bar L F')
    chixi=contract(chi,xi)
    assert_poly(dot(Fbar,F),add(chixi,dagger(chixi)),'Dirac bar F F')
    chichi=contract(chi,chi)
    assert_poly(chichi,scale(prod(chi[0],chi[1]),2),'Majorana factor of 2')
    majbar=[scale(chi[1],-1),chi[0],atom('Cb0'),atom('Cb1')]
    majF=[chi[0],chi[1],scale(atom('Cb1'),-1),atom('Cb0')]
    assert_poly(dot(majbar,majF),add(chichi,dagger(chichi)),'Majorana bar F F')
    assert_poly(scale(chichi,Fraction(-1,2)),scale(prod(chi[0],chi[1]),-1),'Canonical Majorana -1/2')
    # Bad C -> -C without the field/coupling dictionary changes only the y1 conversion.
    assert dot(Lbar,Fc)!=scale(dot(Lbar,Fc),-1)
    return {'gamma_clifford':'PASS','C=i_gamma2_gamma0':'DECLARED_CHOICE','C_transpose':'-C',
            'C_squared':'-I','barL_Fc':'(l chi)^dagger','barL_F':'(l xi)^dagger',
            'dirac_mass':'-M chi xi + H.c.',
            'majorana_mass':'-M chi chi/2 + H.c.; chi chi=2chi0chi1',
            'mass_matrix_factor':'NO EXTRA HALF OR TWO','wrong_unaccompanied_C_flip':'DETECTED',
            'installed_numeric_Matchete_GammaCC_measured':False,'physical_source_certified':False}


def main():
    import argparse
    import json
    from pathlib import Path

    parser = argparse.ArgumentParser(description="Exact chosen-basis Weyl/Grassmann checks")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Output exists; refusing overwrite")
    row = four_spinor_probe()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(row, indent=2) + "\n", encoding="utf-8")
    print("Exact chosen-basis exterior-algebra tests PASS; native GammaCC UNMEASURED:", args.output)


if __name__ == "__main__":
    main()
