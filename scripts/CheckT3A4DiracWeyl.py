"""Check live A(-4) Matchete tree spin chains in an explicit Weyl convention.

The charge-conjugation matrix is a declared representation of the native
abstract algebra. The tree comparison covers the Lorentz structure with the
weak tensors and Yukawa spurions kept as external factors.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import re

import sympy as sp

from Numerical.lo_certification.spinor.raw_llhh import _close_square
from Numerical.lo_certification.spinor.spinors import G, wedge

CHAINS = {
    "y1": {
        "PL": "Transp[l],DiracProduct[GammaCC,Proj[-1]],NewFermion",
        "PR": "Bar[l],DiracProduct[GammaCC,Proj[1]],Transp[Bar[NewFermion]]",
    },
    "y2": {
        "PL": "Bar[NewFermion],DiracProduct[Proj[-1]],l",
        "PR": "Bar[l],DiracProduct[Proj[1]],NewFermion",
    },
    "LLSS": {
        "PL": "Transp[l],DiracProduct[GammaCC,Proj[-1]],l",
        "PR": "Bar[l],DiracProduct[GammaCC,Proj[1]],Transp[Bar[l]]",
    },
}


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def spin_chain(term):
    compact = "".join(term.split())
    require(compact.count("NCM[") == 1, "Expected exactly one spin chain")
    start = compact.index("NCM[") + 3
    chain = compact[start + 1:_close_square(compact, start)]
    return re.sub(r"Field\[(l|NewFermion),Fermion,\{[^{}]*\},\{\}\]", r"\1", chain)


def read_prefactors(native):
    require(native["format"] == "t3-a4-native-lorentz-tree-v1"
            and native["model"] == "A_-4" and native["uv_validated"] is True
            and native["only_integrated_multiplet"] == "F"
            and native["active_heavy_sector_scalars"] == ["S1", "S2"]
            and native["tree_eft_dimension"] == 5,
            "Expected validated A(-4) native tree output with only F removed")
    require(native["native_cc_square_inputform"] == "-1"
            and native["native_cc_transpose_inputform"] == "-GammaCC",
            "Unexpected native charge-conjugation identities")
    for name, signatures in CHAINS.items():
        for chirality, expected in signatures.items():
            row = native["channels"][name][chirality]
            term, = row["terms_inputform"]
            require(spin_chain(term) == expected and row["prefactors"] == [1],
                    f"Native {name} {chirality} spin chain or prefactor changed")
            text = "".join(term.split())
            for spurion in (("y1", "y2") if name == "LLSS" else (name,)):
                require((f"Bar[Coupling[{spurion}," in text) == (chirality == "PL"),
                        f"Unexpected native {name} spurion chirality")
            if name == "LLSS":
                require(re.search(r"\)/Coupling\[MF,", text) is not None,
                        "Expected a single inverse Dirac mass in the tree term")
    mass = native["mass"]
    term, = mass["terms_inputform"]
    require(spin_chain(term) == "Bar[NewFermion],NewFermion"
            and mass["prefactors"] == [-1], "Native Dirac mass changed")


def field(name):
    return tuple(G.var(f"{name}{i}") for i in range(2))


def contract(a, matrix, b):
    return sum(Fraction(matrix[i, j]) * a[i] * b[j]
               for i in range(len(a)) for j in range(len(b)))


def derivative(expression, variable):
    terms = {}
    for key, coefficient in expression.terms.items():
        if variable in key:
            index = key.index(variable)
            terms[key[:index] + key[index+1:]] = (-1)**index * coefficient
    return G(terms)


def substitute(expression, replacement):
    result = G.scalar(0)
    for key, coefficient in expression.terms.items():
        term = G.scalar(coefficient)
        for variable in key:
            term *= replacement.get(variable, G.var(variable))
        result += term
    return result


def solve_heavy(action):
    heavy = ("chi0", "chi1", "eta0", "eta1")
    equations = [derivative(action, variable) for variable in heavy]
    matrix = sp.Matrix([[row.terms.get((variable,), 0) for variable in heavy]
                       for row in equations])
    sources = [substitute(row, dict.fromkeys(heavy, G.scalar(0))) for row in equations]
    coefficients = -matrix.inv()
    solution = dict(zip(heavy, (sum(
        Fraction(coefficients[i, j]) * row for j, row in enumerate(sources)
    ) for i in range(len(heavy)))))
    require(all(substitute(row, solution) == 0 for row in equations),
            "Heavy field solution is not stationary")
    for name in ("chi", "eta"):
        bad = {key: -value if key.startswith(name) else value
               for key, value in solution.items()}
        require(any(substitute(row, bad) != 0 for row in equations),
                f"Regression control failed to detect a flipped {name} field")
    return substitute(action, solution)


def audit(native):
    read_prefactors(native)
    eps = sp.Matrix([[0, 1], [-1, 0]])
    pauli = [sp.Matrix([[0, 1], [1, 0]]), -sp.I*eps, sp.diag(1, -1)]
    zero, eye = sp.zeros(2), sp.eye(2)
    gamma0 = sp.BlockMatrix([[zero, eye], [eye, zero]]).as_explicit()
    gammas = [gamma0, *(sp.BlockMatrix([[zero, s], [-s, zero]]).as_explicit()
                        for s in pauli)]
    gamma5 = sp.I*gammas[0]*gammas[1]*gammas[2]*gammas[3]
    pl, pr = (sp.eye(4)-gamma5)/2, (sp.eye(4)+gamma5)/2
    c0 = sp.I*gammas[2]*gamma0
    require(c0.T == -c0 and c0**2 == -sp.eye(4)
            and all(c0.inv()*g*c0 == -g.T for g in gammas),
            "Declared C fails its matrix identities")

    p, q, chi, eta = map(field, ("p", "q", "chi", "eta"))
    ps, qs, chis, etas = map(field, ("ps", "qs", "chis", "etas"))
    z = (G.scalar(0), G.scalar(0))
    p4, q4 = p + z, q + z
    pbar, qbar = z + ps, z + qs
    # F_D = (chi, -eps eta*) and its Dirac adjoint in the same gamma basis.
    f4 = chi + (-etas[1], etas[0])
    fbar = (-eta[1], eta[0]) + chis
    mass = Fraction(17)
    dirac = -mass * contract(fbar, sp.eye(4), f4)
    require(dirac == -mass*wedge(eta, chi) + mass*wedge(etas, chis),
            "Dirac mass reduction changed")
    y2 = contract(fbar, pl, q4)
    require(y2 == wedge(eta, q) and contract(qbar, pr, f4) == -wedge(etas, qs),
            "Yukawa-2 chiral reduction changed")
    # The barred variables are independent Grassmann generators and conjugate
    # products are compared with reversed order.
    contacts = {}
    for rho in (1, -1):
        c = rho*c0
        y1 = contract(p4, c*pl, f4)
        require(y1 == rho*wedge(p, chi)
                and contract(pbar, c*pr, fbar) == -rho*wedge(ps, chis),
                "Yukawa-1 chiral reduction changed")
        llss = contract(q4, c*pl, p4)
        require(llss == rho*wedge(q, p)
                and contract(pbar, c*pr, qbar) == -rho*wedge(ps, qs),
                "Native LLSS chiral reduction changed")
        action = -mass*wedge(eta, chi) + 2*y1 + 3*y2
        contacts[rho] = solve_heavy(action)
        require(contacts[rho] == Fraction(6, mass)*llss and llss != 0,
                "Stationary UV action does not match the native tree LLSS")
    flipped_y1 = contract(p4, -c0*pl, f4)
    flipped_llss = contract(q4, -c0*pl, p4)
    compensated_action = -mass*wedge(eta, chi) - 2*flipped_y1 + 3*y2
    require(contacts[-1] == -contacts[1]
            and solve_heavy(compensated_action) == contacts[1]
            and -Fraction(6, mass)*flipped_llss == contacts[1],
            "C sign and Yukawa rephasing check failed")
    return {
        "format": "t3-a4-declared-dirac-weyl-tree-v1",
        "model": "A_-4",
        "passed": True,
        "weyl_embedding": "F_D=(chi,-epsilon eta*) with epsilon_12=+1",
        "declared_GammaCC": "rho i gamma^2 gamma^0, rho=+1 chosen",
        "Lorentz_factors_PL": {"y1": "+rho", "y2": "+1", "Dirac_mass": "-1", "LLSS": "+rho"},
        "tree_spinor_factor_relative_to_native": "+1 for rho=+1",
        "native_mass_has_flavour_index":
            re.search(r"Coupling\[MF,\s*\{Index\[", native["mass"]["terms_inputform"][0])
            is not None,
        "stationary_heavy_equations_exact": 4,
        "chiral_spin_chain_products_verified": 7,
        "wrong_stationary_sign_rejected": True,
        "rho_flip_at_fixed_native_parameters_flips_LLSS": True,
        "rho_flip_with_y1_redefinition_preserves_UV_and_LLSS": True,
        "native_GammaCC_numerical_matrix_measured": False,
        "full_one_loop_C5_certified": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native_tree", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    source = args.native_tree.read_bytes()
    report = audit(json.loads(source.decode("utf-8-sig")))
    report["native_tree_sha256"] = sha256(source).hexdigest()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as output:
        output.write(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print("A(-4) Dirac-to-Weyl reduction and stationary F-only LLSS contact: PASSED")
    print("Report:", args.output)


if __name__ == "__main__":
    main()
