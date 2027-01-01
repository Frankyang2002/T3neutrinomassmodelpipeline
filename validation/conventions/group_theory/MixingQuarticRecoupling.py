from __future__ import annotations

"""Exact scalar-quartic recoupling factors in beta_lambda5.

The adapter constructs the fully symmetric real tensor lambda_abcd from
    V4 = (1/4!) lambda_abcd phi_a phi_b phi_c phi_d.

For this convention the pure-scalar one-loop contribution is
    beta_abcd|_{lambda^2}
      = sum_{e,f} [
          lambda_abef lambda_efcd
        + lambda_acef lambda_efbd
        + lambda_adef lambda_efbc
        ].
This is equivalent to (1/8) times the full 24-permutation sum.

For a target real quartic X, write
    lambda_abcd = lambdaT3 * T_abcd + X * X_abcd + ...

The coefficient linear in lambdaT3 * X is then built exactly from the
cross-contractions T*X + X*T in the three channels and projected back onto T.

The output reports
- the exact projection coefficient R_X,
- the projection residual,
- whether the full generated tensor is proportional to the lambdaT3 tensor.
"""

import argparse
from dataclasses import dataclass, asdict
import json
from pathlib import Path
import sys
from typing import Iterable

import sympy as sp


PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from validation.conventions.group_theory.quartic_basis_algebra import basis_tensor
from validation.conventions.group_theory.quartic_basis_algebra import build_cross_tensor
from validation.conventions.group_theory.quartic_basis_algebra import project_onto_direction
from validation.conventions.group_theory.quartic_basis_algebra import scalar_dimension
from validation.conventions.group_theory.quartic_basis_algebra import tensor_inner_product
from RGE.running.intermediate.tensors.QuarticTensorAdapter import SparseQuarticTensor, load_and_build_eft1_quartic_tensor


REAL_TARGETS = (
    "lambdaH1Adj",
    "lambdaH2Adj",
    "lambda12Adj",
    "lambda12Cross",
)


@dataclass(frozen=True)
class ProjectionResult:
    coupling: str
    present_in_seed: bool
    t3_nonzero_components: int
    generated_nonzero_components: int
    projection_coefficient: str | None
    norm_t3: str
    max_residual: str
    residual_nonzero_components: int
    proportional_to_t3: bool


def _text(expr: sp.Expr) -> str:
    return sp.sstr(sp.factor(sp.simplify(expr)))


def _max_residual_text(residual: SparseQuarticTensor) -> str:
    if not residual.entries:
        return "0"

    # Exact expressions do not have a useful universal ordering.  Return a
    # representative simplified nonzero residual rather than a floating norm.
    key = sorted(residual.entries)[0]
    return _text(residual.entries[key])


def recoupling_for_seed(
    quartic_seed_path: Path,
    rgbeta_path: Path,
    *,
    targets: Iterable[str] = REAL_TARGETS,
) -> dict:
    '''EFT1 scalar quartic seed, 
    1. we build the quartic tensor
    '''
    full = load_and_build_eft1_quartic_tensor(
        quartic_seed_path,
        rgbeta_path,
    )
    scalar_dimension_value = scalar_dimension(full)

    # lambdaT3 (lambda_5) is complex.  Keep only its holomorphic tensor direction.
    t3 = basis_tensor(
        full,
        "lambdaT3",
        identify_conjugate=False,
    )
    if not t3.entries:
        raise ValueError(
            f"No holomorphic lambdaT3 tensor found in {quartic_seed_path}."
        )

    results: list[ProjectionResult] = []

    # We combine the lambda5 with all other lambdas and get its factors or residuals
    for coupling_name in targets:
        other = basis_tensor(
            full,
            coupling_name,
            identify_conjugate=True,
        )

        if not other.entries:
            results.append(
                ProjectionResult(
                    coupling=coupling_name,
                    present_in_seed=False,
                    t3_nonzero_components=len(t3.entries),
                    generated_nonzero_components=0,
                    projection_coefficient=None,
                    norm_t3=_text(tensor_inner_product(t3, t3)),
                    max_residual="0",
                    residual_nonzero_components=0,
                    proportional_to_t3=True,
                )
            )
            continue

        generated = build_cross_tensor(
            t3,
            other,
            scalar_dimension_value,
        )
        coefficient, residual, norm = project_onto_direction(
            generated,
            t3,
        )

        results.append(
            ProjectionResult(
                coupling=coupling_name,
                present_in_seed=True,
                t3_nonzero_components=len(t3.entries),
                generated_nonzero_components=len(generated.entries),
                projection_coefficient=_text(coefficient),
                norm_t3=_text(norm),
                max_residual=_max_residual_text(residual),
                residual_nonzero_components=len(residual.entries),
                proportional_to_t3=not residual.entries,
            )
        )

    return {
        "status": (
            "Success"
            if all(item.proportional_to_t3 for item in results)
            else "Failed"
        ),
        "quartic_seed": str(quartic_seed_path),
        "rgbeta_file": str(rgbeta_path),
        "scalar_dimension": scalar_dimension_value,
        "convention": (
            "V4=lambda_abcd phi_a phi_b phi_c phi_d/4!; "
            "beta_lambda|scalar^2 has the three pair-contraction channels"
        ),
        "lambdaT3_holomorphic_nonzero_components": len(t3.entries),
        "results": [asdict(item) for item in results],
    }


def _default_rgbeta(seed: Path) -> Path:
    '''Return the EFT1 RGBeta file'''
    candidate = seed.with_name("eft1_rgbeta_rge.json")
    if not candidate.is_file():
        raise FileNotFoundError(
            f"Could not infer EFT1 RGBeta metadata next to seed: {candidate}"
        )
    return candidate


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Derive lambdaT3 non-singlet scalar-quartic recoupling factors "
            "from exact Matchete real-scalar tensors."
        )
    )
    parser.add_argument(
        "quartic_seed_json",
        type=Path,
        help="eft1_after_F_scalar_quartic_seed.json",
    )
    parser.add_argument(
        "--rgbeta",
        type=Path,
        default=None,
        help="eft1_rgbeta_rge.json; inferred from the seed directory by default.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Optional JSON output path.",
    )
    args = parser.parse_args()

    rgbeta = args.rgbeta or _default_rgbeta(args.quartic_seed_json)
    payload = recoupling_for_seed(
        args.quartic_seed_json,
        rgbeta,
    )

    print(f"seed: {args.quartic_seed_json}")
    print(f"real scalar dimension: {payload['scalar_dimension']}")
    print(
        "lambdaT3 holomorphic tensor components: "
        f"{payload['lambdaT3_holomorphic_nonzero_components']}"
    )
    print()
    print(
        f"{'coupling':<20} {'present':<8} {'R_X':>12} "
        f"{'residual nz':>12} {'closure':>9}"
    )
    print("-" * 68)

    for item in payload["results"]:
        coefficient = item["projection_coefficient"]
        print(
            f"{item['coupling']:<20} "
            f"{str(item['present_in_seed']):<8} "
            f"{str(coefficient):>12} "
            f"{item['residual_nonzero_components']:>12} "
            f"{('PASS' if item['proportional_to_t3'] else 'FAIL'):>9}"
        )

    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(
            json.dumps(payload, indent=2),
            encoding="utf-8",
        )
        print()
        print(f"JSON summary: {args.output}")

    print(f"OVERALL: {payload['status']}")
    return 0 if payload["status"] == "Success" else 1

# Independent representation-theory / RGBeta reference.


"""Independent SU(2) recoupling check for beta(lambdaT3).
Using representation theory to get Beta lambda_5
"""

import argparse
from collections import Counter
from itertools import combinations_with_replacement
import json
from math import factorial
from pathlib import Path
import re
import sys
import sympy as sp
from sympy.physics.wigner import clebsch_gordan

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from RGE.running.intermediate.MatcheteParsing import matching_bracket


TARGETS = ("lambdaH1Adj", "lambdaH2Adj", "lambda12Adj")


def _m_values(d: int) -> list[sp.Rational]:
    j = sp.Rational(d - 1, 2)
    return [j - i for i in range(d)]


def _su2_generators(d: int) -> tuple[sp.Matrix, sp.Matrix, sp.Matrix]:
    '''Create SU2 generator with diagonal T3'''
    j = sp.Rational(d - 1, 2)
    ms = _m_values(d)
    jp = sp.zeros(d)
    jm = sp.zeros(d)

    for col, m in enumerate(ms):
        mp = m + 1
        if mp in ms:
            row = ms.index(mp)
            jp[row, col] = sp.sqrt((j - m) * (j + m + 1))
        mm = m - 1
        if mm in ms:
            row = ms.index(mm)
            jm[row, col] = sp.sqrt((j + m) * (j - m + 1))

    return (
        sp.simplify((jp + jm) / 2),
        sp.simplify((jp - jm) / (2 * sp.I)),
        sp.diag(*ms),
    )


def _dual_map(d: int) -> sp.Matrix:
    """E_j with E |j,m>^* = (-1)^(j-m) |j,-m>.
    Essentially we allow for conjugate complex representation to be equivalent to original rerpesentation
    This equation establishes the equivalence between the two with this E matrix
    For the doublet this is shown is 
    E = i*sigma_2, allowing for our ~H = i sigma_2 H^* """
    j = sp.Rational(d - 1, 2)
    ms = _m_values(d)
    E = sp.zeros(d)
    for row, m in enumerate(ms):
        col = ms.index(-m)
        E[row, col] = (-1) ** int(j - m)
    return E


def _complex_block(d: int, first: int):
    '''Put a complex SU2 multiplet in terms of scalar coordinates in our basis'''
    z = []
    zb = []
    real_symbols = []
    for c in range(d):
        x = sp.Symbol(f"x{first + 2*c}")
        y = sp.Symbol(f"x{first + 2*c + 1}")
        z.append((x + sp.I*y) / sp.sqrt(2))
        zb.append((x - sp.I*y) / sp.sqrt(2))
        real_symbols.extend((x, y))
    return z, zb, real_symbols


def _t3_polynomial(d1: int, d2: int):
    '''Build the quartic polynomial, the HHSS that becomes singlet'''
    H, Hb, hv = _complex_block(2, 1)
    S1, S1b, s1v = _complex_block(d1, 5)
    S2, S2b, s2v = _complex_block(d2, 5 + 2*d1)
    variables = hv + s1v + s2v

    mh = _m_values(2)
    m1 = _m_values(d1)
    m2 = _m_values(d2)
    E2 = _dual_map(d2)

    expr = sp.S.Zero
    for i, mi in enumerate(mh):
        for j, mj in enumerate(mh):
            for M in (1, 0, -1):
                c_h = clebsch_gordan(
                    sp.Rational(1, 2), sp.Rational(1, 2), 1,
                    mi, mj, M,
                )
                if c_h == 0:
                    continue

                for b, mb in enumerate(m1):
                    for r, mr in enumerate(m2):
                        for N in (1, 0, -1):
                            c_s = clebsch_gordan(
                                sp.Rational(d1 - 1, 2),
                                sp.Rational(d2 - 1, 2),
                                1,
                                mb, mr, N,
                            )
                            if c_s == 0:
                                continue
                            c_0 = clebsch_gordan(1, 1, 0, M, N, 0)
                            if c_0 == 0:
                                continue

                            for c in range(d2):
                                if E2[r, c] != 0:
                                    expr += (
                                        c_h * c_s * c_0 * E2[r, c]
                                        * H[i] * H[j] * S1[b] * S2b[c]
                                    )

    return variables, sp.expand(expr), (H, Hb, S1, S1b, S2, S2b)


def _bilinear(zb, z, matrix: sp.Matrix):
    '''We make the bilinear term for something like S^dagger T^A S'''
    return sp.expand(sum(
        zb[i] * matrix[i, j] * z[j]
        for i in range(len(z))
        for j in range(len(z))
    ))


def _adjoint_polynomials(d1: int, d2: int, fields):
    '''We make our non-singlet quartic operators
    HTH STS, or S1TS1 S1TS1 for example which can be triplets etc'''
    H, Hb, S1, S1b, S2, S2b = fields
    gh = _su2_generators(2)
    out = {}

    if d1 > 1:
        g1 = _su2_generators(d1)
        out["lambdaH1Adj"] = sp.expand(sum(
            _bilinear(Hb, H, gh[a]) * _bilinear(S1b, S1, g1[a])
            for a in range(3)
        ))

    if d2 > 1:
        g2 = _su2_generators(d2)
        out["lambdaH2Adj"] = sp.expand(sum(
            _bilinear(Hb, H, gh[a]) * _bilinear(S2b, S2, g2[a])
            for a in range(3)
        ))

    if d1 > 1 and d2 > 1:
        g1 = _su2_generators(d1)
        g2 = _su2_generators(d2)
        out["lambda12Adj"] = sp.expand(sum(
            _bilinear(S1b, S1, g1[a]) * _bilinear(S2b, S2, g2[a])
            for a in range(3)
        ))

    return out


def _tensor_from_polynomial(expr: sp.Expr, variables: list[sp.Symbol]):
    '''We convert our scalar polynomial into the symmetric real quartic tensor
    Assume a polynomial with cx^2yz, with tensor convention 1/4! lambda abcd
    abcd = 4!/2! x^2yz =12x^2yz. Then we know c=1/2 lambda
    '''
    poly = sp.Poly(sp.expand(expr), *variables)
    entries = {}

    for powers, coefficient in poly.terms():
        if sum(powers) != 4:
            continue
        key = []
        multiplicity = 1
        for index, power in enumerate(powers):
            key.extend([index + 1] * power)
            multiplicity *= factorial(power)
        value = sp.simplify(coefficient * multiplicity)
        if value != 0:
            entries[tuple(sorted(key))] = value

    return entries


def _get(tensor, *indices):
    return tensor.get(tuple(sorted(indices)), sp.S.Zero)


def _ordered_weight(key):
    counts = Counter(key)
    value = factorial(4)
    for count in counts.values():
        value //= factorial(count)
    return value


def _inner(left, right):
    total = sp.S.Zero
    for key in set(left) | set(right):
        total += (
            _ordered_weight(key)
            * sp.conjugate(_get(left, *key))
            * _get(right, *key)
        )
    return sp.simplify(total)


def _cross_beta(target, other, n_real: int):
    '''Doing the TX+XT beta'''
    generated = {}

    for key in combinations_with_replacement(range(1, n_real + 1), 4):
        a, b, c, d = key
        value = sp.S.Zero

        for (p, q), (r, s) in (
            ((a, b), (c, d)),
            ((a, c), (b, d)),
            ((a, d), (b, c)),
        ):
            for e in range(1, n_real + 1):
                for f in range(1, n_real + 1):
                    value += (
                        _get(target, p, q, e, f) * _get(other, e, f, r, s)
                        + _get(other, p, q, e, f) * _get(target, e, f, r, s)
                    )

        value = sp.simplify(value)
        if value != 0:
            generated[key] = value

    return generated


def _project(generated, target):
    '''Get coefficient of generated tensor by projection'''
    norm = sp.simplify(_inner(target, target))
    coefficient = sp.simplify(_inner(target, generated) / norm)

    residual = 0
    for key in set(generated) | set(target):
        if sp.simplify(
            _get(generated, *key) - coefficient * _get(target, *key)
        ) != 0:
            residual += 1

    return coefficient, residual


def canonical_recouplings(d1: int, d2: int):
    '''Get all recoupling coefficients from SU2 algebra that makes singlets
    given our dimensions of our scalars'''
    variables, mix, fields = _t3_polynomial(d1, d2)
    target = _tensor_from_polynomial(mix, variables)
    operators = _adjoint_polynomials(d1, d2, fields)

    rows = {}
    for name, polynomial in operators.items():
        other = _tensor_from_polynomial(polynomial, variables)
        generated = _cross_beta(target, other, len(variables))
        coefficient, residual = _project(generated, target)
        rows[name] = {
            "coefficient": sp.sstr(sp.factor(coefficient)),
            "residual_nonzero_components": residual,
            "closure": residual == 0,
        }

    return rows


def _replace_balanced_calls(text: str, head: str, replacement: str = "0") -> str:
    """Replace head[...] calls, including nested brackets, by a scalar token."""
    needle = head + "["
    while True:
        start = text.find(needle)
        if start < 0:
            break

        open_index = start + len(head)
        try:
            close_index = matching_bracket(text, open_index)
        except ValueError as exc:
            raise ValueError(
                f"Unbalanced {head}[...] call in RGBeta expression."
            ) from exc

        text = text[:start] + replacement + text[close_index + 1:]

    return text


def _numeric_cross_coefficient(beta: str, quartic: str):
    """Extract coeff(lambdaT3*quartic) from RGBeta InputForm.
    """
    if not beta or "lambdaT3" not in beta or quartic not in beta:
        return None

    reduced = beta

    # Trace terms can contain Mathematica Dot/Trans/Bar syntax.  They are
    # independent of the quartic coefficient, so remove them structurally.
    reduced = _replace_balanced_calls(reduced, "Tr", "0")
    reduced = _replace_balanced_calls(reduced, "Trans", "0")
    reduced = _replace_balanced_calls(reduced, "Bar", "0")

    # Mathematica InputForm arithmetic -> SymPy arithmetic.
    reduced = reduced.replace("^", "**")
    reduced = reduced.replace(".", "*")

    # Keep only the two symbols whose mixed coefficient is wanted.
    keep = {"lambdaT3", quartic}
    identifiers = set(re.findall(r"\b[A-Za-z]\w*\b", reduced))
    for name in sorted(identifiers, key=len, reverse=True):
        if name not in keep:
            reduced = re.sub(rf"\b{re.escape(name)}\b", "0", reduced)

    try:
        expr = sp.expand(sp.sympify(reduced))
    except Exception as exc:
        raise ValueError(
            f"Could not parse reduced RGBeta beta(lambdaT3): {reduced}"
        ) from exc

    lt3 = sp.Symbol("lambdaT3")
    q = sp.Symbol(quartic)
    coefficient = sp.simplify(expr.coeff(lt3).coeff(q))
    return coefficient if coefficient != 0 else None


def rgbeta_coefficients(path: Path):
    '''Get RGBeta JSON and get coefficients'''
    payload = json.loads(path.read_text(encoding="utf-8-sig"))
    betas = payload.get("betas", {})
    beta = (
        betas.get("lambdaT3")
        or payload.get("report_betas", {}).get("lambdaT3")
        or ""
    )
    return {
        name: _numeric_cross_coefficient(beta, name)
        for name in TARGETS
    }


def rgbeta_reference_main() -> int:
    '''We get our recouplings and optionally compares with RGBeta'''
    parser = argparse.ArgumentParser()
    parser.add_argument("dS1", type=int)
    parser.add_argument("dS2", type=int)
    parser.add_argument("--rgbeta-json", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()

    rows = canonical_recouplings(args.dS1, args.dS2)
    observed = (
        rgbeta_coefficients(args.rgbeta_json)
        if args.rgbeta_json is not None
        else {}
    )

    print(f"dS1={args.dS1}, dS2={args.dS2}")
    print("Canonical SU(2) recoupling, no A--E coefficient fit:")
    print(f"{'quartic':<18} {'canonical':>12} {'residual':>10} {'RGBeta':>12} {'compare':>10}")
    print("-" * 70)

    comparisons = {}
    for name in TARGETS:
        if name not in rows:
            continue
        canonical = sp.sympify(rows[name]["coefficient"])
        rgb = observed.get(name)
        if rgb is None:
            status = "N/A"
            rgb_text = "-"
        else:
            status = "MATCH" if sp.simplify(canonical - rgb) == 0 else "MISMATCH"
            rgb_text = sp.sstr(rgb)
        comparisons[name] = status
        print(
            f"{name:<18} {sp.sstr(canonical):>12} "
            f"{rows[name]['residual_nonzero_components']:>10} "
            f"{rgb_text:>12} {status:>10}"
        )

    result = {
        "dS1": args.dS1,
        "dS2": args.dS2,
        "canonical_recouplings": rows,
        "rgbeta_coefficients": {
            k: None if v is None else sp.sstr(v)
            for k, v in observed.items()
        },
        "comparisons": comparisons,
        "interpretation": (
            "Canonical coefficients are derived from the unique SU(2) invariant "
            "and standard generator normalization Tr(T^A T^B)=T(R) delta^AB. "
            "Any mismatch with RGBeta is a convention/implementation diagnostic."
        ),
    }

    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2), encoding="utf-8")
        print()
        print(f"JSON summary: {args.output}")

    return 0




if __name__ == "__main__":
    if len(sys.argv)>1 and sys.argv[1]=="--rgbeta-reference":
        del sys.argv[1]
        raise SystemExit(rgbeta_reference_main())
    raise SystemExit(main())
