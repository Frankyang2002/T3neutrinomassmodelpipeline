"""Independent validation calculations: quartic gauge checks.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

from functools import lru_cache
from itertools import combinations_with_replacement
import sympy as sp
import argparse
import json
from pathlib import Path
import numpy as np
from Numerical.running import evaluate_inputform_expression
from Numerical.matching.mass_basis.ScalarMassBasis import REP
from validation.matching.rough_inputs.builder import _product
from validation.rge.BCScalarEFTBackground import beta
from validation.rge.BCScalarEFTBackground import gauge_tensors
from validation.rge.BCScalarEFTBackground import three_pairings
from validation.matching.CheckT3All16SignedBaselinePortal import ALL_MODELS
from validation.matching.CheckT3All16SignedBaselinePortal import TOL
from validation.matching.CheckT3All16SignedBaselinePortal import insist
from validation.matching.CheckT3All16SignedBaselinePortal import read_json
from validation.matching.CheckT3All16SignedBaselinePortal import relative
from validation.matching.CheckT3All16SignedBaselinePortal import sha
from validation.rge.workflows.RunT3All16GeneralUV import MANIFEST
from validation.rge.workflows.RunT3All16GeneralUV import QUARTIC_REGISTRY
from validation.rge.workflows.RunT3All16GeneralUV import UV_ARCHIVE
from validation.rge.workflows.RunT3All16GeneralUV import checked_export
from validation.matching.workflows.fixed_order_references import field_maps
from hashlib import sha256
from itertools import combinations
from RGE.running.intermediate import Aminus4EFT1Couplings as eft
from validation.rge.Aminus4EFT1Audit import SCALAR_NAMES
from validation.rge.Aminus4EFT1Audit import _scalar_coordinate_columns
from validation.rge.Aminus4EFT1Audit import scalar_beta_tensor
from validation.rge.quartic_projection_checks import unit_point

# Aminus4QuarticHessianIdentities reference
COORDINATES = (
    'lambdaH', 'lambdaS1', 'lambdaS2', 'lambdaS2Adj',
    'lambdaH1', 'lambdaH2', 'lambdaH2Adj', 'lambda12',
    'lambdaT3.real', 'lambdaT3.imag',
)


def _model():
    phi = sp.symbols('phi0:12', real=True)
    z = [(phi[2 * k] + sp.I * phi[2 * k + 1]) / sp.sqrt(2)
         for k in range(6)]
    h = sp.Matrix(z[:2]); s1 = z[2]; s2 = sp.Matrix(z[3:])
    hd = h.conjugate(); td = s2.conjugate()
    half = sp.Rational(1, 2)
    t_half = (
        sp.Matrix([[0, half], [half, 0]]),
        sp.Matrix([[0, -sp.I * half], [sp.I * half, 0]]),
        sp.diag(half, -half),
    )
    q = 1 / sp.sqrt(2)
    t_one = (
        sp.Matrix([[0, q, 0], [q, 0, q], [0, q, 0]]),
        sp.Matrix([[0, -sp.I*q, 0], [sp.I*q, 0, -sp.I*q],
                   [0, sp.I*q, 0]]),
        sp.diag(1, 0, -1),
    )
    hh = (hd.T * h)[0]
    s1bar_s1 = sp.conjugate(s1)*s1
    s2bar_s2 = (td.T * s2)[0]
    triplet_adj = sum(((td.T * t * s2)[0])**2 for t in t_one)
    portal_adj = sum((hd.T * t * h)[0] * (td.T * u * s2)[0]
                     for t, u in zip(t_half, t_one))
    # 2x2 -> 3 symmetric CG coefficients (1, 1/sqrt(2), 1);
    # the pair of off-diagonal HH components contributes sqrt(2).
    mix = (h[0]**2 * td[0] + sp.sqrt(2)*h[0]*h[1]*td[1]
           + h[1]**2*td[2])*s1
    p = (
        hh**2 / 2, s1bar_s1**2 / 2, s2bar_s2**2 / 2,
        triplet_adj / 2, hh * s1bar_s1, hh * s2bar_s2,
        portal_adj, s1bar_s1*s2bar_s2,
        mix + sp.conjugate(mix),
        sp.I*(mix - sp.conjugate(mix)),
    )
    return phi, tuple(sp.expand(x) for x in p), t_half, t_one, s2, td


def group_identities() -> dict:
    """Exact Pauli Fierz and complex spin-1 adjoint magnitude identity."""
    phi, ps, fundamental, spin1, t, td = _model()
    def delta(a, b): return int(a == b)
    max_nonzero = []
    for a in range(2):
        for b in range(2):
            for c in range(2):
                for d in range(2):
                    lhs = sum(x[a, b]*x[c, d] for x in fundamental)
                    rhs = sp.Rational(1, 2)*delta(a, d)*delta(b, c) - (
                        sp.Rational(1, 4)*delta(a, b)*delta(c, d))
                    max_nonzero.append(sp.simplify(lhs-rhs))
    triplet_spin = sum((td.T * g * t)[0]**2 for g in spin1)
    singlet = 2*t[0]*t[2] - t[1]**2
    expected = (td.T*t)[0]**2 - singlet*sp.conjugate(singlet)
    return {
        'fundamental_Fierz_exact': all(v == 0 for v in max_nonzero),
        'spin_one_adjoint_square_exact': sp.expand(triplet_spin-expected) == 0,
        'identity_spin_one': 'sum_A (S2_dagger T_A S2)^2 = (S2_dagger S2)^2 - abs(2*S2_1*S2_3 - S2_2^2)^2',
    }


@lru_cache(maxsize=1)
def aminus4_quartic_hessian_identities_beta_monomials_exact() -> dict:
    """Return all 55 exact scalar-loop beta monomials by Hessian projection.

    Constructs the 10 invariant quartic polynomials, selects 10 algebraically
    independent coefficients of the 12-variable polynomials and solves the
    resulting rational linear system. Every projected identity is *also*
    checked as a full 12-variable polynomial, not merely at ten sample points.
    """
    phi, basis, *_ = _model()
    polynomials = [sp.Poly(v, *phi) for v in basis]
    monomials = sorted(set().union(*(set(p.monoms()) for p in polynomials)))
    coefficient_matrix = sp.Matrix([
        [p.coeff_monomial(m) for p in polynomials] for m in monomials
    ])
    rows = []
    independent = sp.zeros(0, len(COORDINATES))
    for idx in range(coefficient_matrix.rows):
        candidate = independent.col_join(coefficient_matrix[idx, :])
        if candidate.rank() > len(rows):
            rows.append(idx)
            independent = candidate
            if len(rows) == len(COORDINATES):
                break
    if len(rows) != len(COORDINATES) or independent.det() == 0:
        raise ValueError('Declared invariant basis is not rank 10')
    inverse = independent.inv()
    hessians = [sp.hessian(v, phi) for v in basis]
    answer = {}
    for a, b in combinations_with_replacement(range(len(COORDINATES)), 2):
        # Coefficients for x_a*x_b, including the factor 1/2 for squares.
        loop = sp.Rational(1, 2) if a == b else sp.Integer(1)
        loop *= sum(hessians[a][i, j]*hessians[b][j, i]
                    for i in range(12) for j in range(12))
        loop = sp.expand(loop)
        coeff = sp.Poly(loop, *phi)
        projected = inverse * sp.Matrix([
            coeff.coeff_monomial(monomials[idx]) for idx in rows
        ])
        # The full exact polynomial closure is mandatory.
        rem = sp.Poly(sp.expand(loop - sum(projected[k]*basis[k]
                          for k in range(len(COORDINATES)))), *phi)
        if not rem.is_zero:
            raise ValueError(f'Scalar quartic beta leaves invariant basis: {a},{b}')
        result = {}
        for key, value in zip(COORDINATES, projected):
            if value != 0:
                exact = sp.simplify(value)
                if exact.is_Rational is not True:
                    raise ValueError(f'Unexpected nonrational beta {a},{b}->{key}: {exact}')
                result[key] = exact
        answer[(COORDINATES[a], COORDINATES[b])] = result
    return answer


def monomial_json(monomials: dict) -> list[dict]:
    return [
        {'couplings': list(pair), 'beta_coefficients': {
            key: str(val) for key, val in row.items()}}
        for pair, row in monomials.items()
    ]


def evaluated_beta(monomials: dict, point: dict) -> dict:
    """Evaluate quadratic beta in arbitrary real coordinates exactly or float."""
    if set(point) != set(COORDINATES):
        raise ValueError('Missing/extra quartic coordinate')
    result = {key: sp.Integer(0) for key in COORDINATES}
    for (a, b), row in monomials.items():
        for key, coefficient in row.items():
            result[key] += coefficient * point[a] * point[b]
    return result


def restricted_coefficients(monomials: dict) -> dict:
    """Five disputed channels, exact reference coefficients, no RGBeta use."""
    selected = (
        ('lambdaS2Adj', 'lambdaS2Adj'),
        ('lambdaS2Adj', 'lambdaH2Adj'),
        ('lambdaH2Adj', 'lambdaH2Adj'),
        ('lambdaT3.real', 'lambdaT3.real'),
        ('lambdaT3.imag', 'lambdaT3.imag'),
    )
    return {pair: monomials[pair] for pair in selected}

# CheckT3A4D2TripletQuarticGauge reference
TRIPLET_MODELS = tuple(model for model in ALL_MODELS if 3 in REP[model[0]][:2])


def project_gauge_coefficients(model, columns, selection):
    gauge = gauge_tensors(model)
    dimension = gauge[0].shape[-1]
    zero_q = np.zeros((dimension,)*4)
    zero_mass = np.zeros((dimension, dimension))
    sm = {"g3": 0., "lambdaH": 0., **{name: np.zeros((3, 3)) for name in ("ye", "yu", "yd")}}

    def source(g2, gy):
        _, _, dq = beta({**sm, "g2": g2, "gY": gy}, zero_mass, zero_q, gauge)
        return dq[selection].ravel()

    weak, hypercharge = source(1., 0.), source(0., 1.)
    result = {}
    for monomial, numerator in (("g2^4", weak), ("gY^4", hypercharge),
                                ("g2^2*gY^2", source(1., 1.)-weak-hypercharge)):
        coefficients, _, rank, _ = np.linalg.lstsq(columns, numerator, rcond=None)
        insist(rank == columns.shape[1] and relative(columns@coefficients, numerator) < TOL,
               f"{model} {monomial}: triplet gauge projection failed")
        result[monomial] = coefficients.tolist()
    return result


def gauge_coefficients(model, triplet):
    """Project the native real-field gauge source onto two triplet invariants."""
    gauge = gauge_tensors(model)
    # With interleaved Re/Im slots, S†tS = phi.T @ Hessian @ phi / 2.
    complex_structure = np.kron(np.eye(3), [[0., 1.], [-1., 0.]])
    currents = (1j*gauge[0][:3, triplet, triplet] @ complex_structure).real
    singlet = three_pairings(np.einsum("ij,kl->ijkl", np.eye(6), np.eye(6)))
    adjoint = three_pairings(np.einsum("aij,akl->ijkl", currents, currents))
    columns = np.column_stack((singlet.ravel(), adjoint.ravel()))
    return project_gauge_coefficients(model, columns, (triplet,)*4)


def cross_gauge_coefficients(model):
    """Project the triplet-pair gauge source in the declared Cartesian frame."""
    fields = field_maps(model)
    left, right = fields["S1"], fields["S2"]
    s1, s2 = slice(4, 10), slice(10, 16)
    generators = gauge_tensors(model)[0]
    complex_structure = np.kron(np.eye(3), [[0., 1.], [-1., 0.]])
    currents = []
    for sector in (s1, s2):
        current = np.zeros((3, 16, 16))
        current[:, sector, sector] = (1j*generators[:3, sector, sector] @ complex_structure).real/2
        currents.append(current)
    ordinary = _product((left.conj().T @ left).real, (right.conj().T @ right).real)
    adjoint = sum(_product(a, b) for a, b in zip(*currents, strict=True))
    # One same-variance pairing and one opposite-variance pairing.
    same, opposite = left.T @ right, left.conj().T @ right
    same, opposite = (same+same.T)/2, (opposite+opposite.T)/2
    cross = _product(same, same.conj()) + _product(opposite, opposite.conj())
    selection = (s1, s1, s2, s2)
    columns = np.column_stack([tensor[selection].real.ravel() for tensor in (ordinary, adjoint, cross)])
    return project_gauge_coefficients(model, columns, selection)


def archive_coefficients(betas, names):
    environment = dict.fromkeys(betas, 0.)
    environment.update({name: np.zeros((3, 3)) for name in ("y1", "y2", "y1Conj", "y2Conj")})

    def values(g2, gy):
        point = {**environment, "g2": g2, "gY": gy}
        return np.array([float(evaluate_inputform_expression(betas[name], point)) for name in names])

    weak, hypercharge = values(1., 0.), values(0., 1.)
    return {"g2^4": weak.tolist(), "gY^4": hypercharge.tolist(),
            "g2^2*gY^2": (values(1., 1.)-weak-hypercharge).tolist()}


def audit_payloads(model, uv, eft1):
    dimensions = REP[model[0]][:2]
    sectors = {}
    offset = 4
    for index, dim in enumerate(dimensions, 1):
        if dim == 3:
            names = (f"lambdaS{index}", f"lambdaS{index}Adj")
            reference = gauge_coefficients(model, slice(offset, offset+6))
            sectors[f"S{index}"] = (names, reference)
        offset += 2*dim
    if dimensions == (3, 3):
        sectors["S1S2"] = (("lambda12", "lambda12Adj", "lambda12Cross"), cross_gauge_coefficients(model))
    report = {}
    for sector, (names, reference) in sectors.items():
        stages = {}
        for stage, payload in (("UV", uv), ("EFT1", eft1)):
            archived = archive_coefficients(payload["report_betas"], names)
            error = max(np.max(np.abs(np.subtract(reference[key], archived[key]))) for key in reference)
            stages[stage] = {"archived": archived, "max_coefficient_difference": float(error),
                             "agrees_with_components": bool(error < TOL)}
        report[sector] = {"couplings": names, "component_reference": reference, "stages": stages}
    return report


def audit_agrees(triplets):
    return all(stage["agrees_with_components"] for triplet in triplets.values()
               for stage in triplet["stages"].values())


def run(beta_root, models):
    from validation.rge.workflows.RunT3All16CoupledLLSS import indexed_checksum_matches
    registry = read_json(QUARTIC_REGISTRY)["models"]
    manifest = read_json(MANIFEST)
    report = {}
    for model in models:
        uv, source = checked_export(model, beta_root, registry[model], manifest)
        eft_path = Path(source["file"]).with_name("eft1_rgbeta.json")
        status = read_json(eft_path.with_name("status.json"))
        insist(indexed_checksum_matches(eft_path, status["sources"]["eft1_rgbeta_sha256"]),
               f"{model}: EFT1 RGBeta export checksum mismatch")
        eft1 = read_json(eft_path)
        triplets = audit_payloads(model, uv, eft1)
        report[model] = {"triplets": triplets, "agrees_with_components": audit_agrees(triplets),
                         "UV_sha256": source["sha256"], "EFT1_sha256": sha(eft_path)}
    return report


def checkt3a4d2_triplet_quartic_gauge_main():
    parser = argparse.ArgumentParser(description='Check the triplet self- and cross-quartic gauge betas in real fields.')
    parser.add_argument("--beta-root", type=Path, default=UV_ARCHIVE)
    parser.add_argument("--output", type=Path, required=True)
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--all", action="store_true", help="Audit all triplet-scalar models")
    selection.add_argument("--model", choices=TRIPLET_MODELS, action="append")
    args = parser.parse_args()
    selection = TRIPLET_MODELS if args.all else tuple(dict.fromkeys(args.model or ("A_-4", "D_+2")))
    models = run(args.beta_root, selection)
    agreement = all(result["agrees_with_components"] for result in models.values())
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({"all_exports_agree": agreement, "models": models},
                                      indent=2, allow_nan=False)+"\n", encoding="utf-8")
    for model, result in models.items():
        for species, triplet in result["triplets"].items():
            expected = np.round(triplet["component_reference"]["g2^4"], 10).tolist()
            for stage, row in triplet["stages"].items():
                print(f"{model} {species} {stage}: g2^4 component {expected}, export {row['archived']['g2^4']}; "
                      f"max coefficient difference {row['max_coefficient_difference']:.3e}")
    print(f"Report: {args.output}")
    return 0 if agreement else 1

# CheckT3A4RGBetaQuarticBeta reference
checkt3a4rg_beta_quartic_beta_beta_monomials_exact = aminus4_quartic_hessian_identities_beta_monomials_exact




GAUGES = {"g2": "SU2", "gY": "U1", "g3": "SU3"}
YUKAWAS = {"yu": 3, "yd": 3, "ye": 1}
TOLERANCE = 1e-10


def leg_sum(values: np.ndarray) -> np.ndarray:
    return (values[:, None, None, None] + values[None, :, None, None]
            + values[None, None, :, None] + values[None, None, None, :])


def gauge_tensor(point: dict, quartic: np.ndarray, scalar_generators: dict) -> np.ndarray:
    """Compute the gauge contribution to 16 pi² beta of the 1/4! tensor."""
    generators = np.concatenate([
        point[name] * np.asarray(scalar_generators[group]["scalar"])
        for name, group in GAUGES.items()
    ])
    casimir = np.sum(generators @ generators, axis=0).diagonal()
    pair = generators[:, None] @ generators[None, :]
    anticommutator = (pair + pair.swapaxes(0, 1)).reshape(-1, *generators.shape[1:])
    direct = np.einsum("kab,kcd->abcd", anticommutator, anticommutator, optimize=True)
    three_channels = direct + direct.transpose(0, 2, 1, 3) + direct.transpose(0, 2, 3, 1)
    return -3 * leg_sum(casimir) * quartic + 3 * three_channels


def yukawa_tensor(point: dict, quartic: np.ndarray, higgs_self: np.ndarray) -> np.ndarray:
    """Only H has renormalisable Yukawa vertices after removing heavy fermions."""
    grams = {name: point[name].conj().T @ point[name] for name in YUKAWAS}
    higgs_trace = sum(colour * np.trace(grams[name]).real for name, colour in YUKAWAS.items())
    higgs_box = -4 * sum(
        colour * np.trace(grams[name] @ grams[name]).real for name, colour in YUKAWAS.items()
    )
    higgs_mask = np.array([label.startswith("H[") for label in eft.S_LABELS])
    return leg_sum(higgs_trace * higgs_mask) * quartic + higgs_box * higgs_self


def native_vector(point: dict, expressions: dict) -> np.ndarray:
    values = np.array([
        evaluate_inputform_expression(expressions[name], point)
        for name in (*SCALAR_NAMES[:8], "lambdaT3")
    ], dtype=complex)
    if not np.isfinite(values).all() or np.max(np.abs(values[:-1].imag)) > TOLERANCE:
        raise ValueError("Invalid native quartic beta vector")
    return np.r_[values.real, values[-1].imag]


def check(payload: dict) -> dict:
    from validation.matching.aminus4.RunAminus4FreshIndexCausalBatch import inspect_polynomial
    scalar = inspect_polynomial(payload, checkt3a4rg_beta_quartic_beta_beta_monomials_exact())
    columns = _scalar_coordinate_columns()
    higgs_self = eft.quartic_columns()["lambdaH"]
    generators = eft.gauge_generators()
    expressions = payload["report_betas"]
    quartic_inputs = [(), *((name,) for name in SCALAR_NAMES)]
    zero = unit_point(())
    rng = np.random.default_rng(154)
    yukawas = {
        name: .2 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        for name in YUKAWAS
    }
    probes = {"gauge": [], "SM_Yukawa": [], "mixed": []}

    def compare(category: str, label: str, inputs: dict) -> None:
        point = eft._point(inputs)
        quartic = eft.quartic_tensor(point)
        total = (scalar_beta_tensor(quartic) + gauge_tensor(point, quartic, generators)
                 + yukawa_tensor(point, quartic, higgs_self)).ravel()
        predicted = np.linalg.lstsq(columns, total.real, rcond=1e-13)[0]
        actual = native_vector(point, expressions)
        difference = np.abs(actual - predicted)
        coordinate = int(np.argmax(difference))
        scale = max(1., float(np.linalg.norm(total)))
        closure = float(np.linalg.norm(columns @ predicted - total) / scale)
        probes[category].append({
            "point": label,
            "largest_difference_coordinate": SCALAR_NAMES[coordinate],
            "native": float(actual[coordinate]),
            "reference": float(predicted[coordinate]),
            "max_abs_difference": float(difference[coordinate]),
            "relative_reference_tensor_closure": closure,
        })

    for gauge in GAUGES:
        for names in quartic_inputs:
            compare("gauge", "+".join((gauge, *names)), {**unit_point(names), gauge: 1.})
    for active in (*combinations(GAUGES, 2), tuple(GAUGES)):
        compare("gauge", "+".join(active), {**zero, **dict.fromkeys(active, 1.)})
    for active in (*((name,) for name in YUKAWAS), tuple(YUKAWAS)):
        selected = {name: yukawas[name] for name in active}
        for names in quartic_inputs:
            compare("SM_Yukawa", "+".join((*active, *names)), {**unit_point(names), **selected})
    for i in range(5):
        point = {**zero, **{name: rng.uniform(.2, .9) for name in GAUGES}, **yukawas}
        point.update({name: rng.uniform(-.4, .4) for name in SCALAR_NAMES[:8]})
        point["lambdaT3"] = complex(*rng.uniform(-.4, .4, size=2))
        compare("mixed", f"mixed_{i + 1}", point)

    rows = [row for category in probes.values() for row in category]
    max_difference = max(row["max_abs_difference"] for row in rows)
    max_closure = max(row["relative_reference_tensor_closure"] for row in rows)
    passed = (scalar["native_vs_exact_hessian_failing_probes"] == 0
              and scalar["discrepant_monomial_count"] == 0
              and max(max_difference, max_closure) <= TOLERANCE)
    return {
        "format": "t3-a-minus4-eft1-quartic-beta-reference-audit-v1",
        "model": "A_-4",
        "passed": passed,
        "convention": eft.SIGN_CONVENTION,
        "scalar_only_probes": len(scalar["all_55_probe_details"]),
        "scalar_only_probe_failures": scalar["native_vs_exact_hessian_failing_probes"],
        "scalar_only_discrepant_monomials": scalar["discrepant_monomial_count"],
        "additional_probe_counts": {name: len(group) for name, group in probes.items()},
        "max_abs_difference_16pi2_beta": max_difference,
        "max_relative_reference_tensor_closure": max_closure,
        "tolerance": TOLERANCE,
        "probes": probes,
        "native_Matchete_to_RGBeta_component_map_certified": False,
        "physical_C5_certified": False,
    }


def checkt3a4rg_beta_quartic_beta_main() -> int:
    from validation.matching.aminus4.RunAminus4FreshIndexProductionBatch import compatible_native
    parser = argparse.ArgumentParser(description='Compare the native A(-4) EFT1 quartic betas with a real-component reference.\n\nUses the declared RGBeta reference potential and the three-family SM\nYukawas. Requires the globally projected A(-4) EFT1 RGBeta JSON.\n')
    parser.add_argument("eft1_export", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error(f"Output exists: {args.output}")
    source = args.eft1_export.read_bytes()
    report = check(compatible_native(json.loads(source.decode("utf-8-sig"))))
    report["native_beta_export_sha256"] = sha256(source).hexdigest()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write("\n")
    counts = report["additional_probe_counts"]
    print(f"A(-4) quartic beta checks: {report['scalar_only_probes']} scalar-only, "
          f"{counts['gauge']} gauge, {counts['SM_Yukawa']} SM Yukawa, {counts['mixed']} mixed")
    print(f"Max gauge/Yukawa/mixed difference in 16 pi^2 beta: "
          f"{report['max_abs_difference_16pi2_beta']:.3e}")
    print("PASSED" if report["passed"] else "FAILED", args.output)
    return 0 if report["passed"] else 1


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('CheckT3A4D2TripletQuarticGauge', 'CheckT3A4RGBetaQuarticBeta')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.quartic_gauge_checks <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'CheckT3A4D2TripletQuarticGauge':
        raise SystemExit(checkt3a4d2_triplet_quartic_gauge_main())
    elif check == 'CheckT3A4RGBetaQuarticBeta':
        raise SystemExit(checkt3a4rg_beta_quartic_beta_main())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
