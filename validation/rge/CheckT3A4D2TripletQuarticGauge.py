"""Check the triplet self- and cross-quartic gauge betas in real fields."""

from __future__ import annotations


import argparse
import json
from pathlib import Path

import numpy as np

from Numerical.running import evaluate_inputform_expression
from Numerical.matching.mass_basis.ScalarMassBasis import REP
from research.parallel_t3.rough_inputs.builder import _product
from research.running.BCScalarEFTBackground import beta, gauge_tensors, three_pairings
from validation.matching.CheckT3All16SignedBaselinePortal import ALL_MODELS, TOL, insist, read_json, relative, sha
from research.running.workflows.RunT3All16CoupledLLSS import indexed_checksum_matches
from research.orchestration.benchmarks.RunT3All16GeneralUV import MANIFEST, QUARTIC_REGISTRY, UV_ARCHIVE, checked_export
from research.orchestration.benchmarks.RunT3All16GeneralFixedOrder import field_maps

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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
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


if __name__ == "__main__":
    raise SystemExit(main())
