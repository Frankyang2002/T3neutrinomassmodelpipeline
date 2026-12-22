"""Run the joined UV-to-SMEFT benchmark for the four two-triplet T3 models."""

from __future__ import annotations


from pathlib import Path, PureWindowsPath

import numpy as np

from Numerical.matching.mass_basis.ScalarMassBasis import _metric
from research.parallel_t3.rough_inputs.builder import _cg, _triple
from Numerical.matching.ScalarMatching import scalar_gauge_ward_residuals
from research.parallel_t3.wilson.source_audited_all16 import (
    assert_source_rgbeta_definition, canonical_mix_tensor, source_invariant_units,
)
from research.running.BCScalarEFTBackground import gauge_tensors
from validation.rge.CheckT3A4D2TripletQuarticGauge import audit_agrees, audit_payloads
from validation.matching.CheckT3All16SignedBaselinePortal import TOL, archived_data_dir, insist, quartic_tensor, read_json, relative, sha
from research.matching.aminus4.RunT3A4UVToSMEFT import checked_beta_pair, coordinates, parse_args
from research.orchestration.benchmarks.RunT3ADNeutralUVToSMEFT import (
    QUARTIC_COUNTS, complex_quartic_direction, map_native_quartic_directions, run_batch, run_model,
)
from research.running.workflows.RunT3All16CoupledLLSS import indexed_checksum_matches
from research.orchestration.benchmarks.RunT3All16GeneralFixedOrder import TENSORS, field_maps
from research.orchestration.benchmarks.RunT3All16GeneralUV import MANIFEST, QUARTIC_REGISTRY, ROOT
from research.orchestration.benchmarks.RunT3GeneralRGBetaRefresh import validate_stage
from model.SymbolicStudy import expected_yukawa, fingerprint, quadratic_kind
from research.rge.T3UVComponentQuartics import UVQuarticFlow

MODELS = ("E_-4", "E_-2", "E_+0", "E_+2")
BETA_ROOT = Path("output/parallel_t3/e_rgbeta_contraction_refresh")


def rotate_tensor(tensor, rotation):
    return np.einsum("abcd,aA,bB,cC,dD->ABCD", tensor, *([rotation]*4), optimize=True)


def component_potential(model, rotation, triplet_yukawa_factor):
    units = {key: rotate_tensor(tensor, rotation.T) for key, tensor in source_invariant_units(model).items()}
    units["lambdaT3"] *= 2   # The complex column represents the action plus its Hermitian conjugate.
    fields = field_maps(model)
    y_factors = dict.fromkeys(("y1", "y2"), triplet_yukawa_factor)
    neutral_index = {"E_+0": 1, "E_-2": 2}.get(model)
    neutral_portal = None
    extra = {}
    if neutral_index:
        s, partner = fields[f"S{neutral_index}"], fields[f"S{3-neutral_index}"]
        # The spherical same-variance spin-one metric J becomes -I in
        # the Matchete Cartesian frame, while the opposite pairing is +I.
        holomorphic = -s.conj().T @ s.conj()
        flip = np.eye(16)
        offset = 4+6*(neutral_index-1)
        flip[offset:offset+6, offset:offset+6] = np.diag([-1., 1.]*3)
        counts = QUARTIC_COUNTS[neutral_index-1]
        columns = (
            complex_quartic_direction(holomorphic, partner.conj().T @ partner),
            complex_quartic_direction(holomorphic, holomorphic),
            complex_quartic_direction(holomorphic, s.conj().T @ s),
            complex_quartic_direction(holomorphic, fields["H"].conj().T @ fields["H"]),
            rotate_tensor(units["lambdaT3"].conj(), flip),
        )
        extra = dict(zip((f"lambdaT3GeneralQ{code}I1" for code in counts), columns, strict=True))
        extra[f"lambdaT3GeneralQ{counts[0]}I2"] = -complex_quartic_direction(s.conj().T @ partner,
                                                                              s.conj().T @ partner.conj())
        neutral_portal = (f"lambdaT3GeneralQ{counts[3]}I1", f"muT3GeneralS{neutral_index}Sq", 3)
        y_factors[f"y{neutral_index}Conj"] = -triplet_yukawa_factor
    units.update(extra)

    def mass(values, mh2):
        diagonal = np.diag([mh2]*4 + [np.real(values["mS1Sq"])]*6 + [np.real(values["mS2Sq"])]*6)
        return diagonal if neutral_portal is None else diagonal+4*(values[neutral_portal[1]]*holomorphic).real

    def quartic(values):
        return sum((values[name]*column).real for name, column in units.items())

    path = archived_data_dir(model)/"eft1_after_F_scalar_quartic_seed.json"
    seed = read_json(path)
    rows = [row for row in seed["ScalarQuarticTerms"] if "Coupling[lambdaT3," in row["TermInputForm"]]
    insist(len(rows) == 2, f"{model}: expected both Matchete portal orientations")
    native = np.column_stack([quartic_tensor(seed, rows, 3, 3, "lambdaT3", value).ravel() for value in (1., 1j)])
    portal = units["lambdaT3"]
    target = np.column_stack([portal.real.ravel(), -portal.imag.ravel()])
    mapping, _, rank, _ = np.linalg.lstsq(native, target, rcond=None)
    error = relative(native@mapping, target)
    insist(rank == 2 and error < TOL, f"{model}: signed triplet-pair portal map failed")
    gauges = gauge_tensors(model)[0]
    zero_mass = np.eye(12)
    for name, column in units.items():
        for direction in (column.real, column.imag):
            ward = scalar_gauge_ward_residuals(direction, zero_mass, gauges)
            insist(ward["passed"], f"{model}: gauge invariance check failed for {name}")
    maps = map_native_quartic_directions(model, fields, extra)
    maps["lambdaT3"] = {"RGBeta_to_Matchete": mapping.tolist(), "residual": error, "native_seed_sha256": sha(path)}
    return mass, quartic, set(units), y_factors, neutral_portal, maps


def component_beta_pair(model, beta_root):
    """Read current, staged E exports rejected only by the cross-quartic projector."""
    beta_root = beta_root.resolve()
    model_dir = model.replace("-", "m").replace("+", "p")
    if (beta_root/model_dir).is_dir():
        return checked_beta_pair(model, beta_root)
    refresh = read_json(beta_root/"rgbeta_refresh.json")
    saved_hashes = refresh.get("source_sha256", {})
    insist(saved_hashes.keys() == fingerprint().keys() and
           all(indexed_checksum_matches(ROOT/path, digest) for path, digest in saved_hashes.items()),
           f"{model}: refresh report has stale source fingerprints")
    row = refresh["models"][model]
    marker = "\nExport diagnostics: "
    failure, separator, staged = row.get("error", "").partition(marker)
    insist(row["action"] == "FAILED" and separator and "triplet quartic gauge projection failed (S1S2/" in failure,
           f"{model}: no staged exports rejected solely for the cross-quartic gauge projection")
    # Refresh reports record the original absolute Windows path. Use its
    # directory name within the selected export root after relocating a checkout.
    name = PureWindowsPath(staged.strip()).name
    folder = (beta_root/name).resolve()
    insist(folder.parent == beta_root and name.startswith(model_dir+".staging."),
           f"{model}: invalid staged export directory")
    paths = [folder/f"{name}_rgbeta.json" for name in ("uv", "eft1")]
    uv, eft1 = (read_json(path) for path in paths)
    entry = read_json(QUARTIC_REGISTRY)["models"][model]
    kind = quadratic_kind(read_json(MANIFEST), model)
    for stage, data in (("UV", uv), ("EFT1", eft1)):
        validate_stage(model, stage, data, entry, kind)
    audit = audit_payloads(model, uv, eft1)
    insist(audit_agrees({key: audit[key] for key in ("S1", "S2")}), f"{model}: staged triplet self-quartics failed")
    insist(not audit_agrees({"S1S2": audit["S1S2"]}), f"{model}: staged exports disagree with the recorded failure")
    source = {"file": paths[0].as_posix(), "sha256": sha(paths[0]),
              "source_sha256": refresh["source_sha256"], "additional_Yukawa": expected_yukawa(model),
              "staged_export_purpose": "Gauge, Yukawa and scalar/fermion mass beta functions",
              "native_quartic_gauge_audit": audit}
    return uv, eft1["report_betas"], source, paths[1]


def benchmark(model, args, potential):
    if not args.component_quartics:
        return run_model(model, args, potential)
    return run_model(model, args, potential, beta_pair=component_beta_pair(model, args.beta_root),
                     quartic_flow=UVQuarticFlow(model, potential))


def main():
    args = parse_args(__doc__, beta_root=BETA_ROOT, models=MODELS, component_option=True)
    scalar_maps, _, paths, _ = coordinates()
    a_rotation, _, factors, _ = scalar_maps
    rotation = np.eye(16)
    for offset in (4, 10):
        rotation[offset:offset+6, offset:offset+6] = a_rotation[6:, 6:]
    z = rotation[4:10:2, 4:10:2]+1j*rotation[5:10:2, 4:10:2]
    metric_error = relative(z.conj() @ _metric(3) @ z.conj().T, -np.eye(3))
    # The explicit epsilon triple has a lowered conjugate-triplet index.
    symmetric_cg = _cg()
    literal = np.einsum("aij,abc,cp->ijbp", symmetric_cg, _triple(symmetric_cg), _metric(3))
    portal_error = relative(literal, canonical_mix_tensor(3, 3))
    insist(max(metric_error, portal_error) < TOL, "Triplet metric/epsilon orientation check failed")
    reference = {"triplet_metric": metric_error, "literal_epsilon_triple": portal_error,
                 "RGBeta_source": assert_source_rgbeta_definition(ROOT)}
    if args.component_quartics:
        reference["UV_quartic_beta_source"] = "Real-field one-loop scalar, gauge, anomalous dimension and Weyl box"
    hashes = {name: sha(path) for name, path in {**paths, "native_extra_quartics": TENSORS}.items()}
    return run_batch(args, MODELS, lambda model: component_potential(model, rotation, factors[1]), reference, hashes,
                     "Two-triplet UV-to-SMEFT benchmarks with full scalar/EFT1 component checks and finite thresholds. "
                     "The strict C5 check is against the leading-power UV radial result at the same point.", benchmark)


if __name__ == "__main__":
    raise SystemExit(main())
