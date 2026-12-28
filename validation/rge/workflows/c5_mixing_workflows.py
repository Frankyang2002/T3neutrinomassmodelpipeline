"""Independent validation calculations: c5 mixing workflows.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import json
from pathlib import Path
import sys
from Numerical.sources.MasterBoundary import MODELS
from Numerical.sources.MasterBoundary import FORMAT
from Numerical.sources.MasterBoundary import CERTIFICATES
from hashlib import sha256
from validation.rge.FixedOrderWilsonReference import solve_boundary

# BuildSyntheticGeneralEFT1Fixtures reference
build_synthetic_generaleft1_fixtures_ROOT = Path(__file__).resolve().parents[3]



DIMENSIONS = {"A": (1, 3), "B": (2, 2), "C": (2, 2),
              "D": (3, 1), "E": (3, 3)}


def fixture(model: str) -> dict:
    if model not in MODELS:
        raise ValueError("Unknown model")
    d1, d2 = DIMENSIONS[model[0]]
    ns = 4 + 2*d1 + 2*d2
    s1_r, s1_i = 5, 6
    s2_r, s2_i = 5 + 2*d1, 6 + 2*d1
    # Complex symmetric 3x3 matrix with all three families and CP phases.
    mat = [[complex(2.3e-11/(1+p+q), 2.1e-12*(p+q+1))
            for q in range(3)] for p in range(3)]
    comps_1 = [
        {"indices": [2*p+1, 2*q+1, s1_r, s2_r],
         "value": {"real": mat[p][q].real, "imag": mat[p][q].imag}}
        for p in range(3) for q in range(p, 3)
    ]
    comps_2 = [
        {"indices": [2*p+1, 2*q+1, s1_i, s2_i],
         "value": {"real": -0.31*mat[p][q].real, "imag": 0.2*mat[p][q].imag}}
        for p in range(3) for q in range(p, 3)
    ]
    quartic = [
        {"indices": [3, 3, s1_r, s2_r], "value": 0.09},
        {"indices": [4, 4, s1_r, s2_r], "value": -0.09},
        {"indices": [1, 1, s1_r, s2_r], "value": 0.09},
        {"indices": [2, 2, s1_r, s2_r], "value": -0.09},
        {"indices": [3, 3, s1_i, s2_i], "value": -0.04},
        {"indices": [4, 4, s1_i, s2_i], "value": 0.04},
    ]
    return {
        "format": FORMAT, "model": model, "authority": "synthetic",
        "synthetic_notice": "NOT PHYSICAL: not gauge invariant or Matchete normalized",
        "scheme": "MSbar", "mu_F_gev": 100000.0, "mu_S_gev": 2000.0,
        "n_fermions": 6, "n_real_scalars": ns,
        "lepton_components": [[1, 2], [3, 4], [5, 6]],
        "higgs_real_components": [1, 2, 3, 4],
        "scalar_field_blocks": [
            {"name": "H", "role": "Higgs", "indices": [1, 2, 3, 4]},
            {"name": "toy_S1", "role": "heavy", "indices": list(range(5, 5+2*d1))},
            {"name": "toy_S2", "role": "heavy", "indices": list(range(5+2*d1, ns+1))},
        ],
        "master_lagrangian_convention": "C_ijab psi_i psi_j phi_a phi_b + hc",
        "weinberg_lagrangian_convention": "(1/2) C5_ij (L_i.H)(L_j.H) + hc",
        "certificates": {name: False for name in CERTIFICATES},
        "yukawa_components": [], "gauge_sectors": [],
        "quartic_components": quartic,
        "operators": [
            {"source_id": "synthetic_LLSS_1", "components": comps_1},
            {"source_id": "synthetic_LLSS_2", "components": comps_2},
        ],
    }


def build_synthetic_generaleft1_fixtures_main(argv=None) -> int:
    p = argparse.ArgumentParser(description='Construct exactly 16 UNPHYSICAL schema/linear-algebra test boundaries.\n\nNo file generated here is a phenomenological T3 prediction.  Only the\nrepresentation *sizes* mimic the five T3 families; holomorphic quartic and\nCG coefficients are synthetic, and full gauge fields are deliberately absent.\n')
    p.add_argument("--output-root", type=Path, required=True)
    args = p.parse_args(argv)
    for model in MODELS:
        tag = model.replace("+", "p").replace("-", "m")
        dest = args.output_root / tag / "boundary.json"
        dest.parent.mkdir(parents=True, exist_ok=True)
        with dest.open("x", encoding="utf-8") as f:
            json.dump(fixture(model), f, indent=2, allow_nan=False)
            f.write("\n")
    print(f"Generated {len(MODELS)} synthetic-only fixtures in {args.output_root}")
    return 0

# RunGeneralEFT1C5Mixing reference
run_generaleft1c5_mixing_ROOT = Path(__file__).resolve().parents[3]





def _load(path: Path) -> tuple[dict, str]:
    data = path.read_bytes()
    return json.loads(data.decode("utf-8-sig")), sha256(data).hexdigest()


def _write_exclusive(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8") as f:
        json.dump(value, f, indent=2, allow_nan=False)
        f.write("\n")


def run_generaleft1c5_mixing_main(argv=None) -> int:
    parser = argparse.ArgumentParser(description='Run certified/synthetic master-Weyl EFT1 C5 source mixing for 1 or 16 T3 models.\n\nReads inputs without modifying them. All generated output is under an\nexplicit --output-root and uses exclusive file creation (never overwrites).\n')
    parser.add_argument("--boundary-root", type=Path, required=True,
                        help="Directory of <model_tag>/boundary.json files")
    parser.add_argument("--output-root", type=Path,
                        default=Path("output/general_observable/lo_eft1_mixing"))
    parser.add_argument("--model", choices=MODELS,
                        help="Otherwise process all 16 models")
    parser.add_argument("--allow-synthetic", action="store_true")
    args = parser.parse_args(argv)
    models = (args.model,) if args.model else MODELS
    results = []
    # Preflight EVERYTHING before writing any file. Existing destinations block.
    for model in models:
        tag = model.replace("+", "p").replace("-", "m")
        boundary = args.boundary_root / tag / "boundary.json"
        dest = args.output_root / tag / "c5_eft1_log.json"
        if dest.exists():
            raise FileExistsError(f"Refusing to overwrite existing output: {dest}")
        raw, fingerprint = _load(boundary)
        if raw.get("model") != model:
            raise ValueError(f"Model tag/boundary mismatch: {model}")
        result = solve_boundary(raw, allow_synthetic=args.allow_synthetic)
        result["source_boundary_sha256"] = fingerprint
        result["source_boundary_path"] = str(boundary)
        results.append((model, dest, result))
    summary_path = args.output_root / "summary.json"
    if summary_path.exists():
        raise FileExistsError(f"Refusing to overwrite existing summary: {summary_path}")
    for _, dest, result in results:
        _write_exclusive(dest, result)
    _write_exclusive(summary_path, {
        "format": "t3-eft1-c5-source-batch-summary-v1",
        "count": len(results), "all16": len(results) == 16,
        "models": [{"model": model, "status": result["status"],
                    "output": str(path), "physical": result["physics_completeness"]["physical_eft1_source_verified"]}
                   for model, path, result in results],
        "finite_joint_scalar_matching_included": False,
        "all16_physical_predictions": all(r["physics_completeness"]["physical_eft1_source_verified"]
                                      for _, _, r in results),
    })
    print(f"Wrote {len(results)} model results: {args.output_root}")
    print("Physical sources:", sum(r["physics_completeness"]["physical_eft1_source_verified"]
                                    for _, _, r in results))
    return 0


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('BuildSyntheticGeneralEFT1Fixtures', 'RunGeneralEFT1C5Mixing')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.workflows.c5_mixing_workflows <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'BuildSyntheticGeneralEFT1Fixtures':
        raise SystemExit(build_synthetic_generaleft1_fixtures_main())
    elif check == 'RunGeneralEFT1C5Mixing':
        raise SystemExit(run_generaleft1c5_mixing_main())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
