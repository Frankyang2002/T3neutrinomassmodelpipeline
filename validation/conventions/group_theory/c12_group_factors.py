"""Independent validation calculations: c12 group factors.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations
import sys as _v59_sys

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import json
from pathlib import Path
from typing import Mapping
import sympy as sp
import argparse
from dataclasses import replace
import hashlib
from itertools import combinations_with_replacement

# C12RepresentationGroupFactors reference
_SECTORS = (
    "yukawa_wavefunction", "scalar_pair", "mixed_yukawa_gauge",
    "crossed_yukawa", "conjugate_coefficient_yukawa",
    "scalar_anomalous_dimension", "fermion_anomalous_dimension", "total",
)


def _expression(value: object) -> sp.Expr:
    return sp.sympify(str(value), locals={"sqrt": sp.sqrt, "conjugate": sp.conjugate, "I": sp.I})


def c12_representation_group_factors_canonical(indices: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    i, j, a, b = indices
    return min(i, j), max(i, j), min(a, b), max(a, b)


def _mixed_coefficient(expression: sp.Expr) -> sp.Expr:
    """The independent mixed tree-level y1* y2* matching channel."""
    u = sp.conjugate(sp.Symbol("y1"))
    v = sp.conjugate(sp.Symbol("y2"))
    return sp.expand(expression).coeff(u).coeff(v)


def project_c12_group_factors(
    seed_entries: Mapping[tuple[int, int, int, int], sp.Expr],
    betas: Mapping[str, Mapping[str, object]],
) -> dict:
    """Return exact seed-support group factors or explicitly fail collinearity.

    `seed_entries` must use the matching adapter's separately symmetrised
    real-scalar tensor convention. `betas` uses independent component keys
    from the saved master RGE (e.g. `1,1,5,11`).
    """
    seed: dict[tuple[int, int, int, int], sp.Expr] = {}
    for indices, expression in seed_entries.items():
        key = c12_representation_group_factors_canonical(tuple(indices))
        value = sp.simplify(_mixed_coefficient(_expression(expression)))
        if value == 0:
            continue
        if key in seed and sp.simplify(seed[key] - value) != 0:
            raise ValueError(f"Inconsistent symmetric C12 seed component: {key}")
        seed[key] = value

    if not seed:
        raise ValueError("The matched Wilson seed has no mixed conjugate(y1)*conjugate(y2) C12 channel")

    saved: dict[tuple[int, int, int, int], Mapping[str, object]] = {}
    for raw_key, sectors in betas.items():
        key = c12_representation_group_factors_canonical(tuple(int(x.strip()) for x in raw_key.split(",")))
        if len(key) != 4:
            raise ValueError(f"Invalid saved Wilson component: {raw_key}")
        if key in saved:
            raise ValueError(f"Duplicate independent beta component: {key}")
        saved[key] = sectors

    results: dict[str, dict] = {}
    support = sorted(seed)
    for name in _SECTORS:
        ratios = []
        for component in support:
            raw = saved.get(component, {}).get(name, "0")
            numerator = _mixed_coefficient(_expression(raw))
            ratios.append(sp.simplify(sp.cancel(numerator / seed[component])))
        reference = ratios[0]
        failures = [
            {"component": list(key), "residual": sp.sstr(sp.factor(sp.simplify(value - reference)))}
            for key, value in zip(support[1:], ratios[1:])
            if sp.simplify(value - reference) != 0
        ]
        results[name] = {
            "collinear_on_c12_seed_support": not failures,
            "coefficient": sp.sstr(sp.factor(reference)) if not failures else None,
            "coefficient_latex": sp.latex(sp.factor(reference)) if not failures else None,
            "noncollinear_component_count": len(failures),
            "failures": failures[:12],
        }

    generated_mixed_components = []
    for key, sectors in sorted(saved.items()):
        if key in seed:
            continue
        if _mixed_coefficient(_expression(sectors.get("total", "0"))) != 0:
            generated_mixed_components.append(list(key))

    return {
        "projection_method": "exact mixed-yukawa coefficient; per-component seed-support collinearity",
        "seed_support_component_count": len(support),
        "reference_component": list(support[0]),
        "sectors": results,
        "c12_seed_support_is_invariant_under_projected_beta": results["total"]["collinear_on_c12_seed_support"],
        "generated_mixed_components_outside_c12_seed_support": generated_mixed_components,
        "full_operator_closure_verified": False,
    }


def derive_from_saved_data(data_dir: Path) -> dict:
    """Compute exact factors from existing saved output; never hard-code beta values."""
    data_dir = Path(data_dir)
    seed_file = data_dir / "eft1_after_F_wilson_seed.json"
    rgbeta_file = data_dir / "eft1_rgbeta_rge.json"
    beta_file = data_dir / "eft1_wilson_rge.json"
    for path in (seed_file, rgbeta_file, beta_file):
        if not path.is_file():
            raise FileNotFoundError(f"Required representation-specific RGE input missing: {path}")

    # Import only when actually deriving, so the projection and HTML tests can
    # run independently from the full Matchete/CG adapter.
    from RGE.running.intermediate.tensors.WilsonTensorAdapter import load_and_build_eft1_wilson_tensor

    tensor = load_and_build_eft1_wilson_tensor(
        seed_file, rgbeta_file, chirality="PL", project_operator_symmetry=True,
    )
    payload = json.loads(beta_file.read_text(encoding="utf-8"))
    rgbeta = json.loads(rgbeta_file.read_text(encoding="utf-8"))
    if payload.get("status") != "Success":
        raise ValueError("Saved EFT1 master Wilson beta does not have status Success")
    if payload.get("scan_mode") == "seed_support_only":
        raise ValueError("Complete independent-component beta scan is required for this audit")
    meta = rgbeta["metadata"]
    representation = {
        "dS1": int(meta["dS1"]), "dS2": int(meta["dS2"]),
        "dF": int(meta["dF"]), "alpha": int(meta["alpha"]),
        "shared_scalar": bool(meta.get("SharedScalar", False)),
    }
    if bool(meta.get("SharedScalar", False)):
        raise NotImplementedError("Shared-scalar C12 projector requires a separate channel definition")
    saved_meta = payload.get("metadata", {})
    for key in ("dS1", "dS2"):
        if int(saved_meta[key]) != representation[key]:
            raise ValueError(f"Matching and Wilson RGE disagree on {key}")

    result = project_c12_group_factors(tensor.entries, payload["betas"])
    result["representation"] = representation
    result["sources"] = {
        "matched_wilson_seed": str(seed_file),
        "rgbeta_representation_metadata": str(rgbeta_file),
        "master_wilson_beta": str(beta_file),
    }

    if representation == {"dS1": 2, "dS2": 2, "dF": 1, "alpha": -1, "shared_scalar": False}:
        total = result["sectors"]["total"]
        if total["coefficient"] is not None:
            raw = _expression(total["coefficient"])
            converted = sp.simplify(raw.subs({
                sp.Symbol("lambda12Inv2"): (
                    -sp.sqrt(3) * sp.Symbol("lambda12") / 2
                    + sp.sqrt(3) * sp.Symbol("lambda12Adj") / 8
                ),
                sp.Symbol("lambda12Inv1"): (
                    -sp.Symbol("lambda12") / 2
                    - 3 * sp.Symbol("lambda12Adj") / 8
                ),
            }))
            expected = (
                -3 * sp.Symbol("g2") ** 2 + 2 * sp.Symbol("lambda12")
                - sp.Symbol("lambda12Adj") / 2
                + sp.Symbol("ye") * sp.conjugate(sp.Symbol("ye"))
            )
            result["t3b_paper_basis"] = {
                "coefficient": sp.sstr(sp.factor(converted)),
                "coefficient_latex": sp.latex(sp.factor(converted)),
                "matches_previous_two_operator_diagonal_coefficient": (
                    sp.simplify(converted - expected) == 0
                ),
                "basis_mapping": {
                    "lambda12Inv1": "-lambda12/2 - 3*lambda12Adj/8",
                    "lambda12Inv2": "-sqrt(3)*lambda12/2 + sqrt(3)*lambda12Adj/8",
                },
            }
    return result

# C12ReverseMixingGroupFactors reference
SEED = "eft1_after_F_wilson_seed.json"
QUARTIC = "eft1_after_F_scalar_quartic_seed.json"
RGBETA = "eft1_rgbeta_rge.json"
OUTPUT = "c12_reverse_c5_group_factor.json"
SCHEMA = "t3_c12_reverse_mixing_projection_v1"


def _parse(value: object) -> sp.Expr:
    return sp.sympify(str(value), locals={"I": sp.I, "sqrt": sp.sqrt, "conjugate": sp.conjugate})


def c12_reverse_mixing_group_factors_canonical(key: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    i, j, a, b = map(int, key)
    return (min(i, j), max(i, j), min(a, b), max(a, b))


def _normalised_c12_seed(entries: dict) -> dict[tuple[int, int, int, int], sp.Expr]:
    """Coefficient tensor of conjugate(y1)conjugate(y2)/MF, with CG factors."""
    y1, y2, mf = sp.symbols("y1 y2 MF")
    u, v = sp.conjugate(y1), sp.conjugate(y2)
    out = {}
    for raw_key, value in entries.items():
        key = c12_reverse_mixing_group_factors_canonical(raw_key)
        coeff = sp.simplify(mf * sp.expand(_parse(value)).coeff(u).coeff(v))
        if coeff == 0:
            continue
        if key in out and sp.simplify(coeff - out[key]) != 0:
            raise ValueError(f"C12 tensor symmetry discrepancy at {key}")
        out[key] = coeff
    if not out:
        raise ValueError("No mixed conjugate(y1)*conjugate(y2) C12 operator in matching seed")
    if any(val.free_symbols & {y1, y2, mf} for val in out.values()):
        raise ValueError("The C12 tensor still depends on the matching Yukawa/mass seed")
    return out


def project_reverse_mixing(
    c12_seed: dict[tuple[int, int, int, int], sp.Expr],
    beta_linear_in_lamstar_over_kappa: dict[tuple[int, int, int, int], sp.Expr],
    *,
    all_llss_components: list[tuple[int, int, int, int]],
) -> dict:
    """Exact full-channel proportionality check, not just pivot division."""
    seed = {c12_reverse_mixing_group_factors_canonical(k): sp.simplify(v) for k, v in c12_seed.items() if v != 0}
    if not seed:
        raise ValueError("No C12 template")
    generated = {c12_reverse_mixing_group_factors_canonical(k): sp.simplify(v) for k, v in beta_linear_in_lamstar_over_kappa.items()
                 if sp.simplify(v) != 0}
    keys = {c12_reverse_mixing_group_factors_canonical(k) for k in all_llss_components} | set(seed) | set(generated)
    pivot = min(seed)
    ratio = sp.factor(sp.simplify(generated.get(pivot, sp.S.Zero) / seed[pivot]))
    residuals = []
    for key in sorted(keys):
        difference = sp.simplify(generated.get(key, sp.S.Zero) - ratio * seed.get(key, sp.S.Zero))
        if difference != 0:
            residuals.append({"component": list(key), "residual": sp.sstr(sp.factor(difference))})
    verified = not residuals and bool(generated)
    return {
        "status": "Verified" if verified else "NotProportionalOrAbsent",
        "factor": sp.sstr(ratio) if verified else None,
        "candidate_factor": sp.sstr(ratio),
        "coupling": "conjugate(lambdaT3)",
        "reference_component": list(pivot),
        "template_component_count": len(seed),
        "generated_component_count": len(generated),
        "scanned_llss_component_count": len(keys),
        "residual_count": len(residuals),
        "residuals": residuals[:12],
        "scope": "one-generation, lambdaT3-star channel only; not full 3-generation closure",
    }


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def derive_reverse_mixing(data_dir: Path) -> dict:
    """Re-evaluate a *pure C5 seed* using the source master tensor beta."""
    d = Path(data_dir)
    input_paths = {name: d / name for name in (SEED, QUARTIC, RGBETA)}
    for path in input_paths.values():
        if not path.is_file():
            raise FileNotFoundError(path)

    from RGE.running.intermediate.WilsonRGEConstruction import build_scalar_only_rge_context
    from RGE.running.intermediate.tensors.SMTensorBasis import SparseWilsonLookup, build_weinberg_wilson_tensor
    from RGE.running.intermediate.tensors.WilsonTensorRGE import calculate_complete_wilson_tensor_rge

    context = build_scalar_only_rge_context(input_paths[SEED], input_paths[QUARTIC], input_paths[RGBETA])
    rep_meta = json.loads(input_paths[RGBETA].read_text(encoding="utf-8"))["metadata"]
    if rep_meta.get("SharedScalar", False):
        raise NotImplementedError("Shared-scalar reverse C5 to C12 operator requires a separate template")
    rep = {"dS1": int(rep_meta["dS1"]), "dS2": int(rep_meta["dS2"]),
           "dF": int(rep_meta["dF"]), "alpha": int(rep_meta["alpha"]),
           "shared_scalar": False}
    c12 = _normalised_c12_seed(context.coefficient.entries)

    kappa = sp.Symbol("kappa")
    lamstar = sp.conjugate(sp.Symbol("lambdaT3"))
    c5_entries = build_weinberg_wilson_tensor(context.model, context.fermion_basis, kappa)
    c5_context = replace(context, coefficient=SparseWilsonLookup(c5_entries))

    f = context.fermion_basis
    leptons = [f.global_index("L", 1), f.global_index("L", 2)]
    higgs = set(context.model.block("H").indices)
    bsm_scalars = [i for i in range(1, context.model.total_real_scalar_dimension + 1)
                   if i not in higgs]
    llss_keys = [(i, j, a, b)
                 for i, j in combinations_with_replacement(leptons, 2)
                 for a, b in combinations_with_replacement(bsm_scalars, 2)]
    generated = {}
    for key in llss_keys:
        tensor_beta = calculate_complete_wilson_tensor_rge(
            model=c5_context.model, inputs=c5_context.inputs,
            output_component=key, coefficient=c5_context.coefficient,
            simplify_each=False,
        )
        total = sp.expand(_parse(tensor_beta["total"]))
        lam_coefficient = sp.simplify(total.coeff(lamstar))
        if lam_coefficient == 0:
            continue
        reduced = sp.simplify(lam_coefficient / kappa)
        if reduced.has(kappa, sp.conjugate(kappa), lamstar):
            raise ValueError(f"Reverse C5 beta has unexpected kappa/lambda dependence at {key}")
        generated[key] = reduced

    result = project_reverse_mixing(c12, generated, all_llss_components=llss_keys)
    # The reference T3-B alpha=-1 coefficient fixes the ordered-tensor
    # normalization used in the numerical coupled benchmark.
    if (rep["dS1"], rep["dS2"], rep["dF"], rep["alpha"]) == (2, 2, 1, -1):
        expected = 8 * sp.sqrt(3) / 3
        candidate = _parse(result["factor"]) if result["factor"] is not None else None
        if candidate is None or sp.simplify(candidate - expected) != 0:
            result["reference_mismatch"] = {
                "expected": sp.sstr(expected), "found": result["candidate_factor"],
            }
            result["status"] = "ReferenceNormalizationMismatch"
            result["factor"] = None
    result.update({
        "schema": SCHEMA,
        "representation": rep,
        "source_files_sha256": {name: _sha256(path) for name, path in input_paths.items()},
        "source_paths": {name: str(path) for name, path in input_paths.items()},
    })
    return result


def validate_cached_projection(data_dir: Path, rep: dict) -> dict | None:
    """Return verified factor only for matching representation and current input files."""
    d = Path(data_dir)
    cache = d / OUTPUT
    if not cache.is_file():
        return None
    result = json.loads(cache.read_text(encoding="utf-8"))
    if result.get("schema") != SCHEMA or result.get("status") != "Verified":
        return None
    expected_rep = {k: rep.get(k) for k in ("dS1", "dS2", "dF", "alpha")}
    if any(int(result.get("representation", {}).get(k, -999)) != int(v) for k, v in expected_rep.items()):
        return None
    recorded = result.get("source_files_sha256", {})
    if any(not (d / name).is_file() or recorded.get(name) != _sha256(d / name)
           for name in (SEED, QUARTIC, RGBETA)):
        return None
    if result.get("coupling") != "conjugate(lambdaT3)" or int(result.get("residual_count", -1)) != 0:
        return None
    return result


def _run_one(data_dir: Path, output: Path | None) -> dict:
    result = derive_reverse_mixing(data_dir)
    dest = output if output is not None else data_dir / OUTPUT
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return {"model": str(data_dir), "status": result["status"], "factor": result["factor"],
            "residual_count": result["residual_count"], "output": str(dest)}


def c12_reverse_mixing_group_factors_main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Derive the representation-dependent C5 -> C12 mixing coefficient.\n\nWorks in the repository's one-generation, separately symmetric real-tensor\nconvention. A pure Weinberg seed C5=kappa is inserted in the actual one-loop\nWilson tensor master beta. The term proportional to conjugate(lambdaT3) is\ncompared with the Matchete-CG mixed C12 operator tensor normalized to\nC12 = conjugate(y1)*conjugate(y2)/MF.\n\nA group factor is marked Verified only if the full generated LLSS tensor in\nthis coupling channel is proportional to that matched tensor, including\ncomponents where the matched C12 seed vanishes. No extrapolation between\nrepresentations and no assumption of full three-flavour operator closure.\n")
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--data-dir", type=Path, help="Single saved T3 model data directory")
    group.add_argument("--source", type=Path, help="Root containing saved models; scan data folders recursively")
    p.add_argument("--output", type=Path, help="Only with --data-dir: explicit JSON output")
    args = p.parse_args(argv)
    if args.output and not args.data_dir:
        p.error("--output requires --data-dir")
    if args.data_dir:
        directories = [args.data_dir]
    else:
        directories = [path.parent for path in sorted(args.source.rglob(SEED))]
        if not directories:
            raise FileNotFoundError(f"No {SEED} found under {args.source}")
    summaries = []
    failed = False
    for directory in directories:
        try:
            item = _run_one(directory, args.output)
            if item["status"] != "Verified":
                failed = True
        except Exception as exc:
            item = {"model": str(directory), "status": "Error", "error": str(exc)}
            failed = True
        summaries.append(item)
        print(json.dumps(item))
    print(json.dumps({"count": len(summaries), "verified": sum(s["status"] == "Verified" for s in summaries),
                      "failed_or_unverified": sum(s["status"] != "Verified" for s in summaries)}, indent=2))
    return 1 if failed else 0


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('C12ReverseMixingGroupFactors',)
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.conventions.group_theory.c12_group_factors <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'C12ReverseMixingGroupFactors':
        raise SystemExit(c12_reverse_mixing_group_factors_main())
    return 0




# ValidateDirectWeinbergGroupFactors independent reference
validatedirectweinberggroupfactors__doc = 'Extract and validate the direct EFT1 C12 -> Weinberg SU(2) group factor.\n\nThis file combines the former extraction diagnostic and analytic validator.\n\nAuthoritative fixed-order counting:\n    tree LLSS boundary               O(hbar^0)\n    direct LLSS -> O5 running        O(hbar^1)\n    LLSS self-running                O(hbar^1)\n    self-running + scalar matching   O(hbar^2), excluded here\n\nFor every successful T3 run under ``--root`` we read\n\n    data/eft1_wilson_flavor_at_S_threshold.json\n\nand extract the stored flavor-blind prefactor in\n\n    16*pi^2 beta_kappa = prefactor * C12[p,q].\n\nAfter dividing out lambdaT3, the extracted SU(2) recoupling factor is compared\nwith the analytic Wigner-6j expression defined directly in this validator.\n\nImportant\n---------\nThe direct C12 -> C5 Wigner-6j phase/normalization remains a known physics\nissue in this project. This validator preserves the existing comparison; it\ndoes not claim to resolve that issue or change the formula.\n'


import argparse
from dataclasses import dataclass
import json
from pathlib import Path
import re
from typing import Any

import sympy as sp
from sympy.physics.wigner import wigner_6j


MODEL_DIMS = {
    "A": (1, 3, 2),
    "B": (2, 2, 1),
    "C": (2, 2, 3),
    "D": (3, 1, 2),
    "E": (3, 3, 2),
}


def _validate_t3_dimensions(d1: int, d2: int, d_f: int) -> None:
    if any(d not in (1, 2, 3) for d in (d1, d2, d_f)):
        raise ValueError("Current T3 implementation supports d in {1,2,3}.")
    if abs(d1 - d_f) != 1 or abs(d2 - d_f) != 1:
        raise ValueError("T3 Yukawa invariance requires dSi=dF+/-1.")


def _j(dimension: int) -> sp.Rational:
    return sp.Rational(dimension - 1, 2)


def project_cg_phase(d_f: int) -> int:
    """Project CG convention phase for the currently supported dF<=3 basis."""
    d_f = int(d_f)
    if d_f in (1, 2):
        return 1
    if d_f == 3:
        return -1
    raise ValueError(
        "Unsupported dF for current project CG phase convention."
    )


@dataclass(frozen=True)
class DirectWeinbergGroupFactor:
    dS1: int
    dS2: int
    dF: int
    jS1: str
    jS2: str
    jF: str
    wigner6j: str
    normalization: str
    cg_phase: int
    reduced_factor: str


def direct_weinberg_group_factor(
    dS1: int,
    dS2: int,
    dF: int,
) -> DirectWeinbergGroupFactor:
    """Return the preserved analytic C12 -> C5 Wigner-6j prediction."""

    d1, d2, d_f = map(int, (dS1, dS2, dF))
    _validate_t3_dimensions(d1, d2, d_f)

    j1, j2, jf = _j(d1), _j(d2), _j(d_f)
    sixj = sp.simplify(
        wigner_6j(
            sp.Rational(1, 2),
            sp.Rational(1, 2),
            1,
            j2,
            j1,
            jf,
        )
    )

    normalization = sp.sqrt(3 * d1 * d2 * d_f)
    phase = project_cg_phase(d_f)
    reduced = sp.factor(
        sp.Rational(4, 3)
        * phase
        * normalization
        * sixj
    )

    return DirectWeinbergGroupFactor(
        dS1=d1,
        dS2=d2,
        dF=d_f,
        jS1=sp.sstr(j1),
        jS2=sp.sstr(j2),
        jF=sp.sstr(jf),
        wigner6j=sp.sstr(sixj),
        normalization=sp.sstr(normalization),
        cg_phase=phase,
        reduced_factor=sp.sstr(reduced),
    )


def model_alpha(path: Path) -> tuple[str, int]:
    name = path.parents[1].name
    match = re.fullmatch(r"T3_([A-E])_alpha_([mp])(\d+)", name)
    if not match:
        raise ValueError(name)

    model, sign, magnitude = match.groups()
    alpha = int(magnitude)
    return model, (-alpha if sign == "m" else alpha)


def parse_expression(raw: Any) -> sp.Expr:
    return sp.sympify(
        str(raw).replace("^", "**"),
        locals={
            "lambdaT3": sp.Symbol("lambdaT3"),
            "sqrt": sp.sqrt,
            "log": sp.log,
            "conjugate": sp.conjugate,
        },
    )


def parse_reduced_factor(raw: Any) -> sp.Expr:
    return sp.sympify(
        str(raw),
        locals={"sqrt": sp.sqrt},
    )


def extract_rows(root: Path) -> tuple[list[dict[str, Any]], bool, dict[str, list[str]]]:
    paths = sorted(
        root.glob(
            "T3_*_alpha_*/data/eft1_wilson_flavor_at_S_threshold.json"
        )
    )
    if not paths:
        raise FileNotFoundError(
            "No eft1_wilson_flavor_at_S_threshold.json files found under "
            f"{root}"
        )

    lambda_t3 = sp.Symbol("lambdaT3")
    rows: list[dict[str, Any]] = []

    for path in paths:
        payload = json.loads(path.read_text(encoding="utf-8-sig"))
        if payload.get("status") != "Success":
            continue

        model, alpha = model_alpha(path)
        d_s1, d_s2, d_f = MODEL_DIMS[model]

        direct = payload.get("direct_weinberg_beta") or {}
        raw_prefactor = direct.get("flavor_blind_prefactor")
        if raw_prefactor is None:
            continue

        prefactor = sp.factor(parse_expression(raw_prefactor))
        reduced = (
            sp.factor(prefactor / lambda_t3)
            if prefactor.has(lambda_t3)
            else None
        )

        rows.append(
            {
                "model": model,
                "alpha": alpha,
                "dS1": d_s1,
                "dS2": d_s2,
                "dF": d_f,
                "prefactor": sp.sstr(prefactor),
                "prefactor_over_lambdaT3": (
                    sp.sstr(reduced) if reduced is not None else None
                ),
                "source": str(path),
                "one_generation_beta_kappa_16pi2": direct.get(
                    "beta_kappa_16pi2_one_generation"
                ),
                "canonical_c12_one_generation": direct.get(
                    "canonical_c12_one_generation"
                ),
            }
        )

    grouped: dict[str, set[str | None]] = {}
    for row in rows:
        grouped.setdefault(str(row["model"]), set()).add(
            row["prefactor_over_lambdaT3"]
        )

    alpha_independent = all(len(values) == 1 for values in grouped.values())
    distinct = {
        model: sorted(
            str(value) if value is not None else "<no lambdaT3>"
            for value in values
        )
        for model, values in sorted(grouped.items())
    }

    return rows, alpha_independent, distinct


def load_rows_from_diagnostic(
    path: Path,
) -> tuple[list[dict[str, Any]], bool | None, dict[str, list[str]] | None]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    rows = payload.get("rows") or []
    if not rows:
        raise ValueError(f"No diagnostic rows in {path}")

    return (
        rows,
        payload.get("alpha_independent"),
        payload.get("distinct_reduced_factors"),
    )


def validate_rows(rows: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], bool]:
    out_rows: list[dict[str, Any]] = []
    overall = True

    for row in rows:
        pred = direct_weinberg_group_factor(
            int(row["dS1"]),
            int(row["dS2"]),
            int(row["dF"]),
        )

        reduced_text = row.get("prefactor_over_lambdaT3")
        if reduced_text is None:
            predicted = None
            extracted = None
            residual = None
            ok = False
        else:
            predicted = sp.factor(parse_reduced_factor(pred.reduced_factor))
            extracted = sp.factor(parse_reduced_factor(reduced_text))
            residual = sp.simplify(predicted - extracted)
            ok = residual == 0

        overall &= ok

        out_rows.append(
            {
                "model": row["model"],
                "alpha": row["alpha"],
                "dS1": row["dS1"],
                "dS2": row["dS2"],
                "dF": row["dF"],
                "source": row.get("source"),
                "prefactor": row.get("prefactor"),
                "prefactor_over_lambdaT3": reduced_text,
                "one_generation_beta_kappa_16pi2": row.get(
                    "one_generation_beta_kappa_16pi2"
                ),
                "canonical_c12_one_generation": row.get(
                    "canonical_c12_one_generation"
                ),
                "wigner6j": pred.wigner6j,
                "normalization": pred.normalization,
                "cg_phase": pred.cg_phase,
                "predicted": (
                    sp.sstr(predicted) if predicted is not None else None
                ),
                "extracted": (
                    sp.sstr(extracted) if extracted is not None else None
                ),
                "residual": (
                    sp.sstr(residual) if residual is not None else None
                ),
                "match": ok,
            }
        )

    return out_rows, overall


def validatedirectweinberggroupfactors__main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--root",
        type=Path,
        default=Path("output/full/hypercharge"),
        help=(
            "Root containing T3_*_alpha_*/data/"
            "eft1_wilson_flavor_at_S_threshold.json."
        ),
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=None,
        help=(
            "Optional legacy diagnostic JSON. If supplied, validate its rows "
            "instead of extracting directly from --root."
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(
            "output/group_factors/direct_weinberg_group_factor_validation.json"
        ),
    )
    parser.add_argument(
        "--diagnostic-output",
        type=Path,
        default=None,
        help=(
            "Optional path for writing the former extraction-only diagnostic "
            "payload as a compatibility/debug artifact."
        ),
    )
    args = parser.parse_args()

    if args.input is not None:
        rows, alpha_independent, distinct = load_rows_from_diagnostic(args.input)
        source_mode = "legacy_diagnostic_json"
    else:
        try:
            rows, alpha_independent, distinct = extract_rows(args.root)
        except FileNotFoundError as exc:
            raise SystemExit(str(exc)) from exc
        source_mode = "direct_extraction"

    if not rows:
        raise SystemExit("No successful direct-Weinberg rows were extracted.")

    print("Direct EFT1 C12 -> Weinberg group-factor validation")
    print()
    print("Extracted prefactors:")
    print(
        "model alpha dS1 dS2 dF  "
        "prefactor                     prefactor/lambdaT3"
    )
    print("-" * 92)

    for row in rows:
        print(
            f"T3-{row['model']} {int(row['alpha']):>5} "
            f"{int(row['dS1']):>3} {int(row['dS2']):>3} "
            f"{int(row['dF']):>2}  "
            f"{str(row.get('prefactor')):<28} "
            f"{str(row.get('prefactor_over_lambdaT3'))}"
        )

    print()
    print("Distinct reduced factors by model:")
    if distinct is not None:
        for model in sorted(distinct):
            print(f"  T3-{model}: {distinct[model]}")
    print(f"alpha-independent: {alpha_independent}")

    if args.diagnostic_output is not None:
        diagnostic = {
            "status": "Success",
            "alpha_independent": alpha_independent,
            "distinct_reduced_factors": distinct,
            "rows": rows,
        }
        args.diagnostic_output.parent.mkdir(parents=True, exist_ok=True)
        args.diagnostic_output.write_text(
            json.dumps(diagnostic, indent=2),
            encoding="utf-8",
        )
        print(f"Diagnostic JSON: {args.diagnostic_output}")

    out_rows, overall = validate_rows(rows)

    print()
    print("Analytic Wigner-6j comparison:")
    print("model alpha  predicted             extracted             status")
    print("-" * 74)

    for row in out_rows:
        print(
            f"T3-{row['model']} {int(row['alpha']):>5}  "
            f"{str(row['predicted']):<21} "
            f"{str(row['extracted']):<21} "
            f"{'PASS' if row['match'] else 'FAIL'}"
        )

    result = {
        "status": "Success" if overall else "Failed",
        "source_mode": source_mode,
        "root": str(args.root) if args.input is None else None,
        "input": str(args.input) if args.input is not None else None,
        "alpha_independent": alpha_independent,
        "distinct_reduced_factors": distinct,
        "formula": (
            "(4/3)*etaF*sqrt(3*dS1*dS2*dF)"
            "*Wigner6j(1/2,1/2,1;jS2,jS1,jF)"
        ),
        "phase_convention": {
            "dF=1": 1,
            "dF=2": 1,
            "dF=3": -1,
        },
        "known_issue": (
            "Direct C12->C5 Wigner-6j phase/normalization remains an "
            "unresolved project physics issue; this file only preserves the "
            "existing extraction and comparison."
        ),
        "rows": out_rows,
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2), encoding="utf-8")

    print()
    print(f"Validation JSON: {args.output}")
    print(f"OVERALL:         {result['status']}")
    return 0 if overall else 1



def _v59_entry_ValidateDirectWeinbergGroupFactors():
    raise SystemExit(validatedirectweinberggroupfactors__main())


if __name__ == "__main__":
    raise SystemExit(main())

