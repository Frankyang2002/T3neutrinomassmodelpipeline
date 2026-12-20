"""Yukawa component Ward, normalization, action, and spinor checks.

Each mode retains its original evidence scope and arguments.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from sympy.parsing.mathematica import parse_mathematica
from typing import TypeAlias
import argparse
import json
import os
import subprocess
import sympy as sp
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


# Workstream A: exact component Ward test of the 38 T3 Yukawa matrices.

EXTRAS = {"A_m2", "A_p0", "D_m2", "D_p0", "E_m2", "E_p0"}
MODELS = {
    "A": ((1, 3, 2), (-4, -2, 0)),
    "B": ((2, 2, 1), (-3, -1, 1)),
    "C": ((2, 2, 3), (-3, -1, 1)),
    "D": ((3, 1, 2), (-2, 0, 2)),
    "E": ((3, 3, 2), (-4, -2, 0, 2)),
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def model_labels() -> dict[str, tuple[int, int, int, int]]:
    result = {}
    for family, (dims, alphas) in MODELS.items():
        for alpha in alphas:
            tag = f"m{-alpha}" if alpha < 0 else f"p{alpha}"
            result[f"{family}_{tag}"] = (*dims, alpha)
    require(len(result) == 16, "16 model definitions expected")
    return result


def exact_number(raw: str) -> sp.Expr:
    """Parse exact numeric Mathematica InputForm; reject symbolic leftovers."""
    require(isinstance(raw, str) and len(raw) <= 200, "Invalid numeric component")
    allowed = set("0123456789-+*/^().[] I,Sqrt")
    require(set(raw) <= allowed, f"Unsupported component expression: {raw}")
    val = sp.simplify(parse_mathematica(raw))
    require(not val.free_symbols and val.is_number is True and val.is_finite is True,
            f"Component is not finite/exact numeric: {raw}")
    return val


def tensor_from_record(record: dict, dims: tuple[int, int, int], name: str) -> sp.MutableDenseNDimArray:
    active_dims = [d for d in dims if d != 1]
    require(record.get("dimensions") == active_dims,
            f"{name}: CG shape differs from physical dimensions")
    require(record.get("tensor_accessor") == "Matchete`GetCGTensor"
            and record.get("registered_in_assembled_interaction") is True,
            f"{name}: tensor is not proven native and registered")
    vals = [exact_number(x) for x in record.get("components_inputform", [])]
    require(len(vals) == sp.prod(dims) and any(x != 0 for x in vals),
            f"{name}: empty/wrong-length tensor")
    return sp.MutableDenseNDimArray(vals, dims)


T2 = (
    sp.Matrix([[0, 1], [1, 0]]) / 2,
    sp.Matrix([[0, -sp.I], [sp.I, 0]]) / 2,
    sp.diag(1, -1) / 2,
)
# Exact Matchete-coordinate spin-one reference candidate from Stage27.
# Basis is determined by the native symmetric doublet-triplet CG, not by
# independent numerical RGBeta components. Never label it a native extraction.
T3 = (
    sp.Matrix([[0, 0, 0], [0, 0, sp.I], [0, -sp.I, 0]]),
    sp.Matrix([[0, sp.I, 0], [-sp.I, 0, 0], [0, 0, 0]]),
    sp.Matrix([[0, 0, -sp.I], [0, 0, 0], [sp.I, 0, 0]]),
)


def native_generators(dim: int) -> tuple[sp.Matrix, sp.Matrix, sp.Matrix]:
    require(dim in (1, 2, 3), "Unsupported SU2 dimension")
    return (sp.zeros(1),) * 3 if dim == 1 else T2 if dim == 2 else T3


def ward_residuals(c: sp.MutableDenseNDimArray, dims: tuple[int, int, int],
                   conjugated: tuple[bool, bool, bool]) -> tuple[list[sp.Expr], int]:
    """TENSOR-index Ward equation: sum_r C[...,r,...] T[r,index] = 0.

    A conjugated field transforms with -T*, not T. The transpose location
    is essential: confusing T[r,i] with T[i,r] breaks non-real generators.
    """
    gs = [tuple(-g.conjugate() if conj else g for g in native_generators(dim))
          for dim, conj in zip(dims, conjugated)]
    out = []
    for a in range(3):
        for i in range(dims[0]):
            for j in range(dims[1]):
                for k in range(dims[2]):
                    val = sum(c[r, j, k] * gs[0][a][r, i] for r in range(dims[0]))
                    val += sum(c[i, r, k] * gs[1][a][r, j] for r in range(dims[1]))
                    val += sum(c[i, j, r] * gs[2][a][r, k] for r in range(dims[2]))
                    val = sp.simplify(val)
                    if val != 0:
                        out.append(val)
    return out, 3 * int(sp.prod(dims))


def u1_charges(alpha: int, which: int, extra: bool) -> tuple[Fraction, Fraction, Fraction]:
    y1, yf, y2 = Fraction(alpha, 2), Fraction(alpha + 1, 2), Fraction(alpha + 2, 2)
    if which == 1:
        return (Fraction(1, 2), -yf, -y1 if extra else y1)
    return (Fraction(1, 2), yf, y2 if extra else -y2)


def norm_squared(c: sp.MutableDenseNDimArray) -> sp.Expr:
    return sp.simplify(sum(sp.conjugate(v) * v for v in c._array))


def check_yukawa(model: str, dims: tuple[int, int, int], alpha: int,
                 which: int, extra: bool, record: dict) -> dict:
    # Always field axes = (Bar[L], F^c/F, S1/S2). Matchete's CG record
    # omits only dimension-1 axes; tensor_from_record restores them.
    cdims = (2, dims[2], dims[which - 1])
    conjugated = (True, which == 1, (which == 1) == extra)
    # Baseline: Y1 scalar S1 (not conjugate), Y2 scalar Bar[S2].
    # Extra:    Y1 scalar Bar[S1], Y2 scalar S2.
    require(conjugated[2] == (extra if which == 1 else not extra),
            "Scalar orientation mismatch")
    name = f"{model}/y{which}{'Conj' if extra else ''}"
    c = tensor_from_record(record, cdims, name)
    residuals, equations = ward_residuals(c, cdims, conjugated)
    charges = u1_charges(alpha, which, extra)
    total_charge = sum(charges, Fraction(0))
    require(not residuals, f"{name}: nonzero SU2 Ward residual: {residuals[:4]}")
    require(total_charge == 0, f"{name}: nonzero hypercharge sum: {total_charge}")
    return {
        "model": model,
        "coupling": f"y{which}{'Conj' if extra else ''}",
        "field_order": ["Bar[L]", "F^c" if which == 1 else "F",
                        ("Bar[S]" if conjugated[2] else "S")],
        "tensor_dimensions_with_singlets": list(cdims),
        "native_cg_norm_squared_exact": str(norm_squared(c)),
        "conjugated_axes": list(conjugated),
        "u1_hypercharges": [str(q) for q in charges],
        "u1_ward_residual": str(total_charge),
        "su2_ward_equations_checked": equations,
        "su2_ward_nonzero_residuals": len(residuals),
        "su3_color_singlet_ward": "Trivial (all three project fields are SU3 singlets)",
        "passed": True,
    }


def source_hash(root: Path, relative: str) -> str:
    p = root / relative
    require(p.is_file(), f"Missing source: {p}")
    return sha256(p.read_bytes()).hexdigest()


def check_stage27(root: Path) -> None:
    """Guard the fixed triplet reference basis against a source change."""
    p = root / "output/general_t3_stage22/stage27_triplet_generator_witness.json"
    source = json.loads(p.read_text(encoding="utf-8"))
    require(source.get("status") ==
            "ExactSingleMatcheteCGSixTripletsGlobalRGBetaBasisUncertified",
            "Stage27 triplet witness unavailable/changed")
    mats = source.get("matchete_triplet_candidate_generators", [])
    require(len(mats) == 3, "No Stage27 triplet-generator candidate")
    for a in range(3):
        g = sp.Matrix([[exact_number(x) for x in row] for row in mats[a]])
        require(g == T3[a], "Triplet reference basis changed since Stage27")
    require(source.get("native_rgbeta_s2_generator_components_exported") is False and
            source.get("global_matchete_rgbeta_cartesian_basis_certified") is False,
            "This audit must not silently upgrade Stage27's status")


def build_report(root: Path) -> dict:
    check_stage27(root)
    baseline_dir = root / "Reports/output/workstream_a/native_cg_bridge/native"
    extras_dir = root / "Reports/output/workstream_a/yukawa_component_ward/native_extras"
    rows, extra_equal = [], []
    for name, (s1, s2, f, alpha) in model_labels().items():
        p = baseline_dir / f"{name}.json"
        require(p.is_file(), f"Missing registered Matchete CG: {p}")
        native = json.loads(p.read_text(encoding="utf-8"))
        require(native.get("status") == "LiveRegisteredBaselineCGsCaptured" and
                native.get("model") == name and native.get("full_matchete_check_passed") is True,
                f"{name}: previous live Matchete baseline record rejected")
        original = native.get("native_tensors", {})
        for which in (1, 2):
            key = f"Yukawa{which}"
            rows.append(check_yukawa(name, (s1, s2, f), alpha, which, False, original[key]))
        if name in EXTRAS:
            p_extra = extras_dir / f"{name}.json"
            require(p_extra.is_file(), f"Missing NEW live extra-CG export: {p_extra}")
            live = json.loads(p_extra.read_text(encoding="utf-8"))
            which = 1 if alpha == 0 else 2
            base = original[f"Yukawa{which}"]
            require(live.get("model") == name and live.get("status") ==
                    "LiveExtraCGEqualityVerified" and
                    live.get("extra_yukawa") == f"y{which}Conj" and
                    live.get("full_matchete_check_passed") is True and
                    live.get("extra_equals_baseline_components_exactly") is True,
                    f"{name}: extra CG is not a verified native export")
            new = live["extra_tensor"]
            ref = live["baseline_tensor"]
            active = tuple(x for x in (2, f, s1 if which == 1 else s2) if x != 1)
            for rec in (new, ref, base):
                require(rec.get("dimensions") == list(active), f"{name}: CG dims changed")
            for x, y in zip((new, ref), (base, base)):
                require(len(x["components_inputform"]) == len(y["components_inputform"]) and
                        all(sp.simplify(exact_number(a) - exact_number(b)) == 0
                            for a, b in zip(x["components_inputform"], y["components_inputform"])),
                        f"{name}: live extra/baseline native CG mismatch")
            rows.append(check_yukawa(name, (s1, s2, f), alpha, which, True, new))
            extra_equal.append(name)
    require(len(rows) == 38 and len(extra_equal) == 6, "Missing Yukawa checks")
    return {
        "format": "t3-workstream-a-exact-yukawa-component-ward-v1",
        "status": "ExactSU2U1ComponentWardPassedPhysicalCrossPackageDictionaryPending",
        "models_checked": 16,
        "baseline_yukawas_checked": 32,
        "new_native_extra_yukawas_checked": 6,
        "extra_native_cgs_equal_to_baseline_exact": extra_equal,
        "su2_ward_component_equations_checked": sum(x["su2_ward_equations_checked"] for x in rows),
        "u1_hypercharge_checks": len(rows),
        "su3_c": "Trivial on the model-source color-singlet fields; no colored external indices",
        "triplet_representation_basis": "Stage27 exact CG-derived Matchete reference candidate",
        "independent_native_triplet_generator_coordinates_verified": False,
        "rgbeta_native_ward_check_passed": False,
        "physical_matchete_rgbeta_yukawa_normalization_certified": False,
        "physical_action_equivalence_verified": False,
        "production_rgbeta_modified": False,
        "next_step": "Reconstruct both packages' physical Yukawa actions using the Weyl/Dirac and complex-real scalar conventions; compare exact signed coefficients.",
        "source_sha256": {
            p: source_hash(root, p) for p in (
                "Lagrangian/model/SU2Invariants.wl",
                "Lagrangian/interactions/T3Topology.wl",
                "RGE/running/rgbeta/T3RGBetaModel.wl",
                "output/general_t3_stage22/stage27_triplet_generator_witness.json",
            )
        },
        "yukawas": rows,
    }


def live_export(root: Path, timeout: int) -> None:
    out_dir = root / "Reports/output/workstream_a/yukawa_component_ward/native_extras"
    out_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update({
        "T3_EXPERIMENTAL_GENERAL_FERMIONS": "1",
        "T3_EXPERIMENTAL_FLAVOR_MASSES": "1",
        "T3_EXPERIMENTAL_GENERAL_QUARTICS": "1",
        "T3_EXPERIMENTAL_GENERAL_QUADRATICS": "0",
    })
    wl = root / "validation/lagrangian/NativeUVValidation.wl"
    require(wl.is_file(), f"Missing export script: {wl}")
    for name in sorted(EXTRAS):
        cls, tag = name.split("_")
        dest = out_dir / f"{name}.json"
        proc = subprocess.run(
            ["wolframscript", "-file", str(wl), "extra-cg", str(dest), cls, tag],
            env=env, cwd=root, text=True, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, timeout=timeout, check=False,
        )
        (out_dir / f"{name}.log").write_text(proc.stdout, encoding="utf-8")
        require(proc.returncode == 0, f"{name} live Matchete CG export failed (exit={proc.returncode}); read {name}.log")
        print(f"Live extra CG: {name} PASS", flush=True)


def ward_self_test() -> None:
    e = {"tensor_accessor": "Matchete`GetCGTensor",
         "registered_in_assembled_interaction": True, "dimensions": [2, 2],
         "components_inputform": ["0", "1", "-1", "0"]}
    ident = {**e, "components_inputform": ["1", "0", "0", "1"]}
    r1 = check_yukawa("A_p0", (1, 3, 2), 0, 1, True, e)
    r2 = check_yukawa("D_m2", (3, 1, 2), -2, 2, True, ident)
    require(r1["passed"] and r2["passed"], "Independent singlet fixture failed")
    tampered = {**e, "components_inputform": ["1", "1", "-1", "0"]}
    try:
        check_yukawa("A_p0", (1, 3, 2), 0, 1, True, tampered)
    except ValueError as exc:
        require("SU2 Ward residual" in str(exc), "Wrong failure for corrupted CG")
    else:
        raise ValueError("Negative control incorrectly accepted corrupted CG")
    print("PASS: two exact singlet component Ward fixtures and one nonzero-residual negative control")


def ward_main() -> int:
    parser = argparse.ArgumentParser(description='Workstream A: exact component Ward test of the 38 T3 Yukawa matrices.')
    parser.add_argument("--repo-root", type=Path, default=ROOT)
    parser.add_argument("--all", action="store_true", help="Export six native Matchete CGs, then audit 38 Yukawas")
    parser.add_argument("--no-wolfram", action="store_true", help="Use previously exported native extra CG files")
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--timeout", type=int, default=600, help="Seconds per Wolfram export")
    args = parser.parse_args()
    try:
        if args.self_test:
            ward_self_test()
            return 0
        require(args.all, "Use --all or --self-test")
        root = args.repo_root.resolve()
        if not args.no_wolfram:
            live_export(root, args.timeout)
        report = build_report(root)
        dest = root / "Reports/output/workstream_a/yukawa_component_ward/yukawa_component_ward.json"
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"{report['status']}: {len(report['yukawas'])}/38 Yukawas; "
              f"{report['su2_ward_component_equations_checked']} exact SU(2) equations")
        print("Cross-package physical coupling normalization: NOT CERTIFIED")
        print(f"Report: {dest}")
        return 0
    except (ValueError, OSError, json.JSONDecodeError, subprocess.TimeoutExpired) as exc:
        print("Yukawa component Ward audit BLOCKED: " + str(exc), file=sys.stderr)
        return 2

def ward_entry():
    sys.exit(ward_main())


# Read-only Workstream A: exact 38-Yukawa CG norm and RGBeta prefactor gate.

REPORT_REL = Path('Reports/output/workstream_a/yukawa_normalization_bridge')
NORMALIZATION_WARD_REL = Path('Reports/output/workstream_a/yukawa_component_ward/yukawa_component_ward.json')
NATIVE_REL = Path('Reports/output/workstream_a/native_cg_bridge/native')
EXTRAS_REL = Path('Reports/output/workstream_a/yukawa_component_ward/native_extras')
TRIPLET_REL = Path('output/general_t3_stage22/stage28_live_rgbeta_triplet_structure.json')
PROBE_NAMES = ('A_m2', 'A_p0', 'B_m1', 'C_m1', 'D_m2', 'D_p0', 'E_m2', 'E_p0')
PROBE_SUCCESS = 'NativeRGBetaYukawaInternalPrefactorsVerified'
CG_SCALE_TRIPLET = sp.sqrt(2) / sp.root(3, 4)


def read_json(path: Path) -> dict:
    require(path.is_file(), f'Missing required evidence: {path}')
    with path.open(encoding='utf-8') as stream:
        obj = json.load(stream)
    require(isinstance(obj, dict), f'Invalid object at {path}')
    return obj


def normalization_exact_equal(a: sp.Expr, b: sp.Expr) -> bool:
    return sp.simplify(a - b) == 0


def field_dims(model: str, which: int) -> tuple[int, int, int]:
    s1, s2, df, _ = model_labels()[model]
    return 2, df, (s1 if which == 1 else s2)


def native_record(root: Path, model: str, which: int, extra: bool) -> dict:
    if extra:
        p = root / EXTRAS_REL / f'{model}.json'
        data = read_json(p)
        require(data.get('status') == 'LiveExtraCGEqualityVerified'
                and data.get('model') == model
                and data.get('extra_equals_baseline_components_exactly') is True,
                f'{model}: extra Matchete CG not live-verified')
        return data['extra_tensor']
    p = root / NATIVE_REL / f'{model}.json'
    data = read_json(p)
    require(data.get('status') == 'LiveRegisteredBaselineCGsCaptured'
            and data.get('model') == model
            and data.get('full_matchete_check_passed') is True,
            f'{model}: baseline Matchete CG missing native proof')
    return data['native_tensors'][f'Yukawa{which}']


def cg_info(root: Path, model: str, which: int, extra: bool) -> dict:
    # Recompute independently from native CG vectors rather than trusting the
    # norm reported by the previous Ward stage.
    dims = field_dims(model, which)
    record = native_record(root, model, which, extra)
    name = f'{model}/y{which}' + ('Conj' if extra else '')
    values = tensor_from_record(record, dims, name)
    nsq = norm_squared(values)
    has_triplet = 3 in dims
    reference_norm_sq = sp.Integer(3 if has_triplet else 2)
    expected_norm_sq = 2 * sp.sqrt(3) if has_triplet else sp.Integer(2)
    require(normalization_exact_equal(nsq, expected_norm_sq),
            f'{name}: unexpected Matchete CG norm {nsq}; expected {expected_norm_sq}')
    ratio_abs = sp.simplify(sp.sqrt(nsq / reference_norm_sq))
    target = CG_SCALE_TRIPLET if has_triplet else sp.Integer(1)
    require(normalization_exact_equal(ratio_abs, target), f'{name}: exact CG magnitude mismatch')
    return {
        'model': model,
        'coupling': f'y{which}' + ('Conj' if extra else ''),
        'native_matchete_cg_norm_squared': str(nsq),
        'unit_reference_cg_norm_squared': str(reference_norm_sq),
        'conditional_absolute_cg_ratio': 'sqrt(2)/3**(1/4)' if has_triplet else '1',
        'representation_geometry': 'symmetric_triplet' if has_triplet else 'doublet_singlet',
        'reference_triplet_basis_is_independently_rgbeta_native': False,
        'physical_coupling_conversion_certified': False,
    }


def check_ward(root: Path) -> dict:
    ward = read_json(root / NORMALIZATION_WARD_REL)
    require(ward.get('format') == 't3-workstream-a-exact-yukawa-component-ward-v1'
            and ward.get('status') == 'ExactSU2U1ComponentWardPassedPhysicalCrossPackageDictionaryPending'
            and ward.get('models_checked') == 16
            and ward.get('baseline_yukawas_checked') == 32
            and ward.get('new_native_extra_yukawas_checked') == 6
            and ward.get('su2_ward_component_equations_checked') == 1032
            and ward.get('physical_matchete_rgbeta_yukawa_normalization_certified') is False,
            'Previous component Ward audit is not the expected live 38-Yukawa result')
    require(len(ward.get('yukawas', [])) == 38
            and all(row.get('passed') is True for row in ward['yukawas']),
            'Incomplete Ward audit component rows')
    return ward


def check_stage28(root: Path) -> dict:
    data = read_json(root / TRIPLET_REL)
    require(data.get('models_checked') == 6
            and data.get('all_native_delS2_contractions_passed') is True
            and data.get('all_group_representation_checks_passed') is True
            and data.get('native_numerical_triplet_generators_available') is False
            and data.get('physical_coupling_mapping_certified') is False,
            'Stage28 native abstract symmetric-triplet evidence changed')
    return data


def probe_rgbeta(root: Path, timeout: int) -> None:
    script = root / 'validation/lagrangian/NativeRGBetaValidation.wl'
    require(script.is_file(), f'Missing native RGBeta probe: {script}')
    outdir = root / REPORT_REL / 'native_rgbeta'
    outdir.mkdir(parents=True, exist_ok=True)
    for label in PROBE_NAMES:
        family, tag = label.split('_')
        output = outdir / f'{label}.json'
        # A failed Wolfram process must never be diagnosed from stale JSON.
        if output.exists():
            output.unlink()
        process = subprocess.run(
            ['wolframscript', '-file', str(script), "normalization", str(output), family, tag],
            cwd=root, env=os.environ.copy(), text=True,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            timeout=timeout, check=False,
        )
        (outdir / f'{label}.log').write_text(process.stdout, encoding='utf-8')
        if process.returncode != 0:
            details = ''
            if output.is_file():
                try:
                    failed = read_json(output)
                    details = (f"; step={failed.get('failed_step', 'unknown')}"
                               f"; reason={failed.get('reason', 'unknown')}")
                except (ValueError, OSError, json.JSONDecodeError):
                    details = '; native JSON was not readable'
            require(False,
                    f'{label} RGBeta native prefactor probe failed (exit {process.returncode})'
                    f'{details}; see {outdir / (label + ".log")}')
        print(f'Native RGBeta Yukawa prefactor: {label} PASS', flush=True)


def check_native_probes(root: Path) -> list[dict]:
    rows = []
    for label in PROBE_NAMES:
        data = read_json(root / REPORT_REL / 'native_rgbeta' / f'{label}.json')
        require(data.get('format') == 't3-rgbeta-native-yukawa-prefactor-v1'
                and data.get('status') == PROBE_SUCCESS
                and data.get('model') == label
                and data.get('internal_real_scalar_tensor_prefactor') == 'Sqrt[2]'
                and data.get('physical_action_equivalence_verified') is False
                and data.get('production_modified') is False
                and data.get('rgbeta_native_ward_invoked') is False
                and data.get('registration_scope') == 'IsolatedGaugeFieldsAndYukawas'
                and data.get('masses_and_quartics_registered') is False,
                f'{label}: unexpected RGBeta native probe status/scope')
        baseline = data.get('baseline_yukawas', [])
        require(len(baseline) == 2 and {x.get('coupling') for x in baseline} == {'y1', 'y2'},
                f'{label}: baseline couplings missing')
        extra = data.get('extra_yukawa')
        if label in EXTRAS:
            require(isinstance(extra, dict) and extra.get('coupling') ==
                    ('y1Conj' if label.endswith('_p0') else 'y2Conj'),
                    f'{label}: extra coupling missing')
        else:
            require(extra is None, f'{label}: unexpected extra Yukawa')
        all_records = baseline + ([extra] if extra else [])
        for item in all_records:
            require(item.get('chirality') == 'Right'
                    and item.get('coefficient_of_Matrix_Bar_y') in ('Sqrt[2]', '2^Rational[1, 2]')
                    and item.get('coefficient_of_Matrix_y_in_CouplingBar') in ('Sqrt[2]', '2^Rational[1, 2]')
                    and item.get('native_complex_scalar_yukawa_tensor_prefactor_verified') is True,
                    f'{label}: native RGBeta tensor-normalization probe failed')
        rows.append({'model': label, 'registered_yukawas_checked': len(all_records),
                     'internal_real_scalar_tensor_factor': 'sqrt(2)',
                     'rgbeta_native_ward_invoked': False,
                     'physical_action_equivalence_verified': False})
    return rows


def compile_report(root: Path, native: bool) -> dict:
    check_ward(root)
    check_stage28(root)
    all_rows = []
    for model in model_labels():
        for which in (1, 2):
            all_rows.append(cg_info(root, model, which, False))
        if model in EXTRAS:
            alpha = model_labels()[model][-1]
            all_rows.append(cg_info(root, model, 1 if alpha == 0 else 2, True))
    require(len(all_rows) == 38, 'Wrong total Yukawa count')
    counts = Counter(x['representation_geometry'] for x in all_rows)
    require(counts == {'doublet_singlet': 14, 'symmetric_triplet': 24},
            f'Unexpected representation inventory {counts}')
    probes = check_native_probes(root) if native else []
    return {
        'format': 't3-yukawa-normalization-bridge-stage1-v1',
        'status': ('ExactCGMagnitudesAndNativeRGBetaInternalPrefactorsVerifiedActionDictionaryPending'
                   if native else 'ExactCGMagnitudesVerifiedRGBetaInternalProbePending'),
        'models_checked': 16,
        'native_matchete_yukawas_checked': 38,
        'singlet_geometry_count': counts['doublet_singlet'],
        'triplet_geometry_count': counts['symmetric_triplet'],
        'su2_ward_equations_previously_verified': 1032,
        'exact_absolute_cg_ratio_singlet': '1',
        'conditional_exact_absolute_cg_ratio_triplet': 'sqrt(2)/3**(1/4)',
        'rgbeta_native_internal_prefactor_verified': native,
        'rgbeta_internal_real_scalar_prefactor': 'sqrt(2)' if native else None,
        'rgbeta_native_probe_models': len(probes),
        'native_rgbeta_yukawa_records_checked': sum(p['registered_yukawas_checked'] for p in probes),
        'matchete_rgbeta_physical_action_verified': False,
        'matchete_rgbeta_absolute_coupling_dictionary_certified': False,
        'native_rgbeta_ward_identity_certified': False,
        'native_rgbeta_triplet_component_basis_certified': False,
        'production_modified': False,
        'remaining': [
            'Fix one global gauge-field component map, including SU2 pseudoreal and triplet Bar orientation',
            'Match Matchete NCM/PlusHc bilinears to RGBeta left-handed Weyl bilinears',
            'Reconstruct full complex-to-real scalar action with signs, H.c. and identical-fermion factors',
            'Solve signed complex conjugation-aware physical coupling map and verify every component',
        ],
        'cg_rows': all_rows,
        'rgbeta_native_probe_rows': probes,
    }


def normalization_self_test() -> None:
    require(normalization_exact_equal(sp.sqrt((2 * sp.sqrt(3)) / 3), CG_SCALE_TRIPLET),
            'Triplet analytic normalization failed')
    require(normalization_exact_equal(sp.sqrt(sp.Integer(2) / 2), 1),
            'Singlet analytic normalization failed')
    # Negative controls: a unit off the singlet tensor and incorrectly
    # normalised triplet source tensor must fail.
    require(not normalization_exact_equal(sp.Integer(3), sp.Integer(2)), "Singlet negative control passed unexpectedly")
    require(not normalization_exact_equal(sp.Integer(3), 2 * sp.sqrt(3)), "Triplet negative control passed unexpectedly")
    print('PASS: exact singlet/triplet CG magnitudes and normalization-negative controls')


def normalization_main() -> int:
    parser = argparse.ArgumentParser(description='Read-only Workstream A: exact 38-Yukawa CG norm and RGBeta prefactor gate.')
    parser.add_argument('--repo-root', type=Path, default=ROOT)
    parser.add_argument('--self-test', action='store_true')
    parser.add_argument('--all', action='store_true', help='Run 8 native RGBeta probes and build the full report')
    parser.add_argument('--no-wolfram', action='store_true', help='Use 8 previously saved native RGBeta probe files')
    parser.add_argument('--source-only', action='store_true', help='Exact CG census; do not claim RGBeta internal prefactor verification')
    parser.add_argument('--timeout', type=int, default=600, help='Seconds per native RGBeta probe')
    args = parser.parse_args()
    try:
        if args.self_test:
            normalization_self_test()
            return 0
        require(args.source_only != args.all, 'Choose exactly one of --all or --source-only')
        require(not args.no_wolfram or args.all, '--no-wolfram requires --all')
        root = args.repo_root.resolve()
        if args.all and not args.no_wolfram:
            probe_rgbeta(root, args.timeout)
        report = compile_report(root, native=args.all)
        output = root / REPORT_REL / 'yukawa_normalization_bridge.json'
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
        print(f"{report['status']}: {report['native_matchete_yukawas_checked']} CGs; "
              f"{report['singlet_geometry_count']} singlet, {report['triplet_geometry_count']} triplet")
        print('Absolute physical action/coupling dictionary: NOT CERTIFIED')
        print(f'Report: {output}')
        return 0
    except (ValueError, OSError, json.JSONDecodeError, subprocess.TimeoutExpired, KeyError) as exc:
        print('Yukawa normalization bridge BLOCKED: ' + str(exc), file=sys.stderr)
        return 2

def normalization_entry():
    sys.exit(normalization_main())


# Read-only A(0) Yukawa action bridge, including independent y1Conj.

OUT_REL = Path("Reports/output/workstream_a/yukawa_a0_action_bridge/a0_action_bridge.json")
BASE_REL = Path("Reports/output/workstream_a/native_cg_bridge/native/A_p0.json")
EXTRA_REL = Path("Reports/output/workstream_a/yukawa_component_ward/native_extras/A_p0.json")
EXTRA_RGBETA_REL = Path("Reports/output/workstream_a/rgbeta_extra_yukawa_bridge/native_rgbeta/A_p0.json")
PROBE_REL = Path("Reports/output/workstream_a/yukawa_normalization_bridge/native_rgbeta/A_p0.json")
NORM_REL = Path("Reports/output/workstream_a/yukawa_normalization_bridge/yukawa_normalization_bridge.json")
ACTION_WARD_REL = Path("Reports/output/workstream_a/yukawa_component_ward/yukawa_component_ward.json")
MAT_SOURCE = Path("Lagrangian/interactions/T3Topology.wl")
RGB_SOURCE = Path("RGE/running/rgbeta/T3RGBetaModel.wl")


class BridgeError(ValueError):
    pass


def action_require(condition: bool, reason: str) -> None:
    if not condition:
        raise BridgeError(reason)


def load(root: Path, path: Path) -> dict:
    filename = root / path
    action_require(filename.is_file(), f"Missing prior native evidence: {filename}")
    obj = json.loads(filename.read_text(encoding="utf-8"))
    action_require(isinstance(obj, dict), f"Malformed report: {filename}")
    return obj


def exact_cg(record: dict) -> sp.Matrix:
    action_require(record.get("tensor_accessor") == "Matchete`GetCGTensor"
            and record.get("registered_in_assembled_interaction") is True
            and record.get("dimensions") == [2, 2],
            "A(0) tensor is not an actual 2x2 registered native Matchete CG")
    components = record.get("components_inputform")
    action_require(isinstance(components, list) and len(components) == 4,
            "A(0): wrong number of CG components")
    # A(0) native singlet tensor is real integer. Refuse arbitrary Wolfram
    # code, complex numerical approximations, or nontrivial expressions here.
    action_require(all(value in ("0", "1", "-1") for value in components),
            "A(0): native CG has unexpected noninteger entries")
    return sp.Matrix(2, 2, [sp.Integer(v) for v in components])


def action_exact_equal(x: sp.Expr, y: sp.Expr) -> bool:
    return sp.simplify(x - y) == 0


def source_guards(root: Path) -> dict:
    mat = root / MAT_SOURCE
    rgb = root / RGB_SOURCE
    for source in (mat, rgb):
        action_require(source.is_file(), f"Missing source: {source}")
    ms = mat.read_text(encoding="utf-8")
    rs = rgb.read_text(encoding="utf-8")
    # Read-only source guards: inspect exactly which field orientations and
    # chirality were installed; do not treat old reports as timeless proof.
    for needle in (
        "scalarBar = which === 2;", "useCConj = which === 1;",
        '"Expression" -> PlusHc[',
        "y[p, r] NCM[Bar[l[i, p]], f] scalar CG[cg, labels]",
        "conjugated = which === 1;",
        "coupling[p, r] NCM[Bar[l[i, p]], f] scalar CG[cg, labels]",
    ):
        action_require(needle in ms, f"Matchete source convention changed: {needle}")
    for needle in (
        "T3RGBetaYukawaInvariant[1, 2]", "eps[SU2L @ fund, #2, #3]",
        "{Bar @ S1, l, F}", "Chirality -> Right",
    ):
        action_require(needle in rs, f"RGBeta source convention changed: {needle}")
    return {str(path): sha256((root / path).read_bytes()).hexdigest()
            for path in (MAT_SOURCE, RGB_SOURCE)}


def verify_action_registry(root: Path, probe: dict, checked: list[dict]) -> None:
    expected = "eps[SU2L[fund], t3ry2, t3ry3]"
    if "extra_registration_source" in probe:
        action_require(probe.get("extra_registration_source") == "T3RGBetaAddGeneralFermionYukawas"
                       and probe.get("registered_yukawas_before") == 5
                       and probe.get("registered_yukawas_after") == 6
                       and probe.get("native_extra_same_invariant_as_baseline") is True
                       and all(r.get("invariant_inputform") == expected for r in checked)
                       and probe.get("rgbeta_native_ward_invoked") is False,
                       "A(0) current native RGBeta registry invariant changed")
        return
    reg = load(root, EXTRA_RGBETA_REL)
    action_require(reg.get("status") == "ExtraYukawaRegisteredNativeWardUncertified"
            and reg.get("model") == "A_p0"
            and reg.get("extra_yukawa") == "y1Conj"
            and reg.get("extra_fields_inputform") == "{S1, l, F}"
            and reg.get("baseline_fields_inputform") == "{Bar[S1], l, F}"
            and reg.get("extra_invariant_inputform") ==
                "eps[SU2L[fund], t3ry2, t3ry3]"
            and reg.get("baseline_invariant_inputform") ==
                "eps[SU2L[fund], t3ry2, t3ry3]"
            and reg.get("same_native_su2_invariant_as_baseline") is True,
            "A(0) native RGBeta invariant or scalar orientation changed")



def verify_evidence(root: Path) -> dict:
    source = source_guards(root)
    base = load(root, BASE_REL)
    extra = load(root, EXTRA_REL)
    probe = load(root, PROBE_REL)
    norm = load(root, NORM_REL)
    ward = load(root, ACTION_WARD_REL)

    action_require(base.get("model") == "A_p0"
            and base.get("status") == "LiveRegisteredBaselineCGsCaptured"
            and base.get("dimensions") == [1, 3, 2]
            and base.get("alpha") == 0
            and base.get("full_matchete_check_passed") is True
            and base.get("extra_yukawas_included") == 1,
            "Missing accepted A(0) Matchete action/CG source evidence")
    action_require(extra.get("model") == "A_p0"
            and extra.get("status") == "LiveExtraCGEqualityVerified"
            and extra.get("extra_yukawa") == "y1Conj"
            and extra.get("extra_equals_baseline_components_exactly") is True
            and extra.get("full_matchete_check_passed") is True,
            "A(0) live Matchete y1Conj CG report is missing/uncertified")
    baseline = exact_cg(base["native_tensors"]["Yukawa1"])
    extra_base = exact_cg(extra["baseline_tensor"])
    extra_actual = exact_cg(extra["extra_tensor"])
    action_require(baseline == extra_base == extra_actual,
            "A(0) actual baseline/extra Matchete CGs do not agree")
    epsilon = sp.Matrix([[0, 1], [-1, 0]])
    action_require(baseline == epsilon,
            "A(0) native Matchete CG not in expected epsilon coordinates")

    action_require(probe.get("status") == "NativeRGBetaYukawaInternalPrefactorsVerified"
            and probe.get("model") == "A_p0"
            and probe.get("internal_real_scalar_tensor_prefactor") == "Sqrt[2]"
            and probe.get("physical_action_equivalence_verified") is False,
            "A(0) native RGBeta prefactor probe unavailable/changed")
    rows = probe.get("baseline_yukawas", [])
    extra_row = probe.get("extra_yukawa")
    action_require(isinstance(rows, list) and len(rows) == 2 and
            isinstance(extra_row, dict), "A(0) native RGBeta Yukawa rows missing")
    checked = [r for r in rows if r.get("coupling") == "y1"] + [extra_row]
    action_require([r.get("coupling") for r in checked] == ["y1", "y1Conj"],
            "A(0) y1/y1Conj not independently registered")
    for r in checked:
        action_require(r.get("chirality") == "Right"
                and r.get("native_complex_scalar_yukawa_tensor_prefactor_verified") is True
                and r.get("coefficient_of_Matrix_Bar_y") in
                    ("Sqrt[2]", "2^Rational[1, 2]")
                and r.get("coefficient_of_Matrix_y_in_CouplingBar") in
                    ("Sqrt[2]", "2^Rational[1, 2]"),
                "A(0) chirality or native RGBeta coefficient changed")
    action_require(checked[0].get("fields_inputform") == "{Bar[S1], l, F}"
            and checked[1].get("fields_inputform") == "{S1, l, F}",
            "A(0) probe native scalar orientation changed")
    # Current native normalization mode also witnesses registry geometry.
    # Legacy reports still require the separately archived registration evidence.
    verify_action_registry(root, probe, checked)
    action_require(norm.get("status") ==
                "ExactCGMagnitudesAndNativeRGBetaInternalPrefactorsVerifiedActionDictionaryPending"
            and norm.get("native_matchete_yukawas_checked") == 38
            and norm.get("rgbeta_native_probe_models") == 8
            and norm.get("matchete_rgbeta_absolute_coupling_dictionary_certified") is False,
            "Complete 38-Yukawa normalization audit missing/changed")
    action_require(ward.get("status") ==
                "ExactSU2U1ComponentWardPassedPhysicalCrossPackageDictionaryPending"
            and ward.get("su2_ward_component_equations_checked") == 1032
            and ward.get("new_native_extra_yukawas_checked") == 6,
            "Complete component Ward audit missing/changed")
    return {"cg_matchete": baseline, "source_sha256": source,
            "prior_ward_su2_equations": 1032,
            "prior_38_yukawa_norms": 38}


# A coordinate monomial is (scalar= S or Sbar, bilinear= W or Wbar,
# lepton_SU2_index, F_SU2_index). W = (l_i F_j) Weyl bilinear.
# The Q_M = NCM[Bar[L_i], CConj[F_j]] -> eta * Wbar mapping is an explicit
# hypothesis; eta's complex conjugate is eta^-1 because |eta|=1.
action_Monomial = tuple[str, str, int, int]


def expand_matchete(c: sp.Matrix, *, eta: sp.Expr) -> dict[action_Monomial, sp.Expr]:
    y, yc, yb, ycb = sp.symbols("yM ycM yMbar ycMbar")
    coeff: dict[action_Monomial, sp.Expr] = {}
    for i in range(2):
        for j in range(2):
            coeff[("S", "Wbar", i, j)] = eta * y * c[i, j]
            coeff[("Sbar", "W", i, j)] = eta**-1 * yb * sp.conjugate(c[i, j])
            coeff[("Sbar", "Wbar", i, j)] = eta * yc * c[i, j]
            coeff[("S", "W", i, j)] = eta**-1 * ycb * sp.conjugate(c[i, j])
    return coeff


def expand_rgbeta(eps: sp.Matrix, *, ry: sp.Expr, rybar: sp.Expr,
                  ryc: sp.Expr, rycbar: sp.Expr) -> dict[action_Monomial, sp.Expr]:
    """RGBeta MBL L=-y phi psi psi+HC, with Chirality=Right.

    sqrt2 native Yuk tensor x 1/sqrt2 complex-real scalar projection,
    x two (l,F) permutations x (-1/2) gives -1 per physical monomial.
    """
    coeff: dict[action_Monomial, sp.Expr] = {}
    factor = -sp.Rational(1, 2) * 2 * (sp.sqrt(2) / sp.sqrt(2))
    action_require(factor == -1, "RGBeta real/complex scalar symmetry factor changed")
    for i in range(2):
        for j in range(2):
            coeff[("Sbar", "W", i, j)] = factor * rybar * eps[i, j]
            coeff[("S", "Wbar", i, j)] = factor * ry * sp.conjugate(eps[i, j])
            coeff[("S", "W", i, j)] = factor * rycbar * eps[i, j]
            coeff[("Sbar", "Wbar", i, j)] = factor * ryc * sp.conjugate(eps[i, j])
    return coeff


def compare_actions(m: dict[action_Monomial, sp.Expr],
                    r: dict[action_Monomial, sp.Expr]) -> int:
    action_require(m.keys() == r.keys() and len(m) == 16,
            "Missing scalar/bilinear/SU2 component monomials")
    nonzero = 0
    for key in sorted(m):
        action_require(action_exact_equal(m[key], r[key]),
                f"Action mismatch in {key}: Matchete={m[key]}, RGBeta={r[key]}")
        nonzero += int(m[key] != 0)
    return nonzero


def solve_action(c: sp.Matrix, rho: int) -> dict:
    action_require(rho in (-1, 1), "Epsilon orientation must be +/-1")
    eps = rho * sp.Matrix([[0, 1], [-1, 0]])
    # A common SU(2) field basis is DECLARED, not proved from RGBeta numeric
    # indices; rho represents the remaining epsilon orientation choice.
    ratios = []
    for i in range(2):
        for j in range(2):
            if eps[i, j] != 0:
                ratios.append(sp.simplify(c[i, j] / sp.conjugate(eps[i, j])))
            else:
                action_require(c[i, j] == 0, "Matchete CG has support outside RGBeta epsilon")
    action_require(len(ratios) == 2 and all(action_exact_equal(x, ratios[0]) for x in ratios),
            "No single epsilon-proportional action coefficient")
    q = ratios[0]
    eta = sp.Symbol("eta", nonzero=True)
    y, yc, yb, ycb = sp.symbols("yM ycM yMbar ycMbar")
    # Both independent Yukawas must share the same spinor conversion and SU2
    # reference basis. Their physical RGBeta couplings are NOT H.c. of each
    # other; only ybar is the conjugate of y, and ycbar of yc.
    ry = -eta * q * y
    ryc = -eta * q * yc
    rybar = -eta**-1 * sp.conjugate(q) * yb
    rycbar = -eta**-1 * sp.conjugate(q) * ycb
    m = expand_matchete(c, eta=eta)
    r = expand_rgbeta(eps, ry=ry, rybar=rybar,
                      ryc=ryc, rycbar=rycbar)
    nonzero = compare_actions(m, r)
    action_require(nonzero == 8, "Expected 8 nonzero SU2-spinor-scalar monomials")

    # Cross-check independent y1/y1Conj: they must appear with distinct
    # scalar orientations and are not Hermitian conjugates of one another.
    action_require(sp.expand(m[("S", "Wbar", 0, 1)]).has(y)
            and sp.expand(m[("Sbar", "Wbar", 0, 1)]).has(yc),
            "Independent Yukawa/source scalar orientation mixed")
    return {
        "epsilon_relative_orientation_rho": rho,
        "matchete_to_rgbeta_cg_ratio_q": str(q),
        "physical_candidate_mapping_y1_R": str(sp.simplify(ry)),
        "physical_candidate_mapping_y1Conj_R": str(sp.simplify(ryc)),
        "conjugate_candidate_mapping_y1_Rbar": str(sp.simplify(rybar)),
        "conjugate_candidate_mapping_y1Conj_Rbar": str(sp.simplify(rycbar)),
        "all_monomial_channels_compared": len(m),
        "nonzero_exact_monomial_coefficients_equal": nonzero,
        "all_residuals_zero_exact": True,
        "conditional_on_common_su2_coordinates": True,
        "conditional_on_undetermined_weyl_bilinear_phase_eta": True,
        "physical_absolute_mapping_certified": False,
    }


def action_self_test() -> None:
    c = sp.Matrix([[0, 1], [-1, 0]])
    for rho in (-1, 1):
        result = solve_action(c, rho)
        action_require(result["nonzero_exact_monomial_coefficients_equal"] == 8,
                "Formal A(0) H.c. test failed")
    # Wrong CG support and mismatched antisymmetric orientation must fail.
    for corrupt in (sp.eye(2), sp.Matrix([[0, 1], [1, 0]])):
        try:
            solve_action(corrupt, 1)
        except BridgeError:
            pass
        else:
            raise BridgeError("Negative control accepted an invalid CG")
    # Check that the opposite-scalar coupling cannot silently be identified
    # with the baseline coupling in the independent symbolic M action.
    eta = sp.Symbol("eta", nonzero=True)
    terms = expand_matchete(c, eta=eta)
    action_require(terms[("Sbar", "Wbar", 0, 1)].has(sp.Symbol("ycM")) and
            not terms[("Sbar", "Wbar", 0, 1)].has(sp.Symbol("yM")),
            "Independent extra Yukawa collapsed into baseline")
    # Negative controls catch a missing H.c. channel and an incorrect
    # extra-Yukawa coefficient even with the same SU2 CG tensor.
    rgb = dict(terms)
    rgb.pop(("Sbar", "W", 0, 1))
    try:
        compare_actions(terms, rgb)
    except BridgeError:
        pass
    else:
        raise BridgeError("Negative control accepted missing Hermitian conjugate")
    rgb = dict(terms)
    rgb[("Sbar", "Wbar", 0, 1)] *= -1
    try:
        compare_actions(terms, rgb)
    except BridgeError:
        pass
    else:
        raise BridgeError("Negative control accepted wrong extra-Yukawa sign")
    print("PASS: both epsilon orientations, 16 formal channels, Hermitian conjugates, negative controls")


def action_run(root: Path) -> dict:
    evidence = verify_evidence(root)
    results = [solve_action(evidence["cg_matchete"], rho) for rho in (1, -1)]
    return {
        "format": "t3-workstream-a-a0-conditional-yukawa-action-v1",
        "model": "A_p0",
        "status": "A0ExactFormalWeylActionIdentityBothIndependentYukawasPhysicalPhasePending",
        "source": "Native Matchete y1/y1Conj CG, live RGBeta AddYukawa registry and prefactor, RGBeta MBL Yukawa sign",
        "previous_38_yukawa_cg_and_prefactor_audit": "Passed",
        "previous_1032_component_ward_equations": "Passed",
        "matchete_cg_dimensions": [2, 2],
        "matchete_cg_components": ["0", "1", "-1", "0"],
        "matchete_nonhc_terms": [
            "y1M S1 NCM[Bar[L],CConj[F]] epsilon",
            "y1ConjM Bar[S1] NCM[Bar[L],CConj[F]] epsilon",
        ],
        "rgbeta_native_nonhc_terms": [
            "-Bar[y1R] Bar[S1] (l F) epsilon",
            "-Bar[y1ConjR] S1 (l F) epsilon",
        ],
        "rgbeta_generic_yukawa_tensor_factor": "2/sqrt(2)",
        "rgbeta_complex_scalar_projection": "1/sqrt(2)",
        "rgbeta_distinct_fermion_permutations": 2,
        "rgbeta_generic_lagrangian_yukawa_prefactor": "-1/2",
        "rgbeta_physical_nonhc_coefficient": "-1",
        "physical_fermion_mapping_assumption":
            "NCM[Bar[L_i],CConj[F_j]] = eta * (l_i F_j)^dagger, |eta|=1, in a declared common spinor convention",
        "native_matchete_spinor_conversion_eta_measured": False,
        "native_rgbeta_absolute_epsilon_coordinates_measured": False,
        "conditional_candidate_maps": results,
        "relative_y1Conj_to_y1_mapping_coherent": True,
        "formal_action_identity_under_declared_assumptions": True,
        "absolute_matchete_rgbeta_yukawa_coupling_mapping_certified": False,
        "physical_cross_package_action_certified": False,
        "production_files_modified": False,
        "next_required_measurement":
            "Anchor the four-component Matchete CConj bilinear to the RGBeta left-Weyl bilinear in an explicit canonical spinor convention, then independently fix the RGBeta fundamental epsilon orientation in the same physical component basis.",
        "source_sha256": evidence["source_sha256"],
    }


def action_main() -> int:
    parser = argparse.ArgumentParser(description='Read-only A(0) Yukawa action bridge, including independent y1Conj.')
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--all", action="store_true", help="Audit A(0) using the existing local live reports")
    parser.add_argument("--repo-root", type=Path, default=ROOT)
    args = parser.parse_args()
    try:
        if args.self_test:
            action_self_test()
            return 0
        action_require(args.all, "Specify --self-test or --all")
        root = args.repo_root.resolve()
        result = action_run(root)
        dest = root / OUT_REL
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(result["status"])
        print("A(0) y1 and y1Conj: 8 nonzero coefficients per epsilon orientation, including H.c.")
        print("Spinor phase eta / RGBeta epsilon orientation: NOT NATIVE-CERTIFIED")
        print("Physical cross-package coupling dictionary: NOT CERTIFIED")
        print("Report: " + str(dest))
        return 0
    except (BridgeError, OSError, KeyError, TypeError, json.JSONDecodeError) as exc:
        print("A(0) physical Yukawa action bridge BLOCKED: " + str(exc), file=sys.stderr)
        return 2

def action_entry():
    sys.exit(action_main())


# Read-only A(0) native charge-conjugation + explicit Weyl phase witness.

OUT = Path('Reports/output/workstream_a/yukawa_spinor_phase')
NATIVE = OUT / 'native_matchete/A_p0.json'
DRIVER = Path('validation/lagrangian/NativeUVValidation.wl')
PRIOR = Path('Reports/output/workstream_a/yukawa_a0_action_bridge/a0_action_bridge.json')
STATUS = 'NativeChargeConjugationCheckedCanonicalWeylPhaseFixedByChoicePhysicalDictionaryPending'
NATIVE_STATUS = 'NativeMatcheteAbstractChargeConjugationAndHcPassed'
NATIVE_KEYS = (
    'gamma_cc_square_minus_one',
    'gamma_cc_transpose_antisymmetric',
    'cconj_field_definition_in_bilinear',
    'cconj_flips_left_projector',
    'hermitian_conjugate_matches_explicit_cconj',
    'distinct_native_y1_and_y1conj_present',
)


class PhaseError(ValueError):
    pass


def spinor_require(ok: bool, reason: str) -> None:
    if not ok:
        raise PhaseError(reason)


# Explicit Grassmann (exterior) product; coefficient symbols are commutative,
# spinor components anticommute. Monomial basis uses fixed ordering.
spinor_Monomial: TypeAlias = tuple[str, ...]
Poly: TypeAlias = dict[spinor_Monomial, sp.Expr]
NAMES = (
    'l0', 'l1', 'chi0', 'chi1',
    'lb0', 'lb1', 'chib0', 'chib1', 'xi0', 'xi1', 'xib0', 'xib1',
)
ORDER = {name: idx for idx, name in enumerate(NAMES)}
DAGGER = {
    'l0': 'lb0', 'l1': 'lb1',
    'chi0': 'chib0', 'chi1': 'chib1',
    'lb0': 'l0', 'lb1': 'l1',
    'chib0': 'chi0', 'chib1': 'chi1',
    'xi0': 'xib0', 'xi1': 'xib1',
    'xib0': 'xi0', 'xib1': 'xi1',
}


def variable(name: str) -> Poly:
    spinor_require(name in ORDER, 'Unknown Grassmann component ' + name)
    return {(name,): sp.Integer(1)}


def product(a: Poly, b: Poly) -> Poly:
    out: Poly = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            raw = ma + mb
            if len(set(raw)) != len(raw):
                continue
            swaps = sum(ORDER[raw[i]] > ORDER[raw[j]]
                        for i in range(len(raw)) for j in range(i + 1, len(raw)))
            key = tuple(sorted(raw, key=ORDER.__getitem__))
            out[key] = sp.expand(out.get(key, sp.Integer(0)) + (-1)**swaps * ca * cb)
    return {k: v for k, v in out.items() if sp.simplify(v) != 0}


def add(*items: Poly) -> Poly:
    out: Poly = {}
    for item in items:
        for key, val in item.items():
            out[key] = sp.expand(out.get(key, sp.Integer(0)) + val)
    return {k: v for k, v in out.items() if sp.simplify(v) != 0}


def scale(coef: sp.Expr, p: Poly) -> Poly:
    return {k: sp.expand(coef * v) for k, v in p.items()
            if sp.simplify(coef * v) != 0}


def hc(p: Poly) -> Poly:
    # Hermitian conjugation reverses the *order* of the Grassmann factors.
    result: Poly = {}
    for key, coef in p.items():
        term: Poly = {(): sp.conjugate(coef)}
        for component in reversed(key):
            term = product(term, variable(DAGGER[component]))
        result = add(result, term)
    return result


def components_bilinear(left: list[Poly], matrix: sp.Matrix,
                        right: list[Poly]) -> Poly:
    spinor_require(len(left) == len(right) == matrix.rows == matrix.cols == 4,
            'Expected 4-component Dirac bilinear')
    terms = [scale(matrix[i, j], product(left[i], right[j]))
             for i in range(4) for j in range(4) if matrix[i, j] != 0]
    return add(*terms)


def derive_weyl_identity() -> dict:
    eye = sp.eye(2)
    z = sp.zeros(2)
    sigma = [sp.Matrix([[0, 1], [1, 0]]),
             sp.Matrix([[0, -sp.I], [sp.I, 0]]),
             sp.diag(1, -1)]

    def block(a: sp.Matrix, b: sp.Matrix,
              c: sp.Matrix, d: sp.Matrix) -> sp.Matrix:
        return sp.BlockMatrix([[a, b], [c, d]]).as_explicit()

    gammas = [block(z, eye, eye, z)] + [block(z, s, -s, z) for s in sigma]
    metric = sp.diag(1, -1, -1, -1)
    ident4 = sp.eye(4)
    for mu in range(4):
        for nu in range(4):
            spinor_require(gammas[mu]*gammas[nu] + gammas[nu]*gammas[mu]
                    == 2 * metric[mu, nu] * ident4,
                    'Clifford-algebra verification failed')
    c = sp.simplify(sp.I*gammas[2]*gammas[0])
    eps = sp.Matrix([[0, 1], [-1, 0]])
    spinor_require(c == sp.diag(1, 1, 1, 1) * block(eps, z, z, -eps),
            'Weyl charge-conjugation matrix not in declared convention')
    spinor_require(c.T == -c and c*c == -ident4,
            'Charge-conjugation transpose/square failed')
    for g in gammas:
        spinor_require(sp.simplify(c * g.T * c.inv()) == -g,
                'Charge-conjugation gamma intertwiner failed')

    empty: Poly = {}
    left_bar = [empty, empty, variable('lb0'), variable('lb1')]
    # F = (chi_alpha, bar(xi)^dot(alpha)); bar F = (xi^alpha, bar chi_dot(alpha)).
    f_bar_t = [variable('xi0'), variable('xi1'),
               variable('chib0'), variable('chib1')]
    matchete = components_bilinear(left_bar, c, f_bar_t)
    lambda_chi = add(product(variable('l0'), variable('chi1')),
                     scale(sp.Integer(-1), product(variable('l1'), variable('chi0'))))
    weyl_hc = hc(lambda_chi)
    spinor_require(matchete == weyl_hc,
            'Canonical Weyl identity NCM[Bar L,CConj F] = (l eps chi)^dagger failed')
    spinor_require(matchete and len(matchete) == 2,
            'Unexpected zero or incomplete charge-conjugate bilinear')
    spinor_require(components_bilinear(left_bar, -c, f_bar_t) != weyl_hc,
            'Negative control failed to distinguish C versus -C')
    spinor_require(hc(weyl_hc) == lambda_chi,
            'Hermitian conjugation involution failed')

    return {
        'clifford_identity_verified': True,
        'charge_conjugation_matrix_4_by_4': [[str(v) for v in row] for row in c.tolist()],
        'cc_antisymmetry_and_square_verified': True,
        'cc_gamma_intertwiner_verified': True,
        'weyl_spinor_epsilon': [[int(v) for v in row] for row in eps.tolist()],
        'four_component_to_weyl_bilinear_exact': True,
        'identity_in_declared_weyl_basis':
            'Bar[L] C (Bar[F])^T = (l_0 chi_1 - l_1 chi_0)^dagger',
        'bilinear_grassmann_monomials': len(matchete),
        'explicit_cc_sign_choice': 'C = +i gamma^2 gamma^0',
        'opposite_cc_sign_negative_control_rejected': True,
        'weyl_bilinear_eta_in_chosen_basis': '+1',
        'matchete_abstract_cc_sign_is_native_fixed': False,
        'rgbeta_abstract_eps_12_plus_one_is_native_fixed': False,
        'conditional_y1R_over_y1M_in_chosen_basis_with_rho_plus_one': '-1',
        'conditional_y1ConjR_over_y1ConjM_in_chosen_basis_with_rho_plus_one': '-1',
    }


def check_prior(root: Path) -> None:
    p = root / PRIOR
    spinor_require(p.is_file(), 'Missing passed A(0) action witness: ' + str(p))
    r = json.loads(p.read_text(encoding='utf-8'))
    spinor_require(r.get('status') ==
            'A0ExactFormalWeylActionIdentityBothIndependentYukawasPhysicalPhasePending'
            and r.get('formal_action_identity_under_declared_assumptions') is True
            and r.get('absolute_matchete_rgbeta_yukawa_coupling_mapping_certified') is False
            and r.get('model') == 'A_p0',
            'Existing A(0) conditional action witness missing or changed')
    candidates = r.get('conditional_candidate_maps', [])
    spinor_require(isinstance(candidates, list) and len(candidates) == 2 and
            {i.get('epsilon_relative_orientation_rho') for i in candidates} == {-1, 1},
            'Previous A(0) epsilon alternatives missing')


def check_native(p: Path) -> dict:
    spinor_require(p.is_file(), 'Native Matchete report missing: ' + str(p))
    r = json.loads(p.read_text(encoding='utf-8'))
    spinor_require(r.get('status') == NATIVE_STATUS and r.get('model') == 'A_p0'
            and r.get('full_A0_matchete_build_passed') is True,
            'Matchete native spinor convention test did not pass')
    c = r.get('checks', {})
    spinor_require(isinstance(c, dict) and all(c.get(k) is True for k in NATIVE_KEYS),
            'One or more native CConj/H.c. algebra checks failed')
    spinor_require(r.get('native_concrete_four_by_four_gamma_cc_sign_measured') is False
            and r.get('rgbeta_epsilon_component_orientation_measured') is False
            and r.get('physical_cross_package_coupling_map_certified') is False,
            'Native JSON overclaims physical phase or gauge-basis certification')
    return {'native_checks_passed': len(NATIVE_KEYS),
            'native_charge_conjugate_bilinear':
                r.get('matchete_charge_conjugated_bilinear_inputform', '')}


def spinor_run(root: Path) -> dict:
    check_prior(root)
    result = derive_weyl_identity()
    output = root / OUT
    output.mkdir(parents=True, exist_ok=True)
    native_path = root / NATIVE
    native_path.parent.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update({'T3_EXPERIMENTAL_GENERAL_FERMIONS': '1',
                'T3_EXPERIMENTAL_FLAVOR_MASSES': '1',
                'T3_EXPERIMENTAL_GENERAL_QUARTICS': '1',
                'T3_EXPERIMENTAL_GENERAL_QUADRATICS': '0'})
    # Prevent a stale success report from a previous run being accepted.
    if native_path.is_file():
        native_path.unlink()
    cmd = ['wolframscript', '-file', str(root/DRIVER), "spinor", str(native_path)]
    try:
        proc = subprocess.run(cmd, cwd=root, env=env, capture_output=True,
                              text=True, errors='replace', check=False)
    except OSError as exc:
        raise PhaseError('Cannot start wolframscript: ' + str(exc)) from exc
    (output / 'native_matchete/A_p0.log').write_text(
        proc.stdout + '\nSTDERR:\n' + proc.stderr, encoding='utf-8')
    if proc.returncode != 0:
        diagnostic = ''
        if native_path.is_file():
            try:
                obj = json.loads(native_path.read_text(encoding='utf-8'))
                diagnostic = str(obj.get('failed_step', '')) + ': ' + str(obj.get('reason', ''))
            except (OSError, ValueError):
                pass
        raise PhaseError(f'Native Matchete spinor probe failed (exit {proc.returncode})'
                         + (': '+diagnostic if diagnostic else '')
                         + '; see ' + str(output / 'native_matchete/A_p0.log'))
    proof = check_native(native_path)
    report = {
        'format': 't3-workstream-a-a0-spinor-phase-witness-v1',
        'status': STATUS,
        'model': 'A_p0',
        'matchete_native_abstract_cc_algebra_verified': True,
        'matchete_native': proof,
        'exact_weyl_component_witness': result,
        'matched_existing_a0_action_dictionary': True,
        'coupling_dictionary_in_explicitly_chosen_CC_and_epsilon_basis': {
            'y1_R': '-y1_M',
            'y1Conj_R': '-y1Conj_M',
            'depends_on': ['C = +i gamma2 gamma0', 'eps_12 = +1',
                           'identical phase choice for the left-Weyl heavy field']
        },
        'matchete_installed_concrete_CC_orientation_proved': False,
        'rgbeta_installed_numeric_epsilon_orientation_proved': False,
        'global_dirac_mass_and_y2_phase_transport_proved': False,
        'physical_cross_package_yukawa_dictionary_certified': False,
        'production_files_modified': False,
        'next_gate': 'Transport one common heavy-fermion/Weyl phase through y2 and MF and fix RGBeta eps component orientation',
    }
    dest = output / 'a0_spinor_phase.json'
    dest.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    return {'report': str(dest), 'result': report}


def spinor_self_test() -> None:
    exact = derive_weyl_identity()
    spinor_require(exact['weyl_bilinear_eta_in_chosen_basis'] == '+1',
            'Incorrect canonical Weyl eta')
    # Direct anticommution and H.c. are covered by the exact matrix witness.
    spinor_require(product(variable('l0'), variable('chi0')) ==
            scale(-1, product(variable('chi0'), variable('l0'))),
            'Grassmann interchange did not change sign')
    spinor_require(product(variable('l0'), variable('l0')) == {},
            'Grassmann variable did not square to zero')
    print('PASS: exact gamma algebra, C = +i gamma2 gamma0, Grassmann H.c., eta=+1 in chosen Weyl basis')


def spinor_main() -> int:
    ap = argparse.ArgumentParser(description='Read-only A(0) native charge-conjugation + explicit Weyl phase witness.')
    ap.add_argument('--self-test', action='store_true')
    ap.add_argument('--all', action='store_true')
    ap.add_argument('--repo-root', type=Path, default=ROOT)
    a = ap.parse_args()
    try:
        if a.self_test:
            spinor_self_test()
            return 0
        spinor_require(a.all, 'Specify --self-test or --all')
        r = spinor_run(a.repo_root.resolve())
        print(r['result']['status'])
        print('Native Matchete abstract spinor checks: 6/6 PASS')
        print('Explicit Weyl-basis C choice: eta=+1; y1_R=-y1_M, y1Conj_R=-y1Conj_M')
        print('Installed absolute C sign / RGBeta eps axes / MF and y2 phase: NOT CERTIFIED')
        print('Report: ' + r['report'])
        return 0
    except (PhaseError, OSError, ValueError, TypeError, KeyError) as exc:
        print('A(0) native spinor phase bridge BLOCKED: ' + str(exc), file=sys.stderr)
        return 2

def spinor_entry():
    sys.exit(spinor_main())


MODES = {
    'ward': ward_entry,
    'normalization': normalization_entry,
    'action': action_entry,
    'spinor': spinor_entry
}


def main():
    """Dispatch one explicit validation mode; its remaining arguments are unchanged."""
    if len(sys.argv) == 1 or sys.argv[1] in ("-h", "--help"):
        print("Usage: python "+Path(__file__).name+" MODE [options]")
        print("Modes: "+", ".join(MODES))
        return 0 if len(sys.argv)>1 else 2
    mode = sys.argv.pop(1)
    if mode not in MODES:
        print("Unknown mode: "+mode, file=sys.stderr)
        return 2
    return MODES[mode]()


if __name__ == "__main__":
    sys.exit(main())
