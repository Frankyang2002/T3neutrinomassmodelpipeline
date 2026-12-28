"""Python boundary for T3 matching: validate model requests, execute
wolframscript, interpret matching reports, and build RunRecords.

The physics implementation remains in Wolfram/Matchete. The four former
small helper modules have been consolidated here without changing algorithms.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, TYPE_CHECKING

from common.PipelinePlan import PipelinePlan

if TYPE_CHECKING:
    from common.T3Study import T3ModelRequest
import json
import shutil
import subprocess
import os
import signal

from common.RunRecords import RunRecord
from common.Thresholds import (
    ThresholdPlan, default_threshold_plan, threshold_plan_for_wolfram,
)
from common.T3Model import (
    T3_CLASSES,
    encode_alpha,
    identify_t3_class,
    shared_scalar_formal_dimensions,
    t3_has_neutral_bsm_component,
    valid_shared_scalar_dimensions,
    valid_shared_scalar_topology_dimensions,
    valid_t3_dimensions,
    valid_t3_topology_dimensions,
)

# ---- Model validation and request specifications ----

@dataclass(frozen=True, slots=True)
class ModelRunSpecification:
    """Validated Python-side description of one Wolfram model run."""

    name: str
    alpha: int
    d_s1: int
    d_s2: int
    d_f: int
    output_dir: Path
    model_args: tuple[str, ...]
    shared_scalar: bool = False


def ordinary_run_specification(
    d_s1: int,
    d_s2: int,
    d_f: int,
    alpha: int,
    *,
    output_root: Path,
    force: bool = False,
) -> ModelRunSpecification:
    """Validate and name one ordinary T3 model point."""

    # ``--force`` bypasses only production-scope and neutrality restrictions.
    # It never bypasses the representation-theory conditions that define T3.
    topology_ok = valid_t3_topology_dimensions(d_s1, d_s2, d_f)
    if not topology_ok:
        raise ValueError(
            f"({d_s1}, {d_s2}, {d_f}) does not form the required T3 topology. "
            "Dimensions must be positive, each scalar must satisfy dS=dF±1, "
            "and S1⊗S2 must contain the triplet."
        )

    if not force and not valid_t3_dimensions(d_s1, d_s2, d_f):
        raise ValueError(
            f"({d_s1}, {d_s2}, {d_f}) is outside the current production support. "
            "Normal mode supports only SU(2) dimensions 1, 2, and 3. "
            "Use --force to attempt a larger representation that still satisfies "
            "the T3 topology conditions."
        )

    if not force and not t3_has_neutral_bsm_component(d_s1, d_s2, d_f, alpha):
        raise ValueError(
            f"({d_s1}, {d_s2}, {d_f}), alpha={alpha} has no electrically neutral "
            "BSM component. Normal mode requires at least one neutral state. "
            "Use --force to run this charged-only point explicitly."
        )

    model_class = identify_t3_class(d_s1, d_s2, d_f)

    if model_class is not None:
        name = f"T3-{model_class}"
        output_dir = output_root / (
            f"T3_{model_class}_alpha_{encode_alpha(alpha)}"
        )
    else:
        name = f"T3-d{d_s1}-d{d_s2}-F{d_f}"
        output_dir = output_root / (
            f"T3_d{d_s1}_d{d_s2}_F{d_f}_alpha_{encode_alpha(alpha)}"
        )

    model_args = (
        "DIMS",
        str(d_s1),
        str(d_s2),
        str(d_f),
        encode_alpha(alpha),
    )

    return ModelRunSpecification(
        name=name,
        alpha=alpha,
        d_s1=d_s1,
        d_s2=d_s2,
        d_f=d_f,
        output_dir=output_dir,
        model_args=model_args,
        shared_scalar=False,
    )


def shared_run_specification(
    d_s: int,
    d_f: int,
    *,
    output_root: Path,
    force: bool = False,
) -> ModelRunSpecification:
    """Validate and name one physical shared-scalar T3 model point."""

    if not valid_shared_scalar_topology_dimensions(d_s, d_f):
        raise ValueError(
            f"({d_s}, {d_f}) does not form the shared-scalar T3 topology. "
            "Dimensions must be positive, dS=dF±1, and S⊗S must contain the triplet."
        )

    if not force and not valid_shared_scalar_dimensions(d_s, d_f):
        raise ValueError(
            f"({d_s}, {d_f}) is outside supported shared-scalar mode. "
            "Current production support is dS=2 with dF=1 or 3. "
            "Use --force to attempt a larger topology-compatible representation."
        )

    d_s1, d_s2, d_f_formal = shared_scalar_formal_dimensions(
        d_s,
        d_f,
        force=force,
    )
    alpha = -1
    fermion_label = "N" if d_f == 1 else f"F{d_f}"
    name = f"Scotogenic-dS{d_s}-{fermion_label}"
    output_dir = output_root / f"Scotogenic_dS{d_s}_F{d_f}"
    model_args = (
        "DIMS",
        str(d_s1),
        str(d_s2),
        str(d_f_formal),
        encode_alpha(alpha),
    )

    return ModelRunSpecification(
        name=name,
        alpha=alpha,
        d_s1=d_s1,
        d_s2=d_s2,
        d_f=d_f_formal,
        output_dir=output_dir,
        model_args=model_args,
        shared_scalar=True,
    )


def dimensions_for_class(model_class: str) -> tuple[int, int, int]:
    """Return the formal dimensions of one known T3-A...E model."""

    if model_class not in T3_CLASSES:
        raise ValueError(f"Unknown T3 model class: {model_class}")

    return T3_CLASSES[model_class]

# ---- Wolfram process boundary ----

PROJECT_ROOT = Path(__file__).resolve().parents[2]
OUTPUT_DIR = PROJECT_ROOT / "output"
RUN_MODEL_SCRIPT = PROJECT_ROOT / "Lagrangian" / "matching" / "RunModel.wl"

EFT_ORDER = 5
LOOP_ORDER = 1


@dataclass(frozen=True, slots=True)
class WolframProcessResult:
    """Captured result of one streamed ``wolframscript`` process."""

    returncode: int
    stdout: str
    stderr: str = ""


def _prepare_output_directory(output_dir: Path) -> None:
    """Remove stale model outputs and create a fresh run directory."""

    shutil.rmtree(output_dir, ignore_errors=True)
    output_dir.mkdir(parents=True, exist_ok=True)


def wolfram_script_command(script: Path, arguments: Iterable[str | Path], *,
                           executable: str = "wolframscript") -> list[str]:
    """Common process argument encoding; preserve each driver's input schema."""
    return [executable, "-file", str(script), *(str(value) for value in arguments)]


def _wolfram_command(
    output_dir: Path,
    model_args: list[str] | tuple[str, ...],
    *,
    threshold_plan: ThresholdPlan,
    shared_scalar: bool,
    debug_reports: bool,
    export_rge_tensors: bool,
) -> list[str]:
    """Build the existing ``RunModel.wl`` command line."""

    wolfram_threshold_plan = threshold_plan_for_wolfram(
        threshold_plan,
        shared_scalar=shared_scalar,
    )
    threshold_token = "THRESHOLDS=" + ";".join(
        ",".join(group) for group in wolfram_threshold_plan
    )

    return wolfram_script_command(RUN_MODEL_SCRIPT, [
        str(output_dir),
        str(EFT_ORDER),
        str(LOOP_ORDER),
        *model_args,
        threshold_token,
        *(["DEBUG"] if debug_reports else []),
        *(["RGETENSORS"] if export_rge_tensors else []),
    ])


def _stream_process(command: list[str], *, working_directory: Path | None = None,
                    live_log=None, interrupt_timeout: int = 5) -> WolframProcessResult:
    """The shared Wolfram subprocess boundary; stream output and terminate on Ctrl+C."""
    process_handle = subprocess.Popen(
        command, cwd=working_directory or PROJECT_ROOT,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1,
    )
    output_lines: list[str] = []
    assert process_handle.stdout is not None
    try:
        for line in process_handle.stdout:
            output_lines.append(line)
            if live_log is None:
                print(line, end="", flush=True)
            else:
                print(line.rstrip("\n"), flush=True)
                live_log.write(line)
                live_log.flush()
    except KeyboardInterrupt:
        if live_log is not None:
            print("\n[resume] Interrupted; terminating Wolfram process...", flush=True)
        process_handle.terminate()
        try:
            process_handle.wait(timeout=interrupt_timeout)
        except subprocess.TimeoutExpired:
            process_handle.kill()
            process_handle.wait()
        raise
    finally:
        process_handle.stdout.close()
    return WolframProcessResult(returncode=process_handle.wait(), stdout="".join(output_lines), stderr="")


def _write_process_logs(
    output_dir: Path,
    process: WolframProcessResult,
    *,
    debug_reports: bool,
) -> None:
    """Preserve the existing Wolfram debug/error logging contract."""

    if debug_reports:
        debug_dir = output_dir / "debug"
        debug_dir.mkdir(parents=True, exist_ok=True)
        (debug_dir / "wolfram_stdout.log").write_text(
            process.stdout,
            encoding="utf-8",
        )
        (debug_dir / "wolfram_stderr.log").write_text(
            process.stderr,
            encoding="utf-8",
        )
    elif process.returncode != 0:
        (output_dir / "run_error.log").write_text(
            process.stdout + "\n" + process.stderr,
            encoding="utf-8",
        )


def run_wolfram_model(
    output_dir: Path,
    model_args: list[str] | tuple[str, ...],
    *,
    debug_reports: bool = False,
    export_rge_tensors: bool = False,
    threshold_plan: ThresholdPlan | None = None,
    shared_scalar: bool = False,
) -> tuple[WolframProcessResult, ThresholdPlan]:
    """Execute ``RunModel.wl`` and return its process result and resolved plan."""

    _prepare_output_directory(output_dir)

    resolved_plan = threshold_plan or default_threshold_plan(
        shared_scalar=shared_scalar
    )
    command = _wolfram_command(
        output_dir,
        model_args,
        threshold_plan=resolved_plan,
        shared_scalar=shared_scalar,
        debug_reports=debug_reports,
        export_rge_tensors=export_rge_tensors,
    )

    process = _stream_process(command)
    _write_process_logs(
        output_dir,
        process,
        debug_reports=debug_reports,
    )

    return process, resolved_plan

# ---- Matching result ingestion ----

def physicalize_shared_scalar_summary(
    summary: dict,
    *,
    d_s: int,
    d_f: int,
) -> dict:
    """Return a shared-scalar summary expressed in physical field language.

    Wolfram matching always works with the formal T3 roles S1 and S2. For the
    shared-scalar branch those two roles represent one physical scalar S, so
    Python-facing metadata must collapse simultaneous S1/S2 occurrences back
    to S.

    Only summary metadata is rewritten here. Matching expressions and files
    produced by Wolfram are untouched.
    """

    physical_summary = dict(summary)
    physical_summary["SharedScalar"] = True
    physical_summary["PhysicalScalarField"] = "S"
    physical_summary["FormalScalarIdentification"] = "S1=C*S*, S2=S"
    physical_summary["PhysicalDimensions"] = {"dS": d_s, "dF": d_f}

    physical_stages: list[dict] = []

    for raw_stage in summary.get("EFTStages", []):
        stage = dict(raw_stage)
        integrated = list(stage.get("IntegratedFields", []))
        active = list(stage.get("ActiveHeavyFields", []))

        if "S1" in integrated and "S2" in integrated:
            integrated = [
                field
                for field in integrated
                if field not in {"S1", "S2"}
            ] + ["S"]

        if "S1" in active and "S2" in active:
            active = [
                field
                for field in active
                if field not in {"S1", "S2"}
            ] + ["S"]

        stage["IntegratedFields"] = integrated
        stage["ActiveHeavyFields"] = active

        for key in ("Label", "label"):
            if key in stage:
                stage[key] = str(stage[key]).replace("S1_S2", "S")

        physical_stages.append(stage)

    if "EFTStages" in summary:
        physical_summary["EFTStages"] = physical_stages

    return physical_summary


def load_matching_summary(
    output_dir: Path,
    *,
    shared_scalar: bool,
    d_s: int,
    d_f: int,
) -> dict:
    """Load the Wolfram comparison summary or the established failure fallback."""

    summary_path = output_dir / "comparison_summary.json"

    summary = (
        json.loads(summary_path.read_text(encoding="utf-8"))
        if summary_path.exists()
        else {
            "BuildStatus": "ProcessFailed",
            "MatchingStatus": "NotRun",
        }
    )

    if shared_scalar:
        summary = physicalize_shared_scalar_summary(
            summary,
            d_s=d_s,
            d_f=d_f,
        )

    return summary


def validate_sequential_stage_export(
    name: str,
    output_dir: Path,
    summary: dict,
    process: WolframProcessResult,
    threshold_plan: ThresholdPlan,
) -> dict:
    """Check that Wolfram exported every requested sequential threshold stage."""

    requested_stage_count = len(threshold_plan)
    wolfram_stages = summary.get("EFTStages", [])
    sequential_status = summary.get("SequentialMatchingStatus", "Missing")

    print(
        f"  {name}: sequential matching={sequential_status}; "
        f"EFT stages={len(wolfram_stages)}/{requested_stage_count}",
        flush=True,
    )

    if requested_stage_count > 1 and len(wolfram_stages) != requested_stage_count:
        debug_dir = output_dir / "debug"
        debug_dir.mkdir(parents=True, exist_ok=True)

        (debug_dir / "wolfram_stdout.log").write_text(
            process.stdout,
            encoding="utf-8",
        )
        (debug_dir / "wolfram_stderr.log").write_text(
            process.stderr,
            encoding="utf-8",
        )

        print(
            f"ERROR: {name} requested {requested_stage_count} threshold stages "
            f"but Wolfram exported {len(wolfram_stages)}. "
            f"See {debug_dir / 'wolfram_stdout.log'}",
            flush=True,
        )

        summary["MatchingStatus"] = "SequentialStageExportFailed"

    return summary


def build_run_record(
    *,
    name: str,
    alpha: int,
    d_s1: int,
    d_s2: int,
    d_f: int,
    output_dir: Path,
    shared_scalar: bool,
    process: WolframProcessResult,
    threshold_plan: ThresholdPlan,
) -> RunRecord:
    """Load, validate, and package one completed Wolfram model run."""

    summary = load_matching_summary(
        output_dir,
        shared_scalar=shared_scalar,
        d_s=d_s1,
        d_f=d_f,
    )
    summary = validate_sequential_stage_export(
        name,
        output_dir,
        summary,
        process,
        threshold_plan,
    )

    return RunRecord(
        name=name,
        alpha=alpha,
        d_s1=d_s1,
        d_s2=d_s2,
        d_f=d_f,
        return_code=process.returncode,
        summary=summary,
        output_dir=output_dir,
        shared_scalar=shared_scalar,
    )

_physicalize_shared_scalar_summary = physicalize_shared_scalar_summary

# ---- Public orchestration ----

def run_model(
    name: str,
    alpha: int,
    d_s1: int,
    d_s2: int,
    d_f: int,
    output_dir: Path,
    model_args: list[str],
    debug_reports: bool = False,
    export_rge_tensors: bool = False,
    threshold_plan: ThresholdPlan | None = None,
    shared_scalar: bool = False,
) -> RunRecord:
    """Run one already-specified T3 model through the Wolfram matching boundary."""

    process, resolved_plan = run_wolfram_model(
        output_dir,
        model_args,
        debug_reports=debug_reports,
        export_rge_tensors=export_rge_tensors,
        threshold_plan=threshold_plan,
        shared_scalar=shared_scalar,
    )

    return build_run_record(
        name=name,
        alpha=alpha,
        d_s1=d_s1,
        d_s2=d_s2,
        d_f=d_f,
        output_dir=output_dir,
        shared_scalar=shared_scalar,
        process=process,
        threshold_plan=resolved_plan,
    )


def validate_dimensions(
    d_s1: int,
    d_s2: int,
    d_f: int,
    alpha: int,
    debug_reports: bool = False,
    export_rge_tensors: bool = False,
    threshold_plan: ThresholdPlan | None = None,
    output_root: Path | None = None,
    force: bool = False,
) -> RunRecord:
    """Validate, name, and run one ordinary T3 representation."""

    specification = ordinary_run_specification(
        d_s1,
        d_s2,
        d_f,
        alpha,
        output_root=output_root or OUTPUT_DIR,
        force=force,
    )

    print(
        f"Running {specification.name}, "
        f"dims=({d_s1}, {d_s2}, {d_f}), "
        f"alpha={alpha} ...",
        flush=True,
    )

    return run_model(
        specification.name,
        specification.alpha,
        specification.d_s1,
        specification.d_s2,
        specification.d_f,
        specification.output_dir,
        list(specification.model_args),
        debug_reports,
        export_rge_tensors,
        threshold_plan,
    )


def validate_shared_dimensions(
    d_s: int,
    d_f: int,
    *,
    debug_reports: bool = False,
    export_rge_tensors: bool = False,
    threshold_plan: ThresholdPlan | None = None,
    output_root: Path | None = None,
    force: bool = False,
) -> RunRecord:
    """Validate, name, and run the one-physical-scalar scotogenic branch."""

    specification = shared_run_specification(
        d_s,
        d_f,
        output_root=output_root or OUTPUT_DIR,
        force=force,
    )

    print(
        f"Running {specification.name}, "
        f"shared scalar dims=({d_s}, {d_f}), alpha=-1 ...",
        flush=True,
    )

    return run_model(
        specification.name,
        specification.alpha,
        specification.d_s1,
        specification.d_s2,
        specification.d_f,
        specification.output_dir,
        list(specification.model_args),
        debug_reports,
        export_rge_tensors,
        threshold_plan,
        shared_scalar=True,
    )


def obtain_class_dimensions(
    model_class: str,
    alpha: int,
    debug_reports: bool = False,
    export_rge_tensors: bool = False,
    threshold_plan: ThresholdPlan | None = None,
    output_root: Path | None = None,
    force: bool = False,
) -> RunRecord:
    """Convert a known A-E class into dimensions and then run normally."""

    d_s1, d_s2, d_f = dimensions_for_class(model_class)

    return validate_dimensions(
        d_s1,
        d_s2,
        d_f,
        alpha,
        debug_reports,
        export_rge_tensors,
        threshold_plan,
        output_root,
        force,
    )


# ---- Selected-study request dispatch ----

def build_and_match_t3_model(
    request: T3ModelRequest,
    *,
    pipeline_plan: PipelinePlan,
    study_output_dir: Path,
    debug_reports: bool = False,
    force: bool = False,
) -> RunRecord:
    """Build and match one selected T3 model using the existing Runner.

    ``PipelinePlan`` remains the Python source of truth.  Its historical tuple
    threshold representation is exposed only here because the Wolfram layer
    still consumes that compatibility format.
    """

    threshold_plan = pipeline_plan.threshold_plan
    if request.kind == "class":
        assert request.model_class is not None
        return obtain_class_dimensions(
            request.model_class,
            request.alpha,
            debug_reports,
            False,
            threshold_plan,
            study_output_dir,
            force,
        )

    if request.kind == "shared_dimensions":
        d_s, d_f = request.dimensions
        return validate_shared_dimensions(
            d_s,
            d_f,
            debug_reports=debug_reports,
            export_rge_tensors=False,
            threshold_plan=threshold_plan,
            output_root=study_output_dir,
            force=force,
        )

    d_s1, d_s2, d_f = request.dimensions
    return validate_dimensions(
        d_s1,
        d_s2,
        d_f,
        request.alpha,
        debug_reports,
        False,
        threshold_plan,
        study_output_dir,
        force,
    )


def build_and_match_t3_models(
    requests: Iterable[T3ModelRequest],
    *,
    pipeline_plan: PipelinePlan,
    study_output_dir: Path,
    debug_reports: bool = False,
    force: bool = False,
) -> list[RunRecord]:
    """Build and match all selected T3 models in their requested order."""

    return [
        build_and_match_t3_model(
            request,
            pipeline_plan=pipeline_plan,
            study_output_dir=study_output_dir,
            debug_reports=debug_reports,
            force=force,
        )
        for request in requests
    ]

# ---- Native threshold routing (full-general research backends) ----
# The choice depends on gauge quantum numbers and the actual saved mass basis,
# not a separate executable for every T3 representation.
@dataclass(frozen=True, slots=True)
class NativeThresholdRoute:
    driver: str
    mode: str
    stage: str
    mass_basis: str


def native_scalar_basis(model: str) -> str:
    """Classify one of the 16 ordinary T3 points by its UV quadratic basis."""
    from common.T3Model import neutral_t3_class_points
    points = {f"{cls}_{alpha:+d}": (cls, alpha)
              for cls, alpha in neutral_t3_class_points(range(-4, 3))}
    if model not in points:
        raise ValueError(f"Unsupported ordinary T3 point {model!r}")
    cls, alpha = points[model]
    d1, d2, _ = T3_CLASSES[cls]
    if d1 == d2 and 2 * alpha + 2 == 0:
        return "mixed-complex"
    if (d1 % 2 == 1 and alpha == 0) or (d2 % 2 == 1 and alpha + 2 == 0):
        return "self-bilinear"
    return "ordinary"


def native_threshold_route(model: str, stage: str, *, loop_order: int = 1,
                           phase_resolved_singlet: bool = False,
                           experimental_split_real: bool = False) -> NativeThresholdRoute:
    """Select the implemented backend, failing closed on unsupported handoffs.

    The generic F-only route handles all 16 points, but that does not imply
    the existence or certification of a complete finite scalar matching
    backend for every scalar basis. The phase-resolved singlet WXF route has
    a different F-boundary schema and must be explicitly selected at BOTH
    thresholds. Never substitute the generic real-bilinear batch output.
    """
    basis = native_scalar_basis(model)
    if stage not in ("fermion", "scalar") or loop_order not in (0, 1):
        raise ValueError("Expected fermion/scalar stage and loop order 0 or 1")
    if experimental_split_real:
        if phase_resolved_singlet or basis != "self-bilinear" or stage != "scalar" or loop_order != 1:
            raise ValueError("Experimental split-real continuation requires a self-bilinear scalar stage at one loop")
        return NativeThresholdRoute("Lagrangian/matching/Thresholds.wl", "scalar-split-real",
                                    stage, "split-real")
    if phase_resolved_singlet:
        if model != "D_-2" or loop_order != 1:
            raise ValueError("Phase-resolved WXF backend is implemented only for D(-2) at one loop")
        return NativeThresholdRoute("Lagrangian/matching/Thresholds.wl",
            "fermion-real-singlet" if stage == "fermion" else "scalar-real-singlet",
            stage, "phase-resolved-singlet")
    if stage == "scalar" and loop_order != 1:
        raise ValueError("Current native scalar drivers perform one-loop matching")
    if basis == "mixed-complex":
        return NativeThresholdRoute("Lagrangian/matching/Thresholds.wl",
            ("fermion-loop" if loop_order else "fermion-tree") if stage == "fermion" else "joint",
            stage, basis)
    if stage == "fermion":
        return NativeThresholdRoute("Lagrangian/matching/Thresholds.wl", "fermion", stage, basis)
    if basis == "self-bilinear":
        raise NotImplementedError(
            f"{model}: generic split-real scalar continuation is not a common "
            "certified backend; use a verified specialised boundary and its own schema, "
            "or explicitly request experimental_split_real=True for a candidate")
    return NativeThresholdRoute("Lagrangian/matching/Thresholds.wl", "scalar-ordinary", stage, basis)


def native_threshold_command(root: Path, model: str, stage: str, arguments: Iterable[str | Path],
                             *, executable: str = "wolframscript", loop_order: int = 1,
                             phase_resolved_singlet: bool = False,
                             experimental_split_real: bool = False,
                             driver: Path | None = None) -> list[str]:
    """Construct existing native CLI contracts from the common route.

    Optional driver override supports controlled tests/local installations.
    The caller still validates input artifacts, hashes and result predicates.
    """
    route = native_threshold_route(model, stage, loop_order=loop_order,
                                   phase_resolved_singlet=phase_resolved_singlet,
                                   experimental_split_real=experimental_split_real)
    values = [str(value) for value in arguments]
    expected = {"fermion": (3,), "fermion-tree": (2,), "fermion-loop": (2,),
                "joint": (3,), "scalar-ordinary": (5, 6), "scalar-split-real": (6,),
                "fermion-real-singlet": (1,), "scalar-real-singlet": (3,)}
    if len(values) not in expected[route.mode]:
        raise ValueError(f"{route.mode}: wrong number of native arguments")
    if route.mode == "fermion" and values[1:] != [model, str(loop_order)]:
        raise ValueError("F-only CLI model or loop order does not agree with the route")
    if route.mode in ("scalar-ordinary", "scalar-split-real"):
        cls, alpha = model.split("_", 1)
        if values[:2] != [cls, encode_alpha(int(alpha))]:
            raise ValueError("Scalar-only CLI model does not agree with the route")
    if route.mode == "scalar-split-real" and values[-1] != "extended":
        raise ValueError("Experimental split-real continuation requires the extended inventory")
    source = Path(driver) if driver is not None else root / route.driver
    return wolfram_script_command(source, [route.mode, *values], executable=executable)


def terminate_native_process_tree(process: subprocess.Popen, *,
                                  term_timeout: float = 8,
                                  final_timeout: float | None = None) -> None:
    """Stop a timed-out native launch and its kernel (new process group only)."""
    if process.poll() is not None:
        return
    if os.name == "nt":
        try:
            subprocess.run(["taskkill", "/PID", str(process.pid), "/T", "/F"],
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                           check=False, timeout=20)
        except (OSError, subprocess.TimeoutExpired):
            process.kill()
    else:
        try:
            os.killpg(process.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    try:
        process.wait(timeout=term_timeout)
    except subprocess.TimeoutExpired:
        if os.name != "nt":
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        else:
            process.kill()
        try:
            process.wait(timeout=final_timeout)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()


def _run_native_captured(command, **kwargs):
    """Capture native bytes then decode losslessly enough for diagnostic logs."""
    result = subprocess.run(command, **kwargs)
    def decode(value):
        return value.decode("utf-8", errors="backslashreplace") if isinstance(value, bytes) else (value or "")
    return subprocess.CompletedProcess(result.args, result.returncode,
                                       decode(result.stdout), decode(result.stderr))



def native_batch_plan(root: Path, models, output: Path, *, mixed_inputs: Path | None=None,
                      limit=300, executable='wolframscript'):
    """Plan fresh F -> S native candidate runs, never claim physical closure.

    Mixed-complex models require their own validated numerical input schema.
    Nonmixed models use the symbolic NF=3 extended-inventory driver.
    """
    from common.T3Model import ALL_MODELS
    if type(limit) is not int or limit<=0: raise ValueError('Native time limit must be positive')
    root,output=Path(root).resolve(),Path(output).resolve()
    models=list(models)
    if not models or len(models)!=len(set(models)) or any(m not in ALL_MODELS for m in models):
        raise ValueError('Require distinct supported T3 models')
    plan=[]
    for model in models:
        d=output/model.replace('+','p').replace('-','m')
        basis=native_scalar_basis(model)
        row={'model':model,'basis':basis,'directory':str(d),'complete_C5_certified':False}
        if basis=='mixed-complex':
            inp=None if mixed_inputs is None else Path(mixed_inputs).resolve()/(model+'.json')
            if inp is None or not inp.is_file():
                row.update(status='BlockedMissingMixedInput',required_input_name=model+'.json')
            else:
                f=d/'fermion.json';s=d/'scalar.json'
                row.update(status='Ready',f_report=str(f),s_report=str(s),
                    fermion=native_threshold_command(root,model,'fermion',[inp,f],executable=executable),
                    # Saved tree name is checked against the actual F report before execution.
                    scalar=native_threshold_command(root,model,'scalar',
                        [inp,d/'fermion_eft1_tree.inputform.txt',s],executable=executable))
        else:
            f=d/'F';s=d/'S';cls,alpha=model.split('_')
            row.update(status='Ready',f_report=str(f/'native_status.json'),
                s_report=str(s/'hard_scalar_report.json'),
                fermion=native_threshold_command(root,model,'fermion',[f,model,1],executable=executable),
                scalar=native_threshold_command(root,model,'scalar',
                    [cls,encode_alpha(int(alpha)),f/'data',s,limit,'extended'],
                    executable=executable,experimental_split_real=basis=='self-bilinear'))
        plan.append(row)
    return plan


def execute_native_batch(root: Path, models, output: Path, *, mixed_inputs=None,
                         limit=300, process_timeout=1800, executable='wolframscript'):
    """Run fresh candidate stages and preserve failures, logs and source hashes."""
    from hashlib import sha256
    from common.MatchingSource import matching_source_digest
    if type(process_timeout) is not int or process_timeout<=0:
        raise ValueError('Invalid native process timeout')
    output=Path(output).resolve()
    plan=native_batch_plan(root,models,output,mixed_inputs=mixed_inputs,limit=limit,executable=executable)
    if shutil.which(executable) is None:
        raise FileNotFoundError(f'Native Wolfram executable unavailable: {executable}')
    output.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ,T3_EXPERIMENTAL_GENERAL_FERMIONS='1',
        T3_EXPERIMENTAL_GENERAL_QUARTICS='1',T3_EXPERIMENTAL_GENERAL_QUADRATICS='1',
        T3_EXPERIMENTAL_FLAVOR_MASSES='1')
    # Do not inherit diagnostic mixed-scalar projection switches.
    for key in ('T3_EFT1_LEADING_C5_ONLY','T3_BC_Y_INDEPENDENT_CANONICAL',
                'T3_BC_Y_INDEPENDENT_CHECK_ONLY'):
        env.pop(key,None)
    def run(command,log):
        kwargs={'start_new_session':True} if os.name!='nt' else {
            'creationflags':subprocess.CREATE_NEW_PROCESS_GROUP}
        with log.open('wb') as fh:
            process=subprocess.Popen(command,cwd=root,env=env,stdout=fh,stderr=subprocess.STDOUT,**kwargs)
            try: return process.wait(timeout=process_timeout)
            except subprocess.TimeoutExpired:
                terminate_native_process_tree(process)
                return -1
    def read(path):
        obj=json.loads(path.read_text(encoding='utf-8-sig'))
        if not isinstance(obj,dict):raise ValueError('Invalid native report')
        return obj
    results=[]
    for row in plan:
        row=dict(row);d=Path(row['directory']);d.mkdir()
        try:
            if row['status']!='Ready':continue
            fr,sr=Path(row['f_report']),Path(row['s_report'])
            mixed=row['basis']=='mixed-complex'
            row['fermion_exit']=run(row['fermion'],d/'fermion.log')
            if row['fermion_exit']!=0:raise RuntimeError('F candidate process failed or timed out')
            f=read(fr)
            expected='FermionFirstOneLoopRawSectorsExtractedNotRenormalized' if mixed else 'FThresholdTreeWilsonExported'
            if f.get('model')!=row['model'] or f.get('status')!=expected:
                raise ValueError('F report does not establish accepted raw boundary')
            if mixed:
                if f.get('fermion_field_absent') is not True or not all(f.get(k) is True for k in ('x_scalar_present','y_scalar_present')):
                    raise ValueError('F report does not retain both scalar multiplets')
                name=f.get('matched_eft_file')
                if not isinstance(name,str) or Path(name).name!=name or not (d/name).is_file():
                    raise ValueError('Mixed F tree artifact missing')
                row['scalar'][-2]=str(d/name)
            elif f.get('integrated_fields')!=['F'] or f.get('light_bsm_fields')!=['S1','S2']:
                raise ValueError('Wrong F boundary field inventory')
            row['fermion_report_sha256']=sha256(fr.read_bytes()).hexdigest()
            row['scalar_exit']=run(row['scalar'],d/'scalar.log')
            if row['scalar_exit']!=0:raise RuntimeError('S candidate process failed or timed out')
            s=read(sr)
            expected=('ScalarThresholdOneLoopRawSectorsExtractedNoEFT1Running' if mixed else
                      'ExperimentalSplitRealHardScalarCandidateExported' if row['basis']=='self-bilinear'
                      else 'HardScalarCandidateExported')
            if s.get('model' if mixed else 'Model')!=row['model'] or s.get('status' if mixed else 'Status')!=expected:
                raise ValueError('S candidate report status/model mismatch')
            if (mixed and s.get('no_scalar_fields_in_matched_eft') is not True) or (
                    not mixed and s.get('FullSequentialC5Certified') is not False):
                raise ValueError('Unexpected native scalar result flags')
            row.update(status='BothNativeCandidatesExported_NotRenormalisedFullC5',
                       scalar_report_sha256=sha256(sr.read_bytes()).hexdigest())
        except (OSError,ValueError,RuntimeError,KeyError) as exc:
            row.update(status='BlockedNativeStage',reason=str(exc))
        finally:
            results.append(row)
            (d/'batch_status.json').write_text(json.dumps(row,indent=2)+'\n',encoding='utf-8')
    summary={'format':'T3-native-two-threshold-candidate-batch-v1',
        'source_sha256':matching_source_digest(Path(root)/'Lagrangian/matching/Thresholds.wl'),
        'models':results,'full_sequential_C5_certified':False}
    (output/'batch_summary.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
    return summary


if __name__=='__main__':
    import argparse
    from common.T3Model import ALL_MODELS
    parser=argparse.ArgumentParser(description='Native fermion-first candidate batch; no full C5 certification')
    parser.add_argument('--native-batch',required=True,help='all or comma-separated T3 model labels')
    parser.add_argument('--out',required=True,type=Path)
    parser.add_argument('--mixed-inputs',type=Path,help='Folder containing B_-1.json and C_-1.json native inputs')
    parser.add_argument('--limit',type=int,default=300)
    parser.add_argument('--process-timeout',type=int,default=1800)
    parser.add_argument('--executable',default='wolframscript')
    parser.add_argument('--plan',action='store_true',help='Print commands, no execution')
    args=parser.parse_args()
    models=ALL_MODELS if args.native_batch=='all' else args.native_batch.split(',')
    options=dict(mixed_inputs=args.mixed_inputs,limit=args.limit,executable=args.executable)
    if args.plan:
        print(json.dumps(native_batch_plan(PROJECT_ROOT,models,args.out,**options),indent=2))
    else:
        result=execute_native_batch(PROJECT_ROOT,models,args.out,process_timeout=args.process_timeout,**options)
        print(json.dumps({m['model']:m['status'] for m in result['models']},indent=2))
        raise SystemExit(0 if all(m['status'].startswith('BothNativeCandidates') for m in result['models']) else 2)
