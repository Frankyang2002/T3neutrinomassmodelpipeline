# Numerical consolidation phase 4: flat solver package (historical)

Current paths and verification: [organised numerical package](NUMERICAL_ORGANISED_LAYOUT.md). The flat layout below describes the preceding release.

The sequence is UV -> integrate out all fermions -> scalar EFT ->
integrate out all scalars at one common threshold -> SMEFT.

## Current file ownership

| File (relative to Numerical/) | Responsibility |
| --- | --- |
| Running.py | Sole log-scale IVP backend; RGBeta expression evaluation; UV and scalar-EFT renormalisable running; distinct restricted Cartesian beta functions |
| State.py | Model-aware running states, couplings and vector packing |
| Wilson.py | Explicit complex/real-linear anomalous dimension evolution, master-tensor beta and restricted light-field evolution |
| Pipeline.py | Common threshold boundary projection, full sequential controller, saved endpoint driver, compact input preparation, general RGBeta running and explicit-kernel input |
| FermionMatching.py | Restricted tree and triangle matching, formal-source embedding, explicit finite-boundary provenance checks |
| ScalarMatching.py | Simultaneous real-scalar finite bubble matching with inherited Weinberg coefficient and explicit power counting |
| MassBasis.py | Scalar mass Hessians, mixed/self-bilinear rotations and heavy-fermion matrix diagonalisation |
| SMEFT.py | SM and Weinberg beta/evolution |
| Neutrinos.py | Charged-lepton basis, Majorana mass, Takagi and observables |
| SourceAdapters.py | Ordered Matchete LLSS components, source coupling maps, native C5 evaluation and numerical flavour handoff |
| EvaluateC5.wl | Text/InputForm coefficient evaluation and decomposition into Yukawa channels |
| EvaluateNativeC5.wl | Matchete WXF coefficient evaluation, index/pole validation |
| Scan.py | Repeated point evaluation, bounded scans, Sobol benchmark selection/sensitivity |
| Fit.py | Oscillation objective and numerical optimiser |
| Config.py | Persistent model config bookkeeping |
| __init__.py | Package marker |

Core functions are not newly derived matching expressions. The generic
RGBeta source-driven route and compact Cartesian route retain their different
physics assumptions. They use the same IVP backend. Explicit and master-tensor
Wilson-coordinate evolution likewise retains the correct coordinate and
conjugation conventions. Both scalars are removed together.

The two WL evaluators have distinct input formats and validation logic; without
a native kernel test they are not replaced by one unverified converter. The
A(-2)-only provisional matching CLI is retired; the general flavour/source
evaluators remain. Unique mixing maps and finite source checks are not deleted.

## Relocated data, examples and validation

- `benchmarks/fitted_reference/`: all 16 frozen JSON inputs are byte-for-byte
  unchanged; their manifest contains updated path pointers and original hashes.
  Individually hash-checked files are kept instead of rewriting the values into
  a new single JSON and breaking existing exact-input consumers.
- `configs/numerical_generated/`: all 16 previous generated model configurations
  retain their exact bytes. They differ from both the frozen references and the
  pre-existing `configs/generated_models/`; neither set is overwritten.
- `configs/numerical_studies/`: three historical scenario inputs.
- `examples/NumericalDemo.py`, `examples/numerical_example.json`: synthetic
  fixtures and portable demo generation, outside production engine functions.
- `validation/direct_one_loop/`: exact independent loop core and comparison;
  the charge-audit paths are updated and the existing certification caveats remain.
- `Reports/NumericalResults.py`: reporting orchestration and plotting adapter.
- `studies/analysis/YukawaGrouping.py`: optional fitted-input grouping, since
  the existing full-study command still invokes it.
- `common/T3Model.py`: ordinary catalogue and quadratic sectors alongside the
  representation registry.

Relative scan target and Sobol cache/config paths now resolve at the project
root, rather than accidentally under Numerical/. Existing frozen input files
and archived output hashes are not silently rebased. Some historical
source-signature checks may require re-exporting original native source
artifacts after refactoring. Nothing here claims a complete physical one-loop
EFT.

## Size and assessment

Numerical/: 88 -> 16 non-cache files, 44 -> 14 Python files, approximately
921 -> 550 kB of all non-cache file bytes. This is consolidation and relocating
non-engine inputs, not 72 physical algorithms deleted. Across the repository
(excluding cache, audit and output), Python file count falls from 1,279 to
1,258. The largest remaining files are Scan.py, SourceAdapters.py and
Pipeline.py. They combine several genuinely different tasks or conditional
source contracts. A further reduction should audit and unify those contracts,
not simply combine more files. RGE/ is the next candidate for source-level
consolidation once the symbolic matching conventions have been resolved.

The exact old source paths, original byte hashes and new locations are in
[NUMERICAL_FINAL_MOVES.json](NUMERICAL_FINAL_MOVES.json). The cumulative ZIP
installer checks original/earlier cleanup hashes and performs both writes and
deletions. No GitHub operation is performed.

## Checks

Run from the existing checkout:
```powershell
python -m unittest tests.test_final_numerical_layout tests.test_numerical_consolidation tests.test_numerical_retirement tests.test_unified_numerical_engine
$env:OPENBLAS_NUM_THREADS = "1"
python solve.py --uv-demo all --compare --summary-only --out runs/numerical_flat_check
python pipeline.py scan --help
python pipeline.py fit --help
```

All 16 synthetic UV benchmark CSV rows (both improved and strict) exactly
match phase 3; all 16 nonzero synthetic source RGBeta UV+EFT1 trajectories
also match the previous baseline exactly. The isolated portable zipapp
successfully executes a mixed B(-1) point. All frozen input checks pass.
The selected regression suite contains 370 cases: 366 passed, 3 skipped, and
1 blocked by the same pre-existing A(-4) source digest mismatch in
Lagrangian/interactions/T3Topology.wl. The 13 focused numerical tests also
pass after installation over both original main and the preceding cleanup.
No native Mathematica/Matchete/RGBeta matching was run, and the complete
pytest suite was unavailable in this environment. The archived source-checksum
error is not overridden.

## Source-only installation

The cumulative installer previews and removes existing project-owned
`__pycache__/*.pyc`, orphan `.pyc` and `.pyo` files, and all empty project
directories (including recursively empty parent directories) when invoked with `--apply`. It does not traverse Git metadata,
virtual environments, environment directories, nested Git repositories, or symlink/junction targets. Directories containing any file (including .gitkeep) are preserved.
It never installs compiled Python modules. Both main entry points
(`solve.py`, `pipeline.py`) disable bytecode writes and propagate
`PYTHONDONTWRITEBYTECODE=1` to subprocesses during normal CLI use. No
numerical formula or algorithm has changed in this source-only update.

For other Python commands, set the following variable in PowerShell before
running tests or importing the project in an interactive session:

```powershell
$env:PYTHONDONTWRITEBYTECODE = "1"
python -B -m unittest tests.test_final_numerical_layout
```

Python's `-B` flag prevents creation of new caches, but does not prohibit
reading caches that already exist. Thus apply the installer to remove them
first. Third-party Python packages in your virtual environment may have their
own normal bytecode caches; this is not compiled-only T3 source.
