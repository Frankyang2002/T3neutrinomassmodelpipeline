# Unified numerical engine (phase 2)

**Current paths:** see [organised numerical layout](NUMERICAL_ORGANISED_LAYOUT.md). The following descriptions and source paths are historical.

See [phase 3 research cleanup](NUMERICAL_RETIREMENT.md) for subsequent retirements, matching consolidation and updated verification.

## Design

The numerical solver has three running segments and two common matching
thresholds, in the order UV -> all fermions -> scalar EFT -> all scalars -> SMEFT.
All maintained numerical ODE routines in Numerical use Numerical.RGE.integrate_log_ivp.
RHS functions remain responsible for their beta functions and loop conventions.
The common solver does not change tolerances, interpolate matched thresholds, or
certify a beta function.

| File | Function |
| --- | --- |
| Numerical/RGE.py | One IVP backend in log(mu), scale checks and sampling |
| Numerical/State.py | Model-dependent layout, validated UV/EFT1 states, packing/unpacking |
| Numerical/BetaFunctions.py | Evaluate and validate source RGBeta exports |
| Numerical/Running.py | Renormalisable UV and scalar-EFT running |
| Numerical/Pipeline.py | Sequential workflow and manifest endpoint handoff |
| Numerical/Thresholds.py | Renormalisable boundary projections and threshold diagnostics |
| Numerical/UV.py | Restricted Cartesian UV beta/triangle implementation (compact demo) |
| Numerical/FermionBoundary.py | Compact fermion matching, scalar and restricted EFT1 background flow |
| Numerical/ScalarEFT.py | Complete tensor coordinates and conditional seven-term Wilson evolution |
| Numerical/Wilson.py | Explicit complex/real-linear gamma evolution, including conjugate(C) |
| Numerical/ScalarMatching.py | Simultaneous real-scalar bubble, exact power-counting inputs |
| Numerical/MassBasis.py | Compact and general real Hessian/mixed/self-bilinear rotations |
| Numerical/SMEFT.py | Numerical SMEFT beta, endpoint and saved trajectory |
| Numerical/Neutrinos.py | C5 -> m_nu, charged-lepton basis, Takagi, neutrino observables |
| Numerical/Catalogue.py | Ordinary 16-model assignments, derived from common/T3Model.py |
| Numerical/Fixtures.py | Synthetic fixture construction for the portable solver |

The main package also retains small distinct subdirectories for fitting,
native matching/handoff, source basis translation, direct-loop checks, JSON
inputs, benchmark data, and the main pipeline's report/configuration adapters.
These are not competing IVP engines.

The old t3 namespace has one compatibility alias file; its implementation and
example JSON now live in Numerical. Use Numerical paths in new code. The
portable zipapp contains only the maintained modules and required dependencies.

## Source-driven sequential controller

`Numerical.Pipeline.run_sequential` integrates UV and post-F RGBeta states,
runs the existing seven-term master Wilson tensor RGE on explicit EFT1
coupling samples, matches the full real scalar set with the existing common
bubble kernel, and evolves SMEFT before Takagi diagonalisation. It accepts
explicit F-boundary, EFT1-coupling-tensor and scalar-background source adapters.

The matching and coupling basis dictionaries are *required* inputs. This is an
actual numerical controller, not a replacement derivation of Matchete's native
matching or the anomalous dimensions. It supports the ordinary two-scalar
catalogue. The current scalar loop calculation is a conditional quartic-pair
contribution, so the result is always labelled
`conditional_source_driven_not_full_one_loop_certified`. It does not advertise
a fully renormalised general one-loop 16-model result. Strict one-loop endpoint
matching remains available through run_case with its explicit truncated inputs.

The existing `solve.py` CLI continues to expose the restricted Cartesian demo,
real inputs and precomputed EW-symmetric Wilson/background endpoints.
`pipeline.py` continues the existing symbolic/source workflow.
They share numerical state, beta and matching implementations where conventions
agree. The compact Cartesian UV beta is not silently substituted for the more
general RGBeta source.

## Ownership and reductions

Phase 1 had 522 non-cache files under Numerical (358 Python). Phase 2 has
88 non-cache files under Numerical (44 Python), of which 16 Python
implementation modules are at the root (plus the package initializer).
The reduction in this directory includes relocation: 436 historical or
conditional files are now under research, along with research namespace
initializers. These directories were not in the static import closures of
either the compact solve.py command or the normal pipeline.py entry point.
Ordered tensor translation remains in the production basis directory because
the explicit Wilson engine uses it.

The actual deleted duplicate algorithms include state/vector layout modules,
SMEFT beta/evolution copies, numerical observable and mass conversions,
duplicate compact/parallel scalar models, fixtures and scalar matching, and
duplicate catalogue definitions. See NUMERICAL_ENGINE_MOVES.json and
NUMERICAL_RESEARCH_MOVES.json for the exact source locations. Historical
studies with unique physics or provenance have *not* been deleted.
This is a smaller and independent production numerical package, not a claim
that the whole repository has been reduced by 436 files. Additional deletion
of historical research would require a decision about the unique studies and
reproducibility that should be discarded.

Historical output manifests and certified source hashes were not rebased.
Some archived runs may fail closed when checking the original source paths or
digests after the migration. Do not interpret the changed fingerprints as
new physics validation.

## Verification

- 16/16 synthetic nonzero RGBeta UV and scalar-EFT trajectories exactly
  identical to phase 1 (same state, grid and solver evaluation counts).
- 16/16 compact UV examples and strict-comparison CSV summaries byte-identical
  with the same BLAS thread settings.
- Portable built zipapp executes a mixed-model UV demo outside the repository.
- New sequential source-driven regression executes nonzero master Wilson
  evolution, simultaneous eight-component scalar threshold and SMEFT.
- 363 unittest tests run: 359 pass, 3 skips, 1 pre-existing A(-4) archived
  Lagrangian-signature error. The preceding tree has the identical blocked
  test (361 total, 357 passes, 3 skips, 1 error). No hash gate bypassed.
- No fresh Wolfram/Matchete/RGBeta calculation or full native one-loop
  certification performed. pytest is unavailable in the packaging environment.

Run from the project root:
```powershell
python -m unittest tests.test_numerical_consolidation tests.test_unified_numerical_engine
python solve.py --uv-demo all --compare --summary-only --out output/numerical_unified_check
```
