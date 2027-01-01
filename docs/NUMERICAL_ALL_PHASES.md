# Numerical consolidation — four phases

Historical release. Superseded by [common in-memory execution](NUMERICAL_FINAL_EXECUTION.md); the file count, temporary-file scan route and benchmark limitations below describe that release.

Based on the all-phase Lagrangian physics release. Required physics order:
UV -> all fermions out at MF -> scalar EFT1 -> all scalars out at MS -> SMEFT.
No new physical matching certification is claimed.

## Ownership and size

Numerical: 75 -> 44 source files (25,840 -> 15,977 lines), including
initialisers. The 30 historical conditional files were not default solver
dependencies; 29 remain independent validation/reference workflows under
validation/rge/numerical_reference and validation/matching/numerical_reference.
The single-caller frozen-background pilot was merged into its coupled-UV
reference. ConditionalReferenceInputs also moved to validation. The
relocation ledger records exact original hashes and replacements.
Whole active project Python/Wolfram source count is 723 -> 725: this is
mainly production ownership simplification, not wholesale project deletion.
The retained references are still conditional; they are not production.
Historical source archives are optional and not installed.

- Pipeline.py: common scheduler, explicit Cartesian calculation interface,
  RGBeta/source-C5 compatibility and matched SMEFT continuation.
- matching/CartesianBoundary.py: internal Cartesian UV/MF/MS handoff
  preparation; matching physics and beta functions still owned by their
  respective modules. No new IVP.
- sources/Endpoint.py: prepare/read saved boundary, validate identities,
  scalar matching dispatch, SMEFT continuation, report/NPZ serialization.
- running/Cartesian.py: Cartesian beta functions and running;
  Lagrangian/model/CartesianInvariants.py: representation tensor construction
  and general scalar invariant basis (same functions, same coordinate order).
- running/SourceWilson.py: explicit source gamma complex/real-linear
  transport and input contracts; running/Wilson.py: canonical tensor
  evolution. Both use running/IVP.py.
- matching/mass_basis/ScalarMassBasis.py: numerical scalar mass calculation;
  sources/ScalarBasis.py: native component transport and interpretation.
  Both existing source conventions remain distinct.
- optimisation/Residuals.py: bounded fit parameter types and residual recorder;
  Fit.py: sensitivity-screened optimisation, Scan.py: common point evaluator,
  ScanConfig.py: validated bound parameters. Existing source-based benchmark
  search remains; Cartesian and source-based predictions are not interchangeable.
- Neutrinos.py owns numeric mass and observable calculations;
  LowEnergyNeutrino.py owns legacy symbolic low-energy stage and symbolic
  mass construction. The numerical stage remains importable without symbolic
  mass conversion. Reports/BenchmarkSensitivity.py and Reports/YukawaGrouping.py
  own ancillary analysis; historical full-study command retained.

The two Mathematica coefficient evaluators and native coefficient families
remain separate because their input contracts are distinct; combining them
without live native validation would be unsafe. Heavy positive Takagi and
rank-deficient light Takagi remain separate. The main benchmark search still
uses source-based input and is not a demonstrated Cartesian benchmark fit.

## Common scan and fit: explicit Cartesian backend

Use examples/cartesian_scan.json (synthetic A(-4) demo, not physical fit).
The config uses backend: cartesian, a full compact UV or MF input as
base_state, files.oscillation_target, scales.mu_low_gev, numerical.mode,
and the existing scan bindings and output schema. Source backend is the
default and still uses the original RGBeta and C5 inputs. Bind dotted
scalar coordinates, e.g. Y.real.0.0.0 or quartic_basis_coefficients.HHSS.0.
Finite LLSS sources are point-bound and cannot be reused across a scan.
The actual same threshold calculation is run for every point, with
temporary saved boundaries and output discarded after computing residuals.
Results for Cartesian scans/fits explicitly label their conditional scope.
This is not a claim that all 16 models fit observed neutrino parameters.

    python -B -m Numerical.optimisation.Scan examples/cartesian_scan.json
    python -B -m Numerical.optimisation.Fit examples/cartesian_scan.json --seed-result output/cartesian_scan_demo/scan.json --active-count 1 --max-nfev 2 --output output/cartesian_scan_demo/fit.json

The two-point synthetic scan completed and short fit reduced chi-square
from 41774.48 to 26132.43; the latter is not an acceptable physical fit.

## Checks

All16 general-quartic UV demos reproduced previous masses exactly.
Strict vs leading-power direct triangle relative residual <= 9.81e-15.
The portable source-only Python app ran A(-4) with the new representation
Broad unittest run: 605 tests, 600 pass, 4 skip, 1 pre-existing A(-4) source fingerprint error.
module. There is one SciPy solve_ivp implementation. No compiled bytecode.
Native Wolfram/Matchete not available here; existing A(-4) fingerprint gate
must not be bypassed. Full pytest requires installing dependencies.
