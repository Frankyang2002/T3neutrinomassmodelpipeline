# Phase 1: common quadratic physics and split-real scalar-threshold candidate

The pipeline order remains UV -> all fermions -> EFT1 -> all scalars -> SMEFT.
The production default is unchanged; the new native split-real continuation
is opt-in and experimental. This phase does not certify a new physical C5.

## General quadratic implementation

All 16 points now use one complex quadratic-tensor construction in
`Numerical/matching/mass_basis/ScalarMassBasis.py`:

  V2 = S† A S + (S^T B S + h.c.)/2,
  A = A†, B = B^T.

For grouped real components S = (x+i y)/sqrt(2),

  H = [[Re(A+B), -Im(A+B)], [Im(A-B), Re(A-B)]].

The interleaved Cartesian Hessian is a permutation of this matrix.
Ordinary fields have B=0. The mixed doublet off-diagonal block is
B12 = mu* epsilon, with B21 = B12^T and epsilon12=+1. The two distinct
existing self-bilinear conventions are explicitly preserved:

- native_cartesian: B_self = -2 mu* I (the native L_int sign);
- spherical_potential: B_self = +2 mu* C (the independent potential
  prototype with invariant spherical metric C).

These are declared conventions, not an inferred RGBeta/Matchete map.
The common Hessian is tested against independently evaluated potentials and
analytic spectra. Self-bilinear masses² are M² +/- 2|mu|; the mixed doublet
spectrum independently agrees with its complex 2x2 diagonalisation. The
legacy split minus/plus coordinate map is not assumed an eigenbasis for
complex mu: `ScalarMassAdapter.physical_eigenbasis()` returns the actual
positive real eigenvalues and orthogonal rotation. Forbidden nonzero
bilinears and nonpositive physical scalar masses are rejected.
The fermion triangle and scalar bubble use the same positive real
mass-eigenbasis routine.

## Native matching improvement

Six models (A_-2, A_+0, D_-2, D_+0, E_-2, E_+0) already had an F-only
native mode whose light scalar fields were split in a real-bilinear phase.
The former ordinary scalar continuation rejected this representation.

- `MassBasis.wl`: provides explicit original-species field group names
  and optional exact CG registry collision validation.
- `MatcheteMatching.wl`: structural scalar polynomial degree includes
  Power[Field[...,Scalar,...],n], not just textual occurrences.
- `EFTExport.wl` and `FermionMatching.wl`: enumerate the actual saved
  split-real LLSS and quartic sectors and their CGs. The Wilson seed retains
  its existing filename. The separate
  `data/eft1_after_F_split_quartic_inventory.json` is intentionally distinct
  from the legacy original-complex-coordinate quartic export. Both new
  inventories bind to the SHA256 of the exact saved F-free tree input.
- `Thresholds.wl` and `ScalarMatching.wl`: the existing native ordinary
  one-eigenvalue-template scalar stage now also has an explicit
  scalar-split-real route, not a duplicate matching algorithm. It
  reconstructs all three physical real/complex scalar multiplets as Heavy,
  checks basis and model provenance from both native stage records, compares
  exact LLSS and quartic seed multisets with the complete tree, restores
  CGs, removes already-integrated F, checks reversible scalar-mass
  promotion and equality of pure heavy quadratic terms to FreeLag,
  and only then attempts CheckLagrangian and Match. The scalar-only
  candidate report has an explicitly experimental status.
- `Runner.py`: select this route only with
  `native_threshold_route(model, "scalar", experimental_split_real=True)`.
  Ordinary/default routes and the special D(-2) phase-resolved WXF route
  retain their separate contracts.

This is an implementation candidate, **not a live-tested native result**.
The split-real F basis is still restricted to the real-bilinear phase;
arbitrary complex native triplet rotations, physical native CG convention
certification, the renormalised hard F boundary, per-heavy-eigenvalue
flavour sum, EFT1 running and complete physical C5 are not newly certified.
The handwritten all16 numerical examples remain synthetic/conditional.

## Local native smoke test

Run from the repository root with licensed Wolfram and Matchete available.
New split-quartic inventories require rerunning the F threshold; old data
cannot silently be used in the experimental route.

```powershell
$env:PYTHONDONTWRITEBYTECODE = "1"
$env:T3_EXPERIMENTAL_GENERAL_FERMIONS = "1"
$env:T3_EXPERIMENTAL_GENERAL_QUARTICS = "1"
$env:T3_EXPERIMENTAL_GENERAL_QUADRATICS = "1"
$env:T3_EXPERIMENTAL_FLAVOR_MASSES = "1"

$f = ".\output\physics_phase1\D_m2_F"
$s = ".\output\physics_phase1\D_m2_S"

wolframscript -file .\Lagrangian\matching\Thresholds.wl fermion $f D_-2 1
if ($LASTEXITCODE -ne 0) { throw "F matching failed" }
wolframscript -file .\Lagrangian\matching\Thresholds.wl scalar-split-real D m2 "$f\data" $s 300 extended
if ($LASTEXITCODE -ne 0) { throw "Experimental S matching failed; inspect input audit and report" }
Get-Content "$s\hard_scalar_report.json"
```

A successful report is `ExperimentalSplitRealHardScalarCandidateExported`;
it must still have FullSequentialC5Certified=false. The failure report and
the input audit indicate which gate prevented matching. Never rewrite a
historical physical certificate to bypass source freshness checks.

Repeat with A_-2 (A m2), A_+0 (A p0), D_+0 (D p0), E_-2 (E m2), E_+0 (E p0)
and unique F/S output directories. The next physics task is the local native
regression against the phase-resolved D(-2) and real-bilinear fixed-order
reference before unblocking this route by default.

## Checks performed without native Mathematica

- 16 models: explicit potential equality, spectra, and mass rotations.
- 16 models: common scalar bubble against independent Feynman-parameter
  quadrature and arbitrary orthogonal real-coordinate changes.
- All 16 previous synthetic running comparisons agree within floating-point
  precision (max fractional mass change 3.06e-16, max absolute PMNS change
  3.33e-16, max strict versus UV leading-power residual 4.38e-16).
- Broad unittest regression: 592 tests, 587 passes, 4 skips (including the
  new inert Wolfram test), 1 existing A(-4) source-fingerprint gate error.
- Matching / numerical / workflow test subset: 38 tests, 37 pass, 1 skip.

No production Lagrangian or Numerical file was added. The existing
historical source fingerprints are preserved in the parity ledger; current
source fingerprints reflect intentional implementation changes.
