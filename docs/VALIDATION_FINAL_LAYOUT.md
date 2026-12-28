# Consolidated validation and conditional reference ownership

The production EFT order remains UV -> remove all fermions -> EFT1 with both
BSM scalars -> remove all scalars -> SMEFT. This is a source-maintenance change,
not a new physical one-loop result or an inter-package convention certificate.

## Counts

Counts include executable Python, Wolfram, PowerShell and shell source files
(including tests), excluding runtime output and dependency environments.

| Area | Previous | Current |
| --- | ---: | ---: |
| validation/matching | 155 | 144 |
| validation/rge | 152 | 149 |
| validation/normalisation and validation/group_factors | 70 | 72 (conventions) |
| validation/provisional | 45 | 0 |
| validation/diagnostics | 18 | 0 |
| validation/lagrangian | 28 | 26 |
| validation/direct_one_loop | 6 | 13 |
| validation/backends | 2 | 0 |
| validation root | 6 | 1 |
| **Validation total** | **482** | **405** |
| **Repository executable sources** | **852** | **823** |
| **Executable source lines** | **222422** | **215993** |

The difference between validation and total counts is important: real
numerical, source construction and reporting functions now belong to their
owners, not a deleted calculation. The 29-file net reduction includes removal
of alternative model-specific pipeline commands and campaign-specific fitting
drivers. It is not a claim that 405 independent validation files are minimal.

## Maintained structure

- validation/lagrangian: independent operator and native gauge/CG audits.
  The quadratic inventory used by construction now lives in
  Lagrangian/model/SymbolicStudy.py (independent quadratic audit).
- validation/matching: independent threshold, scalar, fixed-order and
  conditional amplitude references. NativeExpressionChecks.py owns the
  common lexical parsing and radial integral primitives, shared by other
  model checks; the remaining A(-4)-specific hard/soft witness is explicitly
  conditional and retains its original source/pole gates.
- validation/rge: independent beta, Wilson, source-response and convergence
  checks. IntermediateEFTValidation.py contains the dispatch plus the sole
  post-production scalar-only interval check; it does not build the
  authoritative EFT result.
- validation/conventions: independent group theory, coupling-map,
  spinor/real-basis and normalisation references, organised by responsibility.
- validation/direct_one_loop: unchanged independent UV self-energy core and
  comparison, with source charge/multiplicity/covariance audit helpers.

## New ownership and removals

- RGE/running/intermediate/Aminus4EFT1Couplings.py constructs the actual
  explicit 17-key RGBeta-frame EFT1 tensors. It remains an A(-4) native
  reference; a general tensor map for every scalar representation cannot be
  claimed without the native derivation. The Matchete/RGBeta map is unverified.
- RGE/general/wolfram/RGBetaNativeAccess.wl and
  Lagrangian/matching/native/DirectMassBasisReference.wl now reside with the
  actual native implementation. The structural matching-source parity test
  compares the reconstructed native program to its original digest.
- Lagrangian/matching/native/conditional/RunGeneralDMinus2*.py retains the
  distinct phase-resolved D(-2) stage functionality under native matching.
  The original gates and unique stage outputs are not replaced by a guess at
  general self-bilinear matching.
- Numerical/sources/ConditionalReferenceInputs.py preserves the source
  identity, availability and flavour completeness checks of the former
  all16 one-scale fitter, without the obsolete alternate fit/search CLI.
- Numerical/optimisation/conditional/RoughEvaluation.py preserves the
  same-point conditional evaluator, benchmark loading, portal/projection
  policy and native preflight used in the LLSS ablation. The old rough
  Sobol/multistart and warm-start campaign CLIs are retired, not rerun.
  They can be recovered from the optional original-source archive.
  Normal production fitting remains in Numerical/optimisation/Fit.py.
- Numerical/running/conditional/SimultaneousEFT1.py and the mixed and
  coupled numerical routes use the shared Numerical/running/IVP.py
  integration function with unchanged initial conditions, RHS, tolerances,
  and solver options. The nonmixed route is still 14-model; the separately
  source-gated mixed path is not claimed physically equivalent. All
  conditional routines are opt-in (not imported by the default Numerical
  core, as checked by the structural test).
- Reporting diagnostics live in Reports/diagnostics; the selected
  B-specific exploratory forensic pipeline and its standalone comparisons
  are archived. Of the 7 formerly retained validation-only inputs, 3 now live beside their
  owning matching workflows and 4 are archived; see BENCHMARK_LAYOUT.md. The smoke C5 regression command lives in
  tests/run_regression.py.
- Removed the historical class A/B/C/D/E conditional end-to-end dispatch
  family, including the old RunT3All16UVToSMEFT command. Its native source
  independent fixed-order, RGE and tensor kernels remain. This is deliberate
  retirement of a separate historical workflow, not a claim that production
  newly implements its full conditional model coverage.
- Retained mixed experimental source-chain dependencies because the
  independent mixed direct-vs-sequential audit consumes them dynamically;
  these now reside under matching/conditional/mixed_reference, with all
  original source gating. Saved source-pinned artifacts may become stale.

## Verification and limitations

The eligible 585-case Python unittest suite before the extra inventory
assertion matches the prior revision: 581 passed, 3 skipped, 1 known
A(-4) source digest error for Lagrangian/interactions/T3Topology.wl.
The source hash gate was not bypassed. An additional parameterised all-16
inventory and SU(2) weight trace test passes; the simultaneous EFT1 analytic
toy self-test passes. With the same --uv-demo all --compare --summary-only
command, all 16 synthetic JSON and CSV summaries are byte-identical to a fresh
run of the previous revision. JSON SHA-256:
822e1d50c5c9c3c68c8fc14dbb9f87af9c1f09ce9cee0da6bae5f03891277238.

No native Wolfram, Matchete or RGBeta recalculation was possible here and
pytest was unavailable. No physical certificate, numerical matched output,
or cached provenance has been edited to assert new success. Remaining
conditional numerical/reference routines preserve their original explicit
limitations. Full native physics equivalence and further genuinely unified
matching/ADM derivations remain unresolved.

See VALIDATION_FINAL_RETIREMENTS.json for all individual path moves and
deletions with original SHA-256. The optional nested retired-source ZIP stores
the original versions of all removed/changed maintained source files; it is
not installed. Runtime output paths and user data are preserved.
