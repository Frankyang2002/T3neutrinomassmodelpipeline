# Research and validation consolidation

This follows the no-scripts and streamlined-workflows revisions. No core
physical equations were replaced. All fermions leave the UV together, then
both BSM scalars leave the intermediate EFT together before SMEFT.

## Actual changes

32 previous paths are deleted: 8 redundant execution files consolidated
into 3, 7 standalone validation tests relocated into tests/python, and 17
historical campaign-specific drivers retired. The exact former paths,
source hashes, reasons, replacement paths and commands are listed in
RESEARCH_CLEANUP_RETIREMENTS.json. Historical saved numerical outputs are
untouched; retired historical campaign commands and resume histories are
not reproduced by the new primary solver.

- research/parallel_t3/workflows/RunSourceAuditedBenchmark.py takes an
  explicit mode, source-audited or hard-triangle. It preserves the distinct
  zero versus required hard C5 boundary, original summary format and run
  IDs, source checking, physical classification and original scalar
  threshold labels. It does not pretend that one triangle completes the
  fermion hard one-loop matching.
- validation/matching/ReviewNativeMajoranaLoop.py takes an explicit B_-1 or
  C_-1 model; the common full four-index portal identity and independent
  Feynman parameter integral are shared. C_-1 still requires the triplet
  generator metric witness, neutral Cartesian axis and triplet CG values;
  B_-1 uses its original singlet vertices. Native witness format, frozen
  benchmark selection and output record format are unchanged for each.
- research/lo_certification/benchmark/__main__.py selects stages 4, 5, 6
  and 7; the four underlying benchmark calculation modules and archived
  evidence dependencies remain unchanged.
- Seven former validation scripts become tests, including all 16
  fitted-reference structural boundary checks, the normalisation audit
  (including its coupled IVP regression), synthetic UV completion, cached
  scalar Wilson, master Wilson ODE and the extended C5 tests. Standalone
  self-test flags on the two existing extended C5 workflows still invoke the
  test implementation under its new path.

## Example commands from the repository root

    python -B -m research.parallel_t3.workflows.RunSourceAuditedBenchmark --mode source-audited --help
    python -B -m research.parallel_t3.workflows.RunSourceAuditedBenchmark --mode hard-triangle --help
    python -B -m validation.matching.ReviewNativeMajoranaLoop --model B_-1 --help
    python -B -m validation.matching.ReviewNativeMajoranaLoop --model C_-1 --help
    python -B -m research.lo_certification.benchmark 4 --check-only
    python -B -m research.lo_certification.benchmark 7 --help
    python -B -m unittest tests.python.test_research_consolidation tests.python.test_fitted_reference_boundaries

The LO stages require the original generated native/source artifacts;
a missing source is a blocker, not a reason to synthesize a physical result.

## Remaining research code and dependency audit

The two folders contain 862 Python/Wolfram/PowerShell source files versus
891 previously. Research: 679 -> 662; validation: 212 -> 200.
Research + validation source lines: 207454 -> 201009. Eight new test source
files include the seven relocated tests and six new consolidation checks.
The all-source static reachability audit, with each remaining path, source
line count and incoming references, is in RESEARCH_DEPENDENCY_AUDIT.json.
Precedence: core-linked 76, test-linked (not core) 285, other-workflow-linked
(not core/test) 52, research-only or standalone 449.

Core roots intentionally include all source files under Lagrangian, RGE,
Numerical, model, common, physics and t3, plus root pipeline, solve and
full16_symbolic. Other roots include Reports, studies, tools and examples.
Local import and literal filename analysis misses dynamically assembled
paths, and a conditional/import-only edge need not imply runtime use in the
default solver. Thus these counts are candidates for scientific review,
not proof of safe deletion. A particularly worthwhile next decision is
whether to preserve the whole staged parallel_t3 and LO certification
experiments in the active repository, or archive self-contained branches
outside it. The old A(-4)-specific simultaneous IVP remains because
a historical source-exact LLSS report calls that distinct implementation.

## Verification

The new independent Majorana evaluator matched both original functions
exactly on the existing frozen reference inputs across both portal
assignments and both heavy mass assumptions (8 comparisons). Synthetic
native-shaped CG fixtures additionally verify the portal identity gates
and triplet-only mass/neutral-axis guards. New tests exercise explicit
benchmark mode selection, hard boundary injection, resume isolation,
and stage-specific benchmark CLI routing. No new native Matchete or RGBeta
source evidence was generated. The all-16 synthetic UV demo summary CSV
is byte-identical to the previous revision.

The existing fail-closed A(-4) Class-A CG source fingerprint mismatch is
not repaired by changing stored hashes. The real native evidence required
by some old standalone workflows is absent. No GitHub changes are made.

The repeated Python unittest selection ran 585 cases: 581 passed, 3 skipped,
and the same existing A(-4) source-hash error as the 561-case baseline.
No new failures. All six main-layout assertions also passed directly.
Wolfram/Matchete/RGBeta and pytest are unavailable in this execution
environment, so these results establish software parity rather than
full physical certification.
