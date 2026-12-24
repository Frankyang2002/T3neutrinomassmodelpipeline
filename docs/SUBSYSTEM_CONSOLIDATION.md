# Parallel T3 / LO subsystem consolidation

The primary calculation is UV -> integrate out all fermions -> scalar EFT1
-> integrate out all scalars -> SMEFT. Neither historical subsystem was
imported directly by the maintained Lagrangian/RGE/Numerical/core pipeline
sources. Some older research, studies and validation depend on their shared
source adapters and independent computations, however.

## What changed

75 former paths are retired, including 67 executable source/test files
and eight historical LO benchmark inputs/documentation files. The whole
LO benchmark directory (A(-4) Batch 1/3–7) is now archival. The staged
parallel B/C handoff, census and rough-workflow checkpoint launchers,
old all-16 Batch 2/6/7/8 benchmark drivers, and historical LO workstream
report/orchestration drivers have also been retired. Full per-path reasons,
former SHA256 and archive paths are recorded in SUBSYSTEM_RETIREMENTS.json.
The outer distribution contains T3_Retired_Subsystem_Sources.zip, which is
not copied into the active repository by the installer. Its original paths
and bytes have been verified. Historical campaign/test regeneration requires
restoring the archive to an old checkout and providing its native/saved
inputs. Original output directories and fitted inputs have not been changed.

Research: 662 -> 600 source files. Parallel T3: 122 -> 86. LO certification:
88 -> 67. Active repository total: 1315 -> 1249 source files (net -66,
including one additional test). Source lines: 315044 -> 304106 (net -10938).
Counts include Python, Wolfram, PowerShell and shell source, excluding audit,
output, VCS and bytecode caches.

The main numerical kernels are unchanged. The retained research Wilson ADM
adapter formerly mirrored the canonical matrix-free beta formulas and could
silently use the mirror when imports failed. It now calls only the existing
Numerical/running/WilsonBeta.py kernels (all three variants), with the existing
validation and return metadata. Explicit old prefer_repo=False is no longer
supported. Each candidate retains its old convention/status; removing the
duplicate fallback does not certify any candidate. The old adapter source is
in the external archive.

## What remains and why

| Area | Active role |
| --- | --- |
| parallel_t3/background | Saved native background/source contracts consumed by current conditional calculations |
| parallel_t3/complete | Distinct A(-4)/D(-2) handoffs, conditional native Laurent and tensor checks, and callers' existing fit/reference functions |
| parallel_t3/threshold | Simultaneous scalar matching adapters, finite renormalisable and Coleman-Weinberg reference checks |
| parallel_t3/wilson | Conditional full-pair beta adapter, basis/coordinates, native portal and complex/mixed-mass source maps, independent finite/pole/MSbar checks |
| parallel_t3/workflows | Retained native source export/independent audit commands and explicit source-audited comparison |
| lo_certification/couplings | Independent source CG/HHSS normalisation, basis and quartic inventory checks |
| lo_certification/direct_uv | Independent direct-UV p=0 amplitude and native operator/phase checks |
| lo_certification/physical_normalisation, spinor | Independent source and algebraic witnesses for Weyl/spinor, gauge generators, native LLHH and soft CT requirements |
| lo_certification/completeness | Remaining independent source and hard-matching reference functions |

Distinct source-bound algorithms remain, along with dependency-linked tests
and retained native source export routines. These folders are not separate
production pipelines, and their conditional results cannot be promoted into a
certified physical calculation. Remaining names/paths were intentionally
preserved because older native source hashes and multiple research callers
refer to them.

The archived paths had no source dependency from the retained code after
explicitly removing the historical final-report test and LO benchmark CLI
routing test. The test source is included in the external archive. The
general tests and all independent physics references remain. Static local
imports, explicit filenames, and source strings were inspected; dynamic
dependencies on historical generated evidence must still be treated as
archived rather than guaranteed live. No source-pinned artifacts are silently
rewritten or accepted after source changes.

## Commands

Use the current root entrypoints:
    python -B pipeline.py --help
    python -B solve.py --help
    python -B solve.py --uv-demo all --summary-only --out output/subsystem_smoke
    python -B -m unittest tests.python.test_subsystem_consolidation

The UV demo is synthetic, not complete physical matching. Retained
independent source-checked workflows are indexed in WORKFLOW_INDEX.md.

## Verification of this consolidation

- 21 focused unittest cases passed, including all three canonical ADM variants.
- Six retained layout assertions passed.
- The broad unittest selection ran 586 cases: 582 passed, three skipped,
  and one known pre-existing A(-4) handoff error due to the stale
  Lagrangian/interactions/T3Topology.wl source hash in saved evidence.
- The synthetic all-16 UV demo ran before and after this change; summary.csv
  is byte-for-byte identical.
- Eleven archived historical pytest report assertions and one old LO routing
  unittest were retired with their workflows and preserved in the optional
  source archive. They are not claimed to have passed.
- Native Wolfram/Matchete calculations and pytest were not available in this
  environment. This checks the cleanup, not new physics certification.
