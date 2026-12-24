# Removal of the top-level research directory

The active calculation has a single intended sequence: UV -> integrate out all
BSM fermions -> scalar EFT and RGE evolution -> integrate out all BSM scalars
together -> SMEFT -> neutrino observables.

## Decision

Research was a historical collection, not a dependency of the synthetic default
solver. The 600 source files were checked for local imports, explicit source
paths, and references from retained executable tests, validations, reports and
studies. Native source exports and selected independent direct-UV, spinor,
counterterm and pole checks were retained even when not called directly.
Of the former 600 source files, 176 are retired and 424 are relocated or merged.
Three obsolete one-time pruning tools and their accompanying README were also
archived; the new layout regression did not need them. See
FORMER_RESEARCH_SOURCES.json for every original path, original SHA-256, and
current replacement (null if archived).

The retained source ownership is:

| Location | Former research sources | Responsibility |
| --- | ---: | --- |
| validation | 306 | Independent references, source-contract and conditional calculations (including provisional dependencies) |
| studies/analysis | 82 | Retained optional numerical comparisons and fitted-reference workflow dependencies |
| Lagrangian/matching/native | 23 | Optional native Matchete source export/probe routines |
| RGE/general/wolfram | 12 | Optional native RGE tensor export/probe routines |
| common/T3Model.py | 1 merged | Output label formats, sharing one canonical dimension registry |

The old experimental modules needed by retained tests/validation are still
explicitly provisional under validation/provisional. The mixed, source-audited,
and independent reference calculations have not been promoted to the core
implementation. The primary solver's numerical algorithms are unchanged.
This avoids duplicating the production pipeline in another top-level package.

All former source files, including moved originals, accompanying research
documents, original evidence JSON and original external source files edited
during the relocation, are preserved in T3_Former_Research_Sources.zip.
The cumulative installer does **not** install that archive or the preceding
T3_Retired_Subsystem_Sources.zip. It deletes known source paths using reviewed
hashes and automatically prunes empty project directories and Python caches.
Unknown files are not silently deleted. No GitHub operations are performed.

## Reproducibility boundary

Do not interpret the move as a physics certification. Saved native outputs
and hash ledgers retain their original bytes and paths. Older source-pinned
evidence may require regeneration or the original checkout and archive;
source gates are not relaxed and old expected hashes are not rewritten.
Historical docs still describe the original implementation locations.
The preserved source archives are for research recovery, not an additional
maintained execution path. The current workflow index points to retained commands.

## Verification

The repository now contains 1,070 active source files versus 1,249 before,
and 274,436 source lines versus 304,106. Counts exclude output, audit,
VCS and bytecode caches.

- All-16 model inventory and symbolic source self-test passed.
- Synthetic all-16 UV-to-low-energy demo summary.csv is byte-for-byte identical
  before and after this change (SHA-256 ac62a3b2512cca17eb61f9def44f835f313ee44a4a323f5b0d611c0ae6d4e117).
- Fitting and scan CLI initialization passed, not an actual fit/scan.
- Six routing/layout and saved-input hash assertions passed.
- All 31 targeted unittest cases passed on both installation paths
  (previous compact revision and original main snapshot).
- Broad unittest suite: 589 run, 585 passed, 3 skipped, 1 pre-existing
  A(-4) source-hash error (Lagrangian/interactions/T3Topology.wl).
  The same selection before the change had 586 cases with the same error
  and three skips. No test assertions for independent physics were relaxed.
- The archive contains the exact byte-verified original research directory
  (720 files); the installer leaves no research directory, no project
  bytecode and no empty project directories on these tested revisions.
- Native Wolfram/Matchete calculations, complete fits and full pytest were
  not executed; the required native tools and pytest are not installed here.
