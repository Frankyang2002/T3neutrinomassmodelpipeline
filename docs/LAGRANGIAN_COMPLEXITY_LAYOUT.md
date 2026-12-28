# Lagrangian complexity cleanup

The production pipeline remains UV -> integrate out all fermions -> EFT1 ->
integrate out all scalars jointly -> SMEFT. This is a source refactor, not
an extension of the certified physics coverage.

## Size

| Scope | Previous files | Current files |
|---|---:|---:|
| Lagrangian | 33 | 30 |
| Lagrangian/matching/native | 12 | 11 |
| Repository executable sources | 732 | 730 |

Lagrangian has 15,832 -> 13,895 source lines, of which
12,820 -> 12,609 are nonblank. Most line-count reduction is formatting;
two executable files are actually eliminated, and one is relocated.
The substantive changes are the shared inventory and common source/tensor
checks, rather than a change in the mathematical operator basis.

## Ownership

| Path | Responsibility |
|---|---|
| model/T3ModelCatalog.wl | T3 model catalogue |
| model/T3Fields.wl | field and representation registration |
| model/SU2Invariants.wl | independent invariant construction |
| model/LagrangianBuilder.wl | assemble and validate the model Lagrangian |
| model/SymbolicStudy.py | independent scalar inventory, scalar-only and full-general symbolic study and reports |
| interactions/ScalarPotential.wl | scalar masses and interactions |
| interactions/T3Topology.wl | model Yukawa and topology interactions |
| matching/MassBasis.wl | mass rotations, exact coupling and CG transport |
| matching/RunModel.wl | top-level model matching entry |
| matching/RunMatching.wl | common native loading and matching API |
| matching/Thresholds.wl | native basis/stage dispatcher |
| matching/RunThresholdStage.wl | threshold matching CLI |
| matching/Runner.py | Python-native matching orchestration |
| matching/ScalarThresholdMatching.py | resume a saved scalar threshold from the evolved EFT1 |
| matching/coefficients/ | Wilson coefficient extraction, reporting and assembly |
| matching/native/ | backend execution, thresholds, EFT export and basis-specific stage computations |

All paths in this table are relative to Lagrangian. Three paths leave
Lagrangian: QuadraticInventory.py merges into ScalarInventory.py;
TreeWilsonContraction.wl becomes local to the sole partial hard/soft
validation consumer; ExportUVCGRegistry.wl moves to group-factor validation.
The latter retains the independent native CG exporter (with the corrected
project-root path). The independent quadratic enumeration is still
available through `python -B -m Lagrangian.model.SymbolicStudy --quadratic-audit`.
The previous report schemas and the independent audits are preserved.

MassBasis.wl now shares source-term partition and exact proportionality
checks across the existing transports; basis-specific projected tensors,
acceptance conditions, and output keys remain distinct. Thresholds.wl
uses a shared CLI initialization, and the scalar-resume CLI resolves the
current RunThresholdStage.wl automatically. Formatting-only changes reduce
blank-line noise in four matching modules. No compiled Python is required.

The existing public matching entry names are preserved; separate fermion
and scalar stages and distinct physical native-basis implementations
remain necessary. Partial hard/soft and direct one-scale references
remain validation-only paths. No new split-real physical C5 capability is
claimed. Native execution needs a live Wolfram/Matchete installation;
source checks are not a substitute.

LAGRANGIAN_COMPLEXITY_RETIREMENTS.json records the three retired original
paths, destinations and original SHA256. The current source-parity
ledger fingerprints the new include graph (the scalar-resume main entry
also changes). Do not treat old native source hashes as current native
certification: regenerate evidence where exact source pins change.
The optional retired-source ZIP is outside the installed checkout.

## Verification

- All sixteen scalar source inventories and independent quadratic audit
  reports compare identically with the prior revision.
- All sixteen synthetic UV demo RGE-improved/strict comparison summaries
  (JSON and CSV) are byte-identical. These are not native certification.
- The 584-test Python regression selection gives 580 passes, three skips,
  and one already-present A(-4) Class-A CG construction source-fingerprint
  error. An additional new structural regression passed alongside the
  existing layout tests. Four independent static Lagrangian tests passed;
  four optional native Wolfram checks could not run.

## Subsequent symbolic and threshold workflow consolidation

ScalarInventory.py has now been absorbed into SymbolicStudy.py. Use `python -B pipeline.py inventory --all` or `python -B -m Lagrangian.model.SymbolicStudy --inventory --all`; the regular full-general study remains the default.
The optional threshold diagnostics now live in validation/matching/ThresholdDiagnostics.wl. See [workflow cleanup](LAGRANGIAN_WORKFLOW_LAYOUT.md) for current sizes and scope.
