# Symbolic and threshold workflow consolidation

Production order remains UV -> integrate out all fermions -> EFT1
-> integrate out all remaining scalars jointly -> SMEFT. This is a source
organisation refactor, not a new physical matching certification.

## Ownership and commands

- Lagrangian/model/SymbolicStudy.py owns the independent quadratic inventory,
  scalar-only live export, and full-general symbolic workflow. The scalar-only
  and full-general validation and report contracts remain distinct.
- Reports/GeneralSymbolicPresentation.py now owns the full-general text, CSV
  and JSON report writer. No new report module is needed.
- validation/matching/ThresholdDiagnostics.wl contains the four independent
  optional fresh-kernel diagnostic calculations: inherited pole provenance,
  local-loop sanity check, inherited/running separation, and C5 piece reports.
  Their original calculation bodies and calls are preserved in evaluation
  order. They are loaded only when validationMode is enabled.
- The normal threshold registry, gauge kinetic correction, fixed-order
  [A]/[B]/[C] matching, and authoritative pole/RGE coefficient check remain
  in the production files. In particular matrix-element matching must still
  propagate inherited one-loop terms at tree level.

Use any of these from the repository root:

```powershell
python -B pipeline.py inventory --all
python -B pipeline.py inventory --model A_-2 --run --run-id scalar_a_m2
python -B -m Lagrangian.model.SymbolicStudy --quadratic-audit
python -B full16_symbolic.py --reports-only
python -B full16_symbolic.py --model A_-2 --study general_a_m2
```

The former direct ScalarInventory.py and QuadraticInventory.py module
commands have been retired, with the above replacements. The independent
audit still reports 16 models, 8 quadratic slots, 6 self-bilinears and 2
mixed slots. Current source fingerprints appropriately differ from earlier
symbolic/native reports; regenerate source-pinned evidence rather than
silently promoting old artifacts.

## Scope and counts

| Area | User's 33-file starting layout | Previous cleanup | Current |
|---|---:|---:|---:|
| Lagrangian files | 33 | 30 | 29 |
| Lagrangian source lines | 15832 | 13895 | 13039 |
| Repository executable files | 732 | 730 | 730 |

Current phase removes one production file and adds one validation file;
the reporting code moves into an existing Reports file. Most line reduction
in this phase is genuine relocation, not deletion of algorithms.
The specialised native mixed-complex and D(-2) phase-resolved backends,
the original general fixed-order continuation, and the final C5 assembly
remain distinct. A common physical backend for all mass bases requires live
Mathematica/Matchete checks, including previously unsupported cases. No such
new coverage is claimed.
