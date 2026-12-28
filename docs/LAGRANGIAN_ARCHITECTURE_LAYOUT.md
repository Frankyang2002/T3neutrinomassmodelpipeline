# Lagrangian architecture: native stages and coefficient ownership

This phase completes the source-only consolidation that can be tested without
a live Mathematica/Matchete kernel. Production order is unchanged:
UV -> integrate out all fermions -> EFT1 -> integrate out all scalars -> SMEFT.

## Stage ownership

- native/FermionMatching.wl owns the existing guarded ordinary, mixed-complex
  and phase-resolved singlet fermion threshold routes.
- native/ScalarMatching.wl owns the corresponding scalar threshold routes.
  The mixed-complex joint route retains its qualification and evidence gates.
  The six prior mode bodies (except two replaced audit-key implementations)
  are preserved and separately fingerprinted.
- native/MatcheteMatching.wl shares the audit-only representation-aware dummy
  index canonicalization, expanded term inventory, named-heavy-field checks,
  bounded native operations and scalar reduction. Canonicalization is used
  only for audit keys, never to rewrite physical matching inputs.
- Thresholds.wl owns mode dispatch and native CLI preflight, not the actual
  stage workload. The nonmixed diagnostic bodies still run before nonmixed
  threshold matching; mixed diagnostics still run after mixed matching.
- Runner.py now constructs the Wolfram executable/argument prefix for model,
  native stage and saved-WXF scalar-resume launches. The respective CLI
  argument sequences remain distinct.
- coefficients/WeinbergCoefficient.py now owns the existing textual C5
  transformations, pole and flavour-expression checks in addition to its
  parsing and numerical/symbolic coefficient interpretation.
- coefficients/MatchingAssembly.py owns the report/validation inputs,
  pole/RGE consistency decision, coefficient assembly and final payload.
  The moved functions retain their historical ASTs and old import names.

## Size and remaining work

| Measure | Original user layout | Previous checkpoint | Current |
|---|---:|---:|---:|
| Lagrangian files | 33 | 29 | 25 |
| Native files | 12 | 11 | 7 |
| Lagrangian raw lines | 15832 | 13039 | 13066 |
| Lagrangian raw files retired in this phase | | | 6 |
| New stage files in this phase | | | 2 |

The target of 24 files is deliberately not forced. RunThresholdStage.wl uses
a saved WXF contract for fixed-order [A]/[B]/[C] propagation, while
Thresholds.wl uses native mode-specific inputs and evidence. Merging the
executable entry points before a live comparison risks failure of the
fresh-kernel registry and invalidates downstream certified handoffs.
Both stage files are large (1344 and 1479 lines) because they still contain
three materially different basis implementations; MassBasis.wl (1111 lines)
contains basis-specific rotations and exact CG recoupling. A physical
generalization would require an agreed common boundary representation,
live native regression on each mass basis and validation of the currently
unsupported general self-bilinear scalar route. Do not claim these algorithms
are now a single certified backend. No new physical coverage is introduced.

## Regression and evidence

- Exact Python AST parity for relocated expression operations; existing
  whole-file move SHA remains historical provenance, not a current fingerprint.
- Exact mode-body fingerprints derived from the previous source checkpoint
  with only the two explicit audit-key substitutions.
- All 16 synthetic numerical comparison outputs are byte-identical to the
  preceding version when run with the same command.
- Current symbolic source digests change. Do not rewrite fingerprints of
  archived native physics evidence merely to accept it.
- The preceding checkpoint already fails the signed A(-4) handoff freshness
  test because the archived Class-A CG source fingerprint does not match the
  current T3Topology.wl. The gate is retained. It requires live native export
  and downstream handoff regeneration, not a relaxation.

Run from the local repository root:

```powershell
$env:PYTHONDONTWRITEBYTECODE = "1"
python -B -m unittest tests.test_matching_layout tests.test_organised_rge tests.test_workflow_layout
python -B solve.py --running-demo all --compare --summary-only --out output/architecture_demo
```

Native matching requires a licensed local Wolfram installation and Matchete.
