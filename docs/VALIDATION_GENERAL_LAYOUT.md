# General scalar-threshold validation cleanup

This phase removes historical alternate execution paths rather than combining
unrelated checks. The maintained order is UV -> integrate out ALL fermions ->
EFT1 -> integrate out ALL scalars together -> SMEFT. No production solver,
coupling convention, native Wolfram source or benchmark input is changed.

| Executable sources (excluding output/dependencies) | Before | After |
|---|---:|---:|
| Repository | 745 | 737 |
| validation | 327 | 324 |
| Numerical | 77 | 75 |
| tests | 175 | 172 |
| Lines of executable source | 214227 | 212323 |

## What remains and why

- validation/matching/conditional/reference_kernels.py now owns the existing
  hierarchical fixed-order C5 artifact readiness gate. The legacy Stage35
  and Stage36 rerunning/reporting CLIs are retired with their workflow tests.
  Preserve the exact previous source and original provenance evidence for
  historical reproduction; the gate does not establish a new physical
  certification.
- validation/matching/joint_scalar/core.py owns independent real-scalar
  bubble reference integrals and scalar-pair contractions. The former fixed
  B/C-specific 12-real-field Y threshold diagnostic is replaced by a group-
  and dimension-independent tensor partition. This is an algebra/reference
  check, not a proposed EFT with one remaining heavy scalar.
- validation/rge/wilson/joint_threshold_state.py remains the joint crossing
  candidate and its tests require both species present until matching.
  The separate Y/X preparer and Y-only Matchete builder are retired. Native
  mixed-basis, CG/sign and fresh-kernel diagnostics remain independent.
- validation/matching/workflows/RunGeneralT3Observable.py is intentionally
  retained: its running.json results remain a regeneration path for several
  conditional studies, including the all-16 Wilson trial and joint-scalar
  benchmark adapter.
- Archived historical drivers and original tests can be restored together
  into a copy of the previous cleanup state. They are not installed or
  necessary for the maintained pipeline. Old generated outputs are preserved.
  Prior documentation under docs/research is historical, not a current CLI guide.

## Verification

The current scalar-loop reference tests explicitly reproduce the original
HY/XY/YY contraction at fixed input, check a joint arbitrary-size partition,
equal/massless integral limits, scalar symmetry, zero-Wilson control and
d(delta C)/d ln(mu) = -lambda*C/(16*pi^2) at fixed couplings and masses.
The matching readiness gate is fail-closed on missing/malformed evidence;
separate scalar threshold driver tests were archived, not relabelled as
passing tests. New joint-scale controls include upper/geometric roots,
tachyons, absent and nonunique roots.

All 16 synthetic UV->SMEFT demo summaries (JSON and CSV) match the previous
cleanup byte for byte. This does not independently validate new native matching
or physical one-loop predictions. A pre-existing Class-A source-digest check
is still blocked; do not change the recorded digest merely to pass the check.
Wolfram and pytest are not installed in the refactor environment.
The maintained unittest selection ran 580 tests: 576 passed, 3 skipped,
1 pre-existing A(-4) source-digest error. Cumulative installer preview and
apply succeeded against the original snapshot and previous cleanup, with
38/38 focused tests passing in each installed tree. Seeded cache bytecode
and empty folders were removed and a sentinel output file was preserved.

See VALIDATION_GENERAL_RETIREMENTS.json for the exact original source SHA256
and disposition. T3_Retired_General_Validation.zip contains original sources
and original edited files for historical recovery (outside active repository).
