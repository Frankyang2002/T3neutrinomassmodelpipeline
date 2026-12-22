# Numerical research cleanup (phase 3)

**Current paths:** see [phase 4 flat numerical layout](NUMERICAL_FINAL_LAYOUT.md). The following descriptions and source paths are historical.

The maintained numerical workflow is UV -> remove all fermions -> scalar EFT ->
remove all heavy scalars together -> SMEFT. This pass removes redundant source
rather than relocating it. The exact paths, original SHA-256 hashes, reasons,
and replacements for 32 retired Python sources are in
[NUMERICAL_RETIREMENTS.json](NUMERICAL_RETIREMENTS.json).

## Decisions

- The parallel threshold driver is removed. Its callers use
  `Numerical/Pipeline.py`. Before deleting it, 64 synthetic endpoint runs
  (16 assignments, two loop-counting modes, match-only and SMEFT evolution)
  agreed exactly on the shared C5 and scalar-basis arrays.
- The fermion boundary assembly and formal-source bridge now live in
  `Numerical/FermionBoundary.py`. The finite/Laurent provenance requirements,
  conditional normalisations and rejection of uncertified input are retained.
  This is a source consolidation, not new matching physics.
- The optional Y-then-X additional scalar EFT production route is retired.
  Independent scalar-bubble, mass-basis and separated-mass diagnostics are
  retained; these do not introduce an extra EFT in the production sequence.
- Superseded comparisons, fixed-point probes and standalone historical report
  generators are retired. Their existing output and archived source hashes
  are unchanged. Historical documents can refer to now-retired commands.
- Unique conditional research implementations and their tests are not removed
  solely because they are outside the maintained portable solver.

## Verification

```powershell
python -m unittest tests.test_numerical_consolidation tests.test_numerical_retirement
$env:OPENBLAS_NUM_THREADS = "1"
python solve.py --uv-demo all --compare --summary-only --out runs/numerical_cleanup_check
```

367 selected regression cases: 363 passed, 3 skipped, 1 blocked by the same
archived A(-4) source digest mismatch present before this pass
(`Lagrangian/interactions/T3Topology.wl`). No new failures in that suite.
Native Wolfram/Matchete/RGBeta matching was not rerun here. The synthetic
endpoint comparison is not a certificate of physical one-loop completeness.
