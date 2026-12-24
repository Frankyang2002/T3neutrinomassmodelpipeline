# Physics validation consolidation

The calculation remains UV -> all heavy fermions removed -> scalar EFT1 with both BSM scalars -> all heavy scalars removed -> SMEFT. Nothing here certifies a provisional physical coefficient.

Executable source count (Python, Wolfram and shell entry points; excluding runtime output):

| Area | Previous | Current |
| --- | ---: | ---: |
| validation/matching | 171 | 155 |
| validation/rge | 167 | 152 |
| validation/normalisation | 52 | 51 |
| validation/provisional | 46 | 45 |
| Total validation | 515 | 482 |
| Whole maintained repository | 885 | 852 |
| Whole maintained executable source lines | 226934 | 222422 |

## What changed

- Archive the particular saved A(-4) ward-capture debugging campaign and earlier D(-2) representation/embedding trials. Retain the corrected D(-2) mapping, source loading and Ward checks in `validation/matching/self_bilinear/RunDMinus2CorrectedEFT1.py`; its convergence check still works with that interface. Retain the actual independent source-derived matching and tensor checks.
- Retire the 48-case and B(+1) three-scenario thesis-fit drivers; their active hierarchical and legacy C5 reference evaluators now reside in `validation/matching/conditional/reference_kernels.py`. The original 1 TeV reference scale, artifact precedence, source gates, finite checks and parity evaluators are retained. They remain explicitly legacy/conditional, not an additional production matching engine.
- Retire the historical generalised stage-freeze comparison driver, preserving the original frozen Wilson beta and private scratch cleanup in the still maintained three-way LLSS ablation. Archive the two-donor plot-only wrapper and its four file-selection/plot-default tests; all actual LLSS source isolation and report-generation regressions remain.
- Move the existing LLSS heatmap, CSV and donor report functions into `Reports/plotting/LLSSIsolationReport.py`. The validation workflow invokes this reporting owner; its file names, output schema and observables are unchanged. The original ablation reduces from 926 to 541 lines.
- Merge six launch-only command files into their existing validation implementation. Run via modules (from repository root):
  - `python -B -m validation.provisional.T3BCBasisDiagnosis --help`
  - `python -B -m validation.rge.wilson.portal_tensor_audit --help`
  - `python -B -m validation.rge.wilson.scalar_action_audit --help`
  - `python -B -m validation.rge.wilson.native_quartic_projectors_v10 --help`
  - `python -B -m validation.rge.wilson.native_context_quartic_v14 --help`
  - `python -B -m validation.rge.T3RunningQuarticTensor --help`
- Merge the exact chosen-convention four-spinor/Grassmann witness into `validation/normalisation/spinor/spinors.py` using the existing exact Fraction exterior algebra. The original report is reproduced exactly. Run `python -B -m validation.normalisation.spinor.spinors --output path/to/new/weyl_check.json`. Preserve the independent native rule probe and actual three-model complex-source experiment. Two data-only historical native snapshots and their manifests are archived together, not discarded.
- Retire early structural/read-only probes whose scopes were the historical debugging runs, without touching the current native source-check implementation.

All 39 old paths are listed in `PHYSICS_VALIDATION_RETIREMENTS.json` with reasons, original SHA-256 and replacement (if any). The optional nested archive contains their exact original bytes as well as original versions of affected existing files; it is not installed. Data under output/ and previous published results are unchanged. Restore historical campaign source from the optional archive only when reproducing the original workflow; some historical campaigns also need their corresponding saved output and earlier input archives.

## Verification

- 585 Python unittest cases: 581 pass, 3 skipped, 1 existing A(-4) source digest error (Lagrangian/interactions/T3Topology.wl). The error already existed in the previous phase. Do not bypass the hash gate.
- Three new tests: synthetic reference artifact selection/flavour matrix, merged exact Grassmann witness, conditional D(-2) rotation and zero-Wilson beta (included above).
- Six replacement CLI help flag sets matched the previous commands, and 20 targeted tests passed.
- All 16 synthetic demo outputs: unchanged summary SHA-256 ac62a3b2512cca17eb61f9def44f835f313ee44a4a323f5b0d611c0ae6d4e117.
- Native Wolfram/Matchete/RGBeta calculations were unavailable in the execution environment. The complete pytest suite was not run because pytest is unavailable; the reported cases are the eligible unittest suites. The changed source files may invalidate saved source-pinned provenance; no saved physical certificate was regenerated or edited.

## Remaining ownership

The largest areas are still matching and RGE validation. Retain the independent direct UV and sequential threshold witnesses, full general tensor/CG checks, source-gated conditional reference providers and tests. Several retained experimental drivers still depend on each other for source evidence or boundary data. Removing those requires reviewing the producer/consumer graph and whether a maintained workflow can regenerate each required input, not just whether solve.py imports them. Normalisation remains intentionally separate from matching and RGE: it verifies the actual convention/field-redefinition bridge. No attempt was made to erase unique scientific checks to meet a file-count target.
