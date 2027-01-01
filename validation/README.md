# Independent validation

This package verifies source contracts and physics, not an alternative production
pipeline. The physical order remains UV -> remove all fermions -> scalar EFT1
with both scalars -> remove all scalars -> SMEFT.

- conventions: SU(2), CG/tensor geometry, coupling/phase/spinor conventions.
- lagrangian: independent operator inventory and native action checks.
- matching: independent fermion and scalar threshold, hard/soft, C5 and source references.
- rge: independent beta, background and Wilson transports; Interval.py is the post-production gate.
- direct_uv: exact broken-phase full-mass loop and source certification; independent of EFT.
- native: fresh-kernel Matchete and RGBeta standalone exporters/probes. Included matching fragments remain at their established source paths until live native parity is available.

## Current commands

From the repository root (PowerShell):

```powershell
python -B -m validation list
python -B -m validation list --suite matching
python -B -m validation run direct_uv/runner -- components --help
python -B -m validation run direct_uv/source-charge-audit -- --help
python -B -m validation background --stage uv --model all
python -B -m validation background --stage eft1 --model A_-4
.\tests\RunTests.ps1 -Full
.\tests\RunTests.ps1 -Native
```

`background` is a **preview** unless `--execute` is explicitly added. It is
an independent saved-format renormalisable background reference, not a full
T3 EFT calculation. Select `--input-dir` where prerequisite source records
exist. The dispatcher refuses to overwrite native beta exports. Native
subprocesses require installed WolframScript and the relevant package.
`run` forwards the selected check's original options. A check returning zero
does not imply a physics certificate; each check retains its own provenance,
scope and acceptance gates. Historical original command paths are archived.

Strict physical comparisons require the same renormalised inputs, mass/basis,
scale and scheme; missing or stale source hashes must block rather than pass.
Synthetic cases, conditional reference values, native observations and certified
physical results remain distinct. No new physical certification is asserted by
the architecture refactor.

## Consolidated native and Python modes

```powershell
python -B -m validation run direct_uv/runner -- components --help
python -B -m validation run direct_uv/runner -- source-gated --help
python -B -m validation run matching/scalar/MassBasisValidation -- rotate --help
python -B -m validation run matching/scalar/MassBasisValidation -- matchete --help
python -B -m validation run matching/scalar/bc_mass_checks -- bilinear-map --help
python -B -m validation run lagrangian/QuadraticValidation -- self-bilinear --self-test
python -B -m validation list --suite native
# Native examples: select NEW output paths and run only with the installed package.
python -B -m validation run native/matchete/action-probe/cc -- output/audits/native_cc_v58.json
python -B -m validation run native/rgbeta/quartic-geometry/assembly -- output/audits/native_assembly_v58.json
python -B -m validation run native/matchete/NativeQuarticAction/registered-cg -- output/audits/native_cg_v58.json
python -B -m validation run native/rgbeta/NativeComponentProbes/quartic -- output/audits/native_lam_v58.json
```

The native modes launch separate kernels, never mix independent source
contracts, and refuse to overwrite existing evidence. Historic dispatcher
identifiers for merged checks still work; direct invocations of removed filenames
must use the new driver or the dispatcher. Historical campaigns explicitly
retired in v59 are not registered; restore their archived source if needed. See `docs/VALIDATION_ARCHITECTURE.md`.


## v59 maintained source budget

The active tree now contains 135 files. Use the
[consolidation plan and full path mapping](../docs/VALIDATION_TARGET_PLAN.md)
to locate a merged source or restore an intentionally retired campaign. Keep
the physical fermion-first then scalar threshold ordering and source-gated
conditional status of all references. For the specialised D(-2) reference,
the distinct stage entry points are:

```powershell
python -B -m validation run matching/fermion/RunGeneralDMinus2Stage1 -- --help
python -B -m validation run matching/scalar/RunGeneralDMinus2ScalarThreshold -- --help
```
