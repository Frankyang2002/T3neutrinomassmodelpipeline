# Working copy from main

Based exclusively on Frankyang2002/T3neutrinomassmodelpipeline at 423ed2f4ebb3bfde2d7c0efff262f9afeacbc198. No branch or Git history is included. Extract to a fresh directory alongside your original clone. Keep that clone, untracked inputs and historical outputs. Applying the ZIP as an overlay leaves obsolete paths in place.

## Coverage

The repository tree contains 13,224 paths (380,658,298 bytes). audit/main.csv records the decision for each original path. The 2,306 input files used here were matched to Git blob IDs, including every tracked .py, .wl and .ps1. The 10,918 excluded items were classified by Git metadata and path, without individual content review. These account for 350,424,022 bytes. They include historical results in output/ and Reports/output/, Result Graphs/ and .cleanup_quarantine/. No archived data was deleted from the original repository. Saved calculations may still be necessary for specific studies.

- audit/paths.csv gives every destination relative to the extracted project root and the SHA-256 digest except for its own.
- audit/moves.csv lists all 87 path changes. Use the new paths in external commands. A moved Python file such as scripts/studies/RunT3ThesisAll16Stages.py can be called from the root with python -m scripts.studies.RunT3ThesisAll16Stages. Old external paths have no shims.
- audit/skipped.csv lists the 17 skipped tests. The two legacy JSON manifests at the root describe specific historical artifacts. Use audit/paths.csv for this distribution.
- Source grouping is based on static caller and location checks. Dynamic invocations and external launchers may need updates. No absence of static references was treated as proof that a scientific routine was expendable.

## Changes

70 standalone Python drivers are grouped under scripts/ by subject. 13 D(-2) Wolfram programs now live in Lagrangian/dminus2/ and four separate studies in Lagrangian/studies/. The D(-2) include paths resolve to the original Lagrangian root. The production tensor exporter is now also the target of TestT3RGEExport.wl. Three byte-identical test copies were retired. Two .bak or pre-fix snapshots and one obsolete partial CSV are excluded.

The two lambda refits share Numerical/orchestration/FastC5.py with compatibility imports. Scale validation and logarithmic grids share Numerical/running/Scales.py. The original SymPy neutrino mass regression and t3 numerical checks both run. Identical fixture source in two packages is retained because it imports different sibling implementations. The native pipeline and solver remain separate. No new threshold or renormalisation result is claimed.

The output tree retains 47 executable or generated sources and 62 archived inputs. Preserve this directory when cleaning runs. Three Stage 22 JSON records use the CRLF bytes matching their original SHA-256 metadata. The hash check is unchanged. The historical pre-Stage24 covariance test then skips because the source is newer. A new test verifies the exact three hashes separately.

## Verification

Using Python 3.12 on Linux, python -m pytest -q tests gave 1,206 passed, 126 subtests passed and 17 skipped. The original source on the selected saved fixtures gave 1,195 passed, 126 subtests passed, 16 skipped and one failure at the Stage 22 hash check. A fresh synthetic comparison of all 16 models using the same environment on both trees gave identical summary CSV and 880 identical arrays. The symbolic self-test, 16-model inventory and saved D(-2) scalar preflight passed. This checks saved evidence and Python orchestration. Mathematica, Matchete and RGBeta regeneration, real refits, every individual command and unrestricted one-loop matching were not verified.

## Recovering a historical run

The tool reads local Git objects from the pinned commit. It never fetches, changes branches or overwrites different files. The first command previews an archived path. Replace the prefix with the file or directory needed. The original clone must contain the commit. The utility was tested with a small local Git fixture. Do not restore the entire output tree unless the historical data is needed.

```powershell
$repo = 'C:\thesistemp\T3neutrinomassmodelpipeline'
python tools/restore_archive.py --repo $repo --prefix output/parallel_t3
python tools/restore_archive.py --repo $repo --prefix output/parallel_t3 --apply
```

Run the checks in README.md before adopting the new layout. To test the D(-2) boundary without a Wolfram kernel run the following from the project root.

```powershell
python -m scripts.RunGeneralDMinus2ScalarThreshold --preflight-only
```
