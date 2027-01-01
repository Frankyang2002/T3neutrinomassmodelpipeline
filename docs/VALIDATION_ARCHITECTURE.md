# Validation architecture consolidation (v57)

This is a source-maintenance change. Preserve the authoritative UV -> all-F
threshold -> scalar-only EFT1 -> all-S threshold -> SMEFT order, actual
threshold matching conventions and source hash gates. No physical native
one-loop result is certified by this change.

See [validation guide](../validation/README.md), [current workflow index](WORKFLOW_INDEX.md)
and [transition ledger](VALIDATION_TRANSITION_LEDGER.json). The transition
ledger identifies the original source paths, moves, merges, retirements and
original SHA-256 values. Original historical guides, recorded source evidence
and retired/changed source versions are contained in the optional cumulative
installer source archives, not installed into the active checkout.

## Ownership

The one-generation SMEFT tensor calculation now belongs in RGE/running/weinberg.
The post-production interval check stays independent and callable from
pipeline.py. Report-facing analytical group factors remain independent
reference APIs callable by Reports. The all-16 independently generated quartic
multiplicity fixture and existing saved numerical test inputs belong in
tests/fixtures. Two standalone pure synthetic/algebraic report campaigns
become deterministic tests; native exact scalar enumeration joins the native
test suite.

The independent full-mass direct UV loop, source evidence, Weyl and portal
checks now share direct_uv. Matching uses fermion and scalar responsibilities;
conditional numerical references/rough/legacy/background/source-response
namespaces have been replaced with actual mathematical ownership. Native
standalone probes are grouped primarily by Matchete/RGBeta, with included
matching fragments deliberately retained at their established paths because
Wolfram execution is unavailable. The existing source hash acceptance checks
remain strict: old native evidence may need to be regenerated with the moved
sources. No historical hashes are relabelled as current physical certification.

## Execution

`python -B -m validation list` discovers checks with explicit entry points;
`run CHECK -- [OPTIONS]` uses the check's own parser and fresh subprocess.
The explicit UV/EFT1 background command replaces the two old stage-specific
PowerShell wrappers and supports all 16 cases with the A(+0) legacy format
kept separate; preview is default and explicit execution rejects overwriting
native beta export files. It is a background reference, not a new production
or complete physical EFT pipeline. The historical extra-Yukawa export campaign
is archived, not asserted reproduced; actual general Yukawa flow and native
registry evidence remain.

No automatic "all checks passed" certification is given: different checks
require different explicitly supplied source contracts and native artifacts.
The independent reference kernels preserve different physical approximations,
conjugate channels, source normalization and matching scale conditions.

## Measured outcome and verification

- Active validation: 281 -> 231 files (50 fewer; 17.8%); 34 -> 17 subdirectories.
- Python validation files 206 -> 179; Wolfram 48 -> 46; PowerShell 2 -> 0.
- Executable validation lines 96,292 -> 95,392. The major reduction is source
  ownership and orchestration rather than deletion of independent equations.
- Whole working checkout: 768 -> 703 files (65 fewer, including relocated tests,
  consolidated documentation and the new dispatcher; excludes the installer
  archive); executable sources 475 -> 447.
- 372 runnable unittest cases in the main regression: 371 passed, one skipped.
  The additional dispatcher regression passed separately (373 total, 372 passed).
  30 pytest-importing modules could not be collected because pytest is not
  installed in this environment. WolframScript/Matchete/RGBeta were unavailable.
- 178 validation modules imported successfully (excluding the package CLI,
  which is exercised separately), all 365 Python files parsed, current workflow
  index links and literal Wolfram validation path references checked.
- 24 deterministic v56/v57 source-expression, strict O(hbar), spinor,
  hard/soft, pole and scalar-scale reference comparison records are byte-identical.
  Synthetic and source-formatted comparisons are not live native certification.

The proposed ~135-file end state is not reached. Independent derivations,
native included fragments, mode-specific physical checks and source-resolved
conditional calculations still exist. Deeper native reductions require their
on-machine evidence and should not be forced by combining unrelated modules.

## v58: shared native and Python validation drivers

The next pass consolidates 14 further active files (231 -> 217). The validation
package now has 174 Python files, 37 Wolfram files and six data/document files;
17 subdirectories remain justified by different mathematics and source contracts.
Executable lines fall from 95,392 to 95,303; the whole checkout changes from
703 to 689 files, with 433 executable sources. The original 429-file validation
package is reduced by 212 files (49.4%).

| Original responsibilities | Current owner and modes |
| --- | --- |
| Component-input/direct UV source-gated runners | `validation/direct_uv/runner.py`: components, source-gated |
| B/C scalar rotation and native eigenbasis handoff | `validation/matching/scalar/MassBasisValidation.py`: rotate, matchete |
| B/C mixed bilinear map and scalar running closure | `validation/matching/scalar/bc_mass_checks.py`: bilinear-map, original closure and mass crossing modes |
| Unsplit quadratic and self-bilinear eigenbasis checks | `validation/lagrangian/QuadraticValidation.py`: unsplit, self-bilinear |
| Selected-source extra-quartic transport | `validation/rge/wilson/GeneralT3ExtraWilsonTransport.py` |
| Five restricted native action, CC, spinor and flavour witnesses | `validation/native/matchete/NativeActionProbes.wl` |
| Four native geometry/assembly/triplet audits | `validation/native/rgbeta/NativeQuarticGeometry.wl` |
| B/C registered CG and action probes | `validation/native/matchete/NativeQuarticAction.wl` |
| B/C native quartic and mass-bilinear component probes | `validation/native/rgbeta/NativeComponentProbes.wl` |

No physical formula was altered. The original 13 native calculation bodies are
byte-identical apart from leading/trailing whitespace; native package loading
and argument routing now share an owner, and the geometry modes refuse to
overwrite native evidence rather than deleting it. The separate preflight
expressions run before native symbols are parsed. Historical command identifiers
remain selectable through `python -B -m validation run <check> -- <args>`;
the deleted physical filenames themselves are not installed. Original sources
are retained in the cumulative installer's retired-source archive. Existing
saved evidence and historical hash records are not modified or relabelled.

Verification: 376 runnable unittest cases, 375 passed and one skipped;
30 pytest-importing modules could not be collected here. 360 Python files
parsed and 173 validation modules imported (except the package CLI, exercised
separately). 24 previous numerical/source reference records and the additional
focused v57/v58 comparisons of model catalogue, quartic dictionary, conditional
bilinear map, Cartesian self-bilinear spectrum and missing-source direct-UV
behavior were byte-identical. The 13 original native bodies and delimiter checks
passed. **No native WolframScript/Matchete/RGBeta execution was possible here**;
run the native suite and selected freshly consolidated modes on the installed
environment. This is a structural refactor, not new physical certification.


## v59: target consolidation complete

The active validation tree reaches exactly **135 files**, from 217 in v58:
65 source consolidations, 15 retired historical research campaigns
(seven Python and eight standalone Wolfram scripts), and two redundant
package markers. The detailed plan, ownership table, every old-to-new
mapping, retirement reasons and acceptance criteria are in
[VALIDATION_TARGET_PLAN.md](VALIDATION_TARGET_PLAN.md). The v59 transition
ledger records original source hashes, exact symbol moves and CLI aliases.

Active validation comprises 100 Python, 29 Wolfram and six contract/guide
files. All 144 retained command identifiers are accessible through the
dispatcher. Native scripts are only statically checked in this phase;
no new physical certification is asserted.
