# Workflows without a separate scripts tree

The table below records the earlier relocation. For subsequent removals, current ownership and regression results, see [former research directory removal](FORMER_RESEARCH.md) and [streamline layout](STREAMLINE_LAYOUT.md). The table is historical, not the current directory structure.

The former top-level `scripts/` directory has been removed. Use the root
`pipeline.py` / `solve.py` commands for ordinary calculations. The physical
sequence remains UV -> integrate out all BSM fermions -> integrate out all BSM
scalars together -> SMEFT. This relocation does not add or certify physics.

| Destination | Former files | Responsibility |
| --- | ---: | --- |
| research | 420 | Conditional calculations, model-specific studies, reference implementations and unfinished derivations |
| validation | 156 | Independent comparisons, source audits and scientific checks |
| studies | 59 | Multi-step scientific calculation drivers |
| Reports | 40 | Report generation and plotting, not numerical matching |
| tools | 10 | Maintenance, output management and test execution |
| RGE/general | 1 | RGBeta basis generation |
| Retired | 10 | Obsolete package markers, indexes and redundant launchers |

The exact source-to-destination map is [WORKFLOW_MOVES.json](WORKFLOW_MOVES.json).
The [workflow index](WORKFLOW_INDEX.md) gives each current path. For executable
Python modules, use `python -B -m <dotted.module.name>` from the repository root.
Direct file launches used by existing executable callers retain their setup.
For Wolfram drivers, use the listed file with wolframscript -file.

Shared code consolidated in existing modules:
- `Numerical/sources/NativeCoefficients.py`: the existing checked ordered C5
  expression compiler, previously defined in a research runner.
- `research/parallel_t3/wilson/source_audited_all16.py`: common file and
  source-audited boundary/mass update helpers, used by two distinct workflows.
- `Reports/plotting/GenerateT3FrozenRGEData.py`: shared accepted-state selection.
- `studies/analysis/RunT3ThesisFinalOneBatch.py`: native subprocess decoding
  merged from the old Safe launcher.
- `tools/RunTests.ps1`: default core tests and the broader `-Full` selection.

Historical output and provenance records retain their original contents,
including original source paths and hashes. The move ledger records original
source hashes. An old source-pinned evidence bundle can therefore require fresh
generation; do not rewrite its expected hashes to force a pass. The older
script-dependency audits in tools describe the previous layout, not the new one.

This is primarily ownership consolidation, not wholesale research retirement.
Before removal of remaining research workflows, distinguish independent
physics, historical presentation, and the actual executable dependencies.
No bytecode is supplied. The cumulative installer removes Python caches and
empty project directories while excluding Git metadata and virtual environments.

## Verification boundary

The all-16 synthetic benchmark output CSV is byte-identical to the previous
layout. Python source/command checks and native Wolfram lexical checks do not
replace executing native Matchete/RGBeta calculations. The packaging environment
does not have wolframscript or pytest; native results are not newly certified.
The existing A(-4) source-hash mismatch remains fail-closed.
