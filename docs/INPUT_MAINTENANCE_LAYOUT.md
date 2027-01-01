# Inputs, maintenance and generated-output ownership

The earlier cache migration described below was superseded by the [output reset](OUTPUT_RESET.md). The cumulative installer does not recreate retired runtime seeds.

## Current layout

- `configs/defaults/`: general numerical pipeline configuration.
- `configs/targets/`: immutable NuFIT NO and IO targets.
- `configs/benchmarks/`: 16 frozen model configurations, manifest and README.
- Validation inputs live beside their owning workflows under `validation/matching/`. See BENCHMARK_LAYOUT.md.
- `examples/`: synthetic demo and example scan, not physical certificates.
- `output/configs/numerical_generated/`: mutable per-model cache. The previous reuse/reset behaviour is unchanged.
- Each numerical run also records `data/effective_numerical_config.json`, with benchmark search disabled on the replay copy and the actual resolved parameters retained.

The installer migrates the previous 16 generated-cache JSONs byte-for-byte. An existing local legacy cache is preserved even if it differs from the distributed seed; an existing different destination causes the preview to stop. If neither exists, the previous distributed seed is used. Runtime caches are not maintained source files. Existing local results, `runs/` (if present) and report presentation outputs are not deleted or relocated. `Reports/output/` is retained for existing presentation workflows; raw runs and generated configurations use `output/`.

## Historical maintenance

The standalone `tools/`, `audit/`, and `benchmarks/` roots are retired. Test launcher: `tests/RunTests.ps1`. The existing report module has its own CLI:
```powershell
python -B -m Reports.plotting.FermionThresholdVariationFigures
```

The old four-scenario comparison configs, duplicate fitted records and obsolete scan presets are preserved in the optional **T3_Retired_Maintenance_And_Inputs.zip**, not installed as active inputs. The historical comparison resume and beta-term commands have now also been retired; their source is in the validation/study archive, and their inputs can be recovered from the earlier archive.

The frozen 16 model JSON bytes and their SHA-256 values are unchanged. The manifest path metadata was changed; saved certificates that pin changed source bytes or the old manifest remain historical. Do not treat this reorganisation as renewed physical certification. The two legacy repository-relative NuFIT paths continue to resolve to the identical target data. Exact original paths, digests, and retirement decisions are in `INPUT_MAINTENANCE_RETIREMENTS.json`.

Native Wolfram/Matchete calculations were not run in the packaging environment.
