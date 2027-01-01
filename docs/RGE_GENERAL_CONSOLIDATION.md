# General RGE consolidation

The former RGE/general folder had seven computational/registry files and 14
native Wolfram evidence scripts. It has been removed. The RGE tree has 28
files instead of 43. No beta-function terms or threshold ordering are changed.

- FieldBasis, GaugeGenerators, SMTensorBasis (formerly WeinbergTensorAdapter),
  and WilsonTensorRGE (now also owns the collinear anomalous dimensions) live
  under RGE/running/intermediate/tensors.
- GenerateQuarticRegistry.py and QuarticRegistry.json live next to
  GeneralQuartics.wl in RGE/running/rgbeta. The generator uses common.T3Model's
  class dimensions. The registry remains byte-identical; all 16 models'
  previous AddQuartic declaration text has the same hashes. This does not
  certify the physical Matchete/RGBeta tensor mapping.
- Native validation code lives under validation/rge/native_reference and
  validation/conventions/physical_normalisation. ExportRGBetaQuarticEvidence.wl
  accepts declarations or invariants; each mode retains the old JSON schema.
- Historical A(-4) dummy-index experiments and other targeted evidence are
  archived; the independent polynomial comparison remains in
  validation/rge/quartic_gauge_checks.py. The pinned native fresh-index probe
  and launcher are in the retirement archive, not run against changed source.
- Removed inactive RGETENSORS option from Lagrangian matching runner. The
  component-export implementation and its dedicated test are kept for validation.

Commands, from repository root:

```powershell
python -B -m RGE.running.rgbeta.GenerateQuarticRegistry --help
wolframscript -file validation/rge/native_reference/ExportRGBetaQuarticEvidence.wl declarations output/native_declarations.json
wolframscript -file validation/rge/native_reference/ExportRGBetaQuarticEvidence.wl invariants output/native_invariants.json
python -B -m unittest tests.test_rge_final_layout tests.test_rge_compact_layout tests.test_organised_rge tests.test_workflow_layout
```

Exact old source paths and hashes are listed in RGE_GENERAL_RETIREMENTS.json.
Old evidence provenance hashes must still agree; this update does not
invalidate or delete either output directory. Historical recorded source maps
may require regeneration where source paths or hashes have changed.
