# Intermediate EFT source consolidation

Scope: fermion-first intermediate EFT between the common fermion threshold and
the joint scalar threshold. No new anomalous-dimension formula, certified
Matchete/RGBeta basis dictionary, or scalar matching approximation is introduced.

- The A(-4) RGBeta reference is now
  `validation/rge/numerical_reference/Aminus4EFT1Couplings.py`. It retains its
  nine explicit quartic columns and source-normalisation/trajectory audits.
  Common reference labels, gauge generators, and SM Yukawa contractions live in
  `validation/rge/wilson/basis.py`. The generic quartic Hessian product lives in
  `validation/rge/wilson/basis.py`. These are reference coordinates,
  not a certified native change of basis.
- Production full-flavour boundary extraction lives in
  `RGE/running/intermediate/WilsonFlavorBoundary.py`; fixed-order component
  diagnostic transport lives in `validation/rge/IntermediateEFTValidation.py`.
  Historical serialized EFT1 keys and output paths are unchanged.
- Shared exact CG/field parsing and registry loading live in
  `RGE/running/intermediate/MatcheteParsing.py`. The quartic and Wilson adapters
  retain distinct prefactors, index symmetries, and real-field maps.
- `WilsonRGEConstruction.py` constructs model-specific Wilson component beta
  functions using the unchanged `tensors/WilsonTensorRGE.py` master equation.
- `IntermediateEFTRunning.py` uses the correct project root for
  `Lagrangian/matching/RunThresholdStage.wl`.

CLI changes (from repository root):

    python -B -m RGE.running.intermediate.WilsonFlavorBoundary SEED.json --output FLAVOR.json
    python -B -m validation.rge.IntermediateEFTValidation SEED.json WILSON_RGE.json RGBETA.json --mu-high MF --mu-low MS --output TRANSPORT.json

The old combined CLI is removed, not kept as a compatibility module.

Portable verification: identical before/after serialized synthetic quartic
and Wilson tensors (ordinary and shared-scalar), full-flavour boundary and
component transport; exact NumPy-buffer equality of all 16 model reference
gauge matrices, A(-4) reference quartic columns and random complex SM Yukawa
tensor. 86 targeted tests completed (85 passed, 1 skipped); a separate wider
comparison found seven pre-existing missing-generated-output errors in the
same tests before and after refactoring. Wolfram native continuation was not
executed in this environment. No physical certification gates were promoted.
