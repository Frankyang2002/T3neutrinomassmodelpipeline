# Compact RGE layout

Scope: consolidate implementation and clarify responsibility without changing
the EFT sequence (UV → all fermions integrated out → scalar-only EFT → all
scalars integrated out → SMEFT) or physics conventions.

## Current RGE source

| Location | Responsibility |
| --- | --- |
| running/intermediate/tensors/FieldBasis.py | Scalar and fermion component bases |
| running/intermediate/tensors/GaugeGenerators.py | Component gauge generators |
| running/intermediate/tensors/SMTensorBasis.py | Model-to-Weinberg tensor projection |
| running/intermediate/tensors/WilsonTensorRGE.py | General Wilson tensor beta functions and anomalous dimensions |
| running/rgbeta/QuarticRegistry.json | All 16 models' additional RGBeta quartic declarations |
| ../validation/rge/native_reference/T3RGETensorExport.wl | Joint symbolic, component and potential exports |
| group_factors/core/ | Representation factors and reusable quartic tensor algebra |
| group_factors/recoupling/ | Physical mixing and portal recouplings |
| running/UVRunning.py | UV running |
| running/IntermediateEFTRunning.py | Intermediate-EFT running and scalar-only backend |
| running/intermediate/ | Intermediate matching-boundary adapters, parser, Wilson flow and direct Weinberg running |
| running/intermediate/tensors/WilsonTensorAdapter.py | Wilson tensor coordinates and contractions |
| running/intermediate/tensors/QuarticTensorAdapter.py | Scalar quartic coordinates and contractions |
| running/rgbeta/ | Native renormalisable beta calculation, model construction, conventions, Python interface and shared quartic loader |
| running/weinberg/ | Full-flavour SMEFT Weinberg evolution |

The previous per-model Wolfram quartic scripts are replaced by one registry
and one runtime registration routine (GeneralQuartics.wl). The generator
still reconstructs all 16 previous declaration files in memory for parity
checks but writes only the JSON registry. There are 50 additional quartic
slots, 38 new RGBeta vertices, 12 reused vertices, and 8 distinct quadratic
operators. The original JSON is byte-identical. Old declaration hashes are
recorded in RGE_QUARTIC_DECLARATION_PARITY.json.

Native tensor-export experiments now live in validation; production matching no longer exposes its previously inactive RGETENSORS switch. Field bases
are combined; gauge generators remain separate. The scalar-only backend
is folded into IntermediateEFTRunning.py rather than a one-backend directory.
Scalar-only Wilson and quartic tensor adapters have distinct responsibilities
and are separate modules. The one-generation reference benchmarks and
independent group-factor derivations are under validation/. Boundary
schema, normalization and serialization are now in Numerical/sources/
MasterBoundary.py, while independent fixed-order Wilson contraction and
Weinberg projection calculations are in validation/rge/FixedOrderWilsonReference.py.
Numerical/sources/WilsonContracts.py still invokes the reference when doing
the corresponding regression check. The live IVP remains in
Numerical/running/Wilson.py. For source moves see RGE_COMPACT_MOVES.json.
Earlier movement ledgers remain available.

## Verification and limits

- RGE: 103 files / 30,322 lines originally; 54 / 14,000 after phase 7;
  28 files / approximately 10,940 lines now, including registry data.
  Some source has moved, not disappeared.
- 382 selected unittest cases: 378 passed, 3 skipped, 1 failed.
  The existing signed A(-4) handoff fails closed on an archived
  Lagrangian/interactions/T3Topology.wl digest mismatch; not a new RGE result.
- 19 focused layout/registry tests passed, including 5 new tests.
- All 16 previous synthetic numerical benchmark CSV rows byte-identical.
  All 48 Wilson numerical array snapshots exactly equal.
- 65 moved function/class ASTs identical.
- Static certification audit: 16 models and all 50 slots accounted for;
  status remains Uncertified for native coordinate-map certification.
- Synthetic extended-C5 and batch archive tests passed, including the real
  76-variable SM+Weinberg ODE smoke in the latter.
- wolframscript and pytest unavailable in this execution environment.
  New Wolfram registry smoke test provided but not executed. Native
  RGBeta/Matchete beta equality and threshold matching are not certified.
  Historical source-pinned artifacts must be regenerated when changed
  source paths or hashes invalidate their contracts. No archival gate
  has been bypassed.

## Suggested local checks (PowerShell)

From the repository root:

```powershell
$env:PYTHONDONTWRITEBYTECODE = "1"
python -B -m unittest tests.test_rge_compact_layout tests.test_rge_final_layout tests.test_organised_rge tests.test_final_numerical_layout
python -B -m research.orchestration.benchmarks.RunGeneralT3ScalarTensorCertification --static-only --output "$env:TEMP/T3_general_scalar_static.json"
wolframscript -file .\tests\wolfram\TestGeneralQuarticRegistration.wl
```

No GitHub operation is included.

See [RGE general consolidation](RGE_GENERAL_CONSOLIDATION.md) for the current placement and retirement details.
