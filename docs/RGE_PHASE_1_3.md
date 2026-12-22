# RGE refactoring phases 1–3

The existing order remains UV → integrate out all fermions → scalar EFT →
integrate out all scalars together → SMEFT. This is source consolidation,
not a new derivation of the anomalous dimension or matching formula.

## 1. Remove obsolete source paths

Three timestamped RGBeta model backups removed; the current
`RGE/running/rgbeta/T3RGBetaModel.wl` is unchanged. Future backups from the
guarded extra-Yukawa integration script go to output/audits/rgbeta_model_backups/
rather than the source directory.

The intermediate production backend directly calls the actual RGBeta
renormalisable runner, scalar-only Wilson tensor beta evaluator, flavour
boundary exporter and scalar-threshold resume. Three former forwarding files
and the historical MatchedWeinbergRGE wrapper have no remaining implementation
or import path. Existing output formats and symbolic pole checks remain.

## 2. One numerical Wilson engine

| Project path | Responsibility |
| --- | --- |
| Numerical/running/WilsonBeta.py | Shared full master beta; two opt-in candidate replacement modes; restricted light beta |
| Numerical/running/Wilson.py | Complete symmetric coordinates, projections, interpolation and transport; one IVP backend |
| Numerical/sources/WilsonContracts.py | Historical Batch34 canonical coupling samples and boundary contract, source decomposition, report serialization |

`source_v1_unstarred` remains the default. `ward_covariant_candidate`
changes the crossed term to an anti-linear C* term and transposes the gauge
Casimir; `fonseca_eq22_six_term` omits that crossed term and retains the
Casimir orientation. The candidate beta functions retain their existing
coefficients, terms, labels and unverified status. The original Batch34
source authority checks (A(-4)-scoped and synthetic-only) and output schema
are preserved. The general solver does not claim these modes are certified
or select one automatically. The separate independent fixed-order source
comparison remains in GeneralEFT1C5Mixing.py.

## 3. Matching source ownership

| Project path | Responsibility |
| --- | --- |
| Lagrangian/matching/FinalWeinbergCoefficient.py | Authoritative symbolic final coefficient, pole consistency and output |
| Lagrangian/matching/WeinbergFlavor.py | Flavour lifting and interpretation of hierarchical matched C5 |
| Lagrangian/matching/MatcheteC5Parsing.py | Matchete expression parsing |
| Lagrangian/matching/ScalarThresholdMatching.py | Saved Wolfram lower-threshold continuation and orchestration |
| RGE/general/WeinbergTensorAdapter.py | Symbolic Weinberg-to-master tensor embedding |

The four moved (unmerged) files retain their exact original bytes.
The flavour module merges two original implementations without changing
the kernels or input/output contracts. There is no remaining RGE/matching/
subsystem. The complete old-to-new path ledger is RGE_PHASE_1_3_MOVES.json.
Live repository imports and current source-hash path pointers are updated;
archived output hashes and historical provenance are not re-signed.

## Size and verification

RGE: 103 → 88 files, approximately 30,322 → 24,266 lines (20% reduction).
Across Lagrangian, RGE and Numerical together, physical sources and their
data/documentation shrink by approximately 3,811 lines. This is not simply
relocation: three backups, four forwarding interfaces and duplicate Wilson
engine code were retired. Numerical has one additional source-contract file;
Lagrangian receives four matching source files.

- Old versus consolidated Wilson solver: 48 arrays exactly identical,
  including all three synthetic beta modes, trajectory, endpoint beta terms,
  fixed-order output and source-decomposition trajectories.
- 51 focused regressions passed; five new RGE organisation tests passed,
  including existing 12 standalone architecture checks.
- 371 selected regression cases: 367 passed, 3 skipped, 1 blocked by the
  pre-existing A(-4) source digest mismatch in Lagrangian/interactions/T3Topology.wl.
- All 16 synthetic strict/improved CSV benchmark rows byte-identical to the
  numerical organisation release.
- 78 distinct imports across 11 changed or owning modules verified.
- Standalone portable B(-1) solver, pipeline help and actual synthetic
  six-term source-contract CLI run passed. Result remains explicitly uncertified.
- No native Wolfram/Matchete/RGBeta matching was rerun; pytest was unavailable.

Run from the repository root:
```powershell
$env:PYTHONDONTWRITEBYTECODE = "1"
$env:OPENBLAS_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
python -B -m unittest tests.test_organised_rge tests.test_general_eft1_seven_term_flow tests.test_final_numerical_layout tests.test_neutrino_mass_convention
python -B solve.py --uv-demo all --compare --summary-only --out runs/rge_phase_1_3_check
```

Remaining phases: unify RGBeta runners and investigate generated scalar quartic
data; consolidate group factors and symbolic tensor algebra; relocate
independent validation and retire demonstrably superseded experiments.
