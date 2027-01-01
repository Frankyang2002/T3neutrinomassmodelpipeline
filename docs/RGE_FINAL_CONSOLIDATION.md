# Final RGE source consolidation

The production sequence is unchanged:

UV -> integrate out all fermions -> scalar EFT -> integrate out all scalars -> SMEFT.

## Source ownership

The entire RGE/group_factors directory has been removed. The exact old-to-new
path ledger is RGE_GROUP_FACTOR_MOVES.json. Reference formulas and independent
checks are retained, rather than discarded or silently used as authoritative
production beta functions.

| Current path | Responsibility |
| --- | --- |
| common/T3Model.py | Shared representation catalogue, exact Casimir and Yukawa leg factors |
| validation/conventions/group_factors/QuarticTensorAlgebra.py | Sparse tensor contractions and projections |
| validation/conventions/group_factors/quartic_basis_algebra.py | Independent quartic-basis checks, including B(-1) cross-quartic mapping |
| validation/conventions/group_factors/MixingQuarticRecoupling.py | Exact independent mixing-quartic recouplings |
| validation/conventions/group_factors/PortalQuarticFactors.py | Analytic representation-dependent portal beta coefficients, used by reports |
| validation/conventions/group_factors/ValidatePortalQuarticFactors.py | Representation, gauge and saved RGBeta comparison checks |

Standalone reference commands:

    python -B -m validation.conventions.group_factors.PortalQuarticFactors 1 3 2 -4
    python -B -m validation.conventions.group_factors.ValidatePortalQuarticFactors --root output/full/hypercharge
    python -B -m validation.conventions.group_factors.quartic_basis_algebra BcrossQuarticMap --data-dir PATH --output MAP.json

The B(-1) derivation still requires the original native threshold/quartic seeds;
no new Matchete-to-RGBeta mapping is asserted.

## RGBeta

T3RGBetaModel.wl shares model initialisation for all modes, ordinary scalar
registration between UV and fermion-decoupled EFT, shared-scalar registration
between UV and fermion-decoupled EFT, and the common SM and conditional beta
inventories. Public build and beta entry points, registration order, metadata,
and optional UV conjugate Yukawa behaviour are retained. The ordinary and shared
scalar potentials remain distinct. BASE, GENERAL and QUADRATIC profiles and
the existing candidate/physical-certification gates are unchanged.

Native Wolfram execution was unavailable here. The source-level checks are not
a physical native certification. After installation, a useful native smoke check
is to execute the four existing BASE combinations from the repository root
using WolframScript with RGBeta installed:

    wolframscript -file RGE/running/rgbeta/RunBetaFunctions.wl BASE UV 1 3 2 m4 output/rge_final_smoke/ordinary_uv.json
    wolframscript -file RGE/running/rgbeta/RunBetaFunctions.wl BASE EFT1 1 3 2 m4 output/rge_final_smoke/ordinary_eft.json
    wolframscript -file RGE/running/rgbeta/RunBetaFunctions.wl BASE UV SHARED 2 1 output/rge_final_smoke/shared_uv.json
    wolframscript -file RGE/running/rgbeta/RunBetaFunctions.wl BASE EFT1 SHARED 2 1 output/rge_final_smoke/shared_eft.json

Create the destination folder first. Compare status, metadata, ordered
report_betas keys and exact expressions against previously generated outputs
if available.

## Portable verification

- Before/after exact serialized parity for all 16 ordinary model portal factors,
  canonical Yukawa leg factors, SU(2) Casimirs, representation-level checks and
  25-point gauge scan, independent B(-1) quartic reference tensors and an exact
  synthetic nontrivial basis transformation (24 entries).
- 88 focused architecture/numerical tests (87 passed, one skipped);
  13 additional portable report/evaluator/metadata/C12 regression tests passed.
- Two additional pytest-only modules were not run (pytest unavailable).
- Wolfram delimiter, literal beta-inventory and active-content dispatch tests
  passed. Native RGBeta calculations themselves were not run.
- RGE: 27 -> 22 files, 10205 -> 8410 lines. T3RGBetaModel.wl: 1146 -> 980 lines.
  Relocation reduces the production tree rather than deleting scientific evidence.
