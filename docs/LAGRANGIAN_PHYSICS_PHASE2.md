# Phase 2: heavy flavour, hard/soft closure and fixed-order reference

EFT order: UV -> all fermions -> scalar EFT1 -> all scalars -> SMEFT.
No new production module. This phase improves the conditional numerical
T3 triangle sector; it does NOT establish complete native one-loop matching.

## Implementation
- The common positive Takagi routine in FermionMassBasis.py now also serves
  the explicit-source heavy Majorana mass path. It solves the scaled real
  symmetric Takagi eigenproblem and checks the mass congruence, unitarity,
  and singular values. Exactly degenerate positive masses are supported.
- Compact Cartesian inputs may supply a complex symmetric Majorana or
  general Dirac heavy_mass_matrix_gev at MF (without UV running), using
  {"real":[...],"imag":[...]} instead of the diagonal mass list. Rotate both
  Yukawa vertices and the allowed independent YConj vertex before matching.
  Store the matching-scale matrix, masses, rotated Yukawas and residual.
- Stable B0bar integral for large mass ratios and equal masses. The direct
  triangle quadrature now sorts the propagator breakpoints, including the
  degenerate mass case and ratios above unity (direct integral only, not an
  extension of the fermion-first EFT hierarchy).
- triangle_threshold_parts in FermionMatching.py computes and records each
  heavy fermion eigenvalue's C5 hard part, scalar-pair EFT1 running part,
  scalar threshold part, exact direct integral and leading-power integral.
  The complete scalar component sum is projected onto the Weinberg operator.
  For C = fixed tree LLSS and Q = real HHSS, the summand weights multiplying
  C Q/(32 pi^2) are:
    hard: 1 + 2 log(mu_F/M_k)
    running: 2 log(mu_S/mu_F)
    scalar: -B0bar(m_a^2,m_b^2;mu_S)
    total: 1 + 2 log(mu_S/M_k) - B0bar.
  This equals the leading-power triangle kernel, independently of BOTH
  artificial matching scales at fixed background. It does not prove
  cancellation of poles or counterterms for other topologies.
- Dynamic scalar and UV input formats now accept optional
  "strict_reference_scale": "MF". This uses the *same* MF background
  quartics, scalar mass tensor and light beta in the strict one-loop
  hard term, LLHH mixing and scalar bubble. The default "MS" preserves
  the previous common-MS-reference comparison. These are two fixed-order
  reference conventions, differing by higher-order running effects.
  The resummed mode always uses the evolved MS scalar background. MF
  selection requires a common fixed coordinate basis and explicit MF
  tensors; incompatible MS-channel inventories are rejected.
- Reports expose per-heavy C5 decomposition, maximum scalar/fermion mass
  ratio and matching closure. The MF-reference exact UV diagnostic uses
  the same MF masses and quartics; it is not compared to a direct integral
  evaluated at MS. All reported C5 contributions remain conditional.

## Verification
- Six new unittest methods include all16 fixed-background independent
  MF/MS variations, all16 arbitrary complex heavy-flavour input with
  degenerate masses and extra Yukawa where allowed, Takagi degeneracy,
  exact triangle above/below propagator scales, extreme B0bar scale ratios,
  and a D(-2) MF-reference full endpoint test.
- All16 restricted UV-running examples: max relative strict vs leading UV
  1.92e-15; max direct propagator vs spectral 2.26e-15; max leading vs
  exact strict result discrepancy 7.05e-4; max fixed-background closure
  4.42e-16.
- All16 UV-running examples with optional MF strict background:
  max strict vs leading UV 9.34e-16; max closure 3.82e-16.
- Previous all16 synthetic running-demo mass regression: maximum relative
  change 1.12e-15. Matching/numerical/workflow suite: 44 tests, 43 pass,
  one skip (Wolfram unavailable). Full pytest suite not executed here.

## Local commands
    python -B solve.py --uv-demo all --compare --out output/physics_phase2_uv
    python -B -m unittest tests.test_numerical_consolidation tests.test_matching_layout tests.test_organised_rge tests.test_workflow_layout

To repeat with MF reference, change strict_reference_scale in a generated
inputs/fermion.json (copy to a new file), then:
    python -B solve.py --input path/to/copied.json --mode strict_one_loop --out output/physics_phase2_mf

Inspect manifest.json -> triangle_check and rge_bookkeeping. To test the
native split-real route for all six models, use the Phase 1 commands, with
fresh F outputs for each model. The per-heavy Cartesian decomposition is
NOT an evaluator of arbitrary native hard_c5_candidate.txt expressions;
the existing native fingerprint gates must not be bypassed.

## Outstanding
No Wolfram runtime here, so native split-real execution and comparison
against specialised D(-2) remain unverified. Complete native finite
LLSS at F, full dim-5 mixing and threshold wavefunction/EOM terms,
native complex-phase dictionaries, additional operator channels, and
physical all16 C5 certification remain outstanding. A leading-power
triangle comparison does not control higher-dimensional corrections
when a heavy scalar approaches a heavy fermion mass.
