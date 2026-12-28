# General Cartesian physics and native matching boundary

EFT order: UV -> integrate out all fermions at MF -> scalar EFT1 ->
integrate out all scalars at MS -> SMEFT. The new capabilities extend
Phases 1 and 2 without adding production modules. The complete native
one-loop calculation is still not certified.

## Independent real scalar quartics

For the unbroken gauge group, represent each scalar by canonically
normalised real Cartesian components. Construct the symmetric fourth-power
representation of the gauge generators, retaining Z2-even HHSS and SSSS
sectors. Their common kernel gives a complete invariant space in each
sector. The independent singlet count uses the zero hypercharge weight
multiplicity at SU(2) doubled weight 0 minus that at weight 2. Coordinates
are real and Frobenius-orthonormal, with V = Q_abcd phi_a phi_b phi_c phi_d/4!.
Higgs self-coupling remains lambdaH. The ordered basis is constructed by
projecting coordinate axes and orthonormalising in deterministic order.

Inputs may replace **all** legacy portal and BSM self-quartic inputs with
"quartic_basis_coefficients": {"version":"T3-real-Cartesian-invariant-quartics-v1",
"HHSS":[...],"SSSS":[...]}. Use the catalogue command for the index and
normalisation, not the named Wolfram coupling order. This does not provide
the missing named native coupling/CG dictionary. Random coefficients in
the demos need not be bounded from below or fit neutrino data.

| Models | HHSS | SSSS |
|---|---:|---:|
| A_-4, D_+2 | 5 | 4 |
| A_-2, A_+0, D_-2, D_+0 | 9 | 10 |
| B_-3, B_+1, C_-3, C_+1 | 8 | 4 |
| B_-1, C_-1 | 14 | 10 |
| E_-4, E_+2 | 6 | 7 |
| E_-2, E_+0 | 10 | 15 |

## Additional matching and running

- Real bilinear phase coordinates: apply a full phase to the first
  species for mixed-complex bilinears, or a half-phase for self-bilinears.
  Rotate all scalar couplings and both Yukawa vertices, including the
  independent conjugate vertex. This is a Cartesian basis operation, not
  a native symbolic matching certification.
- Scalar threshold: zero-momentum heavy-real-scalar Coleman-Weinberg
  potential. For a Higgs direction i and heavy mass eigenstates a,b,
  delta mH^2 = sum_a Q_iiaa m_a^2(log(m_a^2/muS^2)-1)/(32 pi^2);
  delta lambdaH = -sum_ab Q_iiab^2 B0bar(m_a^2,m_b^2;muS)/(32 pi^2).
  Input flag "apply_scalar_potential_threshold": true uses the resulting
  quartic shift in subsequent SMEFT running, opt-in only. Higgs mass shift
  is reported but the fixed vev is not altered. This is not full momentum-
  dependent or EOM-reduced scalar threshold matching.
- Light Wilson beta: compare the retained L-sector evolution against the
  candidate general six-term Weyl anomalous dimension including eC.
  The all-model test finds agreement in the tested LLSS/LLHH subspace.
  This does not establish closure of every general EFT operator class.

## External finite fermion LLSS boundary

Optional input "finite_fermion_llss_source" names a JSON file (relative to
the input file or absolute). Its sibling NPZ contains complex tensors
tree, uv_pole, uv_finite, eft_pole, eft_finite, counterterm_pole,
counterterm_finite in (p,q,i,j,a,b) order. Their loop factors are already
included. JSON fields:
- format: t3-llss-renormalised-regions-v1; model; scheme: MSbar;
  mu_f_gev; scalar_labels (exact order).
- canonical_weyl_normalization, loop_factor_included,
  all_heavy_fermions_integrated_together, both_scalar_multiplets_retained,
  eft1_soft_subtraction_complete, counterterms_included,
  operator_normalization_verified: all true.
- yukawa_inventory: y1_y2 or y1_y2_yconj, as applicable.
- tensor_npz (sibling filename), tensor_npz_sha256,
  renormalisable_input_sha256 (SHA256 of the sorted compact JSON input
  excluding finite_fermion_llss_source, as computed by CartesianInputs).

The code verifies tree agreement, scale, ordering, hashes and electroweak
Ward identities, then tests UV-EFT+counterterm pole cancellation.
Completeness declarations are NOT independent proof. No genuine native
loop source is bundled. Synthetic subtraction is tested. A finite one-loop
LLSS boundary is inserted in the resummed evolution; its subsequent scalar
loop contribution is formally two-loop and excluded from strict one-loop C5.

## Commands (repository root)

    python -B -m Numerical.running.Cartesian --quartic-basis all --out output/general_quartic_basis.json
    python -B solve.py --uv-demo all --general-quartics --compare --out output/physics_general_all16
    python -B -m Lagrangian.matching.Runner --native-batch all --out output/native_batch --plan
    python -B -m Lagrangian.matching.Runner --native-batch all --out output/native_batch --mixed-inputs output/native_mixed_inputs
    python -B -m unittest tests.test_numerical_consolidation tests.test_matching_layout tests.test_organised_rge tests.test_workflow_layout

Native batch executes fresh fermion then scalar candidate stages, writes
logs and hashes, stops dependent stages on failure, and records status.
B_-1/C_-1 need matching native mixed mass-input JSON documents named
B_-1.json and C_-1.json under the indicated input directory. The batch is
not itself an EFT1 RGE integration. Native Wolfram is absent here.

## Verification and remaining scope

- 16/16 general invariant bases agree with independent representation
  counts; sampled maximum quartic Ward residual 4.22e-16.
- All16 strict triangle vs leading-power direct relative residual <=
  9.81e-15; full direct vs spectral <= 1.12e-14; full exact triangle vs
  sequential leading-power difference <= 7.54e-4 for synthetic hierarchies.
- All16 with MF strict reference and scalar potential threshold enabled:
  strict triangle closure <= 2.62e-15.
- Eight phase-sensitive models: Cartesian covariance <= 6.41e-16.
- Tested light Wilson beta vs six-term candidate <= 1.41e-15.
- Six new tests pass. Broad unittest: 604 tests, 599 pass, 4 skip,
  1 pre-existing A_-4 source fingerprint failure (not bypassed).
- Fixed a previous UV demo metadata initialisation error.

Still needed: execute native batch with Wolfram/Matchete, derive physical
finite UV-minus-EFT LLSS coefficients and signed basis conversion, certify
native/general Cartesian coupling dictionary, prove complete operator mixing
and scalar threshold (including field and parameter redefinitions), and
compare full physical C5 directly against sequential C5. The existing
strict triangle reference is a defined subset, not full one-loop matching.
