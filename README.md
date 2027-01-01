# T3 research pipeline

Latest numerical architecture: [common in-memory execution and interfaces](docs/NUMERICAL_FINAL_EXECUTION.md). Maintained Numerical has 38 source files; preserved conditional studies live under validation. Existing root outputs have been cleared; regenerated output files may be committed to Git. See [output reset](docs/OUTPUT_RESET.md).

Latest physics extension: [general Cartesian quartics, matching and all-phase validity boundaries](docs/LAGRANGIAN_PHYSICS_ALL_PHASES.md). Native matching is still conditional; the general Cartesian basis is independent of the named Wolfram coupling dictionary.

Current validation ownership: [physics validation consolidation](docs/VALIDATION_ARCHITECTURE.md). Historical campaigns are archived; remaining conditional physics references are not promoted to production.

Current input and maintenance layout: [configuration and output organisation](docs/INPUT_MAINTENANCE_LAYOUT.md).

Current repository consolidation: [core ownership and historical study retirement](docs/CORE_STUDY_LAYOUT.md). The redundant `model/`, `physics/` and `t3/` packages are removed. Historical thesis campaign commands are archived separately; retained validation dependencies remain available.

RGE cleanup and source ownership: [RGE phases 1–3](docs/RGE_PHASE_1_3.md).

Current numerical architecture: [organised numerical package](docs/NUMERICAL_ORGANISED_LAYOUT.md). All numerical running uses one log-scale IVP backend. The two matching thresholds, source conventions, benchmark data and independent checks retain their explicit boundaries. Apply the cumulative local cleanup installer rather than overlaying files; it also removes stale project bytecode caches and empty project directories. For standalone imports/tests, set `$env:PYTHONDONTWRITEBYTECODE = "1"` in PowerShell.

For the current two-phase source consolidation (105 → 65 Lagrangian source files), see [Lagrangian refactor](docs/LAGRANGIAN_REFACTOR.md). Apply the replacement bundle to the existing local Git checkout. The older distribution notes below describe the historical first cleanup.

This cleanup is based on main 423ed2f4ebb3bfde2d7c0efff262f9afeacbc198. Install the cumulative replacement bundle into the existing local checkout using its preview/apply installer. A simple overlay would leave obsolete paths in place. See audit/README.md for the historical distribution record; the current file layout is documented above.

The former standalone `scripts/` tree has been removed. Workflows now live with their responsible domain; see [workflow layout](docs/WORKFLOW_LAYOUT.md) and [command index](docs/WORKFLOW_INDEX.md). Historical research sources have been archived or moved into functional validation/reference and study directories; they are not part of the default numerical pipeline.

Latest source cleanup: [removal of the research directory](docs/FORMER_RESEARCH.md), following [subsystem consolidation](docs/SUBSYSTEM_CONSOLIDATION.md), following the [research and validation consolidation](docs/RESEARCH_CLEANUP.md), following the [streamline layout and verification](docs/STREAMLINE_LAYOUT.md). Historical benchmark-only commands and superseded validation launchers are retired; use the current workflow index for retained commands.

## Start here

Run in PowerShell from this directory with Python 3.12.

```powershell
py -3.12 -m venv .venv
$py = ".\.venv\Scripts\python.exe"
& $py -m pip install -r requirements.txt
& $py -m pytest -q tests
& $py pipeline.py inventory --all
& $py pipeline.py symbolic --self-test
& $py pipeline.py solve --uv-demo all --compare --summary-only --out runs/check
```

The inventory and self-test inspect sources. The synthetic comparison exercises the restricted numerical solver. Neither runs a Wolfram kernel. Run the following separately with licensed Wolfram, Matchete and RGBeta available to wolframscript. PDF rendering may require LaTeX.

```powershell
wolframscript -code 'Needs["Matchete`"]; Needs["RGBeta`"]; Print[$Version]'
& $py -X utf8 pipeline.py symbolic --model A_-2 --study check_A_m2 --run-id check_A_m2
& $py -X utf8 pipeline.py --restricted-production --dims 1 3 2 --alpha -2 --threshold F --threshold S1 S2 --numerical --study sequential_A_m2
```

The first native run builds general UV and EFT1 renormalisable interactions and RGEs. Omit --model and choose a new study and run ID for the catalogue. B_-1 and C_-1 retain a mixed mass basis limitation in Matchete. The second run uses restricted matching. Its default CLI order is now UV → remove F at MF → remove all scalars at MS → SMEFT. Explicit threshold groups remain available for legacy studies. Native products go under output/ and Reports/output/. There is no automatic general-symbolic to general-numerical matching bridge.

Use pipeline.py scan --help and pipeline.py fit --help for the original scan and bounded optimiser. A real fit needs a compatible scan configuration with parameter bounds, generated trajectory inputs and a successful seed result. The frozen reference configs are inputs under configs/benchmarks/. The optimiser unit test uses a toy residual. It does not reproduce a physics fit.

To regenerate the scalar definitions from the included manifest, run in a clean working copy. These commands rewrite tracked source files.

```powershell
& $py validation/lagrangian/GenerateGeneralScalarWLManifest.py
& $py RGE/running/rgbeta/GenerateQuarticRegistry.py
& $py -m pytest -q tests/integration/test_validation.py
```

## One UV input through neutrino observables

The default comparison below uses synthetic benchmarks. Run in the extracted directory with Python 3.12. Choose new result directories on repeat runs.

```powershell
python -m pip install -r requirements.txt
python solve.py --uv-demo all --compare --summary-only --out runs/uv
python solve.py --uv-demo A_-4 --compare --out runs/example
python solve.py --input runs/example/A_-4/inputs/fermion.json --out runs/replay
```

The first calculation keeps just summary.csv and summary.json. Omit --summary-only to keep all matrices and editable inputs. The default mode uses RGE improvement. The --compare option also runs strict matching from the same endpoints. The strict/ folder holds the second threshold calculation. The relative_c5_shift_ms column is the Frobenius norm of improved minus strict C5 divided by the strict norm. A zero denominator produces a blank. The two summaries include the mass ordering. Read absolute PMNS entries in the JSON.

The calculation runs from 1 PeV down to 100 TeV, removes all fermions together, evolves the scalar EFT to 1 TeV, removes all heavy scalars together, then runs the SMEFT to 91.1876 GeV. These are demo scales. The general input requires mu_uv_gev > mu_f_gev > mu_s_gev > the low scale. The heavy masses are nondegenerate in the demo. The solver does not fit the SM, electroweak vacuum or neutrino data.

### Editing a UV point

Use format T3-cartesian-UV-v1. All coupling and mass inputs in this format are at mu_uv_gev. Complex matrices are objects with equal-shaped real and imag arrays.

- Give gY, g2, g3, lambdaH inside sm_at_uv. The top-level ye, yu and yd are 3 by 3. gY uses ordinary SM hypercharge. The Higgs quartic convention is lambdaH (H†H)²/2.
- Y has shape 2 by 3 by K in the Cartesian convention below. The optional independent YConj is 3 by K in the six self sectors. Native PL inputs are supported at MF only. Their product factors cannot determine individual UV vertices.
- Supply positive majorana_masses_gev for B_-1 and C_-1 or dirac_masses_gev otherwise. Alternatively replace the list with heavy_mass_matrix_gev, a complex K by K matrix, symmetric in Majorana models. For Dirac masses the row field couples to the first vertex. The internal rotation acts on both Yukawa columns at MF.
- scalar_diagonal_gev2, scalar_mixing_gev2 and higgs_mass2_uv_gev2 set the quadratic terms. The Higgs mass input is the coefficient of H†H. scalar_self_uv is [u1,u2,w] with the convention in the scalar section below.
- Give lambda5 for B,C or lambdaT3 otherwise. Additional invariant interactions may be supplied via additional_quartics_uv as rows [a,b,c,d,value] with sorted zero-based real-field indices and one entry per permutation orbit. Each value adds a fourth derivative of V. Order is H, S1, S2, interleaving real and imaginary components. Only HHSS and SSSS are allowed. Supply complete invariant combinations. The Ward test rejects inconsistent tensors.
- Defaults are dynamic_scalar and t3_triangle. The high-scale example retains illustrative SM couplings from the earlier template as UV inputs. Do not interpret differences from older demos as a pure UV correction.

### What the checks mean

The report gives the gauge couplings at both thresholds, running fermion masses, mass rotation residual and scalar Ward diagnostics. The input background NPZ stores the original heavy flavour matrix at MF and the rotated vertices. The spectral UV integral uses the diagonalised heavy states. The direct calculation in C5_direct_propagators uses the original matrix propagators. Both use the same MF Yukawas and the MS scalar reference. Neither integral is used to adjust the EFT result.

The solver assumes inert scalars, no cubic interactions and the specified lepton vertices. It runs dimension-four couplings across thresholds with tree continuity. It includes the leading hard triangle and the scalar bubble in a restricted dimension-five sector. It does not include general finite renormalisable threshold corrections, a certified full operator basis, complete finite LLSS and wave-function matching, or pole masses. The numerical checks do not establish a complete one-loop calculation.

## Portable app and tests

To build one portable Python file, run the following commands from the extracted root. The app still needs NumPy and SciPy. It contains its own demo input.

```powershell
python solve.py --build-app T3.pyz
python T3.pyz --uv-demo all --compare --summary-only --out runs/portable
```

The numerical solver and its portable build use only NumPy and SciPy. Native exporters and optional validation/study modules remain for regeneration. Archived historical campaigns require the original source checkout.

## Earlier entry points

Use paired EFT1 Wilson and scalar-background inputs at the scalar threshold for any of the 16 assignments. A separate restricted 16-model diagnostic starts at the fermion threshold. The 16 synthetic examples exercise the calculation and are unsuitable as model predictions.

## Run with Python 3.12

From the folder containing solve.py, use a fresh output path on each run.

```powershell
python -m pip install pytest
python solve.py --fermion examples/numerical_example.json --mode strict_one_loop --out runs/fermion
python solve.py --demo all --out runs/demo
python solve.py --wilson runs/demo/A_-4/inputs/wilson.json --background runs/demo/A_-4/inputs/background.json --low 91.1876 --out runs/replay
python -m pytest -q tests
```

Use --demo B_-1 for one model. The demo saves paired examples under each model's inputs folder. Each JSON specifies a sibling NPZ with numerical arrays. The replay above remains synthetic. For an actual calculation supply both manifests from the same model, seed, matching context, source and scales with their corresponding NPZ files. Use a fixed common MS below MF. The scalar rotation must map the background coordinates to the supplied Wilson basis. See the input checks in Numerical/Pipeline.py.

## Calculation

1. Project the supplied full Wilson tensor onto LLHH and LLSS. The convention is C[nu,nu,H0R,H0R] = C5/4.
2. Diagonalise the full real scalar mass matrix and integrate all scalar eigenstates out together at MS. Add the conditional quartic bubble and any separately identified independent hard term to the EFT1 C5. The default rge_improved mode uses evolved coefficients. The strict_one_loop option requires a tree MF tensor and a truncated MS endpoint. Neither adds a second leading logarithm.
3. Run C5 and the full SM Yukawas to the requested scale using the one-loop solver. Use the fixed default v = 246.22 GeV and m_nu = -v² C5 / 2. Rotate with the left singular vectors of the evolved charged-lepton Yukawa matrix before Takagi factorisation.
4. Read summary.json for the mass ordering, labelled masses in eV, splittings in eV² and absolute PMNS entries. AUTO selects the closer squared-mass pair as the solar pair. Mixing columns are ambiguous for exactly degenerate states. Each model's manifest.json records executed stages, input hashes and limitations. The NPZ outputs retain complex coefficients.

These are running masses. Other finite diagrams, wavefunction terms, full operator closure and source normalisation remain uncertified. A successful run only validates the supplied numerical path.

## Restricted fermion-threshold diagnostic

The --fermion option takes the JSON structure in examples/numerical_example.json. All inputs to this option are flagged synthetic. The legacy B_-1 example uses singlet Majorana fermions in their diagonal positive mass basis, matched together at MF. The scalar doublets are D = (epsilon S1*, S2). Y[r,p,k] couples doublet r to lepton p and heavy eigenstate k. Complex arrays use real and imag blocks. The two diagonal scalar masses squared and the upper-right mixing entry in GeV² refer to (S1, epsilon S2*). The scalar mixing pair is [real, imaginary].

With L containing -M NN/2 - J N, tree elimination gives +J M^-1 J/2. The portal potential is lambda5[r,s] (H†D_r)(H†D_s)/2 + h.c. summed over both doublets. The code constructs the symmetric tensors in real components. Only this portal enters the EFT1 anomalous dimension. Gauge and light Yukawa terms vanish by construction. The scalar couplings and mass background are fixed. Running of other couplings, UV evolution, finite hard matching at MF, model generation and fitting are excluded. The general crossed-term problem remains unresolved.

The strict result at MS combines the first-order EFT1 endpoint with a scalar bubble using the tree tensor. In the complex scalar mass basis the reference contribution is

    sum(r,s,k) Y[r,p,k] Y[s,q,k] conj(lambda5[r,s]) / (16 pi² M[k])
        times integral_0^1 dx log((x m[r]² + (1-x) m[s]²) / MF²).

This checks the computed soft terms only. It does not include the hard UV remainder. The rge_improved option uses the integrated Wilson tensor and hence resums only this restricted flow. All scalar eigenstates leave together at MS. The separately supplied sm_at_ms, ye, yu and yd set the SMEFT initial state. Holding them fixed while moving MS changes the low-scale predictions. The scale cancellation test applies to the strict C5 at MS alone.

The result includes inputs/fermion.json and the generated Wilson and background files. The Wilson NPZ retains tree, strict and integrated tensors. The endpoint files can be replayed with --wilson and --background using the same mode. Do not add a second LLSS running logarithm.

## Cartesian tree inputs for all 16 assignments

Run python solve.py --fermion-demo all --out from_MF. Edit a saved MODEL/inputs/fermion.json and replay with --fermion PATH and a new output directory. Use --mode strict_one_loop for the fixed-order threshold check.

T3-cartesian-quartic-v1 uses two 3 by K complex Y arrays. B_-1 and C_-1 use majorana_masses_gev. Other models use dirac_masses_gev and one vertex per partner. Use positive diagonal masses. Set scalar_mixing_gev2 to [0,0] outside mixed and self sectors. For self sectors the split is m² ± 2|mu|. Extra conjugate vertices default to zero.

D1 is epsilon S1* for doublets and S1* otherwise. D2 is S2. The singlet and triplet contractions use epsilon (epsilon12 = +1) and epsilon sigma_a / sqrt(2). The Dirac metric is epsilon for doublets and identity otherwise. B and C use symmetric lambda5 with zero diagonal for Dirac inputs. A, D and E use lambdaT3 = [real, imaginary] with potential

    (lambdaT3/2) (H† sigma_a epsilon H*) X_a + h.c.

X is D1 D2_a for A, D1_a D2 for D and i(D1 cross D2)_a for E. These inputs use Cartesian vertex coefficients. Do not substitute unconverted native couplings. The checks in tests/lagrangian/test_fermion_reference.py cover electroweak invariance and strict complex C5 in this convention. The restrictions on EFT1 running and missing hard terms above still apply.

## Archived PL Yukawas

For any of the 16 models, set format to T3-native-PL-cartesian-portal-v1 in a saved fermion.json. Supply unbarred native y1 and y2 as the two Y arrays. Keep the scalar potential in the Cartesian convention above. The solver conjugates both Yukawas and multiplies the LLSS tree once by the signed factor recorded in inputs/wilson.json. This does not import native quartics or a full Matchete model. In B_-1 the solver also reverses the relative sign of y2 before forming the Majorana current. Supply both matrices without manual sign changes.

For the six self-bilinear assignments an optional YConj object has real and imag arrays of shape 3 by K. This independent coupling multiplies the conjugated scalar leg. It means y1Conj for alpha = 0 and y2Conj for alpha = -2. It is not computed by conjugating Y. The native format accepts the unbarred coupling. Other sectors reject this key. The example generator omits it. A zero value reproduces the restricted two-vertex tree.

## Native tree and archived scalar portals

Run python solve.py --native-demo all --out native_run and edit MODEL/inputs/fermion.json inside that directory. Use --fermion to replay. The synthetic examples use the same mass and flavour template as the Cartesian examples with different portal inputs. They are not fitted benchmark points.

T3-native-PL-HHSS-v1 takes the native tree Yukawas described above. Replace top-level lambda5 or lambdaT3 with a native_portal object. Supply lambdaT3 as [real, imaginary] and all applicable real coefficients, including explicit zeros. For scalar i, a singlet needs lambdaHiInv1, a triplet lambdaHiInv2 and a doublet both. Substitute 1 or 2 for i. For example, A_-4 accepts

```json
{"native_portal":{"lambdaT3":[0.08,0.01],"lambdaH1Inv1":0.01,"lambdaH2Inv2":0.02}}
```

These are the original-field HHSS terms present in the archived full16_symbolic seeds. They supply no independent diagonal lambda5 entries for mixed doublets. Other allowed quartics, including extra triplet invariants, are outside this format. The solver freezes these coefficients between MF and MS. It omits HHHH and SSSS from this diagnostic and does not run the UV theory or add finite MF matching.

## Finite fermion matching for the T3 triangle

Use python solve.py --matched-demo all --mode strict_one_loop --out matched. This selects the synthetic native inputs and adds "fermion_matching": "t3_triangle". The same key works with any supported fermion input. The default "tree" preserves earlier results, including --native-demo. All fermions leave at MF. All scalars leave at MS.

For each fermion eigenstate k the MSbar hard contribution to the full LLHH tensor is

    sum_ab C_tree[k,ijab] q[ABab] (1 + log(MF²/Mk²)) / (32 pi²).

The tree coefficient already contains 1/Mk. The improved solver evolves the sum of tree and hard boundaries. Strict mode runs only the tree at first order and uses the tree for the scalar bubble. The hard contribution is already in C5_EFT1_MS and must never be supplied again at MS.

Inspect MODEL/manifest.json under triangle_check. The complex matrices C5_hard_MF, C5_UV_exact and C5_UV_leading are saved in MODEL/inputs/wilson_at_MS.npz in inverse GeV. Comparisons are relative Frobenius differences at MS, before SMEFT evolution. Strict comparisons are null in improved mode. The direct UV calculation shares the input tensors. It independently evaluates the mass integral, without testing absolute vertex conventions.

This implements the leading dimension-five hard term for the two-Yukawa, one-portal topology. It excludes finite corrections to LLSS, UV running, other operators and higher powers of scalar masses over heavy masses. Use a substantial mass hierarchy. The exact-loop difference is a diagnostic and is never added to the EFT.

## Light SM running between thresholds

Use python solve.py --running-demo all --out running. This is the matched synthetic demo with "eft1_flow": "light_sm". Use the same key with --fermion to enable it on a saved input. Omission selects "quartic_only" for backward compatibility. For a comparison use --matched-demo all in another output directory.

Light couplings supplied at MS are evolved upward to MF to set the EFT1 background, with both heavy scalars active. The Wilson coefficients then evolve downward from the common fermion threshold. All heavy scalars leave together at MS. The independent SM evolution below MS is unchanged. See inputs/wilson.json for the EFT1 solver and high-scale gauge and Higgs values.

The restricted LLHH/LLSS system includes electroweak gauge terms, charged-lepton flavour, the Higgs Yukawa trace, Higgs self coupling and HHSS mixing. The scalar masses and HHSS couplings are fixed. Heavy scalar self quartics, extra operators and UV running remain outside the calculation. The strict C5 at MS retains only first order. A change from gauge and Yukawa running of an already loop-induced C5 enters the improved result at higher order.

## Running scalar potential and mass matrix

Run python solve.py --scalar-demo all --out scalar_run. The saved inputs/fermion.json files use eft1_flow = dynamic_scalar. Replay one with --fermion and a new --out directory. The earlier running-demo still freezes the portal and masses.

In this mode use the following scale assignments.

- At MF supply the heavy mass parameters in GeV² including mixing, higgs_mass2_mf_gev2 (coefficient of H†H), and heavy fermion masses and Yukawas.
- At MS supply the light couplings, the HHSS portal and scalar_self_ms = [u1,u2,w]. The latter adds u1(S1†S1)²/2 + u2(S2†S2)²/2 + w(S1†S1)(S2†S2) to V. The demo takes [0.12,0.10,0.03] and Higgs mass squared -7800 GeV² at MF. These are illustrative choices. All other pure heavy quartics start at zero at MS and may be generated by running.

The solver reconstructs the dimensionless EFT1 background from MS up to MF. The real mass matrix and Wilson coefficients evolve down. All heavy scalars are removed together using the evolved MS mass matrix. The Higgs mass parameter participates in the quadratic evolution. The low-energy calculation still uses a fixed electroweak vev without a fit to the Higgs potential.

The improved hard term uses MF quartics. The default strict reference uses MS quartics throughout the one-loop amplitude, with the same evolved MS masses as the direct UV comparison. Dynamic scalar inputs can instead select strict_reference_scale="MF" for a common MF fixed-order background; see the phase 2 documentation. The two hard terms are stored separately in inputs/wilson_at_MS.npz. See scalar_running in manifest.json and the full matrices in inputs/background.npz. Scalar running is restricted to the unbroken Z2-even potential and inert heavy scalars. No extra Yukawa couplings, UV evolution or complete finite threshold calculation is implied.

### Current validation and reference ownership

See [validation consolidation](docs/VALIDATION_ARCHITECTURE.md) for maintained paths, retired commands, source-gating limitations, and verification results. The old class-specific conditional and one-scale fit campaigns are archived, not alternate production entry points.


Current [Lagrangian physics phase 2](docs/LAGRANGIAN_PHYSICS_PHASE2.md). Previous [Lagrangian physics phase 1](docs/LAGRANGIAN_PHYSICS_PHASE1.md). Previous [Lagrangian architecture](docs/LAGRANGIAN_ARCHITECTURE_LAYOUT.md). Previous [Lagrangian workflow consolidation](docs/LAGRANGIAN_WORKFLOW_LAYOUT.md). Previous [Lagrangian complexity cleanup](docs/LAGRANGIAN_COMPLEXITY_LAYOUT.md). Matching layout: [native matching organisation and command migration](docs/NATIVE_MATCHING_LAYOUT.md). Previous [joint scalar-threshold reference layout](docs/VALIDATION_ARCHITECTURE.md).
