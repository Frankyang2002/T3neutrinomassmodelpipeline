# General T3 thesis rebuild

This campaign uses the existing 16-model sequential neutrino-mass pipeline with complex UV inputs. All fermions decouple at the common fermion threshold. The scalar EFT then runs to the common threshold determined by the evolved scalar spectrum. The final Weinberg coefficient runs to 100 GeV.

## Reproduction

Run from the repository root with the environment used for `studies.analysis.RunT3ThesisSequentialRebuild`. The original restricted campaign's fit JSONs and report tables are required as the reference. The runner reads the same recorded native matching and beta sources.

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
python -X utf8 -m studies.analysis.RunT3ThesisGeneralRebuild --jobs 8
if ($LASTEXITCODE -ne 0) { throw 'General rebuild failed' }
python -X utf8 -m studies.analysis.BuildT3ThesisGeneralTables
if ($LASTEXITCODE -ne 0) { throw 'General tables failed' }
$report = '.\Reports\output\thesis_new_pipeline\general_rebuild_v1'
Start-Process (Resolve-Path "$report\T3_Thesis_General_Tables.html").Path
```

Use `--phase fit`, `--phase transfer`, or `--phase zee` to regenerate individual stages. An individual computation stage accepts repeated `--model` arguments such as `--model D_-2`. The render stage requires complete saved results for all 16 models and the matching `--zee-points` setting. To evaluate a different UV seed or coupling strength, use new `--output` and `--report-dir` directories to keep both campaigns.

## Input and fit conventions

- The original UV masses, scales, SM inputs and real scalar coefficients are inherited. Each registered complex quartic keeps its benchmark real component and receives an imaginary component. The complex bilinears keep their nonzero benchmark values or start at 1% of the smaller scalar mass squared, then receive an imaginary component.
- The default imaginary scalar component is 20% of the corresponding magnitude. Imaginary quartic signs alternate in sorted parameter order to specify the numerical benchmark.
- The ordinary (Y_1,Y_2) matrices start from the restricted sequential refit plus a complex perturbation with 10% relative Frobenius norm. The independent conjugate seed has 20% of the Frobenius norm of the corresponding ordinary matrix. A seeded complex texture is chosen for each model. A(0), D(0), E(0) use `y1Conj` and A(−2), D(−2), E(−2) use `y2Conj`.
- The fit varies the complex Yukawa matrices against the original five normal-ordering oscillation observables. It proposes common lepton-flavour updates using the computed low-scale Takagi basis and scores each update through the full sequential pipeline. A numerical least-squares fit over the real and imaginary entries is available if those updates miss the thesis screen. The five-observable target leaves many equally viable textures and does not constrain CP phases or the absolute neutrino mass.
- Scalar inputs are fixed during a Yukawa refit. This study enables every registered interaction direction permitted in each model at one explicit point and uses the existing hierarchical dimension-five matching. Exploring scalar parameter space requires additional benchmark points.

## Comparison conventions

- Each individual fit file contains the restricted control, the expanded input before refitting, the expanded refit, and, when the conjugate Yukawa exists, a replay with its UV boundary set to zero at fixed refitted ordinary Yukawas and scalar inputs.
- The A(−4) and D(−2) donor transfers hold the corresponding ordinary matrices fixed. Every eligible recipient uses the same D(−2) fitted conjugate matrix in its registered `y1Conj` or `y2Conj` slot. This is a declared transfer convention across different representations. It allows comparison of the two ordinary donors without choosing model-specific conjugate refits.
- The Zee scan uses the original (T_1,T_2,T_3) directions, scaling a conjugate Yukawa by the same factor as its corresponding ordinary Yukawa. The compensation preserves the ordinary leading portal product. Independent scalar couplings can still change the low-energy observables along these directions.

The per-point records are under `output/parallel_t3/thesis_new_pipeline/general_rebuild_v1/`. The figures and tables are under `Reports/output/thesis_new_pipeline/general_rebuild_v1/`. Open `figure_manifest.json` for the figure-to-file mapping. The browser tables compare the expanded campaign to the previous restricted sequential rebuild.
