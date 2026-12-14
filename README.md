# Wiener–Hunt Image Deconvolution in MATLAB

Supervised and unsupervised image restoration for **TP1 and TP2** of the **Image reconstruction** course, Université de Bordeaux, Master's programme IPCVAI.

**Team:** Olena Mikhailova, Narmeen Sabah Siddiqui, Gourab Roy, and Ai Yamamoto.

We restore two blurred and noisy observations using the Wiener–Hunt method. TP1 derives and implements penalised least squares, studies inverse-filter instability, and selects regularisation parameters visually and against a reference image. TP2 estimates the image and regularisation hyperparameters with a Fourier-domain Gibbs sampler. We compare first-difference and Laplacian penalties and examine uncertainty, initialisation, sampling, and convergence.

## Final report

- **[Read the final 15-page PDF](report/Wiener_Hunt_TP1_TP2_Report.pdf)**
- [LaTeX source](report/Wiener_Hunt_TP1_TP2_Report.tex), [source bibliography](report/references.bib), and [build instructions](report/README.md)
- [Original combined DOCX report](TP1-TP2_Combined_Report_Wiener-Hunt_Narmeen_Siddiqui.docx)

The final report covers every TP1 question, TP2's mandatory questions and optional Fourier proof, both practical implementations, verified MATLAB results, and their interpretation. It contains 10 figures, 8 tables and 27 numbered equations. The printed report omits the References and Reproducibility and question coverage sections; source attribution and run instructions remain in the repository documentation. The DOCX is retained as the earlier report; the final LaTeX/PDF incorporates the mathematical and statistical qualifications identified during verification.

## Main results

The metric below is the relative **squared** pixel error, Δ₂ = ‖x̂ − x★‖² / ‖x★‖². Oracle parameters use the reference image. The primary Gibbs estimator selects its parameters without using the reference; the reference is used afterwards to evaluate it.

| Reconstruction | Data1 Δ₂ | Data2 Δ₂ |
|---|---:|---:|
| Observed image | 0.04315 | 0.06898 |
| TP1 gradient-penalty oracle | 0.02024 | 0.03001 |
| TP2 gradient-prior posterior mean | 0.04013 | 0.03206 |
| TP2 Laplacian-prior posterior mean | 0.01701 | 0.02862 |

The gradient-prior Gibbs estimates of μ are approximately **0.00518** and **0.00821**. The squared-Laplacian penalty improves both reconstructions. Stable point estimates do not establish precise posterior uncertainty: the report includes effective sample sizes and conventional split R-hat diagnostics.

![Data2 Laplacian-prior reconstruction: observation, posterior mean, one sample, reference, and posterior standard deviation](Lab2/figures/DataTwo_laplacian_images.png)

## Repository contents

| Path | Contents |
|---|---|
| [`Enseigne/Deconv/`](Enseigne/Deconv/) | Both original `.mat` datasets and the supplied Fourier/sampling helpers |
| [`Lab1/code/`](Lab1/code/) | Wiener–Hunt function, complete TP1 driver, and earlier report builder |
| [`Lab1/figures/`](Lab1/figures/), [`Lab1/results/`](Lab1/results/) | TP1 figures, restoration arrays, distance curves, and parameter tables |
| [`Lab1/report/`](Lab1/report/) | Earlier TP1 reports and their sources |
| [`Lab2/code/`](Lab2/code/) | Gibbs sampler, TP1 verifier, sampler checks, diagnostics, and figure builders |
| [`Lab2/figures/`](Lab2/figures/), [`Lab2/results/`](Lab2/results/) | TP2 figures, saved MATLAB runs, chains, posterior summaries, and sensitivity results |
| [`Lab2/verification/`](Lab2/verification/) | Numerical comparison with the DOCX and recomputed TP1 curves |
| [`report/`](report/) | Final team report, LaTeX/BibTeX source, generated tables, and scientific figures |

The assignment statements are included as [TP1](TP-Deconv-Wiener-Image.pdf) and [TP2](TP-Deconv-Image-Wiener-Hyper.pdf). Build caches, redundant ZIP archives, local logs, and internal review screenshots are not required to reproduce the included work.

## Data

`Enseigne/Deconv/DataOne.mat` and `DataTwo.mat` each contain:

- `Data`: the 256 × 256 blurred and noisy observation;
- `TrueImage`: the supplied reference image;
- `IR`: the 7 × 7 point spread function.

The handouts use the legacy names `Data1`, `Data2`, and `TrueIma`; the code handles the actual supplied filenames and variable names. Data provenance and helper attribution are recorded in [CREDITS.md](CREDITS.md).

## Reproduce the experiments

The work was run with **MATLAB R2025a Update 1**. Open a terminal in the repository root.

**TP1** regenerates its numerical results and figures:

```powershell
matlab -batch "run('Lab1/code/lab1_main.m')"
```

Its optional earlier-report publishing step uses Python and Pandoc. The MATLAB experiments and the committed final report can be used independently of that optional step.

**TP2 and verification**:

```powershell
matlab -batch "addpath('Lab2/code'); lab2_main; analyzeVerification"
```

The primary configuration is 1000 iterations, burn-in 100, initialization at the observed image, and seeds 20261215 and 20261216. Additional runs compare different seeds, reference/noise initialisations, exact Gamma sampling, 3000 iterations, and the intrinsic-prior rank correction. The reference initialisation is explicitly a diagnostic; it is not used in the primary runs.

Optional helpers read the saved MATLAB outputs:

```powershell
python Lab2/code/build_verification.py
python report/scripts/build_tables.py
matlab -batch "addpath('Lab2/code'); renderLab2Figures"
matlab -batch "addpath('report/scripts'); export_report_figures"
```

The Python scripts use the standard library and format measured results; they do not replace the MATLAB experiments. The repository copy uses relative integrity-manifest paths so that verification remains portable after cloning.

**Compile the final report** with MiKTeX or TeX Live, with `pdflatex` on `PATH`:

```powershell
cd report
.\build_report.ps1
```

Keep `figures/`, `tables/`, and the `.tex` file together. Raw data and MATLAB are not needed to compile the existing report assets.

## Verification

The complete 201 × 3 TP1 distance arrays per dataset reproduce exactly. The existing restoration function agrees with an analytical Fourier calculation to numerical precision. The new TP2 MATLAB runs reproduce the earlier report's main results, with expected sampling and rounding differences.

See [REPORT_VERIFICATION.md](Lab2/verification/REPORT_VERIFICATION.md), [lab2_summary.csv](Lab2/results/lab2_summary.csv), and [sensitivity.csv](Lab2/results/sensitivity.csv) for the numerical evidence and qualifications. The original course data, helpers, DOCX, and numerical MATLAB implementations are retained; packaging changes are limited to documentation, relative integrity paths, and repository metadata.

## Attribution

This is a team coursework repository. Please credit all four contributors when referring to the report or results; a citation record is provided in [CITATION.cff](CITATION.cff). The assignment handouts and supplied data/helper functions are course materials, separately attributed in [CREDITS.md](CREDITS.md). The retained source bibliography and credits distinguish the supplied materials from our calculations.
