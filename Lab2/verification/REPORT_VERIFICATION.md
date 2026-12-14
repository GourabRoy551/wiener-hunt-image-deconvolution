# Verification of the combined Wiener-Hunt DOCX report

The report is largely correct in its main derivations and reconstruction results, but some statistical statements need correction or qualification. This audit used MATLAB R2025a Update 1 on the laptop, the supplied data and helpers, and the existing Lab1 function. The original DOCX, Lab1 files, and supplied helpers were retained unchanged.

## Lab 1: existing work verified

All 603 stored distance values per dataset (201 mu values x 3 distances) reproduce exactly. The existing deconvWH function also agrees with an independent analytical Fourier multiplier to approximately machine precision. Direct spatial circular convolution, FFT scaling, and noiseless inversion checks pass.

| Dataset | Observed Delta2 | Inverse Delta2 | Optimal mu: Delta2 / Delta1 / DeltaInf | Minimum Delta2 |
|---|---:|---:|---|---:|
| DataOne | 0.04315431 | 0.098880352 | 0.0316227766 / 0.1 / 0.00794328235 | 0.02023852 |
| DataTwo | 0.06898009 | 27001.241 | 0.0158489319 / 0.0794328235 / 0.00630957344 | 0.03001109 |

The three optimal distances, their ordering, the inverse-filter failures, the large-mu plateaus, and the comparisons of the alternative penalty kernels are consistent with the report. The quoted SNR near 22 dB is valid for a mean-subtracted blurred signal (22.18 dB and 22.08 dB); the report should state that convention. Using total true-image energy instead gives about 24.67 dB. The report's TP1 figures use an unnormalised FFT (DC about 145,700); the supplied unitary MyFFT2 gives DC about 569. Both are valid when used consistently.

## Lab 2: new independent MATLAB run

The primary runs follow Table 1: x0=y; 1000 iterations; burn-in 100; zero Gamma hyperparameters; supplied RNDGamma and RNDGauss; N/2 shape as in the PDF. Gradient and squared-Laplacian penalties were run for both datasets. Ground truth was used after sampling for evaluation and in one explicitly labelled starting-condition diagnostic; it was not used to select the primary hyperparameters.

| Dataset | Penalty D | gamma_e | gamma_x | mu | Noise SD | Posterior mean Delta2 | Report Delta2 |
|---|---|---:|---:|---:|---:|---:|---:|
| DataOne | gradient | 48.9399 | 0.253501 | 0.00518243 | 0.142945 | 0.0401275 | 0.040 |
| DataOne | laplacian | 22.0474 | 0.288121 | 0.01306985 | 0.212972 | 0.0170090 | 0.017 |
| DataTwo | gradient | 21.0062 | 0.172385 | 0.008206807 | 0.218186 | 0.0320568 | 0.032 |
| DataTwo | laplacian | 19.8865 | 0.317764 | 0.01597981 | 0.224244 | 0.0286241 | 0.029 |

The main tables and qualitative conclusion reproduce: the gradient prior underestimates noise for DataOne; it works better for DataTwo; the squared-Laplacian penalty improves both restorations. Stochastic sample values and intervals are not expected to match the original unknown Python seed exactly.

## Uncertainty values verified

The report's approximate coverage percentages are reproduced below. These are pointwise model intervals evaluated over this image; they are not a guarantee of calibrated uncertainty.

| Dataset | Report coverage | MATLAB sample-SD coverage | Mean posterior SD | Rao-Blackwell coverage |
|---|---:|---:|---:|---:|
| DataOne | 88% | 87.5412% | 0.585281 | 87.5687% |
| DataTwo | 99% | 98.9944% | 1.197245 | 99.0082% |

## Corrections and qualifications for the DOCX

1. **Section 3.7: 'as predicted by Q7' is too strong for the full posterior mean.** Q7 establishes E[x | gamma_e,gamma_x,y] = x_WH(gamma_x/gamma_e). Averaging over uncertain precisions gives E[x | y] = E_gamma[x_WH(gamma_x/gamma_e)], which generally differs from x_WH(E[gamma_x/gamma_e]). The finite Gibbs image mean also has Monte Carlo error. State that the images are numerically close, and define the comparison metric. The strict 'within 1%' claim is slightly exceeded for DataTwo in this run.

| Dataset | Finite sample mean vs plug-in image | Average conditional mean vs plug-in image |
|---|---:|---:|
| DataOne | 0.5064% | 0.00242% |
| DataTwo | 1.0598% | 0.00149% |

2. **Section 3.7: define the Laplacian prior correctly.** The 1/frequency^4 prior and the reported improved results use D=L, the four-neighbour Laplacian, hence Pi=D' D=L' L. Saying 'Pi is the four-neighbour Laplacian' instead describes a different prior with low-frequency spectrum 1/frequency^2. Replace it with 'D is the four-neighbour Laplacian and Pi=L' L'.

3. **Sections 3.5 and 3.7: distinguish conditional from marginal uncertainty.** At fixed precisions the stationary circulant covariance has a constant pixel variance. After averaging over precisions, Cov(x | y)=E[Cov(x | gamma,y)]+Cov(E[x | gamma,y]); the second term may vary across pixels. The sampled maps are approximately uniform, with Monte Carlo fluctuations. For real images, conjugate Fourier bins are paired rather than all mutually independent; the provided RNDGauss correctly enforces this symmetry.

4. **Section 3.7: soften exact convergence/accuracy thresholds.** Trace stability around 50-100 iterations is an observation for these runs, not a proof of convergence. In particular, DataOne has split R-hat about 1.06 and only about 31 effective mu samples in 900 retained iterations, so precise posterior intervals merit longer independent chains. The 3000-iteration comparison supports stable point estimates, while the strict convergence claim remains stronger than this evidence. Seed/start/exact-Gamma comparisons are saved below. Similarly, 'within 2%' of the Laplacian grid oracle should be phrased approximately:

- DataOne: posterior-mean Delta2 is 0.488% above the grid-oracle minimum.
- DataTwo: posterior-mean Delta2 is 2.121% above the grid-oracle minimum.

The report's noninformative Gamma formulas, likelihood/prior constants, MAP solution, Gamma conditional moments, Fourier conditional mean and covariance, and square-root covariance scaling are correct under the handout's conventions. The N/2 versus (N-1)/2 DC-rank distinction is already noted in the DOCX and was checked numerically.

## Sample averaging verified

| Dataset | Delta2 after 1 / 10 / 100 / 900 retained samples | Final image sample Delta2 |
|---|---|---:|
| DataOne | 0.064011 / 0.042562 / 0.040442 / 0.040127 | 0.063611 |
| DataTwo | 0.127642 / 0.041798 / 0.033097 / 0.032057 | 0.130402 |

A single random sample's exact error depends on the random seed. The fall in error with averaging matches the report's conclusion.

## Sensitivity and convergence evidence

| Dataset | Variant | mu | Difference from primary |
|---|---|---:|---:|
| DataOne | different_seed | 0.0051064986 | -1.465% |
| DataOne | truth_start | 0.005106473 | -1.466% |
| DataOne | noise_start | 0.0051065032 | -1.465% |
| DataOne | exact_gamma | 0.0050942437 | -1.702% |
| DataOne | long_chain | 0.0051486479 | -0.652% |
| DataOne | intrinsic_rank | 0.0051058392 | -1.478% |
| DataTwo | different_seed | 0.0081905023 | -0.199% |
| DataTwo | truth_start | 0.0081905018 | -0.199% |
| DataTwo | noise_start | 0.0081904966 | -0.199% |
| DataTwo | exact_gamma | 0.0082185907 | +0.144% |
| DataTwo | long_chain | 0.008221476 | +0.179% |
| DataTwo | intrinsic_rank | 0.0081893155 | -0.213% |

| Dataset | Split R-hat: gamma_e / gamma_x / mu | Approximate ESS: gamma_e / gamma_x / mu |
|---|---|---|
| DataOne | 1.06055 / 1.03832 / 1.06218 | 29.7 / 52.2 / 30.6 |
| DataTwo | 0.99968 / 1.01863 / 1.01323 | 532.1 / 44.9 / 50.2 |

ESS and conventional split R-hat are diagnostics, not proofs; correlated draws contain less information than 900 independent draws. The change of starting image uses the same diagnostic random seed to isolate initialization effects. A distinct primary seed provides the independent-chain comparison.

## Files and integrity

- `code/`: complete MATLAB TP2 implementation, Lab1 verifier, sampler checks and figure/diagnostic builders.
- `results/lab2_summary.csv`: measured primary results.
- `results/*_gibbs.mat`: posterior summaries, parameter chains, selected running means and final image sample.
- `results/sensitivity.csv`, `additional_diagnostics.json`: robustness and convergence checks.
- `figures/`: twelve MATLAB PNG figures for the four primary runs.
- `verification/lab1/`: recomputed Lab1 curves, penalty-oracle table and precision checks.
- `verification/claim_comparison.csv`: machine-readable comparison of the main numerical claims.
- SHA-256 integrity check: **43 original files checked, zero changed**. Original DOCX remains unchanged.

All experiments were run in MATLAB. Python only extracted report text, recorded hashes and formatted this summary. The existing Lab1 main script was not rerun because it overwrites its output/report files; its actual deconvWH implementation and all stored numerical curves were independently recomputed without modifying that work.
