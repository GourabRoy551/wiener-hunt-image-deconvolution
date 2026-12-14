# Lab 2 - Unsupervised Wiener-Hunt deconvolution

This folder completes TP-Deconv-Image-Wiener-Hyper.pdf in MATLAB and verifies the existing combined DOCX report. The original DOCX and Lab1 work are preserved.

Run from the course `IR` directory:

```powershell
matlab -batch "addpath('Lab_Work/Lab2/code'); lab2_main; analyzeVerification"
```

The data and professor's helper functions are read directly from `../Enseigne/Deconv`. The existing Lab1 deconvWH function is reused only for verification. No H or D system matrix is constructed.

The default settings are 1000 iterations, burn-in 100, initialization x=y and zero Gamma-prior hyperparameters. Primary seeds are 20261215 and 20261216. The exact-Gamma and initialization/long-chain checks are labelled separately. The sampler does not receive ground truth; evaluation occurs afterwards.

The complete findings, including corrections to the report's wording, are in [REPORT_VERIFICATION.md](verification/REPORT_VERIFICATION.md). Key numerical outputs are [lab2_summary.csv](results/lab2_summary.csv) and [sensitivity.csv](results/sensitivity.csv). Figures and full MATLAB results are in `figures/` and `results/`.

## Theoretical answers (TP2)

- Q1: ky=2/gamma_e; Cy=(N/gamma_e)*log(gamma_e/(2*pi)). These are independent of x.
- Q2: kx=2/gamma_x; Cx=(N/gamma_x)*log(gamma_x/(2*pi))+(1/gamma_x)*log(det(Pi)), for a proper positive-definite Pi. For the gradient prior handle its DC nullspace explicitly or use the intrinsic-prior convention.
- Q3: increasing gamma_x reduces prior variance and favours smaller pixel differences more strongly; Pi sets the correlation structure.
- Q4: mu=gamma_x/gamma_e. More noise or a stronger smoothness prior increases regularization. Common scaling leaves the conditional mean unchanged but changes its uncertainty.
- Q5: with rate beta=||y-Hx||^2/2 and shape N/2, E[gamma_e|x,y]=N/||y-Hx||^2 and Var=2*N/||y-Hx||^4. The mean is inverse residual power.
- Q6: E[gamma_x|x]=N/||Dx||^2 and Var=2*N/||Dx||^4 under the PDF's N/2 convention. The relative SD is sqrt(2/N). The intrinsic rank correction uses N-1 instead of N.
- Q7: Fourier diagonalization gives conditional variance 1/(gamma_e*|H|^2+gamma_x*R) and mean gamma_e*variance*conj(H)*Y, with R the transfer power of D. The image conditional mean is the Wiener-Hunt solution. Real-image Fourier samples must retain conjugate symmetry.

## Implementation

`gibbsWH.m` follows the PDF's Table 1 exactly: draw gamma_e, draw gamma_x, then draw the image. Parseval's identity permits the two quadratic energies to be calculated in Fourier coordinates. `RNDGauss` receives the mean and variance in those coordinates; it applies the square root internally. Retained image means and standard deviations are accumulated without storing hundreds of full samples. An additional Rao-Blackwell estimate separates conditional variance from variation of the conditional means.

The supplied RNDGamma is a Gaussian approximation to a Gamma distribution; this matches the assignment. The verification also runs MATLAB's exact `randg` sampler. Negative/nonfinite draws and invalid zero initializations are detected explicitly.

`lab2_main` creates all numerical outputs and figures. `analyzeVerification` reads the saved results to compute additional diagnostics. `renderLab2Figures` can regenerate figures alone. `build_verification.py` formats the verification notes and verifies the original-file hashes; it performs no deconvolution or sampling.
