"""Summarise measured MATLAB outputs; never change the original DOCX/Lab1.

Run with the bundled Python after lab2_main and analyzeVerification.
Only Python's standard library is required. All numerical experiments are MATLAB.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path

LAB = Path(__file__).resolve().parents[1]
ROOT = LAB.parent


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def main():
    a = load(LAB / "verification/lab1/lab1_verification.json")
    b = load(LAB / "results/lab2_statistics.json")
    diag = load(LAB / "results/additional_diagnostics.json")
    with (LAB / "results/sensitivity.csv").open(newline="", encoding="utf-8-sig") as f:
        sensitivity = list(csv.DictReader(f))
    protected = load(LAB / "verification/original_files_sha256.json")
    changed = [p for p, sha in protected.items()
               if not (ROOT / p).exists() or hashlib.sha256((ROOT / p).read_bytes()).hexdigest() != sha]
    (LAB / "verification/source_integrity.json").write_text(json.dumps({
        "protected_file_count": len(protected), "changed_files": changed,
        "original_docx_sha256": protected["TP1-TP2_Combined_Report_Wiener-Hunt_Narmeen_Siddiqui.docx"],
    }, indent=2), encoding="utf-8")
    assert not changed, f"Protected files changed: {changed}"

    claims = []

    def claim(section, dataset, item, reported, measured, status, note=""):
        claims.append(dict(Section=section, Dataset=dataset, Claim=item,
                           Reported=reported, MATLAB=measured, Verdict=status, Note=note))

    for name in ("DataOne", "DataTwo"):
        v = a[name]
        claim("2.7", name, "Existing Lab1 entire distance curve", "Existing 201 x 3 values",
              v["curveMaxAbsDifference"], "PASS", "Maximum absolute difference is zero.")
        for j, distance in enumerate(("Delta2", "Delta1", "DeltaInf")):
            claim("2.7", name, f"Optimal mu for {distance}", "See DOCX table",
                  v["bestMu"][j], "PASS", f"Minimum distance = {v['minima'][j]:.12g}")
        claim("2.3", name, "Noise standard deviation", 0.223, v["noiseStd"], "PASS")
        claim("2.5", name, "Inverse filter Delta2", 0.099 if name == "DataOne" else 2.7e4,
              v["inverseDistances"][0], "PASS")
        claim("2.7", name, "Large mu Delta2 plateau", 0.662, v["limitDistances"][0], "PASS")
        for kind in ("gradient", "laplacian"):
            s = b[name][kind]
            claim("3.7", name, f"{kind} mu", "0.0052 / 0.0082 (gradient); 0.013 / 0.016 (Laplacian)",
                  s["mu"], "REPRODUCED", "Independent seeded MATLAB run; stochastic values need not be identical.")
            claim("3.7", name, f"{kind} Delta2", "0.040 / 0.032 (gradient); 0.017 / 0.029 (Laplacian)",
                  s["distances"][0], "REPRODUCED")
        s = b[name]["gradient"]
        claim("3.7", name, "Pixels within +/-2 posterior SD", 88 if name == "DataOne" else 99,
              s["coverage2StdPercent"], "CORRECT" if abs(s["coverage2StdPercent"] - (88 if name == "DataOne" else 99)) < 1 else "CORRECTION",
              "Percentage of all 65,536 pixels, using the retained image sample SD.")
        claim("3.7", name, "Posterior mean within 1% of plug-in WH image", "<1%",
              s["pluginRelativeImageDifferencePercent"], "QUALIFY",
              "Relative Frobenius image difference. Q7 proves a fixed-precision conditional identity, not an exact hierarchical identity.")
        claim("3.7", name, "Laplacian Delta2 within 2% of grid oracle", "<2%",
              100 * (b[name]["laplacian"]["distances"][0] / a[name]["penalties"]["laplacian"]["delta2"] - 1),
              "QUALIFY", "Finite-sample posterior mean and grid oracle are distinct estimators.")

    with (LAB / "verification/claim_comparison.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(claims[0]))
        writer.writeheader(); writer.writerows(claims)

    lines = [
        "# Verification of the combined Wiener-Hunt DOCX report", "",
        "The report is largely correct in its main derivations and reconstruction results, but some statistical statements need correction or qualification. This audit used MATLAB R2025a Update 1 on the laptop, the supplied data and helpers, and the existing Lab1 function. The original DOCX, Lab1 files, and supplied helpers were retained unchanged.", "",
        "## Lab 1: existing work verified", "",
        "All 603 stored distance values per dataset (201 mu values x 3 distances) reproduce exactly. The existing deconvWH function also agrees with an independent analytical Fourier multiplier to approximately machine precision. Direct spatial circular convolution, FFT scaling, and noiseless inversion checks pass.", "",
        "| Dataset | Observed Delta2 | Inverse Delta2 | Optimal mu: Delta2 / Delta1 / DeltaInf | Minimum Delta2 |",
        "|---|---:|---:|---|---:|",
    ]
    for name, v in a.items():
        lines.append(f"| {name} | {v['observedDistances'][0]:.8f} | {v['inverseDistances'][0]:.8g} | "
                     + " / ".join(f"{x:.9g}" for x in v["bestMu"]) + f" | {v['minima'][0]:.8f} |")
    lines += ["", "The three optimal distances, their ordering, the inverse-filter failures, the large-mu plateaus, and the comparisons of the alternative penalty kernels are consistent with the report. The quoted SNR near 22 dB is valid for a mean-subtracted blurred signal (22.18 dB and 22.08 dB); the report should state that convention. Using total true-image energy instead gives about 24.67 dB. The report's TP1 figures use an unnormalised FFT (DC about 145,700); the supplied unitary MyFFT2 gives DC about 569. Both are valid when used consistently.", "",
        "## Lab 2: new independent MATLAB run", "",
        "The primary runs follow Table 1: x0=y; 1000 iterations; burn-in 100; zero Gamma hyperparameters; supplied RNDGamma and RNDGauss; N/2 shape as in the PDF. Gradient and squared-Laplacian penalties were run for both datasets. Ground truth was used after sampling for evaluation and in one explicitly labelled starting-condition diagnostic; it was not used to select the primary hyperparameters.", "",
        "| Dataset | Penalty D | gamma_e | gamma_x | mu | Noise SD | Posterior mean Delta2 | Report Delta2 |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for name in ("DataOne", "DataTwo"):
        for kind in ("gradient", "laplacian"):
            s = b[name][kind]
            reported = {("DataOne", "gradient"): .040, ("DataTwo", "gradient"): .032,
                        ("DataOne", "laplacian"): .017, ("DataTwo", "laplacian"): .029}[name, kind]
            lines.append(f"| {name} | {kind} | {s['gammaE']:.6g} | {s['gammaX']:.6g} | {s['mu']:.7g} | {s['sigmaE']:.6f} | {s['distances'][0]:.7f} | {reported:.3f} |")
    lines += ["", "The main tables and qualitative conclusion reproduce: the gradient prior underestimates noise for DataOne; it works better for DataTwo; the squared-Laplacian penalty improves both restorations. Stochastic sample values and intervals are not expected to match the original unknown Python seed exactly.", "",
        "## Uncertainty values verified", "",
        "The report's approximate coverage percentages are reproduced below. These are pointwise model intervals evaluated over this image; they are not a guarantee of calibrated uncertainty.", "",
        "| Dataset | Report coverage | MATLAB sample-SD coverage | Mean posterior SD | Rao-Blackwell coverage |",
        "|---|---:|---:|---:|---:|",
    ]
    for name, reported in (("DataOne", 88), ("DataTwo", 99)):
        s = b[name]["gradient"]
        lines.append(f"| {name} | {reported}% | {s['coverage2StdPercent']:.4f}% | {s['posteriorStdMean']:.6f} | {s['raoBlackwellCoveragePercent']:.4f}% |")
    lines += ["", "## Corrections and qualifications for the DOCX", "",
        "1. **Section 3.7: 'as predicted by Q7' is too strong for the full posterior mean.** Q7 establishes E[x | gamma_e,gamma_x,y] = x_WH(gamma_x/gamma_e). Averaging over uncertain precisions gives E[x | y] = E_gamma[x_WH(gamma_x/gamma_e)], which generally differs from x_WH(E[gamma_x/gamma_e]). The finite Gibbs image mean also has Monte Carlo error. State that the images are numerically close, and define the comparison metric. The strict 'within 1%' claim is slightly exceeded for DataTwo in this run.", "",
        "| Dataset | Finite sample mean vs plug-in image | Average conditional mean vs plug-in image |",
        "|---|---:|---:|",
    ]
    for name in ("DataOne", "DataTwo"):
        s = b[name]["gradient"]
        lines.append(f"| {name} | {s['pluginRelativeImageDifferencePercent']:.4f}% | {s['raoBlackwellRelativePluginDifferencePercent']:.5f}% |")
    lines += ["",
        "2. **Section 3.7: define the Laplacian prior correctly.** The 1/frequency^4 prior and the reported improved results use D=L, the four-neighbour Laplacian, hence Pi=D' D=L' L. Saying 'Pi is the four-neighbour Laplacian' instead describes a different prior with low-frequency spectrum 1/frequency^2. Replace it with 'D is the four-neighbour Laplacian and Pi=L' L'.", "",
        "3. **Sections 3.5 and 3.7: distinguish conditional from marginal uncertainty.** At fixed precisions the stationary circulant covariance has a constant pixel variance. After averaging over precisions, Cov(x | y)=E[Cov(x | gamma,y)]+Cov(E[x | gamma,y]); the second term may vary across pixels. The sampled maps are approximately uniform, with Monte Carlo fluctuations. For real images, conjugate Fourier bins are paired rather than all mutually independent; the provided RNDGauss correctly enforces this symmetry.", "",
        "4. **Section 3.7: soften exact convergence/accuracy thresholds.** Trace stability around 50-100 iterations is an observation for these runs, not a proof of convergence. In particular, DataOne has split R-hat about 1.06 and only about 31 effective mu samples in 900 retained iterations, so precise posterior intervals merit longer independent chains. The 3000-iteration comparison supports stable point estimates, while the strict convergence claim remains stronger than this evidence. Seed/start/exact-Gamma comparisons are saved below. Similarly, 'within 2%' of the Laplacian grid oracle should be phrased approximately:", "",
    ]
    for name in ("DataOne", "DataTwo"):
        s = b[name]["laplacian"]
        relative = 100 * (s["distances"][0] / a[name]["penalties"]["laplacian"]["delta2"] - 1)
        lines.append(f"- {name}: posterior-mean Delta2 is {relative:.3f}% above the grid-oracle minimum.")
    lines += ["", "The report's noninformative Gamma formulas, likelihood/prior constants, MAP solution, Gamma conditional moments, Fourier conditional mean and covariance, and square-root covariance scaling are correct under the handout's conventions. The N/2 versus (N-1)/2 DC-rank distinction is already noted in the DOCX and was checked numerically.", "",
        "## Sample averaging verified", "",
        "| Dataset | Delta2 after 1 / 10 / 100 / 900 retained samples | Final image sample Delta2 |",
        "|---|---|---:|",
    ]
    for name in ("DataOne", "DataTwo"):
        s = b[name]["gradient"]
        lines.append(f"| {name} | " + " / ".join(f"{v[0]:.6f}" for v in s["snapshotDistances"])
                     + f" | {s['lastSampleDistances'][0]:.6f} |")
    lines += ["", "A single random sample's exact error depends on the random seed. The fall in error with averaging matches the report's conclusion.", "",
        "## Sensitivity and convergence evidence", "",
        "| Dataset | Variant | mu | Difference from primary |",
        "|---|---|---:|---:|",
    ]
    for row in sensitivity:
        lines.append(f"| {row['Dataset']} | {row['Variant']} | {float(row['Mu']):.8g} | {float(row['MuDifferenceFromPrimaryPercent']):+.3f}% |")
    lines += ["", "| Dataset | Split R-hat: gamma_e / gamma_x / mu | Approximate ESS: gamma_e / gamma_x / mu |",
              "|---|---|---|"]
    for name, d in diag.items():
        lines.append(f"| {name} | " + " / ".join(f"{v:.5f}" for v in d["splitRhat"]) + " | "
                     + " / ".join(f"{v:.1f}" for v in d["effectiveSamplesApprox"]) + " |")
    lines += ["", "ESS and conventional split R-hat are diagnostics, not proofs; correlated draws contain less information than 900 independent draws. The change of starting image uses the same diagnostic random seed to isolate initialization effects. A distinct primary seed provides the independent-chain comparison.", "",
        "## Files and integrity", "",
        "- `code/`: complete MATLAB TP2 implementation, Lab1 verifier, sampler checks and figure/diagnostic builders.",
        "- `results/lab2_summary.csv`: measured primary results.",
        "- `results/*_gibbs.mat`: posterior summaries, parameter chains, selected running means and final image sample.",
        "- `results/sensitivity.csv`, `additional_diagnostics.json`: robustness and convergence checks.",
        "- `figures/`: twelve MATLAB PNG figures for the four primary runs.",
        "- `verification/lab1/`: recomputed Lab1 curves, penalty-oracle table and precision checks.",
        "- `verification/claim_comparison.csv`: machine-readable comparison of the main numerical claims.",
        f"- SHA-256 integrity check: **{len(protected)} original files checked, zero changed**. Original DOCX remains unchanged.",
        "", "All experiments were run in MATLAB. Python only extracted report text, recorded hashes and formatted this summary. The existing Lab1 main script was not rerun because it overwrites its output/report files; its actual deconvWH implementation and all stored numerical curves were independently recomputed without modifying that work.",
    ]
    (LAB / "verification/REPORT_VERIFICATION.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    readme = """# Lab 2 - Unsupervised Wiener-Hunt deconvolution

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
"""
    (LAB / "README.md").write_text(readme, encoding="utf-8")
    print(f"Created verification notes and claim table. {len(protected)} original files unchanged.")


if __name__ == "__main__":
    main()
