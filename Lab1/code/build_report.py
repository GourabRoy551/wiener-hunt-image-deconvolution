"""Build the teaching report from MATLAB's measured metrics, then run Pandoc.

This optional publishing step uses Python's standard library only. MATLAB
produces the experiments; this script never substitutes Python experiments.
"""
from pathlib import Path
import json
import shutil
import subprocess

LAB = Path(__file__).resolve().parents[1]
REPORT = LAB / 'report'
data = json.loads((LAB / 'results/metrics.json').read_text())


def table(headers, rows):
    """Render plain Markdown tables with consistent numerical precision."""
    def fmt(v):
        return f'{v:.7g}' if isinstance(v, (float, int)) else str(v).replace('|',r'\|')
    return '\n'.join(['| ' + ' | '.join(map(fmt, headers)) + ' |',
                      '| ' + ' | '.join(['---'] * len(headers)) + ' |'] +
                     ['| ' + ' | '.join(map(fmt, row)) + ' |' for row in rows])


def pic(stem, caption):
    return f'\n![{caption}](../figures/{stem}.png)\n'


text = r'''---
title: "Image deconvolution with the Wiener-Hunt method"
subtitle: "Lab 1: derivations, MATLAB implementation and measured results"
author: "Acquisition and Reconstruction practical"
date: "21 November 2026"
lang: en
geometry: margin=22mm
fontsize: 11pt
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
  - \let\originaltableofcontents\tableofcontents
  - \renewcommand{\tableofcontents}{\originaltableofcontents\clearpage}
---

# 1. Introduction

A blurred image mixes neighbouring pixels. A bright point becomes a small spot, and a sharp boundary becomes a gradual transition. Deconvolution tries to reverse that mixing. It is difficult because blur weakens fine details, while measurement noise can remain present at those same spatial frequencies. Simply boosting the weakened frequencies boosts the noise as well.

We use the observation model from the practical, equation (1):

$$y_{n,m}=\sum_{p=-P}^{P}\sum_{q=-Q}^{Q}h_{p,q}x_{n-p,m-q}+b_{n,m},
\qquad y=h*x+b.$$

Here $x$ is the unknown sharp image, $h$ is the known point spread function (PSF), $y$ is the observed image and $b$ represents additive noise and possible model error. A PSF describes the image of a single point. The star in $h*x$ means convolution, whereas a superscript star later means complex conjugation. A low-pass blur passes slowly changing image structures more strongly than rapidly alternating pixels.

The inverse problem is ill-conditioned when small measurement changes produce large reconstruction changes; it is non-unique if the blur completely removes some frequencies. A regulariser supplies a preference for plausible images, here images whose neighbouring pixels usually have similar values. This preference must allow some edges rather than force every pixel to be equal.

The supplied files contain the same 256 by 256 ground truth and two different 7 by 7 PSFs. We use `DataOne.mat`, `DataTwo.mat` and `TrueImage`, which are the actual names; the brief uses `Data1`, `Data2` and `TrueIma`. All experiments below were executed in MATLAB R2025a using the supplied FFT helpers without modifying them. The brief is J.-F. Giovannelli, *Image deconvolution: Wiener-Hunt method*, 23 October 2020, pp. 1-6. Equation and question references below refer to that local brief.

# 2. Theory: Q1 and Q2

## 2.1 Q1: derive the penalised least-squares solution

Flatten an image into a vector solely for the derivation. The code never builds the large matrices. Let $H$ describe blur and let $D$ describe differences. In two dimensions, $D$ can be understood as the vertical stacking of row and column difference operators. We minimise the criterion in section 1.2 of the brief:

$$J(x)=\|y-Hx\|_2^2+\mu\|Dx\|_2^2,\qquad \mu\geq0.$$

The first term measures how well a reblurred reconstruction predicts the observation. The second penalises roughness. The nonnegative scalar $\mu$ controls their relative importance. Expand the real-valued quadratic, using $(AB)^T=B^TA^T$ and the fact that a scalar equals its transpose:

$$\begin{aligned}
J(x)&=(y-Hx)^T(y-Hx)+\mu x^TD^TDx\\
&=y^Ty-y^THx-x^TH^Ty+x^TH^THx+\mu x^TD^TDx\\
&=y^Ty-2x^TH^Ty+x^T(H^TH+\mu D^TD)x.
\end{aligned}$$

For a constant vector $a$, $\nabla_x(x^Ta)=a$. For a constant matrix $A$, $\nabla_x(x^TAx)=(A+A^T)x$; here $A=H^TH+\mu D^TD$ is symmetric. Thus

$$\nabla J(x)=-2H^Ty+2(H^TH+\mu D^TD)x.$$

Setting the gradient to zero gives the normal equation

$$(H^TH+\mu D^TD)\widehat x=H^Ty.$$

If this matrix is invertible, equation (5) follows:

$$\boxed{\widehat x=(H^TH+\mu D^TD)^{-1}H^Ty.}$$

Why is it a minimum? The Hessian is $\nabla^2J=2(H^TH+\mu D^TD)$. For any vector $v$,

$$v^T\nabla^2Jv=2\|Hv\|_2^2+2\mu\|Dv\|_2^2\geq0.$$

Therefore $J$ is convex, so a stationary point is a global minimum. For $\mu>0$ it is strictly convex, with a unique minimum, exactly when $\ker H\cap\ker D=\{0\}$. Differences cannot identify a constant image because its differences are zero; the blur must therefore identify that constant component. Both supplied PSFs have nonzero DC gain, so they do. If a common nullspace exists, the inverse formula is invalid and minimisers are not unique; a pseudoinverse can specify one minimiser.

When $\mu=0$, $J$ is ordinary least squares. If square $H$ is nonsingular, $(H^TH)^{-1}H^T=H^{-1}$, and $\widehat x=x+H^{-1}b$. A small singular value of $H$ becomes a large singular value of $H^{-1}$, amplifying the corresponding noise component. The eigenvalues of $H^TH$ are squared singular values, worsening its condition number. If $H$ is singular, the ordinary inverse does not exist. A finite discrete blur can also be invertible yet practically unusable because its smallest singular value is extremely small; DataTwo demonstrates this distinction.

## 2.2 Q2: diagonalise the periodic operators

The circulant approximation connects opposite borders: the right edge neighbours the left edge, and the bottom neighbours the top. In 2D, the operators are block circulant with circulant blocks. Complex exponentials are their eigenvectors: shifting $\exp(2\pi i\nu n)$ multiplies it by a phase, so convolution multiplies each exponential by one eigenvalue. The Fourier transform expands the image in these eigenvectors.

Let $F$ be the unitary, centred 2D Fourier transform, so $F^\dagger F=FF^\dagger=I$ and $F^{-1}=F^\dagger$. The dagger denotes conjugate transpose. From equation (6),

$$\widetilde H=F^\dagger\Lambda_hF,\qquad \widetilde D=F^\dagger\Lambda_dF.$$

The identities used next are $(AB)^\dagger=B^\dagger A^\dagger$, $(F^\dagger)^\dagger=F$, and $FF^\dagger=I$. For real spatial operators their transpose equals their adjoint; a real operator is not necessarily symmetric. We do not assume $H=H^\dagger$ in general.

$$\begin{aligned}
\widetilde H^\dagger&=F^\dagger\Lambda_h^\dagger F,\\
\widetilde H^\dagger\widetilde H&=F^\dagger\Lambda_h^\dagger FF^\dagger\Lambda_hF
=F^\dagger\Lambda_h^\dagger\Lambda_hF,\\
\widetilde D^\dagger\widetilde D&=F^\dagger\Lambda_d^\dagger\Lambda_dF.
\end{aligned}$$

Write $A=\Lambda_h^\dagger\Lambda_h+\mu\Lambda_d^\dagger\Lambda_d$. Then the normal matrix is $F^\dagger AF$. Its inverse, when it exists, is $F^\dagger A^{-1}F$: multiplying these two expressions cancels the adjacent $FF^\dagger$ and leaves $I$. Substitution into Q1 gives

$$\begin{aligned}
\widehat x
&=(F^\dagger AF)^{-1}F^\dagger\Lambda_h^\dagger Fy\\
&=F^\dagger A^{-1}FF^\dagger\Lambda_h^\dagger Fy\\
&=F^\dagger A^{-1}\Lambda_h^\dagger Fy.
\end{aligned}$$

Multiplying by $F$ and defining $\mathring y=Fy$ and $\mathring{\widehat x}=F\widehat x$ yields equation (7):

$$\boxed{\mathring{\widehat x}=
(\Lambda_h^\dagger\Lambda_h+\mu\Lambda_d^\dagger\Lambda_d)^{-1}
\Lambda_h^\dagger\mathring y.}$$

All matrices inside the parentheses are diagonal. Multiplication, conjugation and inversion act on individual diagonal entries, giving equations (8)-(9):

$$\boxed{G(\nu_x,\nu_y)=
\frac{H(\nu_x,\nu_y)^*}{|H(\nu_x,\nu_y)|^2+\mu |D(\nu_x,\nu_y)|^2},
\quad \widehat X=GY.}$$

Here $H(\nu_x,\nu_y)$ denotes the transfer function, rather than the large spatial matrix. Unitarity also gives Parseval's identity $\|Fz\|_2^2=\|z\|_2^2$, so the objective separates as a sum of scalar frequency objectives:

$$J=\sum_{\nu_x,\nu_y}\left(|Y-HX|^2+\mu |D|^2|X|^2\right).$$

For $\mu=0$ and $H\ne0$, $G=H^*/|H|^2=1/H$. Near a transfer zero, even small noise is strongly amplified. For $\mu>0$, the second denominator term limits that amplification wherever $D$ is nonzero. The two difference kernels on page 5 lead to

$$|D|^2=|D_c|^2+|D_r|^2
=4\sin^2(\pi\nu_x)+4\sin^2(\pi\nu_y).$$

It vanishes only at DC on this grid. This identity also explains why regularisation penalises fast variations more strongly. The optional four-neighbour Laplacian has response $L=4-2\cos(2\pi\nu_x)-2\cos(2\pi\nu_y)$ and penalises $|L|^2$, rather than $L$; its parameter is therefore not directly comparable to the gradient parameter.

The FFT saves memory and computation, but periodic boundaries can create wrap-around interactions and ringing when opposite edges do not match. This is a modelling assumption, not a claim that all physical camera blurs are periodic. Here the direct circular forward-model check is consistent with the supplied observations up to a small residual.

## 2.3 Relation to Wiener filtering

The familiar Wiener frequency filter is $H^*/(|H|^2+S_b/S_x)$ for stationary signal and noise spectra $S_x,S_b$. Our expression has the same structure with $S_b/S_x$ replaced by $\mu|D|^2$. With white Gaussian noise of variance $\sigma_b^2$ and a Gaussian smoothness prior proportional to $\exp[-\lambda\|Dx\|^2/2]$, minimising the negative log posterior gives our objective after multiplication by $2\sigma_b^2$, with $\mu=\lambda\sigma_b^2$. The gradient prior alone is improper on constants; the data identify DC here. This is the regularised least-squares form called Wiener-Hunt in the practical: a Wiener-type linear frequency filter using a prescribed quadratic smoothness model. No signal spectrum is estimated from the observations in this implementation.

# 3. Implementation

## 3.1 The six-step recipe on page 4

`deconvWH(y,h,mu,regType)` implements the recipe as follows:

1. `H = MyFFT2RI(h,N)` computes the blur eigenvalues.
2. `MyFFT2RI` transforms each small centred difference kernel, and their squared magnitudes are added to obtain `absD2`.
3. `G = conj(H)./(abs(H).^2+mu*absD2)` computes the restoring filter on identifiable bins.
4. `MyFFT2(y)` computes the observation coefficients.
5. `G.*MyFFT2(y)` multiplies corresponding frequency bins. The dot is essential: this is element-wise multiplication.
6. `real(MyIFFT2(...))` returns the restored spatial image. The imaginary remainder is only floating-point roundoff for these real inputs and conjugate-symmetric responses.

The function validates its inputs, defaults to `gradient`, and optionally accepts `laplacian`. No dense blur or difference matrix is constructed, in accordance with Remark 1. It stores only image-sized arrays; the FFT costs order $N^2\log N$ for an $N$ by $N$ image.

## 3.2 FFT centring, scaling and pixel coordinates

`MyFFT2(x) = fftshift(fft2(x))/N` for these square images. MATLAB's 2D forward FFT has $N^2$ samples, so division by $N=\sqrt{N^2}$ makes this transform unitary. `fftshift` moves the zero-frequency coefficient to the centre. `MyIFFT2(X) = ifft2(fftshift(X))*N` reverses it. Because $N=256$ is even, `fftshift` is its own inverse; odd image sizes are explicitly rejected rather than silently mishandled by the supplied helper.

`MyFFT2RI` has a different role. It embeds the odd-sized PSF into an $N$ by $N$ zero array with its centre at index $N/2+1$. Its inner `fftshift` moves that centre to array index (1,1), the FFT's origin. Without this step the kernel would introduce an unintended phase ramp and image shift. Its outer `fftshift` centres the frequency coefficients to match `MyFFT2`. There is no division by $N$: these are convolution eigenvalues, not unitary image coefficients. Applying image normalisation to the PSF would make the forward blur too small by a factor $N$.

The axis `nu = (-N/2:N/2-1)/N` runs from -0.5 to $0.5-1/N$ cycles/pixel with spacing $1/N$. The centre is $(0,0)$: DC or zero frequency. Nearby bins represent slow variations; frequencies near the edges represent rapid horizontal or vertical variations. Corners are high in both directions. The vertical frequency axis increases downward to match image row coordinates. Spatial images use column and row indices in pixels. Grayscale figures include colour bars; intensity is in the data's unspecified numerical units. Restored images normally share the true image's display range, without clipping their stored numerical values.

## 3.3 Inverse safeguards and reproducibility

For $\mu=0$, only bins with $|H|\leq\operatorname{eps}(\max|H|)$ are assigned zero gain, and the function warns with their count. This is an explicit numerical pseudoinverse convention. It does not cap small nonzero gains or add hidden regularisation. Neither supplied dataset activates this safeguard: their zero-bin counts are both zero. Thus the inverse failures below are genuine amplification effects, not NaN or Inf handling artefacts.

`lab1_main.m` locates its own folder, adds the original helper directory to the path, loads both datasets and saves all outputs. Eight display parameters are used for Q7; Q8 uses 201 values in `logspace(-10,10,201)`. The logarithmic grid spacing is 0.1 decade, so reported optima are discrete grid minima, not exact continuous minimisers. The visual parameters are separate choices, not silently replaced by oracle minima.

# 4. Results

## 4.1 Q3: observations and their spectra
'''

for name in data:
    text += pic(f'Q3_{name}_images', f'{name}: true image and observed image, with a common intensity range.')
    text += pic(f'Q3_{name}_spectra', f'{name}: centred observed Fourier magnitude, linear and base-10 logarithmic scales.')

text += r'''
Both observations lose the thin bright boundary and small tissue structures. DataTwo is more blurred: its uniform square PSF averages the centre as strongly as every neighbouring point in the support. DataOne retains a direct contribution from the central pixel, preserving more fine structure.

The linear Fourier magnitude is dominated by the central DC peak and nearby low frequencies. The logarithm compresses this dynamic range and makes weak structure and the high-frequency noise floor visible. We plot $\log_{10}(|Y|+\mathrm{eps})$, not a decibel power spectrum. The epsilon prevents a logarithm of zero; it is unrelated to regularisation. Separate colour bars show each spectrum's actual range, so apparent brightness alone should not be used to compare magnitudes across panels.

At high frequencies the two observed spectra have similar background levels. For a quantitative description, the median $|Y|$ over radial frequencies greater than 0.4 cycles/pixel is listed below. This statistic includes residual signal as well as noise; it is not a pure noise-variance estimate.
'''
text += '\n' + table(['Dataset', 'Median high-frequency |Y|', 'Forward residual RMS'],
                     [[n,v['medianHighSpectrum'],v['residualRMS']] for n,v in data.items()]) + '\n'

text += r'''
## 4.2 Q4: impulse responses and transfer functions
'''
for name in data:
    text += pic(f'Q4_{name}_PSF_transfer', f'{name}: PSF, central row/column profiles, transfer magnitude and logarithmic central cuts.')

text += r'''
DataTwo is the 7 by 7 uniform box, with every coefficient $1/49$. DataOne has coefficient $1/63$ away from its centre and $15/63$ at its centre. Defining $h_B$ as the box and $\delta$ as a unit impulse, this gives

$$h_{\rm One}=\frac{2}{9}\delta+\frac{7}{9}h_B,\qquad
H_{\rm One}=\frac{2}{9}+\frac{7}{9}H_B.$$

These exact coefficient relations explain the different behaviour better than simply calling both filters low-pass. Each sums to one and preserves constants. DataOne transmits more high-frequency signal because of its impulse component. DataTwo has a narrower central passband and deeper attenuation bands. A half-amplitude bandwidth is defined here as the first nonnegative horizontal frequency sample where $|H|\leq0.5|H(0)|$; it is not a half-power bandwidth.
'''
text += '\n' + table(['Dataset','Sum of PSF (DC)','Half-amplitude frequency (cycles/pixel)','Minimum sampled |H|','Maximum inverse |G|'],
    [[n,v['dcGain'],v['halfAmplitudeFrequency'],v['minH'],v['maxInverseGain']] for n,v in data.items()]) + '\n'

text += r'''
For the box, $H_B(\nu_x,\nu_y)=B(\nu_x)B(\nu_y)$, where

$$B(\nu)=\frac{\sin(7\pi\nu)}{7\sin(\pi\nu)},\qquad B(0)=1.$$

The continuous response has zero lines at nonzero multiples of $1/7$ cycles/pixel within the displayed interval. Because 256 is not divisible by 7, the FFT grid misses these exact zeros. Near intersections of zero lines, both factors are small, giving the very small sampled minimum in DataTwo. DataOne's added constant term prevents these deep notches on the sampled grid. Neither dataset has a numerical-zero Fourier bin.

The PSFs are symmetric under horizontal/vertical reflection and exchanging axes, so the central row and column curves overlap. This does not imply full rotational isotropy. A square box has axis-dependent attenuation: diagonal cuts are not the same as axis cuts at equal radial frequency. Both filters have square symmetry, rather than exact circular symmetry. A low-pass designation describes the broad attenuation trend; the box also has sidelobes and is not a monotonic ideal low-pass filter.

## 4.3 Q5: implementation and forward-model check

We reblur the truth as $y_0=\operatorname{Re}F^{-1}(H F x^\star)$ and form $r=y-y_0$. We also compute the same periodic blur directly as a sum of shifted images using the PSF coefficients, independently of FFT multiplication. The following are measured results. Relative checks divide a Frobenius error norm by the reference image's Frobenius norm.
'''
text += '\n' + table(['Dataset','Residual norm ||r||2','Residual RMS','Residual mean','FFT round-trip relative error','FFT vs spatial blur relative error'],
    [[n,v['residualNorm'],v['residualRMS'],v['residualMean'],v['fftRoundtrip'],v['convolutionCheck']] for n,v in data.items()]) + '\n'

text += r'''
The residual has a small mean and RMS approximately 0.223 for both datasets. The forward-model residual is compatible with additive noise; its RMS alone cannot prove the original noise distribution. The independent spatial check and the FFT round trip agree to floating-point precision, excluding a phase shift or missing normalisation factor in our implementation. A noiseless DataOne forward blur followed by its inverse also reconstructs the truth to relative error below the asserted tolerance $10^{-11}$. The optional Laplacian branch was executed and checked for finite output; the reported parameter study uses the required first differences throughout.

## 4.4 Q6: the unregularised inverse
'''
for name in data:
    text += pic(f'Q6_{name}_inverse', f'{name}: inverse image with fixed and automatic intensity ranges, and its log Fourier magnitude.')

text += '\n' + table(['Dataset','Observed Delta2','Inverse Delta2','Inverse Delta1','Inverse DeltaInf'],
    [[n,v['observedDistances'][0],*v['inverseDistances']] for n,v in data.items()]) + '\n'

text += r'''
DataOne becomes sharper but much grainier. Its inverse is poor under squared and absolute aggregate errors, though its worst-pixel error is smaller than that of the blurred observation: different criteria can disagree even about whether an inverse is an improvement. It does not suffer the catastrophic explosion seen in DataTwo.

DataTwo's inverse is dominated by large oscillations because near-zero transfer values produce gains approaching two hundred thousand. The fixed-range image saturates, while its automatic-range view and colour bar reveal the actual amplitude. Peaks in the inverse spectrum appear where the original blur had deep notches. Both arrays remain finite: numerical invertibility is not the same as useful restoration. The almost identical forward-residual RMS values indicate that the large difference here is chiefly explained by the PSFs rather than by a much higher noise level in DataTwo.

## 4.5 Q7: regularisation sweep and visual choices
'''
for name in data:
    text += pic(f'Q7_{name}_montage', f'{name}: eight restoration parameters, all shown with the true image intensity limits.')
    text += pic(f'Q7_{name}_gain_cuts', f'{name}: horizontal central cuts of the restoring-filter magnitude for the same parameters.')

text += r'''
Very small parameters leave most of the inverse amplification intact. DataTwo remains visibly unstable at the smallest displayed parameter. Intermediate parameters suppress background grain and oscillation while recovering thinner boundaries than the original blur. At 0.1 and 1 the reconstructions are cleaner but small structures soften. At 100 and $10^4$, only broad variations remain and the image tends towards its mean.

The gain cuts show why: away from DC, raising $\mu$ increases the denominator and lowers the gain. They also show that the filter is not simply a hard frequency cutoff. Frequencies are weighted using both the blur and the gradient spectrum. The displayed cuts pass through the horizontal axis; the full 2D maximum can occur away from that cut, particularly near intersections of DataTwo's notches.

After inspecting these restorations, the visual choices are **0.03 for DataOne** and **0.01 for DataTwo**. DataOne at 0.03 reduces speckle while retaining the narrow outer boundary; 0.1 appears smoother but loses some small detail. DataTwo at 0.01 is a reasonable sharper compromise, with remaining grain and ringing; 0.1 is cleaner but softer. A visual choice is subjective, and a smaller chosen parameter for DataTwo does not mean that its PSF is better conditioned. The appropriate balance depends on the signal lost by each PSF and on which structures the viewer values.
'''
for name in data:
    text += pic(f'Q7_{name}_chosen', f'{name}: truth, observation, and the chosen regularised reconstruction.')

text += '\n' + table(['Dataset','Visual mu','Visual Delta2','Visual Delta1','Visual DeltaInf'],
    [[n,v['empiricalMu'],*v['empiricalDistances']] for n,v in data.items()]) + '\n'

text += r'''
## 4.6 Q8: oracle distance study, with focus on DataTwo

Using the true image only for evaluation, we compute exactly the pixelwise definitions on page 6:

$$\Delta_2(\mu)=\frac{\sum_{p,q}(\widehat x_{p,q}(\mu)-x^\star_{p,q})^2}{\sum_{p,q}(x^\star_{p,q})^2},$$

$$\Delta_1(\mu)=\frac{\sum_{p,q}|\widehat x_{p,q}(\mu)-x^\star_{p,q}|}{\sum_{p,q}|x^\star_{p,q}|},\qquad
\Delta_\infty(\mu)=\frac{\max_{p,q}|\widehat x_{p,q}(\mu)-x^\star_{p,q}|}{\max_{p,q}|x^\star_{p,q}|}.$$

Delta2 is a relative squared error, not its square root. All three criteria are dimensionless. In MATLAB, `x(:)` vectorises pixels; `norm(matrix,1)` or `norm(matrix,inf)` would instead compute induced matrix norms and would be incorrect here. These normalised distances can exceed one. They equal one for a zero reconstruction, but they are not bounded by one.
'''
for name in ['DataTwo','DataOne']:
    text += pic(f'Q8_{name}_distances', f'{name}: distances versus mu on logarithmic axes. Red dots mark grid minima; dashed lines mark the visual parameter.')
    text += pic(f'Q8_{name}_optimal_images', f'{name}: true image and restorations at each distance-minimising parameter, with a common intensity range.')

rows=[]
for n in ['DataTwo','DataOne']:
    v=data[n]
    for i,label in enumerate(['Delta2 (squared)','Delta1','DeltaInf']):
        rows.append([n,label,v['bestMu'][i],v['minima'][i]])
text += '\n' + table(['Dataset','Criterion','Grid-optimal mu','Minimum distance'], rows) + '\n'

text += r'''
For DataTwo, the squared-error optimum is near the chosen visual parameter, and the worst-pixel optimum prefers a slightly smaller parameter. The absolute-error optimum prefers considerably stronger smoothing. Its background contains many nearly zero pixels, so removing small noise over many such pixels can reduce the sum of absolute errors even while sharp structures become softer. Squared error gives more weight to larger errors, while the infinity criterion depends only on the single worst discrepancy. A sharp high-intensity boundary can therefore favour a different compromise from background denoising. This explains the observed order of optima; the same ordering is not a universal theorem.

The three oracle-optimal images consequently look different. In particular, the Delta1 result is smoother, while the DeltaInf result retains more sharpness and grain. An image that looks cleaner is not guaranteed to minimise every criterion. The visual choices and oracle optima agree on the need for moderate regularisation, without selecting an identical scalar. Oracle selection is possible only because this teaching dataset supplies the truth.

### The two parameter limits

For $\mu\to0$, all sampled transfer values here are nonzero, so the reconstruction tends to the inverse-filter image. Thus the three distances tend to the inverse values in Q6, not to zero. On a grid containing exact transfer zeros, this statement would require the chosen nullspace convention.

For $\mu\to\infty$, every non-DC Fourier coefficient tends to zero because the first-difference penalty is strictly positive there. But $|D(0,0)|^2=0$, so

$$G(0,0)=\frac{1}{H(0,0)},\qquad
\widehat x_\infty=\frac{\operatorname{mean}(y)}{\sum h}\,\boldsymbol{1}.$$

Both PSFs have unit DC gain, so the limit is the observed mean image, not the zero image. Its measured limiting distances are:
'''
text += '\n' + table(['Dataset','Mean observed intensity','Limit Delta2','Limit Delta1','Limit DeltaInf'],
    [[n,v['meanObserved'],*v['limitDistances']] for n,v in data.items()]) + '\n'

text += r'''
These values explain the right-hand plateaus. In particular, Delta1 exceeds one in the limit because filling a large dark background with the positive mean can be worse under absolute error than reconstructing zero everywhere. If the regulariser penalised DC, for example an identity penalty, the very-large-parameter result could instead tend to zero and all three distances would approach one. That is a different regularisation model.

# 5. Discussion and conclusion

The reconstruction balances data fit against smoothness. With weak regularisation, the filter has low smoothing bias but high sensitivity to noise. With strong regularisation, the noise contribution is reduced at the cost of systematic loss of edges and small structures. This is the bias-variance trade-off. Writing $Y=HX+B$ makes it explicit:

$$\widehat X-X=(GH-1)X+GB.$$

The first term is the distortion of the true signal and the second is propagated noise. Raising $\mu$ generally suppresses the second while increasing smoothing in the first. At DC, $GH=1$ for these unit-gain PSFs, so the observed mean is preserved.

The key experimental lesson is that a known PSF with deep near-zeros can make ordinary inversion unusable even when no sampled value is exactly zero. DataTwo is the stronger example. First-difference regularisation restores useful structure in both cases, but cannot recover every lost detail reliably. The residual checks support the implementation and the forward model; they do not turn the reconstruction into exact truth.

There are several practical limitations. Real PSFs may be uncertain or vary across the image. The periodic model may create border artefacts. A quadratic penalty smooths genuine edges as well as noise and imposes neither positivity nor explicit edge preservation. The true image is normally unavailable, so the oracle distance study is an evaluation tool rather than a deployable parameter selector.

Possible extensions are an L-curve comparing residual and roughness norms, generalised cross-validation (GCV) to select regularisation through predictive fit, and Bayesian estimation of the hyperparameter. Each replaces access to ground truth with other assumptions and must be checked against the acquisition model. Non-quadratic penalties such as total variation can preserve boundaries better but usually require iterative optimisation instead of one closed-form Fourier multiplication. Boundary-aware padding or a nonperiodic forward operator can address wrap-around assumptions.

# 6. Understand it yourself

1. **What does deconvolution recover?** It estimates the sharp image whose blur could explain the observation, while controlling noise amplification.
2. **Why does mu = 0 fail?** It divides noise by small blur transfer values. The matrix can be invertible and still be badly conditioned.
3. **Why conjugate H in the numerator?** The normal equation uses the adjoint blur; in the Fourier basis its eigenvalues are the complex conjugates of those of the forward blur.
4. **Why are two difference filters required?** They penalise horizontal and vertical changes; adding squared magnitudes accounts for both directions without favouring just one axis.
5. **Is a large mu always better?** It reduces noise but eventually erases useful structure, leaving the observed mean here.
6. **What does the gain look like for large mu?** It becomes small at nonzero frequencies while its DC gain stays one for a unit-sum PSF. The surviving low-frequency neighbourhood narrows as mu grows.
7. **Why show logarithmic spectra?** Weak Fourier coefficients and the noise floor are otherwise hidden by the large DC and low-frequency magnitudes.
8. **Why is MyFFT2RI not divided by N?** It returns convolution eigenvalues. Dividing it would incorrectly rescale the blur operator.
9. **Why shift the padded PSF before fft2?** The physical kernel centre must be at the FFT's array origin; otherwise convolution acquires a spatial shift.
10. **What does the circulant approximation cost?** It imposes periodic neighbours across opposite borders and can introduce nonphysical wrap-around artefacts.
11. **Why do the three optimal parameters differ?** Squared aggregate error, aggregate absolute error, and worst-pixel error weight discrepancies differently.
12. **Does Delta2 = 0.03 mean a 3 percent relative Euclidean error?** No. It means a 3 percent relative squared error; the relative Euclidean error is its square root.
13. **Are the quoted optimal values exact?** They are minima over a specified 201-point logarithmic grid. A finer search could move them.
14. **Can we choose mu from Delta2 on a real photograph?** Only if the sharp reference is known. Otherwise we need visual judgement or a method such as GCV or an L-curve.
15. **Why do overlapping row and column cuts not prove isotropy?** They test only two directions; square symmetry does not imply equal response under every rotation.
16. **Why does the maximum-parameter distance not tend to one?** The difference penalty leaves the constant component unpenalised; the limiting image is nonzero.

# 7. Appendix: execution, files and numerical summary

## 7.1 Run everything

From the workspace root, execute:

```powershell
matlab -batch "run('Lab1/code/lab1_main.m')"
```

Alternatively, give `run` the absolute path to `lab1_main.m` from any current folder. The script resolves data and output paths from its own location. MATLAB regenerates all PNGs at 160 dpi and all measured numbers. It then invokes the small Python report builder so the Markdown tables match the new run. Python requires only its standard library. If Pandoc is available, the builder also produces HTML with MathJax and attempts PDF with XeLaTeX. PDF conversion requires a working TeX installation; its log is saved in `results`. The HTML uses relative PNG links and loads MathJax from the web for mathematical typesetting; the PDF is self-contained.

To rebuild the report from already measured results, execute:

```powershell
python Lab1/code/build_report.py
```

No random numbers are generated: the fixed noise is already stored in the supplied observations. The original helpers and datasets are used in place. The supplied `RNDGamma.m` and `RNDGauss.m` are not used.

## 7.2 Files

| Location | Purpose |
| --- | --- |
| `code/deconvWH.m` | Commented Fourier restoration function and inverse safeguards |
| `code/lab1_main.m` | Runs Q3-Q8, numerical assertions and all exports |
| `code/build_report.py` | Builds this report from measured JSON and publishes with Pandoc |
| `figures/Q3_*` to `figures/Q8_*` | Eighteen PNGs covering both datasets |
| `results/lab1_results.mat` | Both result structures, sweep grid and display parameters |
| `results/Data*_restorations.mat` | Truth, observation, PSF, transfer, residual and selected images |
| `results/Data*_distance_curves.csv` | All 201 parameters and three distances per dataset |
| `results/optimal_parameters.csv` | Six grid-optimal parameter/distance pairs |
| `results/summary.csv`, `results/metrics.json` | Machine-readable headline and detailed measurements |
| `results/matlab_run.log` | Execution messages and verification status |
| `results/pandoc_*.log` | Document-conversion diagnostics |
| `report/Lab1_Report.md`, `.html`, `.pdf` | Teaching report and converted reading copies |

## 7.3 Key numerical results in one place

The tables below collect all three criteria for the observation, inverse, visual reconstruction, individual oracle minima, and infinite-parameter limit. Numerical precision is rounded for reading; MAT, JSON and CSV files retain the calculated values. Intensities and residual norms use the supplied arbitrary intensity units; mu and relative distances are dimensionless.
'''
rows=[]
for n,v in data.items():
    for label,key in [('Observed','observedDistances'),('Inverse','inverseDistances'),('Visual','empiricalDistances'),('Constant limit','limitDistances')]:
        rows.append([n,label,*v[key]])
text += '\n' + table(['Dataset','Image','Delta2','Delta1','DeltaInf'],rows) + '\n\n'
text += table(['Dataset','Criterion','Optimal mu','Minimum distance'],
              [[n,label,v['bestMu'][i],v['minima'][i]] for n,v in data.items()
               for i,label in enumerate(['Delta2','Delta1','DeltaInf'])]) + '\n\n'
text += table(['Dataset','Visual mu','DC gain','Minimum |H|','Max inverse gain'],
              [[n,v['empiricalMu'],v['dcGain'],v['minH'],v['maxInverseGain']] for n,v in data.items()])+'\n\n'
text += table(['Dataset','Residual norm','Residual RMS'],
              [[n,v['residualNorm'],v['residualRMS']] for n,v in data.items()])+'\n'

REPORT.mkdir(exist_ok=True)
(REPORT / 'Lab1_Report.md').write_text(text, encoding='utf-8')
if shutil.which('pandoc'):
    commands = {
        'html': ['pandoc','Lab1_Report.md','-s','--mathjax','--toc','--metadata','pagetitle=Lab 1: Wiener-Hunt deconvolution','-o','Lab1_Report.html'],
        'pdf': ['pandoc','Lab1_Report.md','-s','--toc','--pdf-engine=xelatex','-V','colorlinks=true','-o','Lab1_Report.pdf'],
    }
    for kind,cmd in commands.items():
        if kind=='pdf' and not shutil.which('xelatex'):
            print('XeLaTeX unavailable: PDF skipped.')
            continue
        completed = subprocess.run(cmd,cwd=REPORT,capture_output=True,text=True,encoding='utf-8',errors='replace')
        (LAB / f'results/pandoc_{kind}.log').write_text(completed.stdout+completed.stderr,encoding='utf-8')
        print(f'{kind}: ' + ('created' if completed.returncode==0 else 'FAILED; inspect conversion log'))
else:
    print('Pandoc unavailable: Markdown created; HTML/PDF skipped.')
print('Report regenerated from measured MATLAB metrics.')
