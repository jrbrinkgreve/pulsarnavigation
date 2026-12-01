# 1 Dec 2026 — docs: where the weight of a profile bin comes from (TOA page, Figure 8.5)

Jasper, after a walk through the TOA fit and the channel handling: "can you visually explain the
relation between where the noise coeffs come from, where the true noise level comes from, how the
channels are combined, how the 1/variance is applied, etc? I want this clearly illustrated in the
docs". No code change; nothing was run in MATLAB.

## What the code does (read: `powerCovariance`, `detectChannels`, `foldProfile`, `estimateTOA`)

The variance of one profile bin, channel c and phase bin j, in `estimateTOA`'s radiometer model:

  var(prof_cj) = m_cj² / (B_noise · binDt) × weight2_cj / weight_cj²,   w_cj = 1 / var(prof_cj)

Three factors, three origins:

| Factor | Origin | Code |
|---|---|---|
| 1 / (B_noise · binDt) | the channel filter, which the observer knows | `powerCovariance`, called by `detectChannels`: the noise bandwidth (about 3 MHz for a 3.125 MHz channel) |
| weight2 / weight² (and weightX for the covariance of neighbouring bins) | the filter's noise coefficients V and X(L) (0.888 and 0.046 at lag 1; relative to the radiometer value), the RFI mask (`blankingWeights`: W, V, X per time bin), and the assignment of time bins to phase bins | `foldProfile` ('NoiseCoeffs' or 'DataWeights'; with `noiseCal`, 'ChannelNoise' measured off pulse) |
| m_cj², the level squared | the receiver and the sky: noise power times the channel's gain, plus leftover RFI | not a setting: the fitted model power m = a_c + b s_c T, baseline a_c per channel, so the fit iterates |

The noise coefficients describe how the noise fluctuates, not how strong it is. The level is the
only factor read from the data.

## What went into the docs

- `docs/toa.html`, Section 8.6: a subsection "Where the weight of a bin comes from" (`#weightflow`),
  four paragraphs, placed before the section's closing sentence; Figure 8.5 after Figure 8.4. No
  equation and no existing figure was renumbered (the variance is written inline, without a number,
  because the page's equation numbers are part of an uncommitted edit of 24 Nov).
- Figure 8.5, by the new `docs/tools/figures/gen_weightflow.py` (row added to the figures' README):
  - (a) the flow: channel filter → `powerCovariance`; RFI mask → `blankingWeights`; both →
    `foldProfile`; the level from the data; the three factors; weight = 1 / variance;
    `estimateTOA` 'optimal'; the iteration as a dashed arrow.
  - (b) a computed toy example, not a pipeline run: three channels with the same pulse (amplitude 1,
    Gaussian of FWHM 0.08 turns, rms of a clean bin 0.2), noise drawn with the variance of the
    formula. A clean: weight 1. B level 3: variance 9, weight 1/9. C valid fraction 0.3 in phase
    0.40–0.62: weight 0.3 there. The weighted fit reaches an SNR of 15.6, the equal-weight sum 10.8,
    the clean channel alone 13.0: the equal sum is worse than the clean channel alone.
- `docs/maintenance.html`: a changelog row.

Checked in the docs preview, light and dark: the figure renders, the formulas render (no KaTeX
error), no console errors.

## Panel c, added the same day

Jasper: "in the good direction. How are the correlation results across channels then aligned into a
single fit?", then "Yes, add panel c".

- The answer, from `wlsFit` in `estimateTOA.m`: nothing is aligned in the fit. Dedispersion to the
  reference frequency and one phase model in the fold put every channel on the same phase grid. Each
  channel has a weighted correlation C_c(tau) = sum_j w_cj (prof_cj − mean_c) T(phi_j − tau), and
  N(tau) of Eq. (8.16) is sum_c s_c C_c(tau). The code first adds the channels bin by bin,
  u_j = sum_c s_c w_cj (prof_cj − mean_c), and correlates u with the template once (one FFT on the
  fine grid). D_n(tau) normalizes for the weight under the template at each shift.
- Figure 8.5c, a second computed example (not a pipeline run): 32 equal clean channels, the pulse at
  a true shift of 0.12 turns, matched-filter SNR 1.3 per channel. Left: C_c(tau) of four channels, in
  units of their noise. Right: all 32 added. The sum peaks at 6.7 at shift +0.125 (expected height
  1.3 sqrt(32) = 7.4; the shift grid has steps of 0.004 turns). In 5 of the 32 channels the highest
  point of the channel's own curve lies within 0.02 turns of the pulse.
- A fifth paragraph in the subsection: why no alignment is needed, why the sum works where no channel
  does, and that a wrong DM breaks it without the fit seeing it.
- Checked in the preview, light and dark; two overlaps in the first rendering (the title on panel b's
  legend, a label on the axis title) were fixed.

## State

Not committed. `docs/toa.html` and `docs/maintenance.html` also hold the uncommitted edit of 24 Nov
(the `weightX` derivation, Eq. 8.12; item C1 of `logs/2026-11-25_pending-okays.md`), so a commit of
either file takes that edit with it. Not checked: whether the dedispersion's channel taper is the
2 % of the channel width that the "about 3 MHz" rests on (it gives 3.06 MHz; `powerCovariance`'s
header says B·dt ~ 3 for 0.96 µs bins, which agrees).
