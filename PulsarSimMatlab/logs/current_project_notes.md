# Pulsar navigation – synthetic data & processing pipeline: project notes

Reference document for the MATLAB pipeline that simulates a pulsar signal through a
realistic receiver chain and processes it back into times of arrival (TOAs). It records
what exists, the conventions every stage follows, the physics and formulas behind each
step, what has been validated (with numbers), what went wrong along the way, and what is
still to do.

This file tracks the **current state** of the code (started 30 September 2026 as
`2026-09-30_project_notes.md`). **Last updated: 27 October 2026** (review week: a unit test for every stage 2–6 and
`noiseBandwidth`, §5.2–5.6, §5.15, §5.20, §8 #23, §10; before that the catch-up of 19–23 Oct after an audit,
`.claude/runs/2026-10-23_notes-audit.md`: processIQ/foldToTOA, block C (fast simulator) and block D (motion,
prediction, clock, navigation) as new §5.22–5.39 entries, their results in §7.1–7.6, new bugs in §8, statuses in
§3, §4, §5, §9, §10 and §11 brought up to date; superseded numbers marked, not removed. State on 23 Oct: blocks
A–D closed (C and D on 22 Oct), block E revised on 23 Oct (§11), review of C and D under way,
`2026-10-23_review-C-D.md`). Before: 13 October 2026 (code review: minor fixes,
reuse checks in `main`, `runAllTests`, generator test, frozen test data in `data/test/`;
§10 item 12, `2026-10-13_code-review.md`; docs: 19 diagrams; then the full read-through
`2026-10-13_full-review.md`: all sky and receiver parameters in the reuse check (`checkSkyFiles`),
full-band-only warnings in the experiment scripts). Before: 12 October 2026 (`blankingWeights` long-bin
crash fixed, §10 item 10; B5e cases rerun, §7; stale text fixed; `2026-10-12_overview.md`).
Earlier updates, in order: 5 October 2026 (§9: physical-fidelity and
scintillation assessment; bandpass review and exact radiometer optimum in
`expectedPowerModel`, §5.3/§5.10/§6/§10; phase D SNR sweep `runSNRSweep.m`, §5.12/§7;
RFI test, bpsk fix, `rfiSelect`, §5.3/§7/§8; see `2026-10-05_fidelity.md`). Then 6 October
2026: phase E (`detectPulsar`, `flagChi2`, good TOAs), §5.8/§5.12/§5.13/§7, and the long
H0 run (`runH0.m`, §5.14/§7), and the TOA threshold sweep (design rule SNR ≥ 6–7, baseline
loss, turns per sub-int, §6/§7/§10), and the centroid-offset test (Block 1 closed), reference scenario draft (§11); see
`2026-10-06_phase-e.md`. 7–8 October: block A, the channelized front end (§5.7, §5.8,
§5.13, §5.15–5.18; `2026-10-07_fold-noise.md`, `2026-10-08_optimal-detect-main.md`,
handover `2026-10-08_overview.md`). 8 October: block B1–B4, RFI excision (`blankChannels`,
`detectRFI`, `excision` in main, `runRFITest.m`; §5.19, §5.20, §7, §9, §10;
`2026-10-08_excision.md`). 9 October: B5e, realistic L-band RFI scenario (§5.3, §7, §9,
§10; `2026-10-09_B5e.md`); block B closed 9 Oct (handover `2026-10-09_handover-B-closed.md`;
periodic mask default off); 9 October also: f_out study with the `foldProfile:coverage` and
`estimateTOA:resolution` warnings (§5.7, §5.8; `2026-10-09_fout-study.md`) and the
dispersed-domain idea (§10, deferred; `2026-10-09_dispersed-domain.md`). Status markers: **[validated]** = run in MATLAB and
checked against ground truth; **[written]** = code exists, not yet run;
**[todo]** = not implemented. Rule since the review week (`2026-10-22_handover-E.md`, "How to resume"): Claude may
run the tests, but "validated" only after Jasper's own run; results checked only by Claude's runs say so.

---

## 1. Goal

Pulsar signals arrive at a known location at extremely predictable times. A pulse
arriving earlier than predicted means the observer is closer to the pulsar along that
direction; TOAs from several pulsars (≥ 4 for 3-D position + clock offset) give a
position. This project builds, in MATLAB:

1. a **physics-realistic synthetic data generator** (pulsar → interstellar medium →
   receiver), with full ground truth, and
2. a **processing pipeline** that turns receiver data into TOAs with honest
   uncertainties, and later into a navigation solution,

and validates every processing stage against the ground truth.

Since 22 Oct a navigation solution exists in simulation (`navFit`, `navFilter`, block D). The endpoint of the
development for now (Jasper, 23 Oct; §11): a fixed position in the Netherlands from several pulsars, at the
worst-case flux, with the shortest integration time.

**Scope: millisecond pulsars.** Millisecond pulsars are part of the objective, and have been from the start. The solution must work
for them, so the pipeline must be capable of them; the integration times may just be long. Nothing in the code is specific to them yet.
What it touches, from these notes and the logs (Claude's reading, to be checked when the work starts):
- the reference oscillator: an oven-controlled crystal or a rubidium reference, since a ±2 ppm crystal smears the pulse by 240 µs in a
  120 s sub-int, against J0437's 0.14 ms pulse (§7; `2026-11-09_lo-and-clock.md`);
- the binary orbit, which the simulator and the predictor do not have (§9; ELL1 suffices for J0437 at µs);
- the position ambiguity of a fast pulsar, ±863 km for J0437 (§5), which matters for a site that is not known beforehand;
- the pulsar set: J0437 never rises at 52° N (§9), so a northern millisecond pulsar is needed for a test in the Netherlands;
- the fold against the geocentre proposed on 4 Nov loses about 36 % S/N for J0437 in 120 s sub-ints
  (`2026-11-13_handover-static-nav.md`), so shorter sub-ints or a second fold.

---

## 2. Conventions (apply to every stage)

**File I/O**
- Every stage is **file in → file out, streamed in blocks**; memory is bounded by the
  block/FFT size, never by the file size.
- Real data: **float32, little-endian** (`fopen(..., 'ieee-le')`), no header.
- Complex data: **interleaved float32 I,Q** (I0, Q0, I1, Q1, …; the `.cf32`
  convention), little-endian.
- Detected power: float32 `[nChan × nBins]`, column-major (all channels of bin 1, then
  bin 2, …).
- Every `fwrite` count is checked (a full disk raises an error, not a truncated file).

**Info structs**
- Every stage returns an `info` struct and saves it as `<outputname>_info.mat` next to
  its data file. `main.m` chains stages through these (`info.file`,
  `info.actualFsOut`, …) and reloads them with `loadInfo` when a stage is skipped.
- Common fields: `file`, `inFile`, `precision`, `byteOrder`, `isComplex`, `N`, `fs`,
  `actualFsOut`, stage-specific parameters and conventions, `elapsed`.

**Arguments**
- Required inputs positional; everything else name-value (`arguments` blocks,
  R2019b+; `mustBeTextScalar` needs R2020b+). No Signal Processing Toolbox needed
  (filters are hand-built).

**Time**
- Times are computed in **double precision** from absolute sample indices (single
  precision would round to ~60 ns at t = 1 s). Phases of oscillators/chirps are
  computed from the absolute index, never accumulated.
- Sample k (0-based) of a stream at rate fs is at time k/fs (+ T0, currently 0).
- Block D (added 23 Oct; makeTrajectory.m:17–24, trueResiduals.m:15–29, makeClock.m:4–7, delayModel.m:4–8):
  absolute times t in s since J2000.0 (2000-01-01 12:00 TT); positions in 'ECEF' (Earth-fixed, WGS84) or 'SSB'
  (barycentric, equatorial ICRS axes); delays δ = t_SSB − t_obs; a predictor works in local time τ after its
  `tOrigin`, phases counted from its integer turn N0; the clock error eps = clock reading − true time (the data's
  time stamps are clock readings); a timing residual = observed − predicted arrival (positive = late; a receiver
  closer to the pulsar than assumed gives r < 0); DE440 and TDB − TT in TDB.

**Ground-truth rule**
- **Processing stages only use what a real observer would know**: the ephemeris
  (`ephem` struct in main: f0, F1, TRef, DM, profile width) and receiver settings
  (band, fLO, fs, from `info_IQ`). Ground truth (`info_gen`, `info_disp`, `info_rx`) is
  used only by the synthetic stages and by the check/plot functions.
  Since 19–22 Oct the rule holds by signature for `processIQ` / `foldToTOA` (IQ file or fold, receiver settings,
  ephemeris, processing settings). Truth side as well: `simulateFold` (its `truth` struct), `trueResiduals`,
  `makeClock`; the observer's side gets the predictor from the trajectory it ASSUMES (`makePredictor`) and its own
  clock estimate, and `navFit` / `navFilter` see only TOAs and their residuals.

**Reproducibility**
- Private `RandStream`s: pulsar signal (`mt19937ar`, `seed`), receiver noise
  (`mt19937ar`, `noiseSeed`), RFI (`mrg32k3a` substreams). The global RNG is never
  touched. Same seed → identical data, independent of block sizes.

---

## 3. Pipeline map (`main.m`)

**Scripts** (all run from the `PulsarSimMatlab` folder; `dataDir` is relative):
- `pipelineParams.m`: all parameters (pulsar, simulation, receiver, noise/RFI,
  processing, the observer's `ephem` struct, file names). A script, so its variables
  land in the caller's workspace. Edit parameters here.
- `main.m`: run control (`runStage.*`, `plots.*`), `addpath(functions)`,
  `pipelineParams;`, then the stages below for one realization.
- `runMonteCarlo.m`: many receiver-noise realizations through the same stages (§5.11).
- `runSNRSweep.m`: phase D, TOA precision and error bars versus SNR, pulsar and noise
  realizations both varied (§5.12).
- `runH0.m`: long noise-only run, detection statistics and bin-bin noise correlation under
  H0 (§5.14).
- `runRFITest.m`: B4, each RFI type of the scenario on the channel path, without and with
  excision (files in `data/rfi`; §7); B5e (9 Oct): realistic scenario cases 14–15, a
  per-channel noise check, and the periodic mask as in `main.m`.
- `runLockedRadar.m`: B5b, radar locked to the pulsar: leftover in baseline units, TOA
  bias vs SNR, frequency guard and periodic mask cases (files in `data/locked`; §7).
- Added 19–22 Oct (blocks C and D; §5.28, §5.37–5.39): `runRFIProfile.m` (per-channel RFI statistics for the fast
  simulator, `data/rfi/profile/`), `runScenario.m` (TOA budgets and the fixed-site motion runs with the fast
  simulator, `data/scenario/`), `runShip.m` (the ship's closed loop, navFilter; parked since 23 Oct), and the
  experiments `tests/expSimVsChain.m`, `expSimRFI.m`, `expComponentsChain.m`, `expNavFit.m`, `expNavPlan.m`.
  Since 19 Oct `runMonteCarlo`, `runSNRSweep`, `runH0` and `runRFITest` call `processIQ` / `foldToTOA` (both front
  ends; §5.11, §5.12, §5.14), so only main and the run scripts call the stages (`2026-10-19_processIQ.md`).

```
SKY (synthetic)                      runStage.sky
  1. generatePulsarSignal   ─► test.dat              real, f_in = 4 GHz   [validated]
  2. applyDispersionStream  ─► test_dispersed.dat    real, 4 GHz          [validated]
RECEIVER (synthetic)                 runStage.receiver
  3. addNoiseAndRFI         ─► test_rx.dat           real, 4 GHz          [validated]
  4. applyIQmodulation      ─► test_rx_IQ.dat        complex, 800 MHz     [validated*]
PROCESSING                           runStage.process / .fold / .toa
  (frontEnd in pipelineParams, A4 8 Oct: 'channels' (default) or 'fullband')
  5. applyInverseDispersion ─► test_IQ_dedispersed.dat  complex, 800 MHz  [validated]
  6. detectPower            ─► test_envelope.dat     power, 1 MHz bins    [validated]
  7. foldProfile            ─► test_fold.mat         profiles             [validated]
  8. estimateTOA            (in memory: toa, info_toa)                    [validated]
PROCESSING, channelized (frontEnd = 'channels' in main.m since A4, 8 Oct; fold
  data/test_fold_chan.mat; estimateTOA / detectPulsar with Bnoise of one channel and
  'Weighting' = weighting)
  4b. channelizeIQ          ─► data/chan/*_ch###.dat 128 × complex, 4.17 MHz [validated]
      RFI excision (excision = true, default since 8 Oct; own files *_blanked*, test_dedispB_*):
      detectRFI       power threshold per channel → mask (B2)       [validated]
      blankChannels   ─► data/chan/*_blanked_ch###.dat, masked samples 0 (B1) [validated]
  5b. dedisperseChannels    ─► data/chan/*_ch###.dat 128 × complex, aligned at 1.6 GHz [validated]
  6b. detectChannels        ─► *_power.dat [128 × nBins], 0.96 µs bins + noise stats [validated]
  7b. foldProfile + 'NoiseCoeffs' ─► exact phase-bin covariance (A1a)   [validated]
      foldProfile + 'DataWeights' ─► weights per channel (A1b)  [validated]
  8b. estimateTOA combining channels (A2a)                   [validated]
      estimateTOA 'Weighting','optimal' (A2c-1)               [validated]
      detectPulsar 'Weighting','optimal' (A2c-2)              [validated]
      detectPulsar combining channels (A2b)                    [validated]
  5c. blankingWeights: mask -> exact W, V, X(L) weight file (A3a; in main with excision) [validated]
  A4: switch in main.m (frontEnd, weighting; 'channels' default) [validated]
  B3: excision in main.m: detectRFI → blankChannels → dedisperse → detect →
      blankingWeights → foldProfile 'DataWeights' (instead of NoiseCoeffs) [validated]
      periodicRFI: periodic emitters from detectRFI's events → mask of every predicted
      pulse, merged before blankChannels (B6; periodicMask, default false since 9 Oct) [validated]
      (block B closed 9 Oct; block C, the fast simulator, started 20 Oct: simulateFold & co., §10 item 3;
       C and D closed 22 Oct: §5.22–5.39, §10 items 3 and 14)
VALIDATION
  9. validateTOA            (val struct + figure)                         [validated]
CHECKS (ground truth, optional via plots.*)
  plotDispersionCheck, plotIQCheck, plotDetectedPower, plotFoldCheck,
  expectedPowerModel (shared model)
```
Since 19 Oct steps 5–7 (5b–7b, with excision) are one function, `processIQ` (IQ in, fold out; §5.22), and step 8
with the good-TOA rule is `foldToTOA` (§5.23). Around the chain (docs `pipeline.html`, "Around the chain"): the fast
simulator `simulateFold` (block C, §5.24) draws the fold directly and feeds `foldToTOA`; block D's predictor
(`makePredictor`, §5.33) goes into `foldProfile` 'Predictor', and the TOAs go into the navigation fit (`navFit`,
`navFilter`, §5.35–5.36).

\* validated on noise-free data. The receiver stage (3) and the noise-aware check
functions are validated with noise: reference run −5 dB, L = 0.1 s, fLO 1.3 GHz,
fs 800 MHz, noise seed 43 (SNR 93.4, σ 2.880 µs), Monte Carlo over noise seeds, SNR and
TOA threshold sweeps down to −25 dB, long H0 run (all in §7).

**Run control** (`main.m`): `runStage.sky` (generator + dispersion, the slow part),
`runStage.receiver` (noise/RFI + IQ; rerun alone to change SNR or RFI),
`runStage.process` (dedispersion + detection + fold, `processIQ`; `runStage.fold` merged into it
19 Oct 2026), `runStage.toa` (`foldToTOA` + validation).
Skipped stages reload their `info` from disk; `checkConsistency` warns when files on disk
were made with different parameters: the sky files via `checkSkyFiles` (T, f_in, L, A,
dutycycle, genEnvMode, seed, DM, band, refFreq, dispersed file made from the generator file),
then the receiver files (SNR, receiver input, RFI sources: since 5 Oct, `isequaln` on
`info_rx.rfi.params` vs `rfi`; noiseSeed when there is noise; fLO, fs, filterOrder). A, dutycycle,
genEnvMode, seed, refFreq, noiseSeed and filterOrder only since 13 Oct (full read-through, item 1):
before, e.g. a changed `refFreq` with reused sky files shifted every TOA by τ(old) − τ(new)
(1.6 → 1.4 GHz at DM 5: −2.48 ms, below `validateTOA`'s T/4 warning) without a warning.
Since 13 Oct also the reused processing and fold files: `checkProcessing` (each product made
from the file before it, via `inFile` / `rawFile` / `powerFile`, and its info file at least as
new as its input's; f_out (samples per bin), DM, refFreq, band, chanWidth; weight file vs power
file) and `checkFold` (power file, age, nBin, subintPeriods, ephemeris, data-weight file);
warnings `main:staleProcessing` / `main:staleFold`. Not checked: the excision and periodic-mask
options (not stored in the infos). **Moved 19 Oct:** `checkProcessing` and `checkFold` are now in `processIQ`
(its `'Reuse'` path), with the warnings `processIQ:staleProcessing` / `processIQ:staleFold` (processIQ.m:57–58,
297, 320; `2026-10-19_processIQ.md`, "Step 1 written"); `checkFold` also warns when a reused fold has another
noise-calibration state (20 Oct). main keeps `checkConsistency` (sky and receiver files); since 21 Oct it also
compares `profileComponents` (fixed 23 Oct, §8 #12).
Since 14 Oct: warning `main:brightExcision` on the channel path when `excision` is on and
`snrDB` > −5 (or Inf, noise-free): `detectRFI` then blanks the pulse itself (§5.20). A
driver-level check of a simulation setting, like the reuse checks; processing unchanged.
`plots.*` switch the check figures; `closeFigures` runs `close all`.

**Helpers** (in `functions/`, shared by main and the MC script): `loadInfo(dataFile)`
(reload `<name>_info.mat`), `gaussianTemplate(nBin, fwhmTurns)` (periodic Gaussian,
peak 1 at bin 1; since 20 Oct also `gaussianTemplate(nBin, components)` with [amplitude, centre, FWHM] rows in
turns: their sum, maximum 1, phase 0 = the components' reference point, gaussianTemplate.m:1–25),
`noiseBandwidth(fLow, fHigh, edgeWidths)` (= (∫W²)²/∫W⁴ for a
product of raised-cosine edge tapers; tested 27 Oct by `tests/testNoiseBandwidth.m`: equal to the closed form
(B − 2e + 2e·C(4m,2m)/4^(2m))²/(B − 2e + 2e·C(8m,4m)/4^(4m)) for m = 1, 2 tapers, 391.63180 / 389.61184 MHz at
400 / 8 MHz, to double precision; 128 × channel = full band; unequal widths = quadrature; validated: Jasper's run 27 Oct), `checkSkyFiles(info_gen, info_disp, ...)` (13 Oct:
the sky parameters in which the files on disk differ from `pipelineParams`; `main` warns,
`runMonteCarlo`, `runRFITest` and `runLockedRadar` stop; since 21 Oct an optional 14th input, the profile
components, checkSkyFiles.m:1). **Local functions in main**: `checkConsistency` only since 19 Oct (main.m:194;
`checkProcessing`, `checkFold`, `infoTime` moved into `processIQ`).
**Detection** (processing, after `estimateTOA` in main and `runSNRSweep`):
`detectPulsar` (§5.13); main defines `toa.good = valid & detectedUnknown & ~flagChi2`
and runs `validateTOA` also on the good TOAs only.

**Disk use** ≈ L·(3·f_in·4 + 2·fs·8 + f_out·4) bytes: for L = 1 s at fs = 500 MHz about
56 GB (three 16 GB RF files, two 4 GB complex files, 4 MB power); at fs = 800 MHz about
61 GB. Channel path (main's default): the same RF and IQ files, no full-band dedispersed
or power file, plus 128 channel files, their dedispersed copies and the channel power
(+ blanked copies and the weight file with excision): ≈ 7.2 GB at L = 0.1 s, 800 MHz,
f_out 1 MHz (main's printed estimate counts this since 13 Oct; before it also added the
full-band files). `test.dat` can be deleted after dispersion (only `plotDispersionCheck` needs it).
The MC adds rx + IQ + dedispersed files in `data/mc/` (≈ 2.9 GB at L = 0.1 s, 800 MHz).
(These sizes are for L = 0.1 s. Since 20 Oct the default is L = 0.2 s at DM 25: ~12 GB of full-band files,
`2026-10-20_blockC.md`, "L → 0.2 s"; the DM-5 / 0.1 s dataset is kept in `data/ref_DM5_L0.1/`.)

---

## 4. Reference configuration

**The reference set ("seed 43").** Every validation run since 1 Oct uses it; the unit
tests have it frozen in `tests/testParams.m` (data in `data/test/`, 13 Oct); it is
`pipelineParams.m` as of 13 Oct. Not to be confused with the **reference scenario** of §11
(the design target: a real millisecond pulsar at −54 dB with the reference hardware) or
with the original plan of 30 Sep (end of this section). (Rewritten 13 Oct, full read-through
item 7: this section used to show the 30 Sep plan as "the reference" and the set below as
deviations from it.)

**Two sets since 20 Oct.** `pipelineParams.m` is no longer the 13 Oct set: DM 25 and L = 0.2 s since 20 Oct
(Jasper; pipelineParams.m:24, 28), plus new switches (rows at the end of the table). The unit tests keep the 13 Oct
set frozen in `tests/testParams.m` (DM 5 at line 20, L = 0.1 s at line 24), and all results in §7 before
20 Oct are at DM 5 / 0.1 s. In the table, the DM and L rows give the current defaults in bold; the text of those
rows describes the 0.1 s / DM 5 set.

| Group | Parameter | Value | Notes |
|---|---|---|---|
| Pulsar | T | 10 ms | f0 = 100 Hz |
| | A | 1 | pulsar noise std at pulse peak (signal scale) |
| | dutycycle | 5 % | FWHM of the **power** profile = 0.5 ms, σ = 212.3 µs |
| | genEnvMode | `'power'` | power profile Gaussian with that FWHM |
| | DM | **25** pc cm⁻³ (since 20 Oct, Jasper; near B0329+54's 26.8; was 5) | sweep across the band τ(1.2 GHz) − τ(1.6 GHz) = 31.51 ms (6.302 ms at DM 5); forward dispersion still 2^28 (~12 GB), limit ~DM 30 (§10 item 5) |
| Simulation | f_in | 4 GHz | real RF sampling |
| | L | **0.2 s** (since 20 Oct, Jasper, with DM 25; was 0.1 s — the text in this row is for 0.1 s at DM 5; at 0.2 s / DM 25 the supported range ends at ~168.5 ms: 16 / 15 complete turns; the DM-5 dataset is kept in `data/ref_DM5_L0.1/`) | 10 pulse centres at 5, 15, …, 95 ms; turn k = [10k, 10k + 10) ms. Complete turns: **9 on the full band** (0–8), **8 on the channel path** (1–8): turn 9 is cut at 93.7 ms (full band) / 93.4 ms (channel path): the last 6.3 ms (+ the guard) lack part of the dispersion sweep and lie outside `fullySupported`; and on the channel path turn 0 also lacks its first 0.32 ms (the per-channel dedispersion guard 20/edge width = 20/62.5 kHz; the full band's is 20/8 MHz = 2.5 µs), coverage 0.968 < `MinCoverage` 1 (fold files of 13 Oct). The synthetic file starts exactly on a turn boundary, so any guard longer than ~2.4 µs costs turn 0 |
| | seed | 42 | pulsar signal |
| Receiver | band | 1.2–1.6 GHz | B = 400 MHz |
| | fLO | 1.3 GHz | off centre on purpose: band at −100…+300 MHz baseband, which tests the RF↔baseband mapping |
| | fs | 800 MHz | IQ rate, D = 5 (+300 MHz must lie in the flat passband, cutoff 360 MHz) |
| | filterOrder | 2048 | 2049-tap IQ low-pass |
| | snrDB | −5 dB | ρ = 0.316: SNR per pulse 96.5, best TOA error per pulse 2.892 µs (exact tapers, `expectedPowerModel`; flat-band prediction of `addNoiseAndRFI`: 97.9, 2.85 µs) |
| | noiseSeed | seed + 1 = 43 | the "seed 43" realization |
| | rfiOn | false | RFI is studied on purpose (`runRFITest`): illustrative list `rfiScenario` (carrier at 1351.3 MHz since B3, 8 Oct; was 1350 MHz = edge of channels 48/49), realistic list `rfiRealistic` (B5e, 9 Oct) |
| Processing | refFreq | fHigh = 1.6 GHz | dedispersion reference |
| | f_out | 1 MHz | 1 µs bins on the full band; 0.96 µs (4 channel samples) on the channel path |
| | nBin | 2048 | 4.88 µs phase bins |
| | subintPeriods | 1 | one TOA per complete turn |
| | frontEnd | `'channels'` | since A4, 8 Oct (Jasper); `'fullband'` = the validated reference path |
| | chanWidth, weighting | 3.125 MHz (128 channels), `'optimal'` | channel path only |
| | excision, excisionArgs | true, `{}` | since B3, 8 Oct (Jasper); `detectRFI` defaults |
| | periodicMask, periodicArgs | false, `{}` | true 8–9 Oct (B6-3: `periodicRFI`'s predicted pulses added to the mask); off since 9 Oct (false emitters with dense detections, §9; Jasper) |
| Added 19–21 Oct (pipelineParams only, not in testParams) | profileComponents | `[]` | [amplitude, centre, FWHM] rows (turns; 21 Oct): a multi-component pulse for the generator and the template; `[]` = the single Gaussian of dutycycle (pipelineParams.m:21) |
| | noiseCal | false | channel path: per-channel noise calibration in `processIQ` (20 Oct; §5.22) (pipelineParams.m:139) |
| | scintOn, scint, scintSim | false; J0437 740 MHz / 2290 s; `[]` | for `simulateFold` scenario runs only; the voltage chain ignores them (20 Oct; pipelineParams.m:105–111) |
| | rx, proc, files | structs | built from the variables above for `processIQ` (19 Oct; pipelineParams.m:181–186); optional fields `proc.weightsArgs`, `proc.noiseCal`, `proc.noiseCalOnPulse` |

Printed by `main.m` for this set: full band 9 TOAs, median σ 2.880 µs, SNR 93.4; channel
path 8 TOAs, 2.943 µs, SNR 92.3; with excision 2.956 µs, 91.9 (§7). **These are the DM 5 / 0.1 s numbers.** At
the current defaults (DM 25, L = 0.2 s, channel path, excision; Jasper's run 23 Oct, identical to 21 Oct): 15 of
17 sub-ints fitted, 15 good TOAs, median SNR 92.0, σ 2.951 µs, red. χ² 1.003; validateTOA ratio 0.861, total fold
+0.2135 ± 0.7142 µs (`2026-10-23_review-C-D.md`, "main.m failed since 21 Oct: fixed"; §7.6).

**Original plan (30 Sep 2026, superseded on 1 Oct).** As above except L = 1 s (100 pulse
centres), fLO = 1.4 GHz, fs = 500 MHz (D = 8), snrDB = −20 dB, nBin = 1024 (9.77 µs phase
bins), subintPeriods = 10 (1 for noise-free tests; with L = 0.1 s that left a single
sub-int), RFI scenario later switched on. The noise-free 1 s runs of 29 Sep–1 Oct (§7) used
it; its −20 dB test was superseded by the SNR and threshold sweeps (§10).

---

## 5. Stage reference

### 5.1 `generatePulsarSignal(outFile, T, f_in, A, L, dutycycle, ...)` [validated]

**Physics.** Pulsar radio emission is an incoherent sum of many emitters → the voltage
is Gaussian noise whose **variance** is modulated once per rotation:
x(t) = A·√G(t)·n(t), n white unit-variance, G(t) periodic train of unit-peak Gaussians.
E[x²] = A²·G(t). The noise is white over 0 – f_in/2 (a property of the simulation grid,
not of real pulsars, whose spectra fall as a power law).

**Code.**
- FWHM = dutycycle/100·T; σ = FWHM/(2√(2 ln 2)).
- `'power'` mode: amplitude envelope √G, so the power profile G has the stated FWHM
  (`'amplitude'` mode: amplitude G, power FWHM smaller by √2).
- Pulse centres at (k + 0.5)·T (first pulse at T/2, signal starts near zero) →
  `info.pulseCenters` = ground truth.
- Periodic sum over `nNeighbors = floor(11.75σ/T + 0.5)` neighbours (every Gaussian above
  1e-30 of the peak; at 5 % none; until 13 Oct `max(1, ceil(6σ/T + 0.5))`, bit-identical
  output, ~10 % faster), nearest pulse **per sample** (`k0 = round(t/T − 0.5)`),
  normalized by the exact peak value (`peakNorm`) → no clipping for overlapping pulses.
- Warning `generatePulsarSignal:overlap` above 20 % duty (wider than real pulsars, which
  stay below ~20 %; Jasper, 13 Oct; was > 50 %).
- N = round(L·f_in) + 1 (inclusive endpoint → file lengths end in …001).
- Blocks of 4e6 samples (1001 blocks for 1 s).
- Options: `Seed`, `EnvelopeMode`, `BlockSize`, `SaveInfo`, `Verbose`.

**Info:** format, N, fs, T, A, L, dutycycle, envelopeMode, sigma, FWHM_power,
FWHM_amplitude, pulseCenters, nPulses, seed, rngType, bytesWritten, elapsed.

Progress (with `Verbose`) is printed about every 10 % of the blocks.

**Tests (`tests/testGeneratePulsarSignal.m`, 13 Oct, review item R1; ~4 s; validated: Jasper's run 13 Oct: the 13 tests and testGeneratePulsarSignal all passed;
test 4 then changed from 40 % to 20 % and the warning lowered to > 20 %: Jasper's run of `runAllTests` 13 Oct, passed).** (1) format and ground truth (binary-exact T = 1/1024 s, f_in = 2^27 Hz: the 13th pulse centre on the last sample); (2) power profile, 5 %, 200 pulses at 100 MHz: folded mean x² in 1 µs bins vs A²·G from an independent exact periodic sum (21 images), exact per-bin σ: residuals mean +0.11 ± 0.08, std 0.97 ± 0.06; centre 0.500015 ± 0.000017 turns; width −0.3σ (FWHM 49.92 µs, nominal 50); (3) 'amplitude' mode, power FWHM / √2; (4) 20 % duty, the widest real pulses (Jasper: pulsars stay below ~20 %; was 40 %), all bins: the bins halfway between pulses check the neighbour sum (a generator copy without it fails test 4 only: residual std 5.3); (5) same seed identical, BlockSize 333,333 / 7,919 = one block bit for bit, A = 4 exactly 4 × A = 1 for normal floats (subnormals far off-pulse differ by ≤ 3e-45), another seed differs, global RNG untouched, clock seed reproduces; (6) bad mode / seeds refused; 25 % warns, 20 % does not (threshold lowered from 50 % to 20 % on 13 Oct, Jasper; Claude's run: all passed, tests 1–5 unchanged). `randn` drawn in pieces gives the same numbers as in one piece
(checked for single and double, any split), so the file does not depend on `BlockSize`.

**Multi-component pulse: option `Components` (21 Oct 2026; validated, Jasper's run 22 Oct).** [nComp × 3] rows
[amplitude, centre, FWHM] in turns: the power profile is their sum, scaled to peak 1 (its continuous maximum);
the components' phase 0 sits at (k + 0.5)·T, so `pulseCenters` are the times of that reference point, not
necessarily the peak; 'power' mode only (dutycycle then ignored); one component [1 0 dutycycle/100] = the single
Gaussian bit for bit (generatePulsarSignal.m:35–43). `pipelineParams` `profileComponents` (default `[]`) feeds it
and `ephem.profileFWHM` (the template). Test 7 of `testGeneratePulsarSignal`: 3 components, residual/σ mean
+0.004, std 1.025, centroid and width within 0.3σ, [1 0 0.05] bit for bit, amplitude mode refused; tests 1–6
unchanged (`2026-10-20_blockC.md`, 21 Oct "Step 1 of (3)"; Jasper's runAllTests 22 Oct).

### 5.2 `applyDispersionStream(inFile, outFile, DM, fs, fLow, fHigh, ...)` [validated]

**Physics.** Cold plasma: **phase advance, group delay**. Delay relative to infinite
frequency τ(f) = K·DM/f², K = 4.148808×10³ s·MHz²·pc⁻¹·cm³. With DM = 5:
τ(1.6 GHz) = 8.103 ms, τ(1.2 GHz) = 14.406 ms, smear 6.302 ms. Only the **relative**
delay τ(f) − τ(fRef) is applied (fRef = fHigh by default: the top of the band keeps its
time, lower frequencies arrive later); the bulk τ(fRef) is recorded
(`info.bulkDelayRef`), not applied.

**Transfer function** (standard coherent-dispersion chirp):

H(f) = W(f) · exp(+i·2π·K·DM·(f − fRef)² / (f·fRef²)) · exp(−i·2π·f·s0/fs)

Group delay −(1/2π)·dφ/df = K·DM/f² − K·DM/fRef² + s0/fs. W(f): 1 in the band,
raised-cosine (sin²) edges of width `EdgeFrac`·B = 8 MHz **inside** the band, 0
outside.

**Why band-limited.** (1) Delays diverge as f → 0, no finite kernel can represent them.
(2) Dispersion is phase-only (|H| = 1) and frequency-preserving: energy never moves
between frequencies, so out-of-band content cannot affect in-band data. (3) Dispersion
and the receiver bandpass are both LTI filters and commute, so band-limiting before or
after dispersion gives identical in-band data. W therefore models the receiver
bandpass, not the sky. (Caveat: real receivers are not ideal; strong out-of-band RFI can
cause in-band products through non-linearity; not modelled.)

**Kernel design (`makeDispersionKernel`).**
- Guard g = ceil(GuardTime·fs), GuardTime = 20/edge width = 2.5 µs → 10,000 samples.
- s0 = g + ceil((τ(fRef) − τ(fHigh))·fs) (= 10,000 for fRef = fHigh): zero-lag index
  of fRef.
- Kernel length Nk = s0 + ceil((τ(fLow) − τ(fRef))·fs) + g + 1 = **25,229,772** at 4 GHz.
- Designed on a grid Nf = 2^nextpow2(2·Nk) (2^26), in-band bins only, phase in
  **double** (chirp spans ~1.08 million turns); linear shift term via
  `mod(kb·s0, Nf)` (exact). Hermitian spectrum → real kernel; truncated to Nk;
  `leakage` = energy lost (3.5e-13). Kernel energy Σh² ≈ 0.195 = fraction of white
  noise power passed ≈ 2·(B − 1.25·edge)/fs.

**Streaming (overlap-add).** Carry = M − 1 samples. `chooseBlockSize` requires
blockLen ≥ M − 1 (a carry only spills into the next block) and picks the power-of-two
Nfft with lowest total cost nBlocks·Nfft·log₂Nfft within `MaxMemoryGB` (default 16;
estimate 44 bytes per FFT sample). Output index = full-convolution index − s0 (fRef on
its original time). Final carry flushed; energy delayed past the file end is dropped.
Output length = input length.

**Options:** `RefFreq`, `EdgeFrac` (0.02), `GuardTime`, `MaxLeakage` (1e-8),
`BlockLen` ([] = auto), `MaxMemoryGB` (16), `SaveInfo`, `Verbose`.

**Info:** DM, fLow, fHigh, refFreq, dispersionConst, delayConvention, smearTime,
bulkDelayRef, edgeWidth, kernelLen, kernelZeroLag, kernelLeakage, kernelEnergy, Nfft,
blockLen, nBlocks, memEstimateGB, …

**Run (L = 1 s):** Nfft = 2^28, blockLen = 243,205,685 (91 %), 17 blocks, ~11.8 GB,
81.5 s. The `MaxMemoryGB` default is now 16 GB in the code (machine: 24 GB unified
memory), which covers this 11.8 GB run.

**Tests (`tests/testApplyDispersionStream.m`, 27 Oct, review item R-D1; ~3 s; validated:
Jasper's run 27 Oct, the same numbers as Claude's runs).** Ground truth = the transfer function above without
the s0 shift, W·exp(iφ), computed in the test in double precision (not the kernel code);
a forward + inverse round trip could not catch a wrong sign. Band 1.2–1.6 GHz at 4 GHz,
DM 0.05 except (3). (1) Format and info, 21 fields. (2) Impulse response vs the formula on
the 0–fs/2 grid: relative error energy 1.2e-12 (limit 1e-9) for RefFreq fHigh / 1.4 GHz /
fLow, DM 0 (W only) and EdgeFrac 0.01 / 0.05; group delays within 7.4 ps. (3) DM 5: five
Gaussian tone bursts (σ 0.5 µs, 1.25–1.55 GHz) at one instant; energy-centroid shift =
the power-weighted mean group delay over each burst's spectrum within 9e-4 samples (limit
0.01); the plain τ(f0) − τ(fRef) is 2.2–5.2 samples off (curvature of τ); energy kept to
6e-7. (4) Overlap-add vs one FFT in double: automatic, M − 1 (15 blocks), 300,007,
400,000 (1-sample last block), one block: relative rms 1.1e-6 (limit 1e-5), file ends
included; a 5001-sample file (< s0 = 10,000; flush only) 3.1e-7. (5) kernelEnergy = 0.195
= 2(B − 1.25·edgeW)/fs; white-noise output power −0.33σ (σ 1.7e-3). (6) Leakage ≤ 4e-12
in 10 default runs (limit 1e-10); GuardTime 2/edgeW: 3.59e-8, warns, error energy /
leakage = 1.00000. (7) Eight bad inputs refused with their ids.

### 5.3 `addNoiseAndRFI(inFile, outFile, fs, ...)` + `rfiSource(type, ...)` [validated: noise −5 dB MC; all RFI types 5 Oct, §7; B5a, B5c 8 Oct; B5d 9 Oct (Jasper's run); B5e realistic scenario 9 Oct, Claude's runs; validated 12 Oct by a rerun (Claude's run at Jasper's request)]

**Physics / placement.** Noise and man-made interference are added **at the receiver
input (RF), after dispersion** → they are not dispersed. Dedispersion later applies the
inverse chirp to them, exactly as with real data: a broadband impulse gets smeared
(inverse sweep, ~6.3 ms), a narrowband carrier is only shifted by its frequency's delay.

**SNR definition (what `snrDB` in main means).**
SNR = S_peak / N: pulsar power spectral density at the pulse peak over receiver-noise
PSD, in the band (= S_peak/SEFD in radio-astronomy terms). Independent of bandwidth,
time resolution and dispersion. With the generator's white signal (std A at peak) and
white receiver noise (std σ_n), both at f_in: SNR = A²/σ_n², i.e.
σ_n = A / √(10^(SNRdB/10)). `Inf` → no noise.

**Predictions** (printed, stored in `info.prediction`; radiometer equation for a
Gaussian power profile p(t), incl. self-noise, flat band B = fHigh − fLow, ρ = 10^(SNRdB/10)):
- SNR_pulse² = B·∫(ρp)²/(1 + ρp)² dt; weak pulses: SNR_pulse ≈ ρ·√(B·σ_t·√π) ≈ 388·ρ.
- 1/σ_TOA² = B·∫(ρp′)²/(1 + ρp)² dt; weak: σ_TOA ≈ √2·σ_t / SNR_pulse.
- Folded over N pulses: SNR × √N, σ_TOA / √N.

| snrDB = −20 | predicted |
|---|---|
| SNR per pulse | 3.85 |
| SNR per 10-turn sub-integration | 12.2 |
| SNR all ~100 pulses | 38.5 |
| best TOA error per pulse / sub-int / file | 77.8 µs / 24.6 µs / 7.78 µs |

(Corrected 13 Oct 2026: the table showed 3.88 / 12.3 / 38.8 / 77 µs, the values without
self-noise; `predictPerformance` includes it, as recomputed with its formula.)

These come from `predictPerformance` with a **flat** band B = 400 MHz: a quick
approximation (labelled as such in the print and in `info.prediction.note`), useful for
choosing `snrDB` before anything runs. It is **~1.5 % optimistic** (SNR too high, σ_TOA
too low) at every SNR, because the band tapers pass fewer independent samples
(noise-dominated limit: effective B = (∫W_f²W_i²)²/∫W_i⁴ = 388.4 MHz). The exact
optimum (same Fisher integral with the real tapers) is `expectedPowerModel`
`snrPulse` / `toaErrPulse` (§5.10), printed by `main.m` and `runMonteCarlo.m` since
5 Oct 2026. At −20 dB: 3.79 per pulse, 79.0 µs; at −5 dB: 96.5, 2.892 µs.

**RFI model (`rfiSource`).** Power `INRdB` = RFI power while on, relative to **all**
receiver-noise power in the analysis band (0 dB = as much as the whole in-band noise).
- `'cw'`: carrier, `Freq`, `Drift` [Hz/s], `Phase`.
- `'bpsk'`: GNSS-like spread spectrum, `Freq`, `ChipRate`; random ±1 rectangular chips.
- `'pulsed'`: radar, `Freq`, `PulseWidth`, `PRF`, `ChirpBW` (linear chirp in the pulse),
  `StartTime` (a phase: pulses start at StartTime + k/PRF for every integer k, also before
  it), `RiseTime` (B5a, 8 Oct: raised-cosine edges of this duration centred on
  the nominal edges, so `PulseWidth` = 50 % width; energy (PW − RiseTime/4)·power;
  **default 0.1 µs** = the realistic radar (Jasper); 0 = instant edges, the behaviour
  before 8 Oct, bit for bit). Spectrum: instant edges ~1/f² over tens of MHz;
  raised-cosine edges ~1/f⁶ beyond ~1/(2·RiseTime) = 5 MHz.
- Any type, **rotating antenna** (B5c-1, 8 Oct): `ScanPeriod` (default Inf = off, bit for
  bit as before), `BeamTime`, `BeamWidth` (−3 dB width of the passage in time = azimuth
  beamwidth/360° × ScanPeriod; 1.4° at 10 s → 39 ms), `SidelobeDB` (default −30). Power ×
  g(t) = max(exp(−4 ln2 (dt/BeamWidth)²), 10^(SidelobeDB/10)), dt = time from the nearest
  beam passage; `INRdB` = main-beam peak. Beamwidth and sidelobe levels are assumptions.
- `'noise'` (B5d, 8 Oct): band-limited Gaussian noise, `Freq` (centre), `Bandwidth`: an
  LTE / OFDM downlink (many subcarriers with random data → Gaussian by the central limit
  theorem). Real white noise from counter-based substreams by absolute sample index
  (65,536 per substream, also before the first sample: no switch-on transient), filtered
  by a Kaiser band-pass (−6 dB at Freq ± Bandwidth/2, transition 5 % of Bandwidth, 60 dB
  stopband) with the overlap of the filter length → independent of the block size;
  power = INR × the in-band noise from the filter's own Σh². ~0.5 s per 1 ms at 4 GHz.
  The filter spectrum of a full block is computed once per source (13 Oct, bit-identical,
  −13 % stage time with 3 of 7 sources 'noise'; 67–134 MB per source, ~1.7 GB in
  `runRFITest` case 15).
- `'impulse'`: broadband white bursts, Poisson `Rate`, `Duration`.
Amplitudes: carrier types a = √(2·INR·P_nb) (power a²/2); impulse σ = √INR·σ_n;
P_nb = σ_n²·B/(fs/2). Phases from absolute sample index; chips from `mrg32k3a`
substreams per 65,536-chip chunk; impulse events generated once for the whole file,
each burst from its own substream → block-size independent.

**Scenario in `pipelineParams`** (illustrative L-band; `rfiOn` switch; `rfiSelect` picks
sources by index, 1 L1, 2 L2, 3 radar, 4 carrier, 5 impulses, [] = all):

| Source | Type | Parameters | INR |
|---|---|---|---|
| GNSS L1-like | bpsk | 1575.42 MHz, 1.023 Mchip/s | −10 dB |
| GNSS L2-like | bpsk | 1227.60 MHz, 10.23 Mchip/s | −15 dB |
| L-band radar | pulsed | 1300 MHz, 2 µs, PRF 373 Hz, 1 MHz chirp | +20 dB when on |
| Spurious carrier | cw | 1351.3 MHz (1350 until 8 Oct; that is a channel edge) | −5 dB |
| Broadband impulses | impulse | 200 ns, 50 /s | +20 dB |

Radar PRF is deliberately **not** a harmonic of the pulsar frequency (400 Hz would fold
coherently into the profile and bias TOAs — a real hazard to test once excision exists).

**Realistic scenario (B5e, 9 Oct 2026):** `rfiList` = `'illustrative'` (default, the list
above, Jasper) or `'realistic'` (`rfiRealistic`, 16 sources); `rfiSelect` indexes the chosen
list; both lists stay defined (`rfiScenario`, `rfiRealistic`) for `runRFITest`. Basis: the
reference hardware (the 0.61 m² array, 3×3 then and 4×4 since 20 Nov 2026: the same area, so the same gain and beam;
T_sys 70 K → receiver noise kT·B = −124 dBW in 400 MHz);
array gain ~22 dBi in the main beam (~15°), ~0–3 dBi to the rest of the sky, −10 dBi
assumed to the horizon. GNSS: ICD minimum received power + ~3 dB, summed over the visible
satellites (L1 ~30 add up to Gaussian noise → `'noise'`; the weaker bands one `'bpsk'` each).
Other levels are link-budget estimates (±10 dB). Frequencies verified 8 Oct (§10); radars
and carrier off the channel grid.

| Source | Type | Parameters | INR |
|---|---|---|---|
| GNSS L1 band (~30 satellites) | noise | 1575.42 MHz, 2.046 MHz | −14 dB |
| BeiDou B1I | bpsk | 1561.098 MHz, 2.046 Mchip/s | −23 dB |
| Galileo E6 | bpsk | 1278.75 MHz, 5.115 Mchip/s | −17 dB |
| BeiDou B3I | bpsk | 1268.52 MHz, 10.23 Mchip/s | −23 dB |
| GLONASS G2 | bpsk | 1246 MHz, 5.11 Mchip/s (FDMA approximated) | −29 dB |
| GPS L2 | bpsk | 1227.60 MHz, 10.23 Mchip/s | −22 dB |
| En-route radar, beam passage | pulsed | 1332.9 MHz, 2 µs, 1 MHz chirp, PRF 973 Hz; scan 10 s, beam 39 ms (1.4°) centred in the file, sidelobes −30 dB | +40 dB main beam |
| Radar 2, sidelobes only | pulsed | 1257.3 MHz, 2 µs, 1 MHz chirp, PRF 351 Hz, start 0.7 ms; scan 12 s, beam 6 s away, sidelobes −35 dB | +20 dB main beam |
| LTE band 32, operators 1–3 | noise | 1459.5 / 1472 / 1484.5 MHz, 13.5 / 9 / 13.5 MHz (90 % of 15/10/15 MHz) | 0 / −6 / −3 dB |
| Inmarsat blocks 1–3 | noise | 1528.0 / 1541.4 / 1550.5 MHz, 4 / 6.4 / 2.8 MHz | −17 / −20 / −23 dB |
| Broadband impulses | impulse | 200 ns, 50 /s | +20 dB |
| Local spurious carrier | cw | 1388.9 MHz | −15 dB |

Radar 1 at +40 dB = some tens of km away with terrain in between; a nearby radar is much
stronger and would clip a real ADC (not modelled). `runRFITest` case 15 replaces the three
Inmarsat blocks by ten narrow carriers (§7).

**Options:** `Band`, `SNRdB`, `SignalInfo` (info_gen) or `SignalAmp`, `NoiseStd`, `RFI`,
`Seed`, `BlockSize`, `SaveInfo`, `Verbose`. No lower SNR limit from float32: the noise
dithers the rounding, which adds white noise ~145 dB below the noise power, uncorrelated with
the pulse (the warning `addNoiseAndRFI:weak` below −60 dB said otherwise; removed 13 Oct).

**Info:** noiseStd, noisePSD, noisePowerBand, snrDB, snrDefinition, noiseAddedAt, rfi
(with computed amplitudes and parameters), prediction, seed.

**Tests (`tests/testAddNoiseAndRFI.m`, 27 Oct, review item R-N1; ~4 s; validated:
Jasper's run 27 Oct).** Ground truth = the help texts' definitions computed in the test:
ρ = A²/σ_n², P_band = σ_n²·B/(fs/2), INR = RFI power while on / P_band; the RFI alone =
(noise + RFI) − (noise only), same seed. Band 1.2–1.6 GHz at 4 GHz, 1 ms files. (1) Format
and info, 17 checks (σ_n = A/√ρ, noisePSD, P_band exact; no noise → output = input bit for
bit). (2) White input of std A (a pulsar held at its peak), −5 dB: in-band power ratio
input / noise 0.31712 vs ρ 0.31623 (+1.26σ, 400,001 bins); noise variance −0.64σ; 8
sub-bands of 250 MHz within 2.08σ; the noise does not depend on the input (to float32
rounding). (3) cw (+10 dB, phase, drift) = amp·cos(…) to 1.5e-7 of amp, power 1.000000;
bpsk (−5 dB): chips ±1 to 5.9e-6, constant in all 1023 chips, balanced (−1.34σ), power
1.00000; impulse (+10 dB, 1e5/s, 200 ns): 104 bursts (100 expected), zero outside them,
energy +0.53σ, in-band share 0.1991 (0.2000, −0.43σ). `pulsed` and `noise` stay with
testRadarEdges 3 and testRfiNoise 3. (4) Noise + six sources (rotating cw, two bpsk, one
crossing a 65,536-chip substream, radar, impulses, `noise`), 2.5 ms: BlockSize 4e6,
1,000,003 and one block bit for bit. (5) `predictPerformance` = adaptive quadrature of its
integrals to ~1e-16 at −54 dB, 0 dB and in amplitude mode; at −54 dB the weak-pulse forms
are −3.3e-6 / +2.2e-6 off (self-noise), SNR per pulse 387.99·ρ. (6) Seven bad inputs refused
with their ids.

### 5.4 `applyIQmodulation(inFile, outFile, f_in, fs, fLO, ...)` [validated noise-free]

**Physics.** Analog I/Q receiver: mix with LO, low-pass, sample. Complex envelope
z(t) = LPF{2·x(t)·e^(−i2π·fLO·t)}, so x(t) = Re{z(t)·e^(i2π·fLO·t)}.
- Mapping f_baseband = f_RF − fLO, **no spectral inversion** (fLO = 1.3 GHz, off-centre on
  purpose: 1.2–1.6 GHz → −100…+300 MHz, so a mirrored mapping would fail visibly).
- The mirror image (−1.6…−1.2 GHz → −2.9…−2.5 GHz ≡ +1.1…+1.5 GHz at 4 GHz sampling)
  lies far outside the pass band and is removed.
- Factor 2 (`'Gain','envelope'`, default): compensates the discarded image; tone
  A·cos(2πft + φ) → A·e^(iφ)·e^(i2π(f−fLO)t); mean|z|² = 2·mean(x²) in band.
  (`'unity'` = old behaviour, amplitudes halved.)

**Code.**
Numbers for the current `pipelineParams` (fLO 1.3 GHz, fs 800 MHz; §4). The original
30 Sep set-up (fLO 1.4 GHz, 500 MHz, D = 8, cutoff 225 MHz) would not fit the off-centre band.
- D = round(f_in/fs) = 5 → exactly 800 MHz (complex: covers −400…+400 MHz).
- Kaiser-windowed sinc, **odd length** (2049 taps) → integer group delay G = 1024 input
  samples (256 ns), **removed exactly**. Cutoff default 0.9·fs/2 = 360 MHz, stopband
  80 dB (β = 7.86), transition ≈ 9.8 MHz. Checks: stopband start (≈365 MHz) < output
  Nyquist (400 MHz); `'Band'` inside the flat pass band (−100…+300 within ±355 MHz).
- LO phase in cycles `mod(n0·r, 1) + (0:n−1)·r`, r = fLO/f_in = 0.325 (= 13/40), from the
  absolute index (no drift).
- Overlap-add with carry 2048; Nfft = 2^22 (auto; ~350 MB), 955 blocks for 1 s.
- `writeDecimated`: removes G and keeps every D-th sample on the **global** grid →
  output sample k ↔ input sample k·D ↔ time k/fs exactly. Output length ceil(N/D)
  (800,000,001 for 1 s).

**Options:** `FilterOrder`, `Cutoff`, `StopbandDB`, `Band`, `Gain`, `BlockLen`,
`MaxMemoryGB` (2), `SaveInfo`, `Verbose`.

**Info:** format cf32, N, fs/actualFsOut, fsIn, decimationFactor, fLO, freqMapping,
loPhaseRef, gainConvention, gainFactor, cutoff, transitionWidth, stopbandDB, filterLen,
groupDelayRemoved, t0 = 0, Nfft, blockLen.

**Tests (`tests/testApplyIQmodulation.m`, 27 Oct, review item R-I1; ~2 s; validated:
Jasper's run 27 Oct).** Ground truth = the complex envelope (tone A·cos(2πft + φ) →
A·e^(iφ)·e^(i2π(f − fLO)t), output sample k at k/fs) and the Kaiser design limit δ = 1e-4
(ripple and stopband); the filter coefficients are not used. main's settings (4 GHz, fLO
1.3 GHz, 800 MHz, 2048). (1) Format and info, 22 checks (4,000,003 → 800,001 samples,
interleaved I,Q; 2049 taps, G 1024; no warning with main's Band). (2) Six tones (1.2, 1.25,
1.3 = DC, 1.4, 1.55, 1.6 GHz) = the formula sample for sample within 0.9–5.3e-6 of A (limit
δ; the in-band ripple is 9e-6). (3) Gaussian burst at input 5·k0 → centroid at output k0,
−8.5e-6 sample (limit 1e-3; 204.8 without removing G). (4) Band-limited noise, tapered at
the ends: D·Σ|z|²/Σx² = 2.000003 (limit 2 ± 2e-4). (5) Hann-weighted projections: the
1.4 GHz tone's mirror at −300 MHz −134.3 dB, 1.68 GHz (+380 MHz) −91.7 dB, 1.75 GHz aliased
to −350 MHz −103.8 dB (limit −80 dB; the same as the filter's response computed from its
design). (6) BlockLen 2048 (1954 blocks), 99,999, 1,000,003 vs one block: 2.8–3.0e-7 rms.
(7) Warnings :rate, :band, :alias (silenced; lastwarn records them) and eight refusals.

### 5.5 `applyInverseDispersion(inFile, outFile, fs, fLO, DM, fLow, fHigh, ...)` [validated]

**Physics.** Exact inverse of 5.2, applied at baseband: per bin with RF frequency
f = fLO + f_bb inside the band,
H_inv = W(f)·exp(−i·2π·K·DM·(f − fRef)²/(f·fRef²)); 0 outside. Group delay
−(τ(f) − τ(fRef)): lower frequencies advanced (up to 6.3 ms) → non-causal. Coherent
(acts on voltages): removes dispersion exactly at every frequency, unlike incoherent
(channelized) dedispersion, which leaves intra-channel smearing.

**Code.**
Numbers for the current `pipelineParams` (fs 800 MHz, fLO 1.3 GHz, DM 5, L = 0.1 s; checked
against the saved run `data/mc/mc_dedisp_info.mat`). The original 30 Sep set-up (500 MHz, 1 s)
had nPast 1250, nFuture 3,152,472, Nfft 2^26 in 8 blocks, run 7.4 s.
- Checks: band strictly inside fLO ± fs/2 (0.9–1.7 GHz at 800 MHz); fRef in band.
- Overlap: nFuture = ceil((τ(fLow) − τ(fRef))·fs) + g = 5,043,956;
  nPast = ceil((τ(fRef) − τ(fHigh))·fs) + g = 2001 (g = ceil(2.5 µs·fs) = 2001: 20/edgeW
  is 2000.0000000000002 samples in floating point, so ceil gives 2001).
- H written directly on the FFT grid (in-band signed bins, chunks of 4M, double phase,
  `idx = mod(ks, Nfft) + 1`); complex data → no Hermitian symmetry.
- **Leakage check**: one `ifft(H)`; energy outside lags [−nFuture, +nPast] must be tiny
  (1.2e-12 at the default guard since the sums are in double, 27 Oct, §8 #23; before, the single-precision sums
  reported 1.8e-7, per channel 0 or 6e-8; warn > 1e-6).
- FFT size: candidates from 2^nextpow2(2·overlap) to whole-file, cost
  nBlocks·Nfft·log₂Nfft, 56 bytes/sample, `MaxMemoryGB` (4). L = 0.1 s: candidates 2^24 / 2^25 /
  2^26 cost 2.82e9 / 2.52e9 / 3.49e9 → Nfft = 2^25, step 28,508,475 (85 %), 3 blocks,
  1.88 GB. L = 1 s: 2^26 (13 blocks, 3.76 GB; 2^27 would exceed 4 GB).
- **Overlap-save** with one preallocated buffer [past nPast | outputs step | future
  nFuture], shifted by `step` each block; zero start edge; zero fill after EOF.
- `fullySupported = [nPast+1, N − nFuture] = [2002, 74,956,045]` (of 80,000,001): outputs that
  saw their complete sweep (the last ~6.3 ms did not; the forward stage dropped that energy).

**Options:** `RefFreq`, `AllowRefOutsideBand` (6 Oct 2026), `EdgeFrac`, `GuardTime`,
`Nfft`, `MaxMemoryGB`, `CheckLeakage`, `MaxLeakage`, `SaveInfo`, `Verbose`.

**`AllowRefOutsideBand` (6 Oct 2026, for `dedisperseChannels`).** Default false: fRef must
lie in [fLow, fHigh] as before. True: any fRef > 0, so every narrow channel can be
referenced to the top of the whole band. The filter formula is exact for any fRef
(phase K·DM·(f/fRef² − 2/fRef + 1/f): the 1/f dispersion term, a linear term = pure
delay, a constant); a reference above the band only adds a pure advance
τ(f) − τ(fRef) > 0, so the overlap is then all on the future side. Code: nFuture/nPast
= max(ceil(…), 0) + g (inside the band both terms are ≥ 0 → unchanged); info field
`refOutsideBand`. Regression: the full-band path reproduces `test_IQ_dedispersed.dat`
bit for bit (`tests/testDedisperseChannels.m`, test 1).

**Not checked internally** (see §9): correctness of DM, reference-frequency convention
vs TOA definition, sideband/frequency mapping of the receiver, true fs, limits of the
cold-plasma model.

**Run:** 1.2 s for L = 0.1 s at 800 MHz (saved run); 7.4 s for 1 s at 500 MHz (30 Sep).
Per channel (`dedisperseChannels`, §5.16): nPast 1334 (guard 20/62.5 kHz = 320 µs), nFuture
1467–27,595, Nfft 2^14–2^18, 1.4–2.6 s for all 128 channels.

**Leakage check in double (27 Oct, bug §8 #23).** The self-check summed |h|² and computed
1 − inside/E in single precision, which resolves only 2^-24 = 6e-8 near 1: it reported 0 or
multiples of 6e-8 (1.79e-7 for the reference setting) instead of the true ~1.2e-12. Both sums
are now `sum(…, 'double')`; the output files are bit-identical (7 settings compared with the
HEAD copy, incl. a DM 25 channel), only `info.leakage` (and dedisperseChannels' copy) changes.

**Tests (`tests/testApplyInverseDispersion.m`, 27 Oct, review item R-V2; ~2 s; validated:
Jasper's run 27 Oct, with testDedisperseChannels and testDetectChannels).** Ground truth = the help text's filter W·e^(−iφ)
computed in the test; main's IQ settings, DM 0.05 on the full band, 25 per channel. (1)
Format and info, 23 checks (nPast / nFuture / fullySupported formulas; the default guard is
2001 samples: ceil(20/8 MHz × 800 MHz) = ceil(2000.0000000000002)). (2) Impulse response vs
the formula, error energy 4–23e-14 for RefFreq fHigh / 1.4 GHz / fLow / 1.8 GHz (above,
nPast = guard) / 1.1 GHz (below, nFuture = guard) and DM 0; group delays within 13 ps. (3)
Round trip RF → applyDispersionStream → applyIQmodulation → here = the IQ of the input × W²
(from its FFT in double): 1.93e-6 over all 800,000 samples (limit 1e-4). (4) dedisperseChannels
on four fake channels (1, 64, 65, 128), DM 25, RefFreq 1.4 GHz: each channel = the formula
(≤ 5.9e-14); nPast 1334 / 1334 / 2316 / 53,013, nFuture 80,957 / 2322 / 1334 / 1334; the common
range [max(s1 + nPast), min(s2 − nFuture)]; DM 0 = taper only. (5) Overlap-save = one double
FFT, 2.4–2.8e-7 for Nfft automatic / 2^17 / 2^18 / one block. (6) info.leakage = the formula's
leakage on the run's Nfft grid: 1.170e-12 vs 1.154e-12, 3.570e-8 vs 3.570e-8 (2/edgeW),
1.212e-6 vs 1.212e-6 (0.1/edgeW, the only one that warns); the noise error is a bound, not
an equality (7.6e-14 = 0.065 × leakage; a leaked lag only hurts the start of each block).
(7) Ten refusals.

### 5.6 `detectPower(inFile, outFile, fs, fLO, f_out, ...)` [validated]

**Physics.** After dedispersion the pulse is still noise; only the variance carries the
signal → square-law detection |z|² = I² + Q², averaged per time bin. For
variance-modulated Gaussian noise, a profile-weighted sum of |z|² is the optimal (NP)
statistic, so square-law + folding + matched filtering is the optimal order. Linear,
phase-sensitive steps (dedispersion, beamforming, RFI excision) must happen **before**
squaring.

**Code.**
Numbers for the current set-up (fs 800 MHz, f_out 1 MHz, L = 0.1 s; checked against the saved
run `data/mc/mc_envelope_info.mat`). The 30 Sep set-up (500 MHz, 1 s) had binLen 500.
- binLen = round(fs/f_out) = 800 → 1 µs bins, 100,000 bins for 0.1 s (1,000,000 for 1 s).
- Fast path (1 channel, no band): I² + Q² from the raw read (no complex arrays, no
  sqrt), per-bin sums in double.
- Channelized path (`NChan` > 1 + `Band`): rectangular non-overlapping frames whose length
  divides binLen (≥ `FineBinsPerChan` = 8 FFT bins per channel, FFT-friendly sizes),
  |Z|² summed into channels by one matrix (incl. Parseval 1/(L·binLen)); channels of a
  full-baseband band sum exactly to the total. At 1 MHz bins: up to 32 channels clean.
- Timing: bin k (1-based) time = centroid of its samples:
  t_k = T0 + ((k−1)·binLen + (binLen−1)/2)/fs = `binTime0 + (k−1)·binDt`
  (binTime0 = 799/1.6 GHz = 0.4994 µs). Boxcar → no bias.
- `fullySupportedBins` from `FullySupported` samples: [4, 93,695] for 0.1 s ([4, 993,695] for
  1 s; time-based, so the same at 500 and 800 MHz).

**Info:** layout, nChan, N (bins), fs = actualFout, fsIn, binLen, binDt, binTime0,
chanFreqs, chanEdges, chanFftBins, frameLen, chanMeanPower, samplesDropped,
fullySupportedBins.

**Noise per bin:** relative std 1/√(B_noise·Δt) ≈ 1/√390 ≈ 5.1 % (1 µs, noise-free
case; B_noise ≈ 389.6 MHz for both tapers). Run: 0.17 s for 0.1 s at 800 MHz (saved run);
1.2 s for 1 s at 500 MHz (30 Sep; I/O bound).

**Tests (`tests/testDetectPower.m`, 27 Oct, review list D2-18; ~1 s; validated:
Jasper's run 27 Oct).** Ground truth = the help text: bin k = mean of I² + Q² over its binLen
samples at their centroid time; for complex Gaussian noise var(bin) = (1/binLen)·Σ_L (1 − |L|/binLen)
|C(L)|². main's settings (800 MHz, f_out 1 MHz, binLen 800). (1) Format and info, 21 checks
(800,123 samples → 1000 bins, 123 dropped; binTime0; fullySupportedBins = brute force). (2) Bins =
the double mean of I² + Q² to 6.3e-8; BlockSamples 1001 and 300,007 = the default byte for byte.
(3) A Gaussian power burst with T0 1.234 µs: the bin centroid = its true time to 4.3e-8 bin.
(4) White noise (10,485 bins): mean +0.67σ, variance σ⁴/binLen +0.83σ, lag-1 +0.005 (±0.010);
taper-shaped noise (W of 1.2–1.6 GHz, 8 MHz edges): mean −1.04σ, variance 0.986 of the exact sum
(−1.02σ), the radiometer P²/(B_noise·dt) with B_noise 391.63 MHz = 1.0014 × exact. (5) The unused
sub-band mode (D1-26): 8 channels over the whole baseband = the total power to 1e-7; a tone on an
FFT bin of channel 3 puts 1.000000 of A² there, ≤ 2e-15 elsewhere; no Band / empty channels
refused. (6) f_out 0.7 MHz warns :rate; four refusals.

### 5.7 `foldProfile(info_det, outFile, f0, ...)` [validated]

**Idea.** Average all rotations at equal rotational phase; noise drops as √(number of
turns). Phase model φ(t) = Phi0 + f0·(t − TRef) + ½·F1·(t − TRef)². With TRef = first
true pulse centre (T/2) and Phi0 = 0, every true pulse peak is at an integer phase.

**Code.**
1. Only `fullySupportedBins`.
2. Phase per time bin (double).
3. `turn = round(φ)`, `frac = φ − turn` ∈ [−0.5, 0.5]: each turn runs from half a turn
   before to half a turn after its pulse → cuts fall between pulses.
4. NBin phase bins (function default 1024 = 9.77 µs, the 30 Sep reference run; `pipelineParams`
   2048 = 4.88 µs since 7 Oct, A1a; checked in `data/test_fold_chan.mat`); bin j (1-based)
   centred at phase (j−1)/NBin; negative phases wrap to the end of the array. x = frac·NBin.
5. **Linear assignment** (default): j0 = floor(x), a = x − j0; weights 1 − a and a to
   bins j0 and j0+1. Preserves each sample's mean position exactly; `'nearest'` gave a
   0.5 ns bias (1 µs time grid vs 9.765625 µs phase grid repeat identically every turn).
6. Accumulated per (phase bin, sub-integration): **sum** Σw·P, **weight** Σw,
   **weight2** Σw² (variance of a weighted mean = σ²·Σw²/(Σw)²), **weightX**
   Σw_left·w_right (covariance of neighbouring bins that share time bins).
7. Sub-integrations of `SubintPeriods` turns; `profTotal` = Σsum/Σweight (exact).
8. Per sub-integration: `turnRef` (middle turn), `tRef` = time where φ = turnRef
   (stable quadratic root; F1 = 0: tRef = TRef + (turnRef − Phi0)/f0), `fRef` = spin
   frequency at tRef, `tMean`, `nTimeBins`.
9. Saved to `.mat` (fold + info). Vectorized `accumarray`, chunked reading; 0.05 s.

**Why weightX matters:** with linear assignment a phase bin looks like it has
(2/3)·σ²/n_t variance per turn instead of σ²/n_t (n_t = time bins per phase bin) because it
shares data with its neighbours — σ²/14.7 instead of σ²/9.77 at 1024 bins (the case where it
was found); σ²/7.6 instead of σ²/5.09 now (2048 bins, 0.96 µs channel bins); ignoring the positive covariance underestimates the variance of any sum over
bins by ~1.5× (fold check predicted 0.226 µs instead of the correct 0.277 µs until fixed).

**Coverage warning `foldProfile:coverage` (9 Oct 2026; validated, Jasper's run of
`testFoldWeights` incl. test 7).** Consecutive time bins are f·binDt·NBin
phase bins apart; above 1 a sub-int can leave phase bins empty, and `estimateTOA` /
`detectPulsar` (MinCoverage 1) reject every sub-int. Found in the f_out sweep
(`2026-10-09_fout-study.md`): f_out = 100 kHz with NBin 2048 and 1 turn per sub-int gives
1984 of 2048 bins and no TOAs at all, with no message. Check before folding, on the time grid
alone (observer information): the time bins of sub-int 2 (the first complete one), assigned
as in the fold (linear: both neighbours with weight > 0); fewer than NBin bins hit → warning
with the limits NBin ≤ time bins per turn, binDt ≤ 1/(f·NBin), or more turns per sub-int.
Skipped when f·binDt·NBin ≤ 1 (always covered), with fewer than 3 sub-ints, or above 2^22
time bins in the check. Fold outputs unchanged (tests 1–6 bit-identical).

**Correlated time bins: option `NoiseCoeffs` (7 Oct 2026, A1a; validated, Jasper's
run).** In a narrow channel neighbouring detected time bins are
correlated (§5.17: var V, covariance X(L) at L bins apart, relative to σ² = m²/(B·dt)).
A phase-bin sum S_j = Σ_k a_kj P_k then has
cov(S_j, S_j+d) = σ²·Σ_k Σ_k′ a_kj a_k′,j+d c(k′ − k), c(0) = V, c(±L) = X(L).
- `'NoiseCoeffs'` = [V X(1..Lmax)] (from `detectChannels` info.noise); default 1 =
  independent bins (full band) → everything as before, bit for bit.
- `weight2` = var(S_j)/σ²; `weightX` = cov(S_j, S_j+d)/σ² for d = 1..D, now
  [NBin × nSub × 1 × D] (dimension 3 kept for per-channel weights, A1b). D =
  ceil(Lmax·binDt·f·NBin) + 1: 1 without lags (same shape as before), 3 for the channel
  data (10 ms / 2048 bins, Lmax 7). `info.noiseCoeffs`, `info.covLags`.
- L = 0 terms are the old w² and w_j·w_j+1 sums times V; for L ≥ 1 every pair of time
  bins L apart in the same sub-int adds X(L)·a·a′ to its pair of phase bins (circular,
  both orders); the last Lmax time bins of a chunk are kept for pairs with the next
  chunk (local function `addLagPairs`).
- Not stored: covariance between consecutive sub-int profiles (pairs across a sub-int
  boundary, at phase 0.5, off-pulse), §9.
- Channel data at 10 ms / 2048 bins: phase-bin variance 0.987 of the old model, lag-1
  correlation 0.258 instead of 0.250, lag 2 0.0009, lag 3 5e-6. Fold time 0.26 s vs
  0.18 s (128 channels).

**Tests (`tests/testFoldWeights.m`, run by Claude and Jasper 7 Oct 2026; ~1.5 s).** (1) Without
`NoiseCoeffs` the four pre-A1 reference folds (`tests/makeFoldReference.m` →
`data/mc/foldRef_pre3c.mat`: full band linear / nearest / 3 turns per sub-int, 128
channels) are reproduced bit for bit. (2) Algebra: synthetic 0.96 µs bins, f0 100.3 Hz,
F1 −0.5 Hz/s, 4096 bins (D = 4), chunks of 1000 bins, 3 turns per sub-int, exaggerated
coefficients: weight2/weightX = Aᵀ·C·A per sub-int to 6e-16 (linear) / 3e-16
(nearest), nothing beyond lag D; zero lag coefficients = default bit for bit.
(3) 128-channel seed-43 fold, 13,524 off-pulse bins × 128 channels, normalized
u = (prof/μ − 1)·W/√rad: measured vs new / old model (σ from the channel-to-channel
scatter): variance 3.3402 ± 0.0038 vs new 3.3456 (−1.4σ) / old 3.3903 (−13.1σ); lag 1
0.8647 ± 0.0029 vs 0.8629 (+0.6σ) / 0.8477 (+5.9σ); lag 2 0.0028 ± 0.0029 vs 0.0030
(−0.1σ) / 0 (+1.0σ). The old model is clearly rejected, the new one fits.

**Data weights per channel: option `DataWeights` (7 Oct 2026, A1b; validated, Jasper's
run).** Blanking zeroes voltage samples before dedispersion; a
detected time bin k of channel c then has mean W_kc·m_c (W = valid fraction), variance
V_kc·σ_c² and covariance X_kc(L)·σ_c² with bin k+L — exact from the mask (experiment 3a,
computed later in B). The fold uses them:
- `weight` = Σ a·W (data weight), so `prof` = Σ a·P / Σ a·W is unbiased even when the
  blanking depends on pulse phase; `weight2` / `weightX` as in A1a with the per-bin V_k
  and X_k(L) (X of the earlier bin of a pair).
- Weight file (float32, same time grid as the power): [nChan × (2+Lmax) × N], per bin
  W of all channels, then V, then X(1) … X(Lmax). Option value: info struct with `file`,
  `nChan`, `N`, `Lmax`, `byteOrder`; replaces `NoiseCoeffs` (error if both).
- Output: `weight`, `weight2` [NBin × nSub × nChan], `weightX` [NBin × nSub × nChan × D];
  `prof`, `profTotal` per channel with their own weights. Without `DataWeights`
  dimension 3 stays 1 (bit-identical). `info.dataWeights`, `info.nWeightChan`,
  `info.validFraction`.
- One code path: the A1a lines take scalars (no file) or per-bin arrays (file) with the
  same arithmetic; helper `addTo` (accumarray into the whole array with channel
  offsets). Chunks limited to 2^25/(nChan·(2+Lmax)) bins with a weight file (memory).
- Cost: 128-channel fold 1.8 s with weights vs 0.25 s without (0.1 s of data); fine for
  short voltage data (B), long observations go through the fast simulator (C).
- A time bin with W = 0 adds no power to the sum either (7 Oct, found in A3a, §5.18;
  `testFoldWeights` test 5 checks sum = Aᵀ·(P where W > 0)).
- Consumers: `estimateTOA` (A2a, §5.8) and `detectPulsar` (A2b, §5.13) combine the
  channels with these weights (helper `combineChannels`).

**Tests 4–6 (`tests/testFoldWeights.m`, run by Claude and Jasper 7 Oct 2026; whole test ~7 s).**
(4) Constant weight file (W = 1, V/X as float32) = `NoiseCoeffs` fold in every channel,
bit for bit (same chunks). (5) Random streams (3 channels, W ∈ [0, 1] with 10 % zeros,
random V, X(1..7)), geometry of test 2: weight = AᵀW to 3e-16, weight2/weightX = AᵀCA
per sub-int and channel to 7e-16 (linear) / 0 (nearest). (6) Fake blanking of whole
detected time bins in the 128-channel data (15 % random per channel + every other bin at
phase 0.30–0.36; valid fraction 0.825; exact streams W = keep, V·keep, X·keep_k·keep_k+L):
mean level vs the unblanked fold −0.0019 ± 0.0009 in the window, +0.0001 ± 0.0001 outside
(naive fold ignoring blanking −0.574 / −0.150, as expected 1 − 0.425 / 1 − 0.85);
noise all off-pulse: variance −1.8σ, lag 1 −0.0σ, lag 2 −0.1σ; window alone: variance
−0.8σ, lag 1 +0.6σ. (Tests 3 and 6 use the same noise realization, so their slightly
negative variance offsets are correlated, not independent.)

**Per-channel noise calibration: option `ChannelNoise` (20 Oct 2026; validated via testRFIModel 5, Jasper's run
20 Oct).** [nChan × (1+Lmax)] measured V, X(1..Lmax) per channel (e.g. `rfiProfile` on the observation itself,
`processIQ` `proc.noiseCal`): the noise sums use them instead of the clean flat-channel model, so error bars and
χ² follow each channel's real noise. With `DataWeights` the per-bin V and X(L) are scaled per channel by measured /
model (exact for unblanked bins, proportional near blanks); without, they replace `NoiseCoeffs` per channel; the
weights are then kept per channel; `info.channelNoise` (foldProfile.m:76–83). testRFIModel 5: noise / own model
0.988–1.018 in all channels (clean model: carrier 0.485, narrowband 1.143), TOA χ² 1.0099 ± 0.0068 (clean
0.8746); model coefficients as ChannelNoise = the uncalibrated fold bit for bit (`2026-10-20_blockC.md`, "B2–B4").

**Phase predictor: option `Predictor` (21 Oct 2026, block D2b; validated, Jasper's runs 22 Oct, and test 6 on
23 Oct).** A `makePredictor` struct (§5.33), built with its start at the file's time zero: each time bin gets its
phase from `pred.phase` instead of f0·(t − TRef) (f0, F1, TRef, Phi0 then unused; f0 only labels the output). Each
sub-int's tRef solves pred.phase(tRef) = turnRef (Newton; just outside the span, as for a partial last sub-int,
the phase continues linearly with the edge frequency), fRef = pred.freq(tRef), so TOA = tRef + Δφ/fRef as before
(foldProfile.m:27–38). Without the option the fold is bit-identical; `info.predictor` holds the summary (`[]`
without). **Tests (`tests/testFoldPredictor.m`, 6 checks):** a 50 Hz pulsar seen from a probe at 300 km/s
(Doppler 1e-3, one full turn of drift in 20 s): the predictor fold equals the fold with the data's true phases to
1.1e-8 of the peak; folded with f0 alone the peak drops to 0.022; with an empty delay model the predictor
reproduces the f0/TRef fold to 5e-11 (`2026-10-20_blockC.md`, "D2b"); test 6 (23 Oct, A-1): the 100-turn predictor
fold merged in pairs by `mergeSubints` = the 200-turn fold, tRef to 1.0e-11 s, fRef 1.5e-11 relative (the f0 model
would be off by 1.7e-2 s), a gap refused (`2026-10-23_review-C-D.md`, "A-1 fixed"). Gap: the voltage generator
has a fixed period, so predictor folding is checked on synthetic power series only (`2026-10-22_doppler-dispersion.md`).

### 5.8 `estimateTOA(fold, info_fold, template, ...)` [validated: noise-free, −5 dB MC; A2a, A2c-1 7 Oct 2026]

**Model.** p(φ) = a + b·s(φ − τ) + noise; s = template (peak 1 at phase 0); τ = phase
offset from the ephemeris prediction. **TOA = tRef + τ/fRef** = arrival time of template
phase 0 at the dedispersion reference frequency (1.6 GHz).

**FFTFIT** (Taylor 1992):
- X_k = P_k·conj(S_k), harmonics k = 1…floor(N/2)−1 (DC carries only the baseline;
  Nyquist ambiguous). C(τ) = Re Σ X_k·e^(i2πkτ): continuous cross-correlation (a shift is
  a phase ramp in the Fourier domain).
- Coarse: zero-padded inverse FFT on 8×N points (1/8192 turn = 1.22 µs).
- Refine: Newton on C′(τ) = 0 with analytic C′, C″; steps clamped to one coarse step;
  C″ < 0 required; stop at 1e-14 turns.
- b = C(τ̂)/Σ|S_k|²; a = (P₀ − b·S₀)/N; τ wrapped to [−0.5, 0.5).

**Uncertainty.** Noise model `'radiometer'` (default): per time bin var = m²/(B_noise·Δt),
m = a + b·s the **fitted** model (observer-usable; with receiver noise m includes the
system-power baseline). Per phase bin: var = σ_tb²·W2/W², covariance with neighbour via
weightX. τ solves C′(τ) = Σ d_j·p_j (d from the template slope, largest on the pulse
flanks) → var(τ) = dᵀ·Cov·d / C″². Same for σ_b via C(τ). `'offpulse'` model: variance
and lag-1 covariance from off-pulse residuals (needs receiver noise).

**Main passes** `Bnoise` = noiseBandwidth of the **observer's own dedispersion taper
only** (`info_dedisp.edgeWidth`) ≈ 391.6 MHz, always, regardless of whether noise is
present (ground-truth rule: the observer does not know the dispersion-stage taper).
Receiver noise sees only W_inv, so this is exact for it; when the pulsar dominates
(high SNR, in-pulse) the true value is ~0.5 % lower (both tapers, ≈ 389.6 MHz).
(Before commit f4ac189 main switched to both tapers in the noise-free case.)

**Outputs** per sub-int: valid, coverage (default `MinCoverage` = 1: complete turns
only), phase, phaseErr, toa, toaErr, amp, ampErr, baseline, snr (= b/σ_b), redChi2
(on-pulse bins, model > 1 % of peak), flagChi2, converged, tRef, fRef, turnRef; `toa.total`
(whole fold): phase, phaseErr, timeOffset (= phase/f0, relative to the ephemeris, **not** an
absolute TOA), timeOffsetErr, amp, ampErr, snr, redChi2, flagChi2, converged.
`converged` (14 Oct 2026; deep analysis §9): 'optimal' iterates fit → weights until τ and b
change by < 1e-12, at most `MaxIterations` (10); before, its flag was set but dropped, so a
sub-int that ran all rounds was reported as normal. Now kept per sub-int and for the total
fold, and the summary counts valid sub-ints that did not converge (their TOA is kept);
'equal' does not iterate (true). Old outputs bit-identical; main's folds (channel path
'optimal' and 'equal', full band) all converged; forced to 2 rounds, none did. Validated 15 Oct
(Jasper's `runAllTests`: all passed).

**Quality flag** (6 Oct 2026): option `MaxRedChi2` (default 2) → `flagChi2` = redChi2 > 2.
Red. χ² = Σ (p_j − m_j)²/v_j over the on-pulse bins / (n − 3): normalized residuals
squared and averaged, ≈ 1 ± √(2/n) (≈ ± 0.09 for ~260 bins) when the profile is template +
noise; ≫ 1 when something else is in it. The error bar only measures the sharpness of the
correlation peak and cannot see a wrong peak; χ² checks the fit itself (radar lock: χ²
939–1625 with σ_TOA 1 µs). Threshold 2 ≫ clean scatter and the known high-SNR excess
(1.05–1.1); not sensitive to moderate RFI (χ² ~1.3), by choice.

**Noise-model check `pChi2`** (16 Oct 2026, Jasper's option C of the χ²-threshold decision;
deep analysis §12): the threshold 2 was set on the full band (~260 dof); on the channel path
(~263 × 128 ≈ 34,000 dof, σ 0.0077) it is ~130σ, so noise-model failures pass silently
(B5e narrow carriers χ² 1.22 = 28σ, error bars 3.4 % too small). New output `toa.pChi2`
(and `toa.total.pChi2`) = P(χ² ≥ observed | template + modelled noise). Neighbouring phase
bins are correlated (linear assignment, ρ ≈ ¼): var(χ²) = 2 Σ_ij ρ_ij², computed from the
lag covariances the fit already has; χ² matched to g·χ²_ν with the same mean (dof) and
variance (g = var/(2 dof), ν = 2 dof²/var), tail by `gammainc(…, 'upper')` (local function
`chi2Tail`). The summary counts sub-ints with `pChi2` < `Chi2Alarm` (default 1e-3). **Report
only**: `flagChi2`, `MaxRedChi2` = 2 and "good TOA" unchanged (rejected options: keep 2 alone;
a probability threshold that drops TOAs, which would drop every B5e narrow-carrier TOA). The
fix for flagged cases is the parked per-channel noise calibration. Approximations: tail
shape by moment matching (ν ≈ 30,000 on the channel path: essentially exact); the fitted
parameters only through the mean (−3; the 'optimal' baselines absorb ~nChan·263/2048 on-pulse
dof, 0.04σ). Test: `testOptimalTOA` test 4, `pChi2` uniform (KS, 1e-3 level). **Validated 16 Oct**
(Jasper's runs: testOptimalTOA all passed, KS D 0.017–0.050 < 0.069; `main` identical TOAs, no alarm).

**Optimality note.** FFTFIT weights by the template slope: optimal for white
(receiver-dominated) noise. With pure self-noise (variance ∝ profile²) a flatter
weighting (centroid) is better: 0.28 µs vs 0.47 µs per pulse in the noise-free run, and
the reduced χ² comes out ~1.06–1.09 (reproduced by simulation with a perfect noise
model; excess from low-level tail bins). Both effects should disappear once receiver
noise dominates. A weighted fit using the radiometer model would be optimal in both
regimes (todo). (19 Oct: on the channel path the 'optimal' fit's 1/variance weighting acts like it in the
self-noise regime: +10 dB σ 0.360 µs against the full band's 0.537 µs, runSNRSweep smoke test, Claude's run;
`2026-10-19_processIQ.md`, "Checks of runSNRSweep / runRFITest".)

**One TOA vs many:** one profile of all pulses has the same precision as the weighted
mean of per-pulse TOAs (constant profile, exact phase model). Sub-integrations are needed
to validate error bars, see drift (phase-model errors, motion, clock, **position error**)
and catch bad data. For a single TOA set `subintPeriods` ≥ number of turns (e.g. 1e6;
`Inf` is rejected).

**Template.** Main uses `gaussianTemplate(nBin, ephem.profileFWHM)`. `estimateTOA`
accepts any [NBin × 1] profile with phase 0 at bin 1, so real data with other pulse
shapes needs only a different template source (multi-component model or high-SNR
observed profile); its phase 0 then defines the TOA.

**Resolution warning `estimateTOA:resolution` (9 Oct 2026; validated, Jasper's run of
`testChannelTOA` incl. test 7).** A profile bin is the pulse averaged over
a time bin (binDt·f0 turns) and spread over ~1 phase bin by the fold's assignment; the
template is the unsmoothed pulse at the bin centres. Warning when r = max(binDt·f0, 1/NBin)
> w/5, w = the template's narrowest width at half maximum (`halfMaxWidth`: circular, edges
interpolated; a Gaussian gives its FWHM). Observer information only; `info.binResolution`
and `info.templateWidth` returned. Calibration (`2026-10-09_fout-study.md`, −5 dB, 5 seeds,
rms error / error bar, 1.04 with fine bins): **time bins** of w/2.5 → 2.04, w/5 → 1.08,
w/15 → 1.03; **phase bins only** (1 µs time bins) of w/1.2–1.6 → 1.14–1.16, w/2.4–6.4 →
1.05–1.06, w/12.8 → 1.04 (red. χ² 1.45 → 1.06 → 1.007 at SNR 92). So coarse time bins are
the critical side; the w/5 rule covers both conservatively. Main's settings: r = w/102.
Later, if coarse bins are ever needed: a bin-smoothed template.
**Changed 20 Oct 2026 (Jasper: "tighten the resolution warning to FWHM/10", then "go ahead with the spectral
effective width"; validated by testChannelTOA 7 revised, Jasper's run 22 Oct).** The rule above (w/5, width at half
maximum, `halfMaxWidth`) is superseded: the warning fires when r > w/10, and w is now the **spectral width**
w = √(3 ln 2)/π / k_t = 0.459/k_t, k_t² = Σk⁴|S_k|² / Σk²|S_k|² over the fit's harmonics (local function
`spectralWidth`, estimateTOA.m:30–32, 201–210, 681): a Gaussian's FWHM exactly (so the 9 Oct calibration carries
over), but it also sees narrow features below half maximum. Why: at low SNR coarse bins cost more than the 9 Oct
high-SNR sweep showed (B0329+54's five components: pull width 1.18 at SNR 7 with NBin 1024, 1.08 with 2048; §7.2).
B0329+54: w = 0.00774 turns (half-maximum width 0.0104) → NBin 1024 warns (1/7.9), 2048 passes (1/15.8); J0437
single Gaussian 0.0245 (1/12.5 at NBin 512). Caveat: a noisy template has a white harmonic floor (smooth it or set
`MaxHarmonic`). testChannelTOA 7: Gaussian 0.05000, two components 0.01139 and B0329+54 0.00774 against their
analytic harmonics (1e-6); the six warning cases unchanged (`2026-10-20_blockC.md`, "Resolution warning
tightened", "Spectral template width in estimateTOA").

**Channels combined: A2a (7 Oct 2026; validated, Jasper's run).**
For a fold with several channels (nChan > 1) the profile is p = Σ_c prof_c (equal
weights). Exclusion rule: a channel is used only if it has data (W > 0) in every phase
bin where any channel has data (a missing channel would leave a dip); partial weights
stay in. Noise: channels independent → var(p_j) = Σ_c s_cj²·W2_cj/W_cj²,
cov(p_j, p_j+d) = Σ_c s_cj s_c,j+d·WX_cjd/(W_cj W_c,j+d) for all lags d = 1..D,
s_cj = m_c(φ_j)/√(B_c·binDt), m_c = a_c + b_c·template(φ − τ) with a_c, b_c from the same
Fourier projection as a, b (τ fixed; Σ a_c = a). `'Bnoise'` = noise bandwidth of one
channel of the fold (scalar or per channel; full-band fold: the band). `'offpulse'`
model: lags 1..D from the residuals. New outputs `toa.nChanUsed`,
`toa.total.nChanUsed`. Helper `combineChannels` (own file since A2b). Single-channel folds: same
arithmetic as before, bit-identical. Equal channel weights are not optimal when
channels differ in noise (heavily blanked channels); inverse-variance weighting later.

**Tests (`tests/testChannelTOA.m`, run by Claude and Jasper 7 Oct 2026, ~4 s; reference
`tests/makeToaReference.m` → `data/mc/toaRef_preA2.mat`, made with the pre-A2 code on
the frozen folds of `foldRef_pre3c.mat`).** (1) Full band bit-identical (linear,
'offpulse', MinCoverage 0.3 with gap filling, nearest, 3 turns per sub-int);
nChanUsed 1. (2) phaseErr / ampErr = explicit √(dᵀΣd)/|C''| and √(cᵀΣc)/Σ|S|² with the
full covariance matrix built channel by channel: max rel. diff 4e-16 (128 channels,
NoiseCoeffs, 3 lags) and 2e-16 (per-channel weights, fake blanking 5 % + channels 1–10
blanked at phase 0.40–0.42 in odd turns → 118 channels used in odd sub-ints, 128 in even,
as the rule says); Bnoise per channel = scalar. (3a) 128-channel fold vs the fold of the
summed channel power (old way): TOAs equal to 5.7e-7 σ (float32 rounding of the summed
file), error ratio 0.9996 (≈ √0.9984: for TOAs the old model was nearly right), red. χ²
0.983 vs 0.971 (ratio 1/0.987: per-bin variance now exact). (3b) blanked (valid fraction
0.949) vs unblanked: 8 TOAs, mean difference −0.20 ± 0.50 µs; error ratio 1.041 (odd
sub-ints lose 10 of 128 channels). The rms difference (1.33 µs) is above the
nested-estimator guess √(σ_b² − σ_u²) ≈ 0.8 µs, which only holds for an optimal
estimator (equal channel weights and FFTFIT under self-noise are not); 8 TOAs only → A3
tests error-bar honesty over many seeds.

**Optimal weighting: A2c-1 (7 Oct 2026; validated, Jasper's run).**
Option `'Weighting'`: 'equal' (default, unchanged) or 'optimal' — all channels fitted at
once, prof_cj = a_c + b·s_c·T(φ_j − τ) + noise: baseline a_c per channel, one amplitude b
times the known relative gain s_c (`'ChannelGain'`, default 1; observer knowledge:
pulsar spectrum × bandpass), one τ. Why not a free b_c per channel: at −54 dB each
channel's pulse has SNR ≪ 1 per sub-int, 128 free amplitudes would fit noise. Weights
1/variance per bin and channel (radiometer model with the current fit, or per-channel
off-pulse residuals), iterated to convergence (|Δτ| < 1e-12, ≤ `'MaxIterations'` 10).
For fixed τ, a_c and b by weighted least squares; τ maximizes N(τ)/√Dn(τ) (the weighted
matched filter): FFT correlations on the Upsample grid, bounded search (`fminbnd`), then
Newton on the analytic slope (a search on values alone stops at ~1e-10 turns). Error
bars: sandwich Cov = A⁻¹BA⁻¹, A = JᵀWJ, B = JᵀWΣWJ with the full covariance of every
channel (all lags); the weights ignore neighbour covariances (correlation ~0.26; small
loss), the error bars do not. Empty bins weigh nothing → no exclusion rule, no dips;
`nChanUsed` = channels with data; new output `chanBaseline` (a_c). 'amp'/'ampErr' =
b·Σs_c (as the summed pulse), 'baseline' = Σa_c. Local functions `fitOptimal`, `wlsFit`,
`chanNoise`, `quadForm`, `objective`, `slope`.

**Tests (`tests/testOptimalTOA.m`, run by Claude and Jasper 7 Oct 2026, ~127 s).** (1) default =
pre-A2 bit for bit. (2) one channel, 'offpulse' (uniform weights): τ = FFTFIT to 1.7e-16
turns, amplitude 6e-14, baseline 1e-14; error bars 1.011 ± 0.004 × FFTFIT's (model vs
data curvature, second order). (3) 128 channels, unblanked and fake-blanked (channels
with empty phase bins): from the outputs, τ is a maximum of N/√Dn, b and a_c = WLS (5e-15),
phaseErr / ampErr = sandwich with explicit sparse covariance matrices (≤ 8e-14). (4) Monte
Carlo, 800 profiles per level drawn with the exact covariance of 64 fake-blanked channels
(5 with empty phase bins): SNR 10 — bias −0.8σ (optimal) / −1.1σ (equal), pull std 1.037 /
1.041 ± 0.025; SNR 40 — +1.2σ / +1.0σ, pull std 1.006 / 1.006; scatter optimal/equal 0.963
(predicted from the error bars 0.968) and 0.955 (0.955). (5) fake-blanked data: optimal
uses all 128 channels (equal 118/128), TOAs equal within −0.006 ± 0.352 µs, errors 3.008
vs 3.037 µs.

### 5.9 `validateTOA(toa, info_gen, ...)` [validated]

Matches each valid TOA to the nearest true pulse centre; errors, normalized errors
z = err/toaErr; mean ± expected, rms vs predicted rms (ratio), χ² with both tail
probabilities (`gammainc`), fractions |z| < 1 and < 2 (expect 68.3 % / 95.4 %), total-fold
offset in σ. Figure: errors with ±1σ, histogram vs N(0,1), Q-Q plot, amplitude and SNR per
sub-int. **Monte Carlo:** pass struct arrays `[toa1 toa2 …]` and `[info_gen1 …]`; all
TOAs are pooled.

### 5.10 Check / plot functions (ground truth)

- **`expectedPowerModel(info_gen, info_disp, info_IQ, info_dedisp, info_rx)`** [written]:
  complex baseband PSD S = s_s·p(t)·Wf²Wi² + s_n·Wi² (noise added after dispersion sees
  only Wi). Mean: Ps = sigScale·p(t), Pn; variance of a bin mean over dt:
  (css·Ps² + 2·csn·Ps·Pn + cnn·Pn²)/dt with css = ∫(WfWi)⁴/Js², csn = ∫Wf²Wi⁴/(Js·Jn),
  cnn = ∫Wi⁴/Jn², Js = ∫(WfWi)², Jn = ∫Wi². sigScale = g²A²Js/fsIn, Pn = g²σ_n²Jn/fsIn.
  Variance formula verified numerically (0 ≤ ρ ≤ 100, within 1 %). RFI is **not** in the
  model (shows up as excess in the checks).
  **Best achievable** per pulse (added 5 Oct 2026; Fisher information of the detected
  power, total-power detection, optimal time weighting): with
  v = css·Ps² + 2·csn·Ps·Pn + cnn·Pn², SNR² = ∫Ps²/v dt, 1/σ_TOA² = ∫Ps′²/v dt
  (dt cancels) → `M.snrPulse`, `M.toaErrPulse` (NaN without noise: the integrals diverge
  in the tails). Flat band (all c = 1/B) reduces to `predictPerformance`. Same Gaussian
  profile and ±8σ grid as `predictPerformance`. Checked: 96.5 / 2.892 µs at −5 dB in
  MATLAB = Python port.
- **`plotDetectedPower`** [validated noise-free; noise version written]: overview,
  optional channel waterfall, zoom vs expected, normalized residual (all bins with noise;
  on-pulse only without). Centroid checks on (P − measured off-pulse baseline). Prints
  per-pulse offsets (≤ 20 pulses listed), summaries, normalized-residual stats on- and
  off-pulse. `DisplayAverage` (auto) averages bins for display only. Output `check` is a
  struct (`pulses`, `baseline`, `displayAverage`, `zAll`).
- **`plotFoldCheck`** [validated noise-free; noise version written]: total profile vs
  expected (kernel-averaged: time-bin boxcar + assignment kernel), zoom, normalized
  residual, sub-int stack (baseline-subtracted), per-sub-int centroid offsets with
  covariance-correct errors (`combNoise`).
- **`plotIQCheck`** [validated noise-free; patched for noise]: dynamic spectra of dispersed
  and dedispersed IQ with expected sweep, power vs expected, mean spectra, raw I/Q zoom,
  per-pulse centroid/energy.
- **`plotDispersionCheck`** [validated]: raw vs dispersed dynamic spectra with expected
  sweep, band-integrated power.

### 5.11 `runMonteCarlo.m` [validated, −5 dB, 10 seeds]

**Idea.** The pulsar signal is fixed (sky files from a `main.m` run, same `seed`); only
the receiver noise changes. The spread of TOAs between realizations is exactly what the
radiometer error bars of `estimateTOA` claim to describe, so the pooled normalized errors
z = (TOA − truth)/toaErr must be N(0,1), to within ~1/√(number of TOAs).

**Code.**
- `nSeeds` at the top (default 10); noise seeds `seed + (1:nSeeds)`. Seed 1 equals
  main's `noiseSeed = seed + 1`, so its TOAs must be identical to main's with
  `frontEnd = 'fullband'` (built-in check).
- `pipelineParams;` for all parameters; `info_gen`, `info_disp` via `loadInfo`. Errors
  (`runMonteCarlo:stale`) if the sky files do not match (`checkSkyFiles`; before 13 Oct only
  T, L, f_in, seed, DM and band).
- Full-band path only (it predates the channelized front end): since 13 Oct it warns
  (`runMonteCarlo:fullBandOnly`) when `frontEnd` is not `'fullband'` (excision and weighting
  are ignored), and (`runMonteCarlo:noExcision`) when RFI is on: the full band has no excision.
- Per seed: the same stage calls as `main.m` (`addNoiseAndRFI` → `applyIQmodulation` →
  `applyInverseDispersion` → `detectPower` → `foldProfile` → `estimateTOA`), with
  `'Verbose', false`, fold not saved, intermediate files in `data/mc/` (overwritten each
  seed, so main's files are never touched). One progress line per seed.
- `validateTOA(toaAll, repmat(info_gen, 1, nSeeds))` pools all TOAs; the radiometer
  prediction is printed at the end.
- Cost at L = 0.1 s: roughly 15–20 s per seed.

**Superseded 19 Oct (step 2 of the processIQ plan; `2026-10-19_processIQ.md`):** per seed `addNoiseAndRFI` →
`applyIQmodulation`, then `processIQ` (own files in `data/mc/`, channel files in `data/mc/chan/`) and `foldToTOA`;
the front end comes from `pipelineParams` (default: channels, excision, 'optimal'), so the "full-band path only"
text above no longer holds; the warning `runMonteCarlo:fullBandOnly` was removed, `runMonteCarlo:noExcision` stays
for the full band with RFI (runMonteCarlo.m:66). Per-seed line adds good TOAs, median χ², min pChi2, blanked
fraction; pooled pChi2 (mean, fraction < 0.05, KS D). Seed 43 = main on the channel path (8 TOAs, 2.9559 µs).
Results (A3b, 50 seeds; full band reproduces the old 0.950): §7.1.

### 5.12 `runSNRSweep.m` [validated, 5 Oct 2026]

**Idea.** Phase D: how TOA precision and error-bar honesty change with SNR, against the
exact optimum (`expectedPowerModel` `toaErrPulse`). Unlike `runMonteCarlo.m` the **pulsar
realization changes too**: at high SNR the self-noise would otherwise be identical in
every realization and missing from the scatter.

**Code.**
- Top: `nReal` (10), `snrList` ([−25 −20 −15 −10 −5 0 10 20] dB), `replotOnly` (true:
  only redraw the figure from `data/mc/snrSweep.mat`).
- Outer loop j: new sky (generator + dispersion) with pulsar seed `seed + 100·(j−1)`,
  noise seed = pulsar seed + 1 (j = 1 = main's 42/43: built-in check, with
  `frontEnd = 'fullband'`; full-band path only, warnings `runSNRSweep:fullBandOnly` /
  `:noExcision` as in `runMonteCarlo`, 13 Oct). Inner loop over
  `snrList`, same sky and same noise seed (noise only rescaled: common random numbers,
  so SNR points are correlated, TOAs within one point are independent across j).
- Same stage calls as `main.m`; files `data/mc/sweep_*` (main's / MC files untouched).
  Optimum per sub-int from `expectedPowerModel` (once per SNR, j = 1).
- Per SNR point: pooled `validateTOA` (`'Plot', false`), plus robust σ = 1.4826·median|err|
  and outlier fraction |z| > 5. Summary table printed; results saved to
  `data/mc/snrSweep.mat` (res, toaC, genAll, …).
- Figure (local `plotSweep`): σ_TOA vs SNR (rms, robust, predicted, optimum); ratios
  rms/pred and pred/opt on a linear 0.8–3 axis (off-scale points on the edge, labelled);
  |z| < 1 and outlier fraction vs best SNR per sub-int.
- Cost: ≈ 7 s sky + ≈ 8 s per SNR value per realization; full run 11.6 min.
- Phase E additions (6 Oct): `detectPulsar` per (realization, SNR) (`detC`); a true **H0
  pass** per realization: zero sky (`generatePulsarSignal` with A = 0, made once,
  `sweep_zero.dat`) + receiver noise (`'NoiseStd'` 1, the realization's noise seed),
  processing, only `detectPulsar` (`detH0C`, `res.h0`). (A very low SNR such as −50 dB is
  not H0: it is a real small-antenna operating point.) Second table: T0 mean/std, P_D
  known/unknown vs theory Q(η − SNRopt), χ² flags, good TOAs, outliers and rms/pred among
  good TOAs, H0 line. Figure 2×2 with a detection panel (H0 false alarms in its title).
  Full run 13.0 min.
- **Superseded 19 Oct (step 3b; `2026-10-19_processIQ.md`):** per (realization, SNR) `processIQ` + `foldToTOA`
  (files `data/mc/sweep_*`, `data/mc/chan/sweep_*`), H0 pass `processIQ` + `detectPulsar`; front end from
  `pipelineParams`; warning `runSNRSweep:fullBandOnly` removed (`:noExcision` stays, runSNRSweep.m:90). Channel
  path: `excisionMaxSNR = -5` (excision off above it: bright pulsar); no channel-path optimum (full-review item 8), so
  optSigma / optSNR are NaN and the detection theory and SNR axes use the measured mean T0 (`res.xSNR`). Full band
  old vs new bit-identical (1 realization, −5 / +10 dB). The weak-regime channel sweep (−25 … −11 dB, 20 Oct): §7.1.

### 5.13 `detectPulsar(fold, info_fold, template, ...)` [validated, 6 Oct 2026; A2b 7 Oct; A2c-2 8 Oct]

**Question.** Is the pulsar there? Neyman–Pearson test of H0 (baseline + noise) against
H1 (baseline + template-shaped pulse + noise) at a fixed false-alarm probability P_FA
(default 1e-3 per profile), for every sub-int and the total fold. Observer-only (fold,
template, B_n, P_FA). Separate from the TOA error bar, which assumes the found peak is the
pulse; the detector asks whether the best peak stands out more than noise ever would.

**Code / maths.**
- H0 noise normalization: baseline a = mean(p) (exact under H0), per time bin var
  a²/(B_n·Δt), per phase bin v_j = that·W2_j/W_j², neighbour covariance from weightX (as
  `estimateTOA`); `normProfile` = (p − a)/√v.
- Known phase (`'Phase'`, default 0 = ephemeris): T0 = cᵀ(p − a)/√(cᵀ·Cov·c), c = template
  at that phase minus its mean. H0: N(0,1) → η₀ = Φ⁻¹(1 − P_FA) = 3.09.
- Unknown phase: T(τ) for all bin shifts (numerator and variance by FFT correlation),
  Tmax, phaseMax. Look-elsewhere: Rice, P_FA(η) ≈ Q(η) + √λ₂/(2π)·e^(−η²/2),
  λ₂ = Σ(2πk)²|S_k|²/Σ|S_k|² (k ≥ 1) → Rice factor 5.51, η = 4.15.
- Noise check: off-pulse variance (template at phaseMax < 1 % of peak) / radiometer
  variance with the off-pulse baseline (`noiseRatio`; carrier ~1.65, radar ≫ 1).
- Output `detection` (not `det`: would shadow `det()`), `info` (PFA, lambda2, riceFactor).

**Validation.** NumPy (20,000 H0 profiles with neighbour correlation): T0 mean 0.014, std
0.996; P(Tmax > η) 0.0098 at 1e-2, 0.0009 at 1e-3 (Rice slightly conservative far from
the tail: 0.26 at 0.3). MATLAB −5 dB: 9/9 detected, noise ratio 0.992, T0 114.5 (> SNR
93.4 by ×1.23: T0 uses the H0 noise and ignores self-noise; irrelevant for detection and
for the small-antenna regime). Sweep results in §7. Long H0 run (§5.14): T0 std 1.008 ±
0.024, false alarms at the nominal rates down to 1e-2…1e-3.

**Channels combined: A2b (7 Oct 2026; validated, Jasper's run).**
As `estimateTOA` (§5.8): profile = sum of the channel profiles with the exclusion rule
(shared helper `functions/combineChannels.m`, moved out of `estimateTOA`); H0 noise per
channel at its own baseline a_c (mean of its profile): var(p_j) = Σ_c a_c²/(B_c·binDt)·
W2_cj/W_cj², covariances for all lags d; T0 denominator and the FFT noise correlation of
Tmax with one term per lag; `'Bnoise'` per channel of the fold; `detection.nChanUsed`,
`detection.total.nChanUsed`. Single-channel folds bit-identical.

**Tests 4–6 (`tests/testChannelTOA.m`, run by Claude and Jasper 7 Oct 2026; whole test ~5 s).**
(4) Full band bit-identical to `toaRef_preA2.mat` (linear, Phase 0.01, MinCoverage 0.3,
nearest, 3 turns). (5) T0, normProfile and Tmax = explicit formulas with the full H0
covariance matrix of the combined profile: max rel. diff ≤ 4e-16 (128 channels with
NoiseCoeffs; blanked with exclusion). (6) Noise ratio (off-pulse variance / H0 model)
on the channel path 0.9973 ± 0.0061 (unblanked) and 1.0049 ± 0.0067 (blanked), mean over
8 sub-ints → the per-bin H0 model is honest; old summed-power path 0.9842, ratio 1.0133
(fold level, A1a: 1.0134); same best phase and detections; T0 ratio 1.0008.

**Optimal weighting: A2c-2 (8 Oct 2026; validated, Jasper's run).**
Option `'Weighting'` 'optimal' (and `'ChannelGain'`), as `estimateTOA`: the weighted
matched filter over channels, N(τ) = Σ_c s_c Σ_j w_cj (p_cj − p̄_c) T(φ_j − τ), w = 1/var
under H0 (channel level a_c = data-weighted mean, radiometer, fold weights), normalized by
its exact H0 standard deviation including all lags of weightX — so T0 and T(τ) are N(0,1)
under H0 and the thresholds stay (η 3.09 / 4.15 at P_FA 1e-3; Rice's formula assumes a
stationary process — with blanking the weights vary slightly with phase, measured fine).
All bin shifts at once: Var(m) = corr(Ω, c²) − Σ_c s_c² W_c T̄_c(m)² + 2 Σ_d [corr(H_d, c·c_d)
− Σ_c s_c² T̄_c(m) corr(h_cd + h_cd(−d), c) + Σ_c s_c² T̄_c(m)² Σ_j h_cjd], h_cjd =
w_cj w_c,j+d cv_cjd, T̄_c = corr(w_c, c)/W_c (one FFT batch per lag). Known phase: direct
sums. normProfile = Σ_c s_c w_cj (p_cj − p̄_c)/√(Σ_c s_c² w_cj) (unit variance per bin
under H0); noiseRatio from it with the off-pulse level correction per channel; 'baseline'
= Σ a_c; no exclusion rule. Local function `testOptimal`.

**Tests 6–10 (`tests/testOptimalTOA.m`, run by Claude and Jasper 8 Oct 2026; whole test ~130 s).**
(6) default bit-identical to pre-A2. (7) T0, Tmax and normProfile = explicit sparse H0
covariance matrices (unblanked / blanked 128 channels): ≤ 1e-15. (8) H0 Monte Carlo (800
profiles, covariance of 64 fake-blanked channels, P_FA 0.05): optimal T0 mean +0.001, std
1.009; false alarms known 0.054, unknown 0.051 (design 0.05 ± 0.008); noise ratio 0.996
(equal: 0.054 / 0.055, 0.996). (9) H1 (pulse at the predicted phase): detected fraction
0.914 vs theory 1 − Φ(η − SNR) 0.910 (equal 0.890 / 0.889); detection SNR optimal/equal
1.041. (10) fake-blanked data: all 128 channels, same detections and phase (±1 bin) as
'equal', noise ratio 1.0002 ± 0.0067.

### 5.14 `runH0.m` [validated, 6 Oct 2026]

**Idea.** Many independent noise-only (H0) profiles to test the H0 side of `detectPulsar`
and the noise covariance model behind it (and behind the TOA error bars): T0 ~ N(0,1),
exceedance rates at several P_FA, and the correlation of `normProfile` between phase bins
(model: lag 1 from weightX, 0 beyond).

**Code.** `nPass` (100) passes; zero sky (generator with A = 0, made once,
`h0_zero.dat`); per pass receiver noise (`'NoiseStd'` 1, seed `seed + 10000 + i`, no
overlap with the sweeps) → main's full-band processing → `detectPulsar` (full band only;
since 13 Oct warnings `runH0:fullBandOnly` / `:noExcision` as in `runMonteCarlo`; 9 complete turns per
pass at L = 0.1 s). Collects T0, Tmax, noiseRatio, the circular autocorrelation of each
`normProfile` (FFT) and the model lag-1 correlation WX/√(W2_j·W2_{j+1}). Implied T0 std
from the measured correlation: √(Σ R_c·r / Σ R_c·r_model), R_c = template
autocorrelation. Exceedances at P_FA 1e-1, 1e-2, 1e-3 (Φ⁻¹ and Rice thresholds). Saves
`data/mc/h0Run.mat`; figure: T0 histogram vs N(0,1), P(statistic > η) vs theory (log),
correlation vs lag. Files `data/mc/h0_*`; ~8 s per pass (100 passes ≈ 14 min).

**Superseded 19 Oct (step 3a; `2026-10-19_processIQ.md`):** per pass zero sky + noise as before, then `processIQ`
(files `data/mc/h0_*`, `data/mc/chan/h0_*`) and `detectPulsar` with out.Bnoise / out.weighting; front end from
`pipelineParams`; warning `runH0:fullBandOnly` removed (`:noExcision` stays, runH0.m:63). The model correlation of
normProfile on the channel path comes from a new local function `modelCorr` (lags 1..3 of the combination
detectPulsar uses; one channel reduces to WX/√(W2·W2′)); with excision the blanked fraction per pass. Full band
old vs new bit-identical (10 passes). `data/mc/h0Run.mat` now holds the 19 Oct channel-path 100-pass run (the 6 Oct
full-band result is only in §7 and docs `scripts.html`). Channel-path results: §7.1.

### 5.15 `channelizeIQ(inFile, outBase, fs, fLO, fLow, fHigh, ...)` [validated 6 Oct 2026 (Jasper's run); channelized front end, unit 1]

**Idea.** First stage of the channelized front end (§10 agreed order item 1): split the IQ
stream into nChan channels that tile [fLow, fHigh] exactly, each a complex voltage stream
at a reduced rate, so RFI excision and coherent dedispersion can work per channel.
Channel j is what a separate receiver would give: mix down by its centre
fc_j = fLow + (j − ½)·ChanWidth (LO phase 0 at input sample 0), zero-phase low-pass,
keep every D-th sample: y_j(m) = Σ_n h(mD − n)·x(n)·e^{−i2π(fc_j − fLO)n/fs}.
- Sample m at t0 + mD/fs (group delay removed → no TOA offset); RF = fc_j + f_bb (no
  inversion) → each channel file is a normal IQ file with fLO = fc_j, fs = fs/D.
- Unit DC gain: tone amplitude and passband PSD preserved; the channels' parts inside
  ±ChanWidth/2 add up to the IQ band power.
- **Oversampled** (default 4/3): K = fs/ChanWidth = 256, D = K·3/4 = 192, channel rate
  4.17 MHz. Prototype flat to ±ChanWidth/2 (1.5625 MHz), stopband from fs/D − ChanWidth/2
  (2.604 MHz) → decimation aliases only into the transition region, never into the useful
  band; the transition is removed later (per-channel dedispersion keeps ±ChanWidth/2).
  A critically sampled filterbank (D = K) would alias into the channel edges.

**Method (polyphase form).** With fc_j − fLO = (k_j + β)·fs/K (β = ½ here, band edges on
the K-grid) and prototype h(r) centred at G = (M−1)/2, zero-padded to L = P·K:
y_j(m) = e^{−i2π(k_j+β)(mD+G)/K} · Σ_p e^{+i2πk_j p/K}·u_m(p),
u_m(p) = Σ_q hb(p+qK)·x(mD+G−p−qK), hb(r) = h(r)·e^{+i2πβr/K}: weight a frame of L
samples, fold into K bins, one K-point IFFT for all channels, phase correction from the
absolute index (double). Same arithmetic as K mix-filter-decimate receivers at ~1/K cost.
Prototype: Kaiser-windowed sinc (copy of `applyIQmodulation`'s `kaiserLowpass`), cutoff
fs/(2D), transition fs/D − ChanWidth → 3853 taps (16 per branch) at 80 dB.

**Files.** `<outBase>_ch001.dat` … (cf32 per channel), `<outBase>_info.mat`
(`loadInfo(outBase)` works). Info: nChan, chanFreqs, chanWidth, fs (channel rate), K,
decimation, oversampling, prototype (taps), passband/stopband edges, groupDelayRemoved,
t0, fullySupported (1-based outputs that see only real data: inputs mD ± G inside the
file), conventions. Edge outputs see zero-padding.

**Tests (`tests/testChannelizeIQ.m`, run by Claude and Jasper 6 Oct 2026, identical results).**
- Tones (4 tones, channels at, beside and far from them): every sample equals the exact
  prediction A·e^{iφ}·Hc(Δf)·e^{i2πΔf·t_m} to ≤ 2.7e-7 (single precision) → frequency
  mapping, LO phase, timing and gain exact. |Hc| = 1 ± 1.2e-4 to ±1.5625 MHz; stopband
  −80.2 dB.
- White noise (2^23 samples): channel power / Σh² = 1.0007 (per channel 0.988–1.016,
  1σ 0.55 %); passband PSD level 1.0004 of expected; flat within ±3 % (Welch scatter).
- Real data (`test_rx_IQ.dat`, seed 43, −5 dB): Σ channel band powers / IQ band power
  = 1.00007; 0.1 s → 128 × 416,667 samples in 4.1 s (`data/chan/`, 427 MB).
- Tests 4–7 (27 Oct, review item R-C1; validated: Jasper's run 27 Oct):
  (4) the LO position: fLO 1.3015625 GHz (on a channel centre, β = 0) and 1.301 GHz (off the grid,
  β = 0.18), test 1's tones plus two at the band edges: 14 channels = the formula to 2.9e-7; the same
  grid; the channel files equal the fLO 1.3 GHz ones to 1.4e-7 rms (a channel depends only on the RF
  signal and fc_j: x_bb·e^(−i2π(fc_j − fLO)t) = x_RF·e^(−i2π fc_j t)). (5) Oversampling 2 (D 128,
  6.25 MHz): 1285 taps = the Kaiser formula, flat to 1.6e-4, stopband −79.6 dB; tones to 2.5e-7, one
  4 MHz from channel 50's centre (|Hc| 0.053) aliasing to −2.25 MHz. (6) BlockOut 1, 7, 100, 341 =
  one block, all 128 files byte for byte (the FFT batch size does not change the rounding); T0 only
  sets info.t0. (7) Seven refusals (grid ×2, band ×3, notFound, empty).

### 5.16 `dedisperseChannels(info_chan, outBase, DM, ...)` [validated 6 Oct 2026 (Jasper's run); channelized front end, unit 2]

**Idea.** Coherent dedispersion per channel of `channelizeIQ`, reusing the validated
`applyInverseDispersion` on each channel file (an ordinary IQ file, fLO = channel
centre, fs = 4.17 MHz):
- band = channel centre ± ChanWidth/2: the chirp filter is zero outside, which removes
  the channelizer's transition region → channels tile the band exactly;
- RefFreq = one common frequency (default top of the band, 1.6 GHz) with
  `AllowRefOutsideBand` (§5.5): each channel's chirp includes its delay to the reference
  → all channels aligned at 1.6 GHz, no separate shift step;
- taper (`EdgeFrac` 0.02 of the channel) inside each channel: neighbours do not overlap →
  independent noise; ∫W² = 390.0 MHz, the same as the full-band path (0.02 of 400 MHz).
- Memory: kernel per channel = sweep to the reference at 4.17 MHz (DM 100 bottom channel
  ~5e5 samples, ~120 MB = 2^21 × 56 B) instead of ~1e8 at 800 MHz → processing side of §10 item 5
  solved. DM 5: Nfft 2^14…2^18, max leakage 3.3e-12 (2.2e-12 at DM 25, measured 27 Oct; the 6e-8 quoted before
  was the single-precision step, §8 #23), 128 channels in 1.7 s.

**Info.** chanFiles, chanFreqs, chanWidth, fs, N, t0, DM, refFreq, edgeWidth, per-channel
nPast / nFuture / Nfft / leakage, fullySupported (valid in every channel: channelizer
range shrunk by each channel's filter reach), BnoiseChan (3.0596 MHz) and
BnoiseTotal = nChan·BnoiseChan (391.6 MHz, as the full band), bulkDelayRef.

**Tests (`tests/testDedisperseChannels.m`, run by Claude and Jasper 6 Oct 2026, identical results).**
1. Regression: full-band `applyInverseDispersion` with defaults bit-identical to
   `test_IQ_dedispersed.dat` (nPast, nFuture, Nfft equal).
2. Commutation: channelize(full-band dedispersed) vs dedisperseChannels(channelize(IQ))
   inside each channel's flat band: |ρ| ≥ 0.999993, phase ≤ 1.2e-5 rad, power ratio
   1 ± 3e-5 (channels 4–125; the outer 3 see the full-band 8 MHz taper) → chirp
   segments, inter-channel delays and phase exact.
3. End to end (seed 43, −5 dB; per-channel `detectPower` at fs/4 = 1.0417 MHz, channel
   powers summed, fold, TOAs): 8 TOAs, channelized − full band mean +0.19 µs, rms
   0.51 µs (0.18 σ). Expected: the paths keep slightly different parts of the same
   noise (channel-edge tapers vs the full-band taper), detected-power noise correlation
   ρ = ∫(W_i·W_ch)²/√(∫W_i⁴·∫W_ch⁴) = 0.979 → each difference scatters with
   σ·√(2(1−ρ)) = 0.205 σ. Test: χ² of the normalized differences 5.98 for 8 (99.8 %
   range 0.86–26.1), mean +0.32 (limit ±1.16) → consistent; a processing error would
   show as an offset many standard errors large (or in test 2). Median SNR 91.79 vs
   93.36 (ratio 0.983, expected 0.979: in the
   *simulation* the pulsar also passed the forward-dispersion 8 MHz taper, which overlaps
   the full-band dedispersion taper, so the channel tapers cost 2.1 % of the signal; on
   real data both paths collect the same 390.0 MHz); fold noise ratio 0.955 vs 0.990
   (scatter ~0.033 each).
4. Time-bin noise of the summed channel power: var / radiometer 0.884 (predicted 0.888
   ± 0.005 from the channel spectrum), lag-1 correlation 0.054 (0.052 ± 0.004) → the
   narrow-channel correlation-time effect (§9) is real and modelled exactly.

### 5.17 `powerCovariance(chanWidth, edgeWidth, fs, nPerBin, ...)` + `detectChannels(info_dc, outFile, f_out, ...)` [validated 6 Oct 2026 (Jasper's run); unit 3b]

**`powerCovariance`: exact noise statistics of detected time bins.** A bin is the mean of
|y|² over n samples; for Gaussian y with spectrum S (normalized autocorrelation R), relative
to the radiometer value m²/(B·dt): variance V = C(0)/rad, covariance with bin k+L
X_L = C(L)/rad, C(L) = (1/n²)Σ_{a,b}|R(a−b+Ln)|², rad = Σ_l|R(l)|²/n. Summed over all lags
V + 2ΣX_L = 1 exactly → the old "independent bins" model is right for long sums, not bin
by bin when B·dt is small. S = W² of the per-channel taper (chirp is all-pass, drops out
without blanking). Lmax = smallest L with V + 2Σ_{≤L}X ≥ 1 − 0.002. Values (3.125 MHz,
62.5 kHz edges, 4.1667 MHz): n = 4 (0.96 µs): V 0.8877, X 0.0458 / 0.0051 / 0.0020 …,
Lmax 7 (captured 0.9984; slow 1/L² tail from the sharp channel edges); n = 16: V 0.9625,
X₁ 0.0173, Lmax 2; full band n = 800: V 0.9986, X₁ 7e-4, Lmax 1. `MaxLag` default from the
frequency grid (no wrap-around).

**`detectChannels`: detection of all channels into one file.** Validated `detectPower` per
dedispersed channel (rate fs/round(fs/f_out), one warning if it differs: 1 MHz →
1.0417 MHz, 4 samples), interleaved block-wise into the existing layout
float32 [nChan × nBins] (temporaries deleted) → `foldProfile` reads it unchanged.
Info: detectPower's fields used by the fold (file, nChan, N, binTime0, binDt,
fullySupportedBins, byteOrder, chanFreqs, …) + chanWidth, chanMeanPower, BnoiseChan,
BnoiseTotal, `noise` (powerCovariance struct, the same for every channel and bin without
blanking; per-bin streams from the mask in step 2). 0.1 s, 128 channels: 0.5 s.

**Tests (`tests/testDetectChannels.m`).** (1) powerCovariance vs the statistics of the actual
dedispersion impulse response of channel 1: V, X identical (max |ΔX| 6e-10). (2) Rows of
the interleaved file bit-identical to detectPower per channel. (3) foldProfile on the
128-channel file: channel sum = fold of the summed power (1.2e-8). (4) Measured on the
seed-43 data, 68,803 off-pulse bins × 128 channels: V 0.8866 (pred 0.8877 ± 0.0006),
X₁₋₃ 0.0455 / 0.0053 / 0.0018 (pred 0.0458 / 0.0051 / 0.0020 ± 0.0004); variance of 5-bin
sums (~ one 4.9 µs phase bin) 0.9685 × 5·rad (pred 0.9692 ± 0.0014; the independent-bin
model says 1).

### 5.18 `blankingWeights(info_chan, info_dc, info_det, mask, outFile, ...)` [A3a, validated 7 Oct 2026 (Jasper's run); long-bin fix validated 12 Oct]

**Idea.** Excision zeroes channel samples before per-channel dedispersion; the fold needs
per detected bin the valid fraction W, variance V and lag covariances X(L) (A1b
`DataWeights`). For Gaussian input they follow exactly from the mask and the channel's
filter h (experiment 3a, generalized to lags): C(a, a+τ) = Σ_l h(l)h*(l+τ)·keep(a−l), one
FFT convolution of the mask per sample lag τ = 0…(Lmax+1)n−1 (32 for Lmax 7, n 4);
W = mean of C(a,a)/m0, V and X(L) = (1/n²)·Σ|C|²/m0² over the sample pairs of bins k, k+L,
divided by `info_det.noise.radiometer`.
**Code.** Mask = rows [channel, first, last] (1-based channel samples; clipped,
overlaps allowed). h per channel: an impulse through `applyInverseDispersion` with the
channel's settings and its `Nfft` (checked: same nPast/nFuture as `dedisperseChannels`),
via two temporary files with unique names (`tempname`, since 13 Oct; before: named after the
output file, so two runs at once could overwrite each other's).
Unblanked channels: W = 1 and the unblanked V0, X0 from their own h (= spectrum
constants to 5e-9). `MinWeight` (default 1e-6): W below it → W = V = X = 0 (and X with
an empty partner bin). Weight array held in memory (`MaxMemoryGB`; ~0.5 GB for 0.1 s of
128 channels). ~0.3 s per blanked channel + 2 s for the 128 filters.
**Fold rule found with it (7 Oct):** a time bin with W = 0 must not add its power either
(`foldProfile`, §5.7): the leftover power of such bins (effective W ~4e-7, filter tails)
biased phase bins with almost no weight by up to +285 % (channels with 100 µs blanks:
+4.9e-3 ± 0.7e-3 of the folded mean, 7σ; after the fix −1.6e-4 ± 0.9e-4).
**Mean with the true channel spectrum (7 Oct, Jasper's decision):** the channel samples
are not white (channelizer output flat to ±1.6e-4 in the useful band, 0.5 at Nyquist,
mean 0.951 over the sample band; autocorrelation R_x significant to lag ~19). Blanking
mixes the roll-off region into the band, so W uses the true R_x:
E|y(a)|² = Σ_d R_x(d)·(q_d ∗ keep·keep_d)(a) (d ≥ 0, counted twice for d > 0), normalized by
the unblanked value; one extra FFT of the mask product per lag d (~20). R_x from
`info_chan.prototype` (|response|² aliased at the channel rate; `channelAutocorr`). New
first input `info_chan`; option `InputSpectrum` 'channelizer' (default) / 'white'.
Effect on W: ~1 % for nearly empty bins (W < 1e-2), ≤ 0.07 % for W ≥ 0.1. V and X keep
the white form (error bars only; within 1–2 % in heavily blanked bins, §9).

**Tests (`tests/testBlankingWeights.m`, run by Claude and Jasper 7 Oct 2026, ~66 s).** (1) W (with
R_x, as u'·R·u), V, X(1..7) (white) vs the direct sample covariance matrix
C = H·diag(keep)·H' for 221 bins in channels 1, 64, 128 (blanks 1–3001 samples): max
diff 3e-8 (float32 file). (2) unblanked V0, X0 = spectrum constants (5e-9); empty mask →
fold = NoiseCoeffs fold (weight, prof bit-identical, weight2 1e-8); far bins = V0, X0;
messy mask = clean mask; (2e) channel autocorrelation from the prototype vs measured on
raw channel samples (8 channels, 19 lags): max diff 7e-4 (≤ 2.3σ); white would be off by
up to 0.05. (3) end to end
on seed-43 data, voltages blanked before dedispersion (10,342 mask rows, 2.7 % of
samples: random 20 µs, broadband 1 µs impulses, radar 373 Hz and 400 Hz (phase-locked),
30 µs on the pulse in channels 90–100, 100 µs every 1.1 ms in 110–115, 30 ms gap in 64,
channel 10 dead): detected power E[P_b] = W·E[P_u] to −0.2e-5 ± 1.4e-5, and per W group
down to W = 1e-6 within ≤ 1σ (σ from the channel scatter: 4 % for W < 1e-4, 0.2 % for
0.1–0.5, 0.01 % above 0.9; white-input W differs by ~1 % at W < 1e-2 — not resolvable
here; the exactness rests on (1) + (2e)); folded mean
unbiased off-pulse (−0.8e-5 ± 1.9e-5), per blanking type and per valid-fraction group
(≤ 2σ), and on the pulse in the pulse-blanked channels (−0.0009 ± 0.0014 of the pulse
height; naive fold −0.221); noise in valid-fraction groups within ≤ 1.6σ (precision
0.1–1.8 % of the variance), w² model off by up to +55 %, w model −6 %; channel use as the
rule says (10 never; 64 left out in sub-ints 3–6; 110–115 left out everywhere, their
100 µs blanks leave empty phase bins in 1-turn sub-ints); TOAs consistent (−0.25 ± 0.35 µs,
errors 3.05 vs 2.93 µs); noise ratio 0.987 ± 0.005, paired with the unblanked fold on
the same channels −0.0075 ± 0.0060.

**Long time bins (12 Oct 2026; §10 item 10).** Fix: `Qf = fft(q, M, 1)` in the lag loop. At
τ = numel(h) − 1, q_τ is a single number, and `fft` of a scalar returns a ROW, so `Kf .* Qf`
became M×M (2^19 × 2^19, "4096 GB"). This happens whenever (Lmax+1)·n ≥ numel(h), i.e.
for long time bins. Lags beyond the filter give an empty column, which `fft(…, M, 1)` turns
into zeros (correct: C = 0 there). Short bins: no change (tests 1–3 reproduce the 7 Oct
numbers exactly). **Test 4** (`testBlankingWeights`): 1401-sample bins with Lmax 1, so the lag
range reaches channel 128's filter (2802 samples); 3 blanks in channel 128. 9 bins vs the
direct covariance matrix: max diff 2.8e-8. The HEAD version fails this case with the
4096 GB error (checked 12 Oct). Claude's and Jasper's runs 12 Oct: ALL PASSED, ~110 s in total.
**Lag-array memory (fixed 12 Oct):** the lag loop stored |C(a, a+τ)|² for every sample and lag
(n·nb·(Lmax+1)·n doubles: 0.1 GB at 1 MHz, ~14 GB at 2 kHz for 0.1 s) before `binSums` added them
up. Now each lag is added into V, X as soon as it is computed (local function `addLag`, the
former body of `binSums`' loop): one lag in memory, whatever the bin length. Same additions in
the same order → weight files **bit-identical** to before (checked 12 Oct with the committed
version on the test-1 mask, a dense 128-channel mask and the long-bin case; slightly faster);
`testBlankingWeights` all passed, same numbers (Claude's and Jasper's runs): validated.
**Still limited (not fixed; design ready):** (1) run time ∝ number of lags, (Lmax+1)·n FFT
pairs per blanked channel (~10 ms each at 0.1 s: ~40 s per channel at 2 kHz); (2) file length:
each blanked channel is processed whole (FFT size ≥ number of samples) and the weight array
`Y` is held in memory — 0.5 GB at 0.1 s, **4.8 GB at 1 s (above the 4 GB default `MaxMemoryGB`:
L = 1 s stops with an error)**. Design (§9): time blocks with an overlap of the filter reach
(nF + nP + nR samples; exact, since C(a, a+τ) only uses the mask near a), block-outer /
channel-inner loop, `Y` written per block, clean blocks skipped.
Workaround since 20 Oct: `processIQ` passes the optional `proc.weightsArgs` to blankingWeights; `runRFIProfile`'s
1 s runs set `{'MaxMemoryGB', 8}` (processIQ.m:38–39; `2026-10-20_blockC.md`, "runRFIProfile, 1 s").

### 5.19 `blankChannels(info_chan, mask, outBase, ...)` [B1, validated 8 Oct 2026 (Jasper's run)]

**Idea.** Excision blanks (zeros) channel voltage samples before dedispersion, where a
radar pulse is ~8 samples long. Zeros carry no RFI, noise or pulsar (weight 0); at −54 dB
subtraction could never leave less RFI than pulsar. Zeroing (not deleting) keeps the
regular time grid that coherent dedispersion needs. Dedispersion then spreads each blank
over the filter's reach (~130–310 output samples per channel, each losing a fraction of
its data) → `blankingWeights` (§5.18) turns the same mask into exact W, V, X.
**Code.** Mask rows [channel, first, last] (format of `blankingWeights`): clipped,
overlapping / unsorted allowed, empty rows ignored; normalized per channel (sorted,
merged where overlapping or touching). Writes blanked copies `<outBase>_ch###.dat`
(masked samples 0, the rest bit-exact), streamed in blocks (`BlockSize`, default 2^20;
result independent of it); never overwrites the raw files. Output = `info_chan` with new
`file` / `chanFiles` plus `rawFile`, `mask` (normalized), `nMaskRows`, `blankedSamples`,
`blankedFraction`, `blockSize`; `dedisperseChannels` and `blankingWeights` take it unchanged.
**Tests (`tests/testBlankChannels.m`, ~10 s, Claude and Jasper 8 Oct).** (1) 1727 mask rows,
5.2 % blanked: masked samples exactly 0, others bit-identical, counts right; (2) merge /
clip cases right, normalized mask fed back → identical files; (3) BlockSize 4099 = one
block; (4) empty mask → byte-identical copies; (5) `dedisperseChannels` on it: same grid,
83 unblanked channels bit-identical to the unblanked run; channel 128 changes only within
the filter reach (−1467 / +1334 samples; 7.9e-7 of the rms beyond it).

### 5.20 `detectRFI(info_chan, ...)` → `[mask, info]` [B2, validated 8 Oct 2026 (Jasper's run)]

**Statistic.** Per channel, power p = |x|² of the raw channel samples, averaged over
windows of n = 1, 2, 4, 8, 16 samples (stride max(1, n/2)); flagged if mean > η_n·m.
Exactly: Σ p / m = Σ λ_k E_k (E_k unit exponentials; λ_k eigenvalues of the n × n
correlation matrix toeplitz(ρ(0..n−1)), ρ(d) = Σ h(r)h(r + dD)/Σh² from the channelizer
prototype; ρ(1) = 0.05; λ 0.61–1.05 for n = 16). Survival function = a chain of
exponential stages (phase-type), [1 0 … 0]·expm(Q x)·1, exact without cancellation;
η_n solves it = PFA (default 1e-6): 13.82, 8.39, 5.39, 3.68, 2.69. The Gamma with the
matched variance (n_eff = n/(1 + 2Σ(1 − d/n)ρ²), 15.8 for n = 16) has a thinner tail:
1.02 / 1.04 / 1.08–1.10 × the intended false flags at 1e-3 / 1e-4 / 1e-6 — seen in the
first test run, hence the exact form (thresholds move < 0.5 %).
**Baseline.** m per channel and 16 ms block (`BaselineTime`) = median(p)/ln 2 (exact for
exponential power; RFI in a fraction f raises it by ~1.4 f), fully supported samples;
pass 2 (`Passes`) without the flagged samples. Constant-envelope channels (carrier, GNSS)
get m up to 1/ln 2 too high → they flag less (intended: not excised; little weight in the
'optimal' fit).
**Mask.** Flagged windows widened by `Guard` (default = prototype half-length in channel
samples, (3853 − 1)/2/192 → 10), merged. Windows only up to 16 samples (decision 8 Oct):
at −5 dB the pulse raises the power by 32 % and 256-sample windows blank 14 % of the
on-pulse data; from −20 dB down no window is triggered by the pulsar (≤ 2.3e-6).
**Limit: bright pulsars** (deep analysis 13 Oct §4; help text 14 Oct): valid for ρ ≲ 0.3
(`snrDB` ≤ −5). On the pulse peak, 16-sample windows are flagged 10 % at 0 dB, 63 % at +3 dB,
almost all from +5 dB; from +10 dB single samples pass 100× and the frequency guard spreads;
noise-free data flags every on-pulse window. The mask depends on the pulse, which
`blankingWeights` does not model: TOA unbiased (symmetric), amplitude, SNR, χ² wrong. `main`
warns (`main:brightExcision`, §3; validated 15 Oct by Jasper — no test runs `main`, the warning
rests on Claude's case check).
**Frequency guard (B5b-2, 8 Oct).** A strong event (peak sample power ≥ `FreqGuardMin`
= 100 × baseline, +20 dB) is also blanked, same samples, in `FreqGuard` channels on each
side (**default 7**, Jasper, from the B5b sweep: 1 µs locked-radar bias only below −51 dB,
~0.004 % of the data per guard channel): its spectral sidelobes there are below the noise
per sample but add up coherently in the fold if the RFI is locked to the pulsar (B5b, §7). Weak flags (noise,
the pulsar) never reach 100× and do not spread. info: `ownFlaggedSamples`, `nStrong`,
`flaggedSamples` (final mask incl. guard), `events` (B6-1: every own flagged interval,
before the frequency guard, as [channel, first, last, peakSample, peak/baseline], for
`periodicRFI`).
Options `Scales`, `PFA`, `Guard`, `FreqGuard`, `FreqGuardMin`, `BaselineTime`, `Passes`,
`KeepWindows`, `MaxMemoryGB`.
Uses only the channel data + channelizer settings. ~3 s for 0.1 s of 128 channels.
**Tests (`tests/testDetectRFI.m`, ~33 s, Claude and Jasper 8 Oct;** own 0.05 s noise-only and
noise + RFI channel files through addNoiseAndRFI → applyIQmodulation → channelizeIQ with
the same noise seed, difference = RFI alone). (1) noise: baseline / block mean 1.00008 ±
0.00020; false windows / expected at 1e-3 0.989–1.004 (± 0.006–0.017), at 1e-4
0.989–1.056 (± 0.02–0.06); defaults blank 5.4e-5 of clean data (bound 6.7e-5).
(2) −5 dB pulsar (seed-43 files, channels 4–125, outside the dispersion stage's 8 MHz
band-edge taper where the simulated pulse is weaker): flagged windows on / off the pulse
= prediction per window size (256 samples 3441 vs 3441); blanked on-pulse 9.3e-4 vs
off-pulse 4.5e-5 (windows 1–16), 13.9 % on-pulse with windows to 256. (3) RFI: radar all
19 pulses blanked in channels 32–33, energy removed in 31–34 1 − 8e-8; over all channels
1.3 % of the radar energy is in sidelobes outside 32–33 (sharp-edged pulse, flagged in
channels 27–39) and 0.18 % remains (this included ~0.02 % of always-on GNSS L1 sidelobes
in the radar windows — BPSK, 1/f² over tens of MHz; since 8 Oct each channel's steady RFI
level is subtracted first: ≈ 0.16 %); impulses (1000/s) 98.65 % removed (expected ~98 %);
carrier / GNSS channels no flags of their own (baseline 47× / 7× / 14×). (3d, with the
frequency guard ±7; Jasper's run 12 Oct identical) mask = own detections + every strong event copied to ±7 channels
(independent coverage check); no strong events on noise or from the −5 dB pulsar; radar
energy left over all channels (steady level subtracted) zero within ~1e-6 (1.0e-4
without the guard), radar flagged in channels 24–41; impulses (1000/s) 99.84 % removed
(98.65 %), blanked 0.81 % (0.65 %).

**Per-channel thresholds: option `ChannelThresholds` (21 Oct 2026, default true; validated, Jasper's run of
testDetectRFI 4, 22 Oct).** The thresholds above assume each channel's noise has the channelizer's (flat)
spectrum. Continuous noise-like RFI narrower than a channel (a 200 kHz carrier, an LTE edge) is still complex
Gaussian but correlated over ~20 samples, so its window means fluctuate more and the white thresholds flag its own
power peaks (~1400 false windows per carrier channel per second on the chain, against ~2): those cuts made the
blanked phase bins 4–9 % noisier than any model of independent blanking (testRFIChain, 21 Oct; §7.2). From pass 2
each channel's own complex autocorrelation r_c(d), d = 0 … max(Scales) − 1, is measured on all supported samples
except the previous pass's strong intervals (peak ≥ 30 × baseline: pulsed RFI), and its thresholds come from the
eigenvalues of the Hermitian toeplitz(r_c) with the exact method above (helper `windowThresholds`); such a channel
also takes its baseline from those samples. A channel keeps the white thresholds unless its own move one by more
than 1 % (estimation noise ~1e-4): clean channels bit for bit (detectRFI.m:60–80, 129, 171; memory 48 + 16 bytes
per channel sample, detectRFI.m:181). Test 4 (3 carriers 200 kHz at −21 dB, +20 dB radar on the middle one):
flagged / expected at PFA 1e-3 1.07, 1.06, 1.12, 1.15, 0.96 (± 0.05–0.14) against 1.8 … 63 with white thresholds;
default PFA 1 / 0 windows instead of 432 / 386; 19 / 19 radar pulses on the carrier blanked; tests 1–3 identical
except 3d's unguarded blanked fraction 0.6487 → 0.6484 % (`2026-10-20_blockC.md`, 21 Oct "(b) part 2"). Effect on
§9's periodicRFI false emitters (dense false flags): not rerun (runRFITest cases 14–15 still at the white thresholds;
docs `limits.html`).

**Tests 5–6 (27 Oct, review item R-E1; validated: Jasper's run 27 Oct).** On test 1's noise-only channels,
same noise, so baseline ratios barely scatter. (5) Power × G(t), one pass, PFA 1e-3: a ramp of +10 % over the 0.05 s
file (3.3 % per 16.7 ms block) and a +5 % step mid-block 2. Gained / clean baseline per block = the median of the gained
exponential power (ramp 1.0166 / 1.0500 / 1.0832 vs 1.01661 / 1.04994 / 1.08327; step 1 / 1.02461 / 1.05); flagged /
predicted (exact survival at G_eff/G(t)) 0.985–1.009, the prediction only 0.2–1.1 % (ramp) / 0.4–2.6 % (step) above
nominal; last / first tenth of the ramp blocks 1.2–1.5 measured vs 1.22–1.62 predicted. So the §10 E1 estimate (+25 % /
+60 % at a block end) holds locally and averages away. (6) Dense bursts at random times per channel: strong +20 dB, 4
samples, 3 % of the samples; weak +3 dB, 16 samples, 1 %. Pass-1 baseline 1.0540 = the mixture median 1.0540; pass 2
1.0049 vs 1.0056 predicted from what pass 1 left (~45 % of the weak-burst samples escape pass 1 and are 0.6 % of the
pass-2 baseline samples). Weak bursts wholly blanked by own detections 51 % → 58 %; strong ones missed 11 / 8 of
200,064 (a Gaussian burst fades below every threshold; Gamma estimate 18). Clean-stretch false windows = each pass's
prediction. Defaults (ChannelThresholds true): no channel takes its own thresholds, the same result. With independent
strong bursts in every channel the frequency guard blanks 99 % of the data (own detections 33 %): review list D2-22.

### 5.21 `periodicRFI(info_chan, info_rfi, ...)` → `[rows, info]` [B6, validated 8 Oct 2026 (Jasper's run of testPeriodicRFI)]

**Idea.** What makes periodic RFI dangerous — regular timing, so it can pile up at fixed
pulse phases (B5b) — also makes it predictable: once the period and one pulse time are
known, every pulse is known, also those too weak to be seen (radar sidelobes, B5c).
Irregular RFI (Poisson impulses, PRF jitter) cannot be predicted but cannot fold
coherently either. Uses only `detectRFI`'s events (no ground truth).
**Method.** (1) pulses: events at the same time (interval centres within `GroupTime` = 8
samples) in neighbouring channels (gaps ≤ 2); time = centre of the interval in the
strongest channel (symmetric time guard). (2) emitters: narrowband pulses (< `MaxSpan` = 32
channels) grouped by strongest channel (within `ChanGroup` = 2); broadband pulses one group.
(3) period: candidates = gaps to the next 3 pulses / 1…`MaxMissing` (8), in `PeriodRange`
(50 µs – 20 ms); per candidate the best phase and the m of n pulses within ±`TimeTol`
(4 samples); significance p = n·P(Bin(n−1, q) ≥ m−1), q = (2·TimeTol + 1)/P (one pulse sets
the phase); the smallest p wins (P, not P/2: same pulses, twice the chance); accepted if
p × (number of candidates) < `FalseAlarm` (1e-6) and m ≥ `MinPulses` (6); least-squares
refit of t0, P on the inliers (twice); inliers removed, group searched again. (Counting
inliers alone failed: for short trial periods random impulses fit 6 pulses somewhere —
3 fake emitters in the first test run.) (4) mask: every predicted pulse in the file,
unconditionally (data-independent: blankingWeights stays exact, no truncation), over
width + 2·(`Guard` + `TimeTol` + 4σ_pred(k)), in the emitter's channels ± `FreqGuard`.
Fixed PRF only (v1); groups with ≥ MinPulses pulses but no period are reported
(`info.unfitted`: impulses, or a staggered PRF). Not yet scalable to hours of data (all
pulse pairs, one row per pulse and channel). info: emitters (prf, period, periodErr,
logChance, t0, nGroup, nInliers, rmsResid, channels, blankChannels, pulseWidth, nPredicted,
maxSigmaPred), nPulses, unfitted, blanked fractions.
**Tests (`tests/testPeriodicRFI.m`, ~35 s, Claude's run 8 Oct;** own 0.05 s channel data,
same noise seed, RFI alone = difference). (1) noise: 60 detected pulses, no emitter, no
rows. (2) impulses 1000/s: 157 pulses, no emitter (6 groups without a period). (3) scenario
radar: PRF 372.9992 ± 0.0018 Hz (true 373), 18 pulses fit; predicted vs true pulse centres
≤ 0.4 samples; all pulses blanked; 0.107 % blanked by prediction. (4) rotating radar, only
−35 dB sidelobes: found from detectRFI's 42 % of pulses (PRF 373.0001 Hz); with the
prediction 100 % blanked; radar energy left (±20 µs windows, all channels) 0.48 → 8.8e-6;
0.051 % blanked by prediction.
**In `main.m` (B6-3):** with `excision` and `periodicMask` (default true until 9 Oct, **false since 9 Oct**: false
emitters with dense detections, §9; fix design in `2026-10-09_handover-B-closed.md`), `periodicRFI`
runs on `detectRFI`'s info and its rows are added to the mask before `blankChannels`.
Without periodic RFI it adds nothing: main.m at −5 dB without RFI finds 245 detected
pulses (noise + the bright pulsar), 0 emitters, identical TOAs — the pulsar is not taken
for periodic RFI (dispersed: its pulse arrives 59 µs later per channel at 1.3 GHz, so
neighbouring channels do not combine into one simultaneous pulse, and its detections
jitter across the 0.5 ms pulse, far outside ±1 µs).

*(§5.22–5.39 added 23 Oct 2026 in the notes catch-up: the processing boundary of 19 Oct, block C (fast simulator,
20–22 Oct) and block D (motion, prediction, clock, navigation, 21–22 Oct). Facts from the help headers and the
logs `2026-10-19_processIQ.md`, `2026-10-20_blockC.md` (history of C and D), `2026-10-22_handover-D.md`,
`2026-10-23_review-C-D.md`; docs pages pipeline, simulator, prediction, clock, navigation, scenario.)*

### 5.22 `processIQ(info_IQ, rx, ephem, proc, files, ...)` → `out` [validated 19 Oct 2026 (Claude's batch run at Jasper's request; Jasper: "this one time consider it validated by me"); IQ in, fold out]

**Idea.** What an observer does with the receiver's IQ data up to the fold, as one function: front end (full band,
or channelized with excision), detection, fold (§10 item 7, redesigned 16–19 Oct). The input is the IQ file the
receiver writes (in simulation `applyIQmodulation`; later a real recording), so the ground-truth rule holds by the
signature: IQ file, receiver settings, ephemeris, processing settings. MATLAB reference ("golden model") for a
later FPGA/GPU port: the same stage boundaries and intermediate files. The TOAs follow in `foldToTOA` (§5.23).
**Code.** `out = processIQ(info_IQ, rx, ephem, proc, files, 'Reuse', tf, 'Verbose', v)`. info_IQ: file,
actualFsOut, fLO, t0; rx: fLow, fHigh; ephem: f0, F1, TRef, DM (profileFWHM is for foldToTOA); proc: frontEnd,
refFreq, f_out, nBin, subintPeriods, chanWidth, weighting, excision, excisionArgs, periodicMask, periodicArgs, and
the optional fields weightsArgs (blankingWeights options, e.g. `{'MaxMemoryGB', 8}`), noiseCal (20 Oct, default
false: `rfiProfile` on this observation's off-pulse bins → `foldProfile` 'ChannelNoise'), noiseCalOnPulse (default
1.5 FWHM around each component); files: the output names of both front ends (processIQ.m:21–51). Steps: (1) front
end — full band `applyInverseDispersion`, `detectPower`; channels `channelizeIQ`, with excision `detectRFI`
[+ `periodicRFI`] → `blankChannels`, `dedisperseChannels`, `detectChannels`, with excision `blankingWeights`;
(2) `foldProfile` (NoiseCoeffs, or DataWeights with excision); (3) Bnoise and weighting for foldToTOA. 'Reuse'
true (main: `runStage.process = false`): saved files and fold after `checkProcessing` / `checkFold` (warnings
`processIQ:staleProcessing` / `processIQ:staleFold`); input checks `processIQ:fields`.
**Outputs.** out: frontEnd, fold, info_fold, Bnoise, weighting, info_det, info_dedisp (full band) or info_chan,
info_dc, info_w (channels); with excision rfiMask, info_rfi, info_per, info_chanD (added 19 Oct for runRFITest);
info_cal with noiseCal (processIQ.m:76–83).
**Validation (19 Oct).** Old main (HEAD) vs new main, both front ends and the reuse path: fold, toa, detection and
data files (md5) identical, no warnings. Full band 9 TOAs, median σ 2.8799 µs, SNR 93.36, χ² 0.963; channels 8 TOAs,
2.9559 µs, SNR 91.86, χ² 1.008, total +0.0564 ± 0.9826 µs (= 16 Oct). Then the run scripts on it: runMonteCarlo
(A3b, §7.1), runH0, runSNRSweep, runRFITest (full band old vs new bit-identical; runRFITest cases 1 and 3
bit-identical); runLockedRadar stays on the stages (difference channels by superposition)
(`2026-10-19_processIQ.md`). Since then on every main.m run (current numbers: §4).

### 5.23 `foldToTOA(fold, info_fold, profileFWHM, Bnoise, ...)` → `[toa, detection, info]` [validated 19 Oct with processIQ; component templates 20 Oct (testSimulateFold 14, Jasper's run 20 Oct)]

**Idea.** The back end of the processing as its own function (Jasper 19 Oct: "keep runTOA as a separate
function"), so a fold from elsewhere — `simulateFold` — goes through exactly the same code. Observer information
only: the fold, the template from the ephemeris, the noise bandwidth of the observer's own filters.
**Code.** (1) template = `gaussianTemplate(NBin, profileFWHM)`: a FWHM in turns, or [nComp × 3] components (20 Oct);
(2) `estimateTOA`; (3) `detectPulsar`; (4) `toa.good = valid & detected (unknown phase) & ~flagChi2` (MaxRedChi2 2;
pChi2 reported, it does not decide; §5.8). Options 'Weighting' ('equal' default, 'optimal'), 'Verbose'; the full
band passes 'equal' explicitly. Bnoise: full band the noise bandwidth of the dedispersion taper; channels BnoiseChan
of one channel; with the simulator's NPol the observer passes Bnoise × NPol. Outputs toa (+ good), detection, info
(template, Bnoise, weighting, toa, detect) (foldToTOA.m:1–48).

### 5.24 `simulateFold(f0, rhoDB, nTurns, ...)` → `[info, fold, truth]` [block C, the fast simulator; validated: testSimulateFold 1–15 Jasper's run 20 Oct, 16 Jasper's run 22 Oct, all in runAllTests 23 Oct; against the voltage chain expSimVsChain, expSimRFI, expComponentsChain, Jasper's runs 23 Oct]

**Idea.** Hours of observation cannot be simulated at voltage level (~61 GB per second). This draws the fold that
`foldProfile` would make (linear assignment) straight from its statistics, so foldToTOA / estimateTOA /
detectPulsar run on it unchanged. Truth side: the observer gets only fold and info, which hold nothing
foldProfile's would not; the truth is a separate struct (simulateFold.m:4–20). The simulator works in the
predictor's frame: all physics of block D (geometry, motion, clock) enters through 'PhaseOffset' (review 22 Oct).
Built 20 Oct in the order C1 (one channel) → C2 (validation) → C4a (channels) → C4b (RFI) → C3a–c (schedule,
scintillation, adaptive sub-ints); NPol, Components, ObserverNoise 20 Oct; PhaseOffset as a function of time 21 Oct.
**Model** (per sub-int, phase bin j at φ_j = (j−1)/NBin; simulateFold.m:129–161):
- mean m_cj = 1 + g·g_c·ρ·p̃(φ_j − PhaseOffset) in channel c (baseline 1 = the receiver-noise power; g =
  SignalGain, g_c = ChannelGain); p̃ the unit-peak periodic Gaussian (or the peak-normalized sum of 'Components')
  averaged over a time bin and the assignment triangle, exact in Fourier space: p̃_k = p_k·sinc(k·BinDt·f0)·sinc²(k/NBin);
- asymptotic weights for time bins spread uniformly in phase, n = SubintPeriods/(NBin·f0·BinDt) time bins per
  phase bin: weight n, weight2 2n/3, weightX n/6 (neighbour correlation 0.25); with correlated time bins
  (c(0) = V, c(±L) = X(L), consecutive bins δ = f0·BinDt·NBin phase bins apart): weight2 = n·Σ_L c(L)K(Lδ),
  weightX(d) = n·Σ_L c(L)K(d − Lδ), K(s) = 2/3 − s² + |s|³/2 for |s| < 1, (2 − |s|)³/6 for 1 ≤ |s| < 2;
- noise Gaussian: var(prof_j) = m_j²/(Bnoise·BinDt)·weight2/weight², neighbour covariance
  m_j·m_j+1/(Bnoise·BinDt)·weightX/(weight_j·weight_j+1), circular, lags 1..D — the model of estimateTOA and
  detectPulsar (m², so the pulsar's own noise is in); channels independent; asymptotic weights give a circulant
  correlation matrix, drawn by FFT (eigenvalues 1 + 2Σ_d r_d cos(2πkd/NBin)); copied weights: a sparse Cholesky factor;
- RFI (C4b): mean L_c + pulse, weights × v_c per channel; the fold's weight2/weightX from the clean model (what the
  observer assumes), the noise drawn with the measured coefficients ('ObserverNoise' 'measured' = the calibrated
  observer, whose weights use them too); blanked bins taken as spread evenly over pulse phase.
**Options** (simulateFold.m:42–127). 'FWHM' (0.05 turns) or 'Components' [amplitude, centre, FWHM]; 'PhaseOffset'
(scalar, per sub-int, or a handle @(t) of the sub-ints' tRef: trueResiduals' phaseOffset); 'NBin' (2048);
'SubintPeriods' / 'SubintTime'; 'Passes' [nPass × 2] s (absolute times; complete turns and sub-ints inside passes);
'FluxScale' or 'Scintillation' (bandwidth HWHM, timescale 1/e, band; own random stream, the noise draws unchanged;
warning above timescale/5); 'Bnoise' (391.6e6; channel path 3.0596e6); 'NPol' (the average of NPol polarizations =
Bnoise × NPol for the observer; works with 'RFI'); 'BinDt' (1e-6; channels 0.96e-6); 'NChan', 'ChannelGain' (truth:
e.g. the forward band-edge taper), 'NoiseCoeffs'; 'MaxMemoryGB' (2); 'RFI' (an rfiProfile struct); 'ObserverNoise';
'SignalGain'; 'TRef'; 'Weights' (copied from a voltage fold); 'Seed'; 'Verbose'. ρ convention: pulse-peak signal PSD
over receiver-noise PSD per polarization (the simulator's snrDB convention; the scenario page's W_eq = 2·W50 rule is
2.7 dB lower for the same pulsar).
**Outputs.** info (foldProfile's fields; predictor [], channelNoise; sourceFile 'simulateFold', simulated true,
weights 'asymptotic' / 'copied'); fold (foldProfile's fields and conventions); truth (T, pulseCenters, phaseOffset,
rhoDB, rho, signalGain, channelGain, FWHM, components, Bnoise, nPol, seed, peak; with RFI level, validFraction,
noiseRatio; pass; fluxScale) (simulateFold.m:163–179).
**Tests (`tests/testSimulateFold.m`, 16 tests, ~1 min).** (1) noise-free mean vs foldProfile on a synthetic
erf-averaged power series: 5.33e-5 of the peak (limit 5e-4); (2) asymptotic noise, 4000 sub-ints: var 0.9999, lag 1
0.2497; (3) copied weights: var 0.9996; (4) foldToTOA at −5 dB, 400 one-turn sub-ints: SNR 93.5, σ 2.907 µs, pulls
std 0.997; H0 3000 sub-ints T0 std 1.000, 3 false alarms (3.0 expected); (5) 20 h in 60 s sub-ints in 0.05 s;
(6) closed-form correlated weights vs foldProfile with NoiseCoeffs: 1.9e-5; (7) 16 channels H0: var 0.9993, lags
0.2583 / 0.0012 / 0.0002 (model 0.2586 / 0.0012 / 0); (8) 128 channels −5 dB 'optimal', 180 TOAs: pulls 1.005,
σ 2.881 µs vs 2.907 µs of one channel (0.991: the 1/variance weighting beats FFTFIT by ~1 % at −5 dB); (9) RFI, an
8-channel synthetic profile: means = levels, variance / observer model 1.001, 1.002, 1.301, 1.001, 0.361 … (expected
1, 1, 1.3, 1, 0.36); (10) one pass = the nTurns interface bit for bit, two passes with absolute tRef; (11) FluxScale
0.25 → amplitude ratio 0.250; scintillation field ACF 0.363 at Δt_d (1/e), 0.490 at Δν_d (½); 2 MHz scintles in 128
channels variance 0.801 vs 0.791 expected (grid fix, 20 Oct); (12) mergeSubints = foldProfile's 5-turn fold to
1e-12; adaptiveSubints at −25 dB (§5.26); (13) NPol 1 = no option bit for bit, NPol 2 = Bnoise × 2 exactly;
AcrossGaps; (14) components: [1 0 FWHM] = 'FWHM' bit for bit, three components vs foldProfile 8.6e-5 of the peak,
foldToTOA pulls −0.041 / 0.998; (15) 'ObserverNoise' 'measured': χ² 0.9576 → 1.0000 ± 0.0017; (16) 'PhaseOffset'
handle = scalar and per-sub-int values bit for bit (`2026-10-20_blockC.md`, C1 to D3c step 3). Kinds of check
(review 23 Oct): against foldProfile 1, 3, 6, 12, 14; self-consistency 2, 4, 7, 8, 9, 11, 13, 15; bookkeeping 5, 10,
16; against the voltage chain only the experiments (§5.39, §7.2); gaps T2-1 … T2-4 (§10 item 15).

### 5.25 `mergeSubints(fold, info_fold, group)` → `[foldM, infoM]` [C3c, 20 Oct; validated: testSimulateFold 12 (Jasper's run 20 Oct); predictor branch 23 Oct, testFoldPredictor 6 (Jasper's run 23 Oct)]

**Idea.** Sums and weights of a fold add, so sub-ints can be merged after folding without loss: the merged sum,
weight, weight2, weightX are the sums over the members, prof = sum ./ weight. Works for foldProfile's and
simulateFold's folds (one or more channels, shared or per-channel weights).
**Code.** group [nSub × 1]: runs of consecutive sub-ints numbered in order (0 or NaN leaves one out). subint:
turnFirst / turnLast of the first / last member, turnRef = round((turnFirst + turnLast)/2) as foldProfile, tMean
weighted, nTimeBins summed; tRef / fRef from the f0 / F1 phase model at turnRef. **Predictor folds (23 Oct, review
item A-1, Jasper: "okay, go ahead and fix it"):** tRef = tRef_m + (turnRef − turnRef_m)/fRef_m and fRef = fRef_m,
from the member m that holds turnRef (exact but for ½(ḟ/f)Δt²: ~45 ns for 60 s sub-ints on the Earth; the f0 model
was off by ≈ (v·n̂/c)·t, 0.3 s per hour for B0329+54); a group whose turnRef falls in a gap is refused
(`mergeSubints:predictor`); non-predictor folds bit-identical. infoM: nSub, subintPeriods NaN, subintGroup. Exact
except the covariance across internal sub-int boundaries, which foldProfile does not store either
(mergeSubints.m:1–41; `2026-10-23_review-C-D.md`, "A-1 fixed").

### 5.26 `adaptiveSubints(fold, info_fold, template, Bnoise, ...)` → `[foldM, infoM, sel]` [C3c, 20 Oct; validated: testSimulateFold 12–13 (Jasper's runs 20 Oct)]

**Idea.** Choose the sub-int length from the data (§10 item 6). Scintillation changes the SNR of a sub-int by large
factors from hour to hour, so short sub-ints are merged until the merged profile reaches the target SNR of the
design rule (~7), where every TOA is good (adaptiveSubints.m:4–9).
**Code.** Runs = consecutive sub-ints without a turn gap; within a run, add sub-ints until detectPulsar's
known-phase T0 of the running sum, at the predicted phase, reaches 'TargetSNR' (7) or 'MaxSubints' sub-ints; the
leftover at a run's end is kept (sel.complete false); mergeSubints makes the fold. 'AcrossGaps' (20 Oct; default
false): all sub-ints one run, groups continue over gaps (a worst-case J0437 TOA is longer than a pass; needs a phase
model coherent over the gap — exact in the simulator); 'TargetSNR' Inf + 'MaxSubints' k = fixed groups; 'Weighting'.
sel: group, nMerged, T0, complete, run (adaptiveSubints.m:11–48).
**Tests.** testSimulateFold 12: at −25 dB (4000 one-turn sub-ints, SNR ~1.2 per turn) 109 complete groups, median 36
sub-ints, TOA pulls +0.152 ± 0.096, std 0.975: the stopping rule biases the closed groups' SNR up a little, not the
arrival times; with 2 s scintles 147 groups, −0.081 / 1.039; two passes: no group spans the gap. Test 13:
AcrossGaps true, 1 of 110 groups spans the gap, its TOA z 0.15; fixed groups of 10 (`2026-10-20_blockC.md`, C3c,
"NPol and AcrossGaps"). The callers (runShip, runScenario) use AcrossGaps true with the open group carried to the
next day. Review observations A-2 … A-4 (§10 item 15).

### 5.27 `rfiProfile(info_det, info_w, ...)` → `prof` [C4b, 20 Oct; 'Lmax' 21 Oct; validated: testRFIModel 1–5 (Jasper's run 20 Oct), 6 (Jasper's run 22 Oct); on the chain testRFIChain (Jasper's run 22 Oct)]

**Idea.** Measures, on a voltage-chain run without pulsar (zero sky + receiver noise + RFI, channel path with
excision), what the RFI leaves in each channel's detected power, so `simulateFold` 'RFI' reproduces it in folds of
any length: level L_c (mean power over the receiver-noise level), noise coefficients V_c, X_c(1..Lmax) relative to
μ_c²/(BnoiseChan·binDt) (the normalization of detectChannels' clean model), valid fraction (1 − blanked). Time-domain
quantities, so they transfer to any pulsar, NBin or sub-int length (rfiProfile.m:4–23).
**Code.** Only fully valid bins (W ≥ 'MinValid', 1 − 1e-6) enter μ, V, X (lag pairs need both bins valid); the
receiver-noise level is the median channel mean or 'RefLevel'; 'Lmax' (21 Oct; default the clean model's lags, 7 on
the channel path; runRFIProfile measures 30: a 200 kHz carrier's power correlation has a sidelobe at lags 7–20 with
5–7 % of its long-run noise); 'Ephem' + 'OnPulse' (20 Oct): time bins within a half-width around the predicted pulse
left out of level, variance and lags (for `processIQ` proc.noiseCal on the observation itself); 'ChunkBins';
'Label'. prof: label, nChan, chanFreqs, chanWidth, binDt, BnoiseChan, Lmax, level, noiseCoeffs [nChan × (1+Lmax)],
modelCoeffs, validFraction, nValidBins, refLevel, duration, sourceFiles, made (rfiProfile.m:25–57). Assumptions of
the RFI model: stationary RFI, correlations only over the measured lags, Gaussian folds, blanking not locked to the
pulsar (`2026-10-20_blockC.md`, "Scenario design; RFI model validation").
**Tests (`tests/testRFIModel.m`, 6, synthetic with closed-form truth, ~30 s).** (1) rfiProfile vs closed forms
(channels noise, carrier I = 4, narrowband noise-like RFI J = 3, blanked impulses, carrier + impulses): within 2.1σ,
valid fraction exact; (2) foldProfile with the weight file vs simulateFold with the measured profile: level, weight,
noise/model (carrier 0.485 / 0.488, narrowband 1.143 / 1.136), neighbour correlation within 2.6σ; (3) foldToTOA:
SNR 8.61 / 8.44, σ 31.9 / 32.5 µs, within 2.1σ; (4) negative control, AR(1) 0.98 RFI beyond the measured lags: the
real fold noise 3.3× the simulated (z +41); (5) 'OnPulse' and foldProfile 'ChannelNoise' (§5.7); (6) 'Lmax' 300 on
the control's channel: sum rule 14.04 (closed form 14.13), fold noise/model 5.468 real vs 5.492 simulated (z −0.2)
(`2026-10-20_blockC.md`). Review observations P3-2 … P3-4 (§10 item 15).

### 5.28 `runRFIProfile.m` (script) [C4b, 20 Oct; profiles Claude's runs; the 21 Oct profiles are the default since 23 Oct (P3-1)]

Runs the voltage chain without pulsar through `processIQ` (channel path, excision) and `rfiProfile`. Cases
'realistic' (`rfiRealistic`, 16 sources), 'inmarsatNarrow' (ten 200 kHz carriers in channels 105–114, runRFITest
case 15), 'noiseOnly'; lengths 1 s (the steady part: the en-route radar's beam passage moved outside the run) and
0.1 s (exactly runRFITest's settings). Saves `data/rfi/profile/rfiProfile_<case>_<L>s.mat`; `overwrite = false`
skips existing files; 1 s runs need `proc.weightsArgs = {'MaxMemoryGB', 8}` (runRFIProfile.m:1–29, 40–50). Two
generations of 1 s profiles: 20 Oct (white detectRFI thresholds, 7 lags) and 21 Oct (per-channel thresholds, 30
lags). **23 Oct (P3-1, Jasper's option a):** the 21 Oct files moved to `data/rfi/profile/`, the 20 Oct ones to
`data/rfi/profile_20oct/`; the 0.1 s profiles stay the 20 Oct ones (they match runRFITest's 12 Oct reference);
`profile_21oct/` keeps only the intermediate `p_*_info.mat` files. Readers: runScenario (P0 = the noise-only
channel settings, PR = realistic), runShip (P0), expSimRFI. 1 s profiles (21 Oct set): mean blanked fraction
4.72e-5 (noise only), 1.93e-3 (realistic), 2.08e-3 (narrow); worst channel noise ratio 1.028 / 4.948 / 4.945. The new
noise-only profile changes clean runs only at rounding level (Claude's check: first 8 coefficients equal, lags 8–30
exactly 0) (`2026-10-23_review-C-D.md`, part 3 and "P3-1 done").

### 5.29 `makeTrajectory(type, ...)` → `traj` [block D1a, 21 Oct; validated: testMakeTrajectory (7 tests), Jasper's run 22 Oct]

**Idea.** The receiver's position at any time, as one struct with a position and a velocity function, whatever the
receiver is: a fixed site, a ship (waypoints), a probe (barycentric positions), or anything that gives positions,
e.g. a Kalman filter's propagated state ('custom': the entry point for sensor fusion, Jasper 21 Oct). delayModel
turns it into delays; the simulator's truth and the observer's prediction are two trajectories (makeTrajectory.m:4–9).
**Code.** 'fixed' (Lat, Lon, Height; 'OffsetENU' [east north up] m, e.g. the true site 100 km east); 'track' (Time,
Lat, Lon, Height; 'Interp' linear / pchip / spline, in ECEF); 'barycentric' (Time, Pos [3 × K] m, SSB); 'custom'
(Frame, PosFcn, VelFcn or a central difference). Conventions: t in s since J2000.0 (2000-01-01 12:00 TT); frame
'ECEF' (rotates with the Earth) or 'SSB' (equatorial, ICRS axes); WGS84; velocity relative to the trajectory's own
frame. Output: type, frame, pos, vel, tRange, params; 'fixed' also ecef and enu (makeTrajectory.m:11–42).
**Tests.** 7 tests against closed forms and an independent ECEF → geodetic inverse; 'spline' added after the first
draft (pchip leaves metres on an hourly-sampled orbit, the spline 1 mm) (`2026-10-20_blockC.md`, D1a).

### 5.30 `delayModel(t, traj, psr, ...)` → `d` [D1b 21 Oct, 'Ephemeris' D5b–d 22 Oct; validated: testDelayModel (11 checks), Jasper's runs 22 Oct; its callers' tests in runAllTests, Jasper's run 23 Oct]

**Physics.** The time to add to the receiver's arrival time to get the arrival at the SSB:
δ(t) = t_SSB − t_obs = Roemer + curvature + Einstein + Shapiro (delayModel.m:4–8). Roemer r_obs·n/c (±499 s from the
orbit, ±21 ms from the rotation); curvature −(|r_obs|² − (r_obs·n)²)/(2cD), only with psr.distance (~1 µs for
B0329+54 at ~1 kpc); Einstein TDB − TT = 1.657 ms sin g + 14 µs sin 2g plus the site term v_E·r_site/c² (~1 µs,
daily); Shapiro +2T☉ ln((|r| + r·n)/AU), T☉ = GM/c³ = 4.925 µs (B0329+54 −17 … +6 µs over a year) (delayModel.m:34–46).
**Earth model.** Analytic by default (decision 1 of block D, 21 Oct): EMB on a Keplerian orbit (Standish's
elements), the Sun around the SSB from Jupiter and Saturn, the Earth around the EMB from a lunar series, the Earth
rotation angle from UT1 ≈ TT − 69.184 s, no precession or nutation. Against DE440 (22 Oct): the Earth relative to the
Sun within ~1.5e4 km, but relative to the SSB up to 3.2e5 km off (Uranus and Neptune left out), so B0329+54's Roemer
delay is off by up to 0.66 s; truth and observer share the model, so a 100 km offset is measured the same to
2.1e-12 s (delayModel.m:48–60). 'Ephemeris' (a loadEphemeris struct, D5b–d): geocentre, its velocity and the Sun from
DE440 at TDB = TT + (TDB − TT); TDB − TT integrated from the file (D5c); the site turned with IAU 2006 precession, the
leading nutation terms and apparent sidereal time (D5d; without them ~40 km at the site in 2026). 'DeltaT' TT − UT1
(default 69.184 s; UT1 − UTC < 0.9 s left out; real data: IERS Bulletin A). Other options 'Terms', 'Moon', 'Planets'.
Output d: total, roemer, curvature, einstein, shapiro, rObs, vObs, rEarth, vEarth, rSun, nHat, frame, model.
**Tests (`tests/testDelayModel.m`, 11 checks).** 1–9 closed forms (the daily term at 52° N for B0329+54 7.607 ms; 100
km east = a 193.33 µs daily sine, exact to 1.5e-13 s; Shapiro over 2026 −17.1 … +5.8 µs); 10 'Ephemeris': geocentre =
the file's to 3.6 mm, 7.4e-10 m/s; the analytic model off by 15,465 km (Sun) and 320,277 km (SSB); Einstein = the
file's TDB − TT; 11 against JPL Horizons for a 52° N 5° E site: 28 m and 30 m at 2026-03-01 00:00 / 06:00 TT (UT1 −
UTC left out), 9 m at J2000; without precession and nutation 16.0, 13.2, 0.2 km (`2026-10-20_blockC.md`, D1b, D5b,
D5c, D5d). Not in the model: a dispersion term (§10 Open items) and the other terms of §10 item 13.

### 5.31 `loadEphemeris(file)` → `eph` [D5a, D5c, 22 Oct; validated: testLoadEphemeris (5 checks), Jasper's run 22 Oct]

Reads JPL's binary SPK file once (NAIF DAF format, type-2 Chebyshev segments; bodies chained to the SSB through their
centres) and returns handles: `eph.earth / sun / moon / emb(t)` → [r, v] (m, m/s, ICRF), `eph.state(target, center,
t)`, `eph.tdbMinusTT(t)`, span, segments; t in s TDB since J2000 (loadEphemeris.m:1–47). File
`data/ephem/de440s.bsp` (NAIF, 32,726,016 bytes, 1849–2150; git-ignored; sha256 c1c7feea…, `2026-10-20_blockC.md`
D5a). TDB − TT (D5c): d(TDB − TT)/dt = (v_E²/2 + U)/c² − L_C, L_C = 1.48082686741e-8 (IAU 2000 B1.5, from Irwin & Fukushima 1999; the "IAU 2006 B3" here was wrong, corrected 10 Dec 2026), U from the Sun,
Moon and planets (DE440 GMs), trapezoid rule on a 6 h grid, cubic spline, the constant = the USNO series' mean over
2000–2050. Tests: the geocentre against JPL Horizons (DE441) at three epochs 0.045 m and 1.1e-7 m/s; velocity =
central difference to 1.1e-6 m/s; EMRAT 81.300568; TDB − TT against the USNO series 2000–2050 rms 2.25 µs, max 7.07 µs
(bounds 5 / 10 µs; the analytic two terms rms 16.5, max 33.2 µs); bad inputs refused. (The help's first sentence still
says the analytic orbit is good to ~1e4 km / ~30 ms; the measured values are in §5.30.)

### 5.32 `makeClock(tSpan, ...)` → `clk` [D3b, 21 Oct; validated: testMakeClock (5 checks), Jasper's run 22 Oct]

**Physics.** Every time stamp comes from the receiver's oscillator. eps(t) = clock reading − true time = Offset +
Rate·(t − t1) + Drift·(t − t1)²/2 + x(t), x the integral of the fractional-frequency noise with one-sided spectrum
S_y(f) = h0 + h_1/f + h_2/f² (white, flicker, random-walk FM); Allan variance σ_y²(τ) = h0/(2τ) + 2 ln2·h_1 +
(2π)²/6·h_2·τ (Van Dierendonck, McGraw & Brown 1984, eqs. 6–8) (makeClock.m:4–19). Truth side (trueResiduals
'Clock'); the observer never sees it.
**Code.** 'Preset' "perfect" (default) or "crystal" (the paper's 3e-11 oscillator, h = [1.8e-21 6.492e-22 1.37e-24]),
'H', 'Offset', 'Rate', 'Drift', 'Step' (60 s), 'Seed'. White FM exact steps; random-walk FM exact two-state process
(q2 = 2π²h_2); flicker by FFT synthesis over twice the span (Allan variance within 3 % from 5 steps, 9 % high at 2);
linear between nodes (left-out bridge 0.12 ns for the crystal). An SDR's TCXO (e.g. ±2 ppm) enters through 'Rate';
its noise is not published (measure on the device). Output: offset, rate, sigmaY handles, tSpan, step, h, preset,
deterministic, seed, grid, made (makeClock.m:20–58).
**Tests.** Allan variance of 40 × 20,000-step clocks: white and random walk within 2× their scatter at 2–1000 steps;
flicker within 3 % from 5 steps; the crystal within 5 %; without flicker, 200 s after a known start 8.46 ns against
the paper's 8.50 ns (eq. 60) (`2026-10-20_blockC.md`, D3b). Note: the crystal preset is steadier than a stock SDR
TCXO (0.65 against ~3.6 µs per hour, a log estimate; `2026-10-22_handover-E.md`, update) → step E5.

### 5.33 `makePredictor(psr, traj, tSpan, ...)` → `pred` [D2a 21 Oct, 'Clock' D3c 21 Oct; validated: testMakePredictor (8 tests), Jasper's run 22 Oct]

**Physics.** The pulsar's phase is defined at the SSB: φ(t_SSB) = Phi0 + f0(t_SSB − TRef) + F1(t_SSB − TRef)²/2. A
pulse received at t arrives at the SSB at t + δ(t) (delayModel), so the receiver should see φ(t + δ(t)): the Earth's
orbit changes the rate by up to 1e-4 (Doppler), its rotation by 1e-6, a ship by 3e-8. As at observatories (TEMPO's
polycos) the phase is precomputed once per observation as short polynomials, and the fold only evaluates them; the
trajectory is the only input about the receiver (decision 2 of block D, 21 Oct) (makePredictor.m:5–15).
**Code.** `pred = makePredictor(psr, traj, [t1 t2], ...)`; psr: f0, F1, TRef (SSB), Phi0, raDeg, decDeg, distance.
Adaptive Chebyshev segments: 'SegLength' 3600 s, 'Degree' 12, 'Tol' 1e-9 s checked halfway between nodes, split down
to 'MinSeg' 1 s (a ship's turn is a kink in the delay); 'DelayArgs'; 'Clock' (D3c, option (a): the observer folds with
its own clock estimate epsHat(c); the data's time stamps are clock readings, turned into t = c − epsHat(c) before the
delays; an SDR's ±2 ppm would smear 240 µs in a 120 s sub-int). Precision: phases relative to N0, the integer turn at
t1; only frac0 carries the double rounding (~1e-6 turns), one constant for the span. Output: tOrigin, tSpanLocal, N0,
frac0, seg, coef, phase(τ), freq(τ) (the observed spin frequency), fRange, maxErr, psr, trajType, delayArgs, clock,
tOriginTrue, made; outside the span error `makePredictor:range` (makePredictor.m:20–56).
**Tests.** 8 tests; test 8 ('Clock'; 2.5 ms offset, rate 1.7e-6, ageing 1.5e-13/s): phase vs direct 2.6e-10 s, freq vs
the phase's slope per clock second 2.6e-11, a zero estimate bit-identical, a bad clock refused. trueResiduals check 7
found a 7 ns constant phase error (the true-time origin computed as one absolute number); fixed with an exact
difference first, u0 = ((t0 − TRef) − e0) + δ0, bit-identical without a clock (`2026-10-20_blockC.md`, D2a, D3c steps
1–2). Used by foldProfile 'Predictor' (§5.7).

### 5.34 `trueResiduals(t, psr, trajTrue, trajAssumed, ...)` → `res` [D3a, 'ClockEstimate' D3c, 21 Oct; validated: testTrueResiduals (7 checks), Jasper's run 22 Oct]

**Physics.** The observer folds with a predictor made from the trajectory it ASSUMES and stamps the data with its
own clock; the pulses arrive where the TRUE trajectory puts them. A pulse passing the SSB at S arrives at true time
t with t + δ_T(t) = S, and is expected at t_A with t_A + δ_A(t_A) = S; the clock reads c = t + eps(t) and the observer
corrects it with epsHat(c). Residual r = (c − epsHat(c)) − t_A = x + eps(t) − epsHat(c), x = t − t_A =
(δ_A − δ_T)/(1 + dδ_A/dt) to first order, solved by Newton steps in small differences. In the fold the pulse sits at
f·r turns (f: the assumed prediction's observed frequency); positive = late; a receiver closer to the pulsar than
assumed gives r < 0. A site 100 km east of the assumed one, B0329+54 at 52° N: a daily sine of 193.33 µs (2.7e-4
turns). Unambiguous while |f·r| < 0.5 turns: ±107,000 km for B0329+54, ±863 km for J0437 (warning
`trueResiduals:wrap`) (trueResiduals.m:15–32). Truth side.
**Code.** Options 'Clock' (a handle or a makeClock struct), 'ClockEstimate' (the observer's epsHat, as makePredictor
'Clock'), 'DelayArgs'. Output: t, residual, geometric, clock, clockEstimate, fObs, phaseOffset (→ simulateFold
'PhaseOffset'), deltaTrue, deltaAssumed, solveErr (trueResiduals.m:34–57).
**Tests.** 100 km east = the closed form −(R δr·n)/c to 2.9e-11 s (the full model adds the 31 ns Einstein site term);
a probe at 300 km/s, 1000 km closer: −(1000 km/c)/(1 + v/c) to 4.9e-11 s; data from the true probe folded with the
assumed predictor put the pulse at −0.16678 turns as predicted (4.7e-6 turns); check 7 (SDR-like clock 3 ms + 2e-6,
estimate 10 µs and 2e-7 off): folded pulse 5.6e-6 turns from phaseOffset; a perfect estimate leaves residual =
geometric to 1.2e-13 s (`2026-10-20_blockC.md`, D3a, D3c step 2).

### 5.35 `navFit(toa, psrs, site, ...)` → `fit` [D4a, D4b-1, tSub, 22 Oct; validated: testNavFit (11 checks), Jasper's runs 22 Oct; on the scenario runs expNavFit, Jasper's run 23 Oct]

**Model.** A TOA of pulsar k at t_i: r_i = a_i·dx + c_k + noise, a_i = −R_z(θ(t_i))'·n_k/c (θ the Earth rotation angle as
delayModel; dx the site offset in ECEF; c_k the clock offset plus the pulsar's own offset). The Earth's rotation turns
the two equatorial components into a daily sine; the polar component gives a constant −dZ·sin(dec_k)/c, the same as
c_k. 'Start' (Jasper, 21 Oct): "self" (default; dX, dY and one c_k per pulsar; the polar component unobservable for a
fixed site) or "calibrated" (a known start: c_k = 0; dX, dY, dZ). Left out: the factor 1/(1 + Doppler) (10 m on
100 km) and the Einstein site term (navFit.m:19–31).
**Clock ('Clock', D4b).** Generalized least squares with Cov(r_i, r_j) = σ_i²δ_ij + K_ij, K_ij = q1·min(τ_i, τ_j) +
q2·(m²M/2 − m³/6) (m, M the smaller and larger of τ_i, τ_j since 'ClockStart'), q1 = h0/2, q2 = 2π²h_2; flicker left
out (~3 µs against ~76 µs a day). "self" adds a rate column. The fit estimates the clock wander at every TOA and
predicts it later (clockAt, clockAtErr; universal-kriging errors), which the observer feeds back to makePredictor
'Clock' (navFit.m:33–47).
**Robust.** Mixture (1 − ε)·N(0, σ²) + ε·N(0, (kσ)²), ε 0.02, k 4 (from the 100-day scenario tail: 1.9 % beyond 3σ),
EM-IRLS until the step is < 1e-9 of its error; an outlier counts ~16× less (navFit.m:49–56).
**TOAs as time-averages ('tSub', 22 Oct).** A TOA merges sub-ints over hours, sometimes two passes a day apart, so its
row is the mean over its sub-ints' times; one time tag damps the daily sine to 0.79 over 9 h of hour angle, or flips
its sign at the midpoint of two passes (found in runShip, D4d) (navFit.m:12–17).
**Code.** toa: t, r, sigma, k, optional tSub; psrs: raDeg, decDeg; site: the ASSUMED `makeTrajectory('fixed', …)`.
Options Start, Robust, OutlierFraction, OutlierScale, MaxIter, Clock, ClockStart, Predict (the covariance of a TOA
schedule only, for planning). Output: p, cov, east / radial / polar and errors, covEq, enu and covENU (calibrated),
resid, z, gamma, outlier, chi2Core, nIter, and with 'Clock' clock, clockErr, clockRate, clockAt, clockAtErr
(navFit.m:58–85). Columns are scaled before solving (RCOND 1e-18 with metres and seconds).
**Tests (`tests/testNavFit.m`, 11).** Noise-free [30 −20 10] km ENU to 2.8 m (calibrated) / 3.7 m (self); Monte Carlo
400: east 101.0 ± 30.2 km (stated 30.5), pulls 0.991 / 0.973; 2 % outliers at 5–10σ: robust pulls 1.045 (99.1 %
flagged, 0.09 % false), least squares 1.510; calibrated polar ±14.6 km (stated 15.7); Predict exact; checks 8–10 the
clock (pulls 0.92 / 1.00 after the kriging fix; 1000 realizations per case 0.981–1.017); check 11 tSub: averaged east
1002.2 ± 82.3 km, pull std 0.972, the point model at the circular-mean tag 844.9 km (`2026-10-20_blockC.md`, D4a,
D4b-1, "TOAs as time-averages"). Results on the scenario runs: §7.4. Open for real data (parked): the rows use the
Earth rotation angle only (with 'Ephemeris' data the axis has turned 0.37°: < ~6 km on the offsets).

### 5.36 `navFilter(toa, psrs, traj, ...)` → `fit` [D4d-1, 22 Oct; validated: testNavFilter (7 checks), Jasper's runs 22 Oct; **parked 23 Oct** with runShip (§11)]

Linear Kalman filter and Rauch–Tung–Striebel smoother around the dead-reckoning (DR) track. State (metres): position
error dp (east, north, and up with 'Height' false) and velocity error dv in the LOCAL frame of the DR track (a
current is then a constant dv), clock b, d (c × offset, c × rate; the two-state model as navFit), one J_k per pulsar
("self"). Measurement c·r = a(t)·M(t)'·dp + b + J_k + noise, linear in the state. 'Start' self / calibrated;
'ClockPrior' (D4c-1: sigmas of b and d at the first TOA with "calibrated"; taken as exact, the clock's error bars are
2.6× too small, the position hardly suffers); robust mixture on the innovation, one pass; 'Predict'; predict(t) for
the feedback; tSub rows. Defaults: PositionPrior 1e7 m, VelocityPrior 0.3 m/s, VelocityNoise 1.2e-7 m²/s³
(navFilter.m:1–79). Bugs on the way: the velocity first kept in ECEF (a constant east current got a 37 % vertical
part, east pulls 31) → the local frame; the smoother gain solved on a correlation matrix (covariances spanned 15
orders). Tests: a fixed site = navFit to 1.9e-5 … 7.4e-5 of the errors; ship 14 d along 50° N, B0329+54 + B0950+08,
crystal clock, 40 realizations: pulls east −0.20 / 1.029, north −0.11 / 0.911, DR 553 km → filter 95 km after 14 days;
2 % outliers: robust 1.045 / 0.737, 95 % caught; check 6 ('ClockPrior'): pulls east 1.036, north 0.911, clock 0.896;
check 7 (tSub): east +0.11 / 1.102, north −0.06 / 1.191 (`2026-10-20_blockC.md`, D4d-1, D4c-1, tSub). Open
(`2026-10-22_handover-E.md`, update): in runShip the port's 1 km prior applies at the first TOA, 9–14 h after
departure at worst flux.

### 5.37 `runScenario.m` (script) [block C/D driver; budgets and motion runs: Claude's runs; the fit on its motion files (expNavFit) validated by Jasper's run 23 Oct]

TOA budget of the reference scenario with the fast simulator, for B0329+54 from 52° N (passes above 20°, 19.6 h, one
per sidereal day; five components at 1410 MHz, NBin 2048, 120 s sub-ints, 2 h chunks) and J0437 from 30° S (12.3 h
passes; eight components fitted on 21 Oct to the Parkes 1369 MHz profile, NBin 1024, 300 s sub-ints), each at
nominal and worst flux (ρ from S1400, SEFD 3.2e5 / 7.4e5 Jy and the pulse area: B0329+54 −45.0 / −48.6 dB, J0437
−51.2 / −54.8 dB), NPol 2, 128 channels with the band-edge taper (truth), the channel settings of the 1 s noise-only
RFI profile (P0). The observer: adaptiveSubints (TargetSNR 7, AcrossGaps, the open group carried into the next chunk
and day) and foldToTOA with Bnoise × 2 (runScenario.m:1–75, 92–119). Variants (line 74): 'clean', 'rfi' (realistic
profile, flat-channel observer), 'rfiCal' (ObserverNoise 'measured'), 'rfiCalScint', 'rfiCalScintFixed' (fixed groups
of rfiCalScint's median length). Without motion the true pulse sits 0.1 FWHM from the prediction. With motion (D3c,
D4b; `motion.on`): the true site offset (default 100 km east), clock "perfect" or "sdr" (crystal noise and a rate
within ±2 ppm; the port calibration 1 ms / 1e-9), `motion.track` "daily" (from 20 TOAs on, navFit with the clock model
after each day predicts the next day's clock) or "none"; per TOA tAbs, resid, trueResid and its parts, tSub; each TOA
tagged by sideTag (the time nearest its mean time with the circular-mean sidereal phase of its sub-ints; until 22 Oct
the middle turn). nDays 30, overwrite false; files `data/scenario/scenario_<psr>_<flux>_<variant>_<n>d[...].mat`
(old results in `pre-22oct-tag/`, `profiles_20oct/`). Reruns need edits in the file (variants, motion settings); a
settings hook as in runShip was proposed (`2026-10-23_review-C-D.md`, rerun plan R2). Results: §7.3, §7.4.

### 5.38 `runShip.m` (script) [D4d-2, 22 Oct; Claude's runs; seed 1 at worst flux, calibrated start, reproduced by Jasper's run 23 Oct; **parked 23 Oct**]

A ship that knows its route only by dead reckoning (a rhumb line from route.start with route.heading and route.speed)
follows B0329+54 and B0950+08 in simultaneous digital beams (Jasper, 22 Oct). The truth adds a drawn mean current and
a Gauss–Markov wander around it; the clock is the crystal with a rate drawn within ±2 ppm. The observer starts from
port (position to 1 km, clock to 1 ms and 1e-9), folds each pulsar above 20° with its current track and clock
estimate (simulateFold with trueResiduals' offsets), forms TOAs as runScenario, and after each day runs navFilter
("self", or "calibrated" with the port's clock errors as 'ClockPrior') on all TOAs so far and predicts the next day.
Per-sub-int bookkeeping and sideTag (the fix of 22 Oct: B0950+08's TOAs tagged between two passes carried none of the
position signal); the ideal twin (the same smoother on ideal TOAs at the same tags) for evaluation; `shipOpts`
(nDays, flux, seed, start) (runShip.m:1–40; `2026-10-20_blockC.md`, D4d-2, "runShip bug: the real cause", "runShip:
fix, ideal twin, …"). Results: §7.4. Open (handover-E, update): no RFI or scintillation in runShip, B0950+08 a single
Gaussian; its file tag would overwrite D's files in runs with another clock, RFI or scintillation.

### 5.39 Experiments of blocks C and D (`tests/exp*.m`, no PASS/FAIL)

| Experiment | What | Key numbers | Status |
|---|---|---|---|
| `expSimVsChain` (C2, C4a) | simulateFold against the saved full-band chain sweeps (−25 … +20 dB; threshold sweep −20 … −15 dB), H0, and the channel path; takes its sub-int count from main's current fold | §7.2; −5 dB 2.9148 µs / SNR 93.28 on 23 Oct (2.9146 / 93.25 on 20 Oct, main's fold since changed to DM 25 / 0.2 s) | validated, Jasper's run 23 Oct |
| `expSimRFI` (C4b) | part 1: the 0.1 s profiles against runRFITest (reads its 12 Oct results); part 2: the 1 s profiles, −5 dB, 50 × 8 TOAs per case | §7.2 | validated, Jasper's run 23 Oct (with the 20 Oct profiles); part 2 with the 21 Oct profiles: Claude's run 23 Oct |
| `expComponentsChain` | B0329+54's five components on the 10 ms pulsar: voltage chain at DM 2.6, −5 dB, channel path with excision, 6 seeds × 0.2 s, against simulateFold('Components') | chain 108 TOAs: SNR 48.1, σ 1.505 µs, rms/pred 1.026 ± 0.068, χ² 1.0027, pChi2 < 0.05 0.083; simulator 1800 TOAs: 48.4, 1.495 µs, 1.010 ± 0.017, 1.0030, 0.082 | validated, Jasper's run 23 Oct (45–60 min) |
| `expNavFit` (D4a, D4b) | navFit on runScenario's 30-day motion files (perfect clock nominal / worst; SDR tracked / untracked) | §7.4 | validated, Jasper's run 23 Oct |
| `expNavPlan` (D4c-0) | navFit 'Predict' on TOA schedules from the real passes above 20° at 52° N 5° E (B0329+54 from the scenario runs; B0950+08, B1642−03, B1929+10 from the scenario page's table) | §7.4 | validated, Jasper's run 23 Oct |

expSimVsChain, expSimRFI and expComponentsChain are scripts sharing the base workspace; since 23 Oct each clears a
leftover `restoreDir` before `cd(root)` (§8 #14) (`2026-10-23_review-C-D.md`).

---

## 6. Key formulas (quick reference)

| Quantity | Formula |
|---|---|
| Dispersion delay | τ(f) = K·DM/f², K = 4.148808e3 s·MHz²·pc⁻¹·cm³ (4.148808e15 s·Hz² per DM unit) |
| Forward chirp | exp(+i2π·K·DM·(f − fRef)²/(f·fRef²)) |
| Group delay | τ_g = −(1/2π)·dφ/df |
| Complex envelope | z = LPF{2·x·e^(−i2π·fLO·t)}, f_bb = f_RF − fLO |
| Pulsar power after IQ | sigScale = g²·A²·Js/f_in = 4·388.4 MHz/4 GHz ≈ 0.388 (A = 1) |
| Power bookkeeping | generator 1 → after dispersion ≈ 0.195 (in band) → after IQ ≈ 0.388 |
| Bin noise (flat band) | σ/P = 1/√(B_noise·Δt) |
| Noise bandwidth | B_noise = (∫W²)²/∫W⁴ (≈ 389.6 MHz pulsar = both tapers, ≈ 391.6 MHz noise-only = dedispersion taper) |
| Weighted mean variance | σ²·Σw²/(Σw)² |
| SNR definition | ρ = S_peak/N (per Hz, in band) = A²/σ_n² |
| Per-pulse SNR (weak) | ≈ ρ·√(B·σ_t·√π) ≈ 388·ρ (0.5 ms pulse, 400 MHz) |
| Per-pulse TOA error (weak) | ≈ √2·σ_t / SNR_pulse |
| Best achievable, exact tapers | SNR² = ∫Ps²/v dt, 1/σ_TOA² = ∫Ps′²/v dt, v = css·Ps² + 2·csn·Ps·Pn + cnn·Pn² |
| Power vs statistical bandwidth | ∫W² (mean power: 390.0 / 388.4 MHz) vs (∫W²)²/∫W⁴ (variance: 391.6 / 389.6 MHz); B_n ≥ ∫W² for W ≤ 1 |
| TOA | tRef + τ/fRef |
| Detection thresholds | known phase η₀ = Φ⁻¹(1 − P_FA); unknown phase Q(η) + √λ₂/(2π)·e^(−η²/2) = P_FA (3.09 / 4.15 at 1e-3) |
| Detection probability | P_D = Q(η − SNR) (known phase; unknown phase approx.) |
| Reduced χ² | Σ (p_j − m_j)²/v_j / (n − 3), ≈ 1 ± √(2/n) for template + noise |
| Turns per sub-int | N = (SNR_target/SNR_turn)², SNR_turn ≈ ρ·√(B·σ_t·√π)·loss (≈ 373·ρ here); target 6–7 |
| Baseline-estimation loss | √(1 − (Σs)²/(N_bin·Σs²)) = 0.962 for the 5 % Gaussian template |
| FFTFIT uncertainty | σ_τ = √(dᵀ·Cov·d)/|C″| |
| RFI window power (detectRFI) | Σ_n p/m = Σ λ_k E_k, λ = eig(toeplitz(ρ)); P(> x) = [1 0…0]·expm(Qx)·1 |
| Robust baseline | m = median(|x|²)/ln 2 (exponential power) |
| Periodic RFI significance (periodicRFI) | p = n·P(Bin(n−1, q) ≥ m−1), q = (2·TimeTol + 1)/P; accept if p·N_cand < 1e-6 |
| *Added 23 Oct (blocks C and D; sources in §5.24–5.35; docs `formulas.html`)* | |
| Template spectral width (estimateTOA, since 20 Oct) | w = √(3 ln 2)/π / k_t = 0.459/k_t, k_t² = Σk⁴\|S_k\|²/Σk²\|S_k\|²; warning when max(binDt·f0, 1/NBin) > w/10 |
| Fast simulator mean (simulateFold) | m_j = 1 + g·g_c·ρ·p̃(φ_j − Δφ), p̃_k = p_k·sinc(k·BinDt·f0)·sinc²(k/NBin) |
| Asymptotic fold weights | n = SubintPeriods/(NBin·f0·BinDt): W = n, W2 = 2n/3, WX = n/6; correlated bins W2 = n·Σ_L c(L)K(Lδ), WX(d) = n·Σ_L c(L)K(d − Lδ), K(s) = 2/3 − s² + \|s\|³/2 (\|s\| < 1), (2 − \|s\|)³/6 (1 ≤ \|s\| < 2), δ = f0·BinDt·NBin |
| Delay to the SSB (delayModel) | δ = r_obs·n/c − (\|r_obs\|² − (r_obs·n)²)/(2cD) + (TDB − TT) + 2T☉ ln((\|r\| + r·n)/AU), T☉ = 4.925 µs |
| Predicted phase (makePredictor) | φ(t + δ(t)), φ(t_SSB) = Phi0 + f0(t_SSB − TRef) + F1(t_SSB − TRef)²/2 |
| Timing residual (trueResiduals) | r = x + eps(t) − epsHat(c), x = (δ_A − δ_T)/(1 + dδ_A/dt); phase offset in the fold f·r |
| Clock (makeClock) | σ_y²(τ) = h0/(2τ) + 2 ln2·h_1 + (2π)²/6·h_2·τ; q1 = h0/2, q2 = 2π²h_2 |
| Navigation row (navFit) | r_i = a_i·dx + c_k, a_i = −R_z(θ_i)'·n_k/c; clock covariance K_ij = q1·min(τ_i, τ_j) + q2·(m²M/2 − m³/6) |
| Robust mixture (navFit, navFilter) | (1 − ε)·N(0, σ²) + ε·N(0, (kσ)²), ε 0.02, k 4 |
| One-pulsar precision, east (formulas.html, corrected 23 Oct) | σ_east ≈ √(2/N)·σ_TOA·c / cos δ (B0329+54: 302 TOAs of 738 µs → 31.1 km) |
| Figure of merit | σ_TOA·√(hours per TOA) (µs·√h; smaller is better) |

---

## 7. Validation record

**Noise-free, L = 1 s, fs = 500 MHz, f_out = 1 MHz, 1024 bins, 1 turn per sub-int:**

| Check | Result | Expected |
|---|---|---|
| Detected-power normalized residual (127,512 on-pulse bins) | mean −0.0016, std 1.0015 | 0 ± 0.0028, 1 ± 0.0020 |
| Per-pulse centroid offsets (99 pulses) | mean +0.005 µs, rms 0.301 µs | rms 0.277 µs (χ² ≈ 117/99, p ≈ 0.1) |
| Per-pulse energy ratio | mean 1.0000, scatter ~0.24 % | ~0.19 % |
| Fold: total centroid | +0.005 ± 0.028 µs, energy ratio 0.99999 | 0 |
| Fold: normalized residual (131 bins) | mean −0.065, std 0.973 | 0 ± 0.087, 1 ± 0.062 |
| Fold: sub-int centroid rms | 0.301 µs vs expected 0.277 µs (after covariance fix) | identical to per-pulse offsets |
| TOAs | 99/100 fitted, median SNR 448.7, median σ 0.466 µs, median red. χ² 1.086 | σ ≈ 0.469 µs (NumPy MC) |
| validateTOA | mean −0.020 ± 0.047 µs, rms 0.491 vs 0.466 µs (ratio 1.053), χ² 109.9/99 (p = 0.21), |z|<1 63.6 %, |z|<2 97.0 % | 68.3 % ± 4.7 %, 95.4 % |
| Total fold | τ = −2.04e-6 turns = −0.020 ± 0.047 µs (−0.44σ), SNR 4464 (≈ 449·√99), amp 0.3883 ± 0.0001 | amp 0.3884 |
| Reproducibility | first 9 pulse offsets identical between 0.1 s and 1 s runs (same seed) | |

**With receiver noise, −5 dB (ρ = 0.316), L = 0.1 s, fLO = 1.3 GHz, fs = 800 MHz,
2048 bins, 1 turn per sub-int, noiseSeed 43 (1 Oct 2026, single run):**

| Check | Result | Expected |
|---|---|---|
| Noise baseline | 1.232 measured | 1.233 (g²σ_n²·∫W²/f_in) |
| Detected-power normalized residual, off-pulse (73,604 bins) | mean −0.0054, std 0.9995 | 0 ± 0.0037, 1 ± 0.0026 |
| Detected-power normalized residual, on-pulse (11,592 bins) | mean −0.0065, std 0.9959 | 0 ± 0.0093, 1 ± 0.0066 |
| Fold normalized residual on / off (263 / 1785 bins) | std 0.987 / 0.990 | 1 ± 0.044 / 1 ± 0.017 |
| TOAs | 9/10 fitted (turn 9 partial → rejected), median SNR 93.4, median σ 2.880 µs, median red. χ² 0.963 | SNR 97.9 (flat 400 MHz band), best σ 2.85 µs |
| validateTOA | mean −0.21 ± 0.96 µs, rms 2.50 vs 2.88 µs (ratio 0.868; ±0.24 for 9 TOAs), χ² 6.8/9 (p = 0.34), \|z\|<1 66.7 % | ratio 1 |
| Total fold | −0.21 ± 0.96 µs (−0.22σ), SNR 280.8 | 0 |
| Check-function centroids | per pulse mean +3.7 µs (noise ~6.2 µs each), total +3.68 ± 2.06 µs (1.8σ) | 0; **resolved 6 Oct: fluctuation of seed 43** (5 seeds, see below) |

Conclusions: noise model and B_noise correct; FFTFIT within ~1 % of the radiometer
optimum at this SNR (little self-noise); off-centre baseband (fLO 1.3 GHz) mapping
correct. Reference values for MC seed 43: median SNR 93.4, median σ 2.880 µs.

**Monte Carlo, same setup, 10 noise seeds (43–52), 90 TOAs (`runMonteCarlo.m`, 1 Oct 2026):**

| Check | Result | Expected |
|---|---|---|
| Mean error | −0.000 µs | 0 ± 0.31 µs |
| rms / predicted rms | 2.762 / 2.907 µs = 0.950 | 1 ± 0.075 (−0.7σ) |
| Reduced χ² | 0.91 (90 dof) | 1 ± 0.15 |
| \|z\| < 1 | 72 % | 68.3 ± 4.9 % |
| Q-Q plot | on the line incl. tails | |

→ `estimateTOA` uncertainties validated with receiver noise at −5 dB; the noisy chain
is validated at this SNR. Mean predicted σ 2.907 µs ≈ 2 % above the flat-band optimum
(2.85 µs), but only **0.5 %** above the exact optimum with the real tapers (2.892 µs,
§5.10; computed 5 Oct): FFTFIT is nearly optimal at −5 dB.
Caveat: the seeds share the pulsar realization; its pure self-noise share is ~4 % of the
per-bin variance at the peak here, so the TOAs are nearly independent. At high SNR the
MC must also vary the pulsar seed. The check-function centroid offset (+3.7 µs) is not
tested by the MC (no plot checks there).

**Phase D SNR sweep (`runSNRSweep.m`, 5 Oct 2026): 10 pulsar + noise realizations ×
8 SNR values, L = 0.1 s, 1 turn per sub-int, 90 TOAs per point (times per sub-int, µs):**

| snrDB | SNR opt | rms | robust | pred | opt | rms/pred | pred/opt | χ²_red | \|z\|<1 | \|z\|>5 |
|---|---|---|---|---|---|---|---|---|---|---|
| −25 | 1.2 | 2430 | 1470 | 217 | 249 | 11.2 | 0.87 | 561 | 18 % | 57 % |
| −20 | 3.8 | 995 | 83.9 | 82.2 | 79.0 | 12.1 | 1.04 | 116 | 56 % | 5.6 % |
| −15 | 11.8 | 26.3 | 27.6 | 25.6 | 25.3 | 1.030 | 1.012 | 1.07 | 62 % | 0 |
| −10 | 35.4 | 8.60 | 8.53 | 8.28 | 8.28 | 1.040 | 1.000 | 1.08 | 66 % | 0 |
| −5 | 96.5 | 3.07 | 2.80 | 2.91 | 2.89 | 1.053 | 1.007 | 1.11 | 66 % | 0 |
| 0 | 216 | 1.30 | 1.25 | 1.22 | 1.17 | 1.061 | 1.050 | 1.12 | 68 % | 0 |
| +10 | 496 | 0.561 | 0.537 | 0.538 | 0.358 | 1.044 | 1.502 | 1.09 | 63 % | 0 |
| +20 | 657 | 0.489 | 0.482 | 0.472 | 0.198 | 1.036 | 2.380 | 1.07 | 61 % | 0 |

Built-in check: j = 1 at −5 dB gives median SNR 93.4, σ 2.880 µs (= main / MC seed 43).

Conclusions:
1. **Error bars honest for SNR per sub-int ≳ 10**, from receiver-noise- to
   self-noise-dominated (−15…+20 dB): rms/pred 1.03–1.06 (± 0.075), χ²_red 1.07–1.12,
   no outliers. The self-noise part of the radiometer model is now tested (pulsar varied).
   Watch item: all ratios 3–6 % above 1, but the points share the realizations (≈ one
   measurement of ~1.04 ± 0.075); consistent with the noise-free run (1.053). Settle
   with nReal ≈ 40 at two SNRs if needed.
2. **Threshold:** below SNR ≈ 10 per sub-int outliers appear (locking on a noise peak,
   errors up to ±T/2): 5.6 % at SNR 3.8 (Gaussian core still correct: robust 83.9 vs
   82.2 µs), 57 % at 1.2 (TOAs ~random; fitted SNR biased up by peak picking, median
   ~2.1). Rule: sub-int length for SNR ≥ 10; navigation needs outlier rejection.
   Transition between SNR 3.8 and 11.8 not resolved (extra points −19…−16 dB).
3. **FFTFIT efficiency:** optimal (≤ 1 %) up to −5 dB; 1.05 at 0 dB, 1.50 at +10 dB,
   2.38 at +20 dB. FFTFIT saturates at ≈ 0.47 µs (noise-free self-noise value; median
   SNR 444.7 vs 448.7 noise-free) while the optimum keeps falling (information in the far
   tails where ρp ≈ 1; needs an exactly known profile shape). Realistic small-antenna
   navigation (≈ −25…−50 dB, §9) is weak-signal → FFTFIT optimal → **phase F low
   priority**; phase E first.
4. The quick test's +10 dB ratio 0.56 (2 realizations, 18 TOAs) was a fluke.

**RFI test (`main.m`, −5 dB, L = 0.1 s, noise seed 43, one source at a time via
`rfiSelect`, then all; 5 Oct 2026).** Reference: noise only, median SNR 93.4, σ 2.880 µs.

| Run | Generator check | Effect | TOAs |
|---|---|---|---|
| Carrier 1350 MHz, −5 dB | baseline 1.632 (pred. 1.633) | off-pulse residual std 1.2885 vs 1.285 predicted from the cross term 2·P_cw·P_n (a carrier adds less variance than noise of equal power, which would give 1.32) | SNR 74.1 (pred. ~75), σ 3.69 µs (×1.28); ratio 0.805, χ² 5.9/9, total +0.33σ: valid; error bars ~3 % pessimistic expected |
| Radar 1300 MHz, +20 dB | pulses at k/373 s; after dedispersion 4.17 ms earlier (τ(1.3) − τ(1.6)), ~20 µs streaks (1 MHz chirp × 18.9 µs/MHz; peaked, time–bandwidth product 2); median baseline unchanged (1.236) | spikes ~21 in 1 µs bins; energy ≈ one pulsar pulse each, 3.7 per turn | **destroyed**: rms 2013 µs, ratio 1941, total −40 µs (−28σ), red. χ² 1625, **with confident error bars** (median σ 0.96 µs) |
| Impulses 50/s, 200 ns, +20 dB (4 bursts) | vertical lines before dedispersion, reversed 6.3 ms sweeps after; ~0.3 % of baseline per µs (off-pulse residual mean +0.010) | coherent dedispersion spreads broadband impulses: natural suppression | unaffected: SNR 93.2, σ 2.866 µs, ratio 0.919 |
| All five | GNSS L1 peak, L2 ~20 MHz bump in the mean spectrum; baseline 1.795 / 1.808 (pred. 1.80 = 1.233·(1 + 1.026·(0.316 + 0.1 + 0.032))) | as radar, plus SNR loss from carrier/GNSS | destroyed: ratio 1674, total −40 µs (−20σ), red. χ² 939 |

Conclusions: all five RFI types verified (after the bpsk fix, §8 #10). Constant-envelope
RFI (carrier, GNSS) lowers SNR but keeps TOAs valid; impulses are harmless after
coherent dedispersion; the radar is catastrophic and only the reduced χ² flags it →
red. χ² flag in `estimateTOA` (cheap, phase E) and RFI excision before dedispersion
(Block 2; the radar is trivial to find there). Check figures with strong RFI: the
dynamic-spectrum colour scale is set by the carrier and the residual panel is pushed
off-axis by the baseline offset (cosmetic; percentile colour limits would help).
Check-function centroid offset again positive (+6.3 µs carrier run, +3.1 µs impulse run;
same noise seed as the +3.7 µs item).

**Check-function centroid offset: 5 noise seeds (`main.m`, −5 dB, pulsar seed 42, noise
seeds 43–47, 9 pulses each; 6 Oct 2026):**

| noise seed | 43 | 44 | 45 | 46 | 47 | pooled |
|---|---|---|---|---|---|---|
| mean per-pulse centroid offset [µs] | +3.72 | +0.45 | −3.46 | −1.19 | −2.43 | **−0.58 ± 0.93** (45 pulses) |
| total-fold centroid [µs] | +3.68 | +0.37 | −3.54 | −1.07 | −2.42 | −0.60 ± 0.92 |
| FFTFIT total fold [µs] | −0.21 | +0.63 | +0.28 | −1.03 | +0.82 | +0.10 ± 0.43 |

No bias: the +3.7 µs was a +1.8σ fluctuation of seed 43, repeated by the carrier and impulse
runs (same noise). Per-seed means scatter as expected (std 2.8 vs 2.07, 5 values). Centroid
and FFTFIT disagree per seed (correlation −0.25): different weighting; the centroid is
dominated by the window wings (lever arm t − c) and is ~2× noisier. Centroid rms over 45
pulses 5.24 µs vs predicted 6.21 (ratio 0.84 ± 0.11, 1.5σ; noise-free run went the other
way, 0.301 vs 0.277) → not significant, not pursued.

**Phase E sweep (`runSNRSweep.m` with detection, 6 Oct 2026; same seeds as phase D, TOA
table identical; P_FA 1e-3, η 3.09 / 4.15; 90 sub-ints per point):**

| snrDB | SNR opt | T0 mean | T0 std | P_D known (theory) | P_D unknown (theory) | χ² flags | good | \|z\|>5 good | rms/pred good |
|---|---|---|---|---|---|---|---|---|---|
| H0 (no pulsar) | 0 | −0.011 | 1.102 | 0/90 false alarms (0.09) | 0/90 (0.09) | – | – | – | – |
| −25 | 1.21 | 1.15 | 1.11 | 0.022 (0.030) | 0.011 (0.002) | 0 | 1 | 0 | 1.16 (n = 1) |
| −20 | 3.79 | 3.66 | 1.11 | 0.711 (0.759) | 0.433 (0.358) | 0 | 39 | **0 %** (all: 5.6 %) | 1.12 ± 0.11 |
| −15 | 11.79 | 11.60 | 1.13 | 1 (1) | 1 (1) | 0 | 90 | 0 | 1.030 |
| −10…+20 | ≥ 35 | ≥ SNR | 1.16–4.8 | 1 | 1 | 0 | 90 | 0 | = all |

Conclusions:
1. False alarms 0/90 under a true H0; T0 mean = matched-filter SNR in the weak regime
   (3.66 vs 3.79, 11.60 vs 11.79); P_D on the theory curves (−20 dB: known −1.1σ, unknown
   +1.5σ; the unknown-phase theory is approximate and slightly low).
2. **Good TOAs are outlier-free**: at −20 dB 39 of 90 kept, 0 % outliers (rms 995 → 73 µs,
   |z| < 2 94.9 %); at ≥ −15 dB nothing rejected; no χ² false flags without RFI.
3. T0 > SNR at high SNR (self-noise ignored by the H0 normalization; T0 std grows to ~4.8)
   — expected, irrelevant for the small-antenna target.
4. **Watch item:** T0 std 1.102 ± 0.075 under H0 (1.4σ), 1.11–1.13 at −25…−15 dB, and the
   phase D error-bar ratios 1.03–1.06 — all from the same 10 noise realizations, so ≈ one
   hint that the noise model underestimates the σ of template-weighted sums over many bins
   by ~5–10 % (per-bin variance is right: noise ratio 0.992, residual std 0.9995 → it would
   have to be correlation beyond neighbouring bins; no mechanism identified). If real, the
   effective threshold is ~3.8σ → ~4–5× the nominal P_FA. Test: long H0 run (no pulsar,
   ~900 sub-ints → T0 std ± 0.024, ~0.9 false alarms expected vs ~4 if real).
   **→ Resolved by the long H0 run (below): a fluctuation of the shared noise realizations.**

**Long H0 run (`runH0.m`, 6 Oct 2026; 100 passes, 900 noise-only profiles):**

| Check | Measured | Expected |
|---|---|---|
| T0 std / mean | **1.0076** / +0.034 | 1 ± 0.024 / 0 ± 0.033 |
| noise ratio | median 0.996 | 1 |
| normProfile correlation lag 0 / lag 1 | 0.999 / **0.2484** | 1 / model 0.2501 (weightX) |
| lags 2–200 | mean −0.0008, max \|r\| 0.0026 | 0 (noise 0.0007; mean-subtraction gives −(1 + 2ρ₁)/N ≈ −0.0007) |
| T0 std implied by the measured correlation | 0.997 | measured 1.008 |
| exceedances P_FA 1e-1 / 1e-2 / 1e-3 (expected 90 / 9 / 0.9) | T0: 96 / 7 / 3; Tmax: 88 / 13 / 1 | (σ 10 % low would give ~25 at 1e-2) |

Conclusions: the noise covariance model is complete for noise-dominated data (per-bin
variance, neighbour covariance, nothing beyond) → the detector thresholds give the stated
P_FA (tested down to 1e-2…1e-3) and the TOA error bars are right in the weak-signal regime.
The phase E T0 std 1.10 and the phase D ratios 1.03–1.06 were most likely the same
shared-noise fluctuation (any remaining few % at high SNR would be in the self-noise part,
irrelevant for the small-antenna target). Rice follows the measured Tmax tail for η ≳ 2.5
(below, the approximation exceeds 1; thresholds are at 3.5–4.2).

**TOA threshold sweep (`runSNRSweep.m`, 6 Oct 2026; nReal 20 → 180 sub-ints per point,
−20…−15 dB in 1 dB steps; phase D/E results kept in `data/mc/snrSweep_phaseDE.mat`):**

| SNR per sub-int (opt) | 3.8 | 4.8 | 6.0 | 7.5 | 9.4 | 11.8 |
|---|---|---|---|---|---|---|
| outliers \|z\| > 5, all TOAs | 5.0 % | 1.7 % | 0 (< 1.7 %, 95 %) | 0 | 0 | 0 |
| good TOAs (yield = P_D unknown phase) | 72 (40 %) | 129 (72 %) | 166 (92 %) | 180 (100 %) | 100 % | 100 % |
| outliers among good TOAs | 0 | 0 | 0 | 0 | 0 | 0 |
| rms/pred, good TOAs | 1.20 ± 0.08 | 0.97 | 1.01 | 1.01 | 1.02 | 1.02 |
| P_D known (theory) | 0.711 (0.759) | 0.883 (0.953) | 0.994 (0.998) | 1 | 1 | 1 |
| T0 mean / SNR opt | 0.950 | 0.956 | 0.962 | 0.965 | 0.972 | 0.978 |

H0: 0/180 false alarms, T0 std 1.020. Outlier rate close to the rough prediction
(√λ₂/2π)/√2·e^(−SNR²/4) (~1 % at 4.8, ~0.05 % at 6.0; overestimates ~2× at 3.8).

Conclusions:
1. **Design rule: SNR per sub-int ≥ 6–7** (was ≥ 10): 92 % usable TOAs at 6, 100 % at 7.5;
   the detector removes all outliers at any SNR; error bars of good TOAs honest from SNR ≈ 5
   (slight excess 1.20 at 3.8, where only 40 % survive and selection favours upward noise).
   10 → ~6.5 allows (10/6.5)² ≈ 2.4× shorter sub-ints.
2. **Baseline-estimation loss:** T0 ≈ 0.96 × SNRopt. SNRopt assumes a known noise level;
   the observer estimates the baseline from the same profile (zero-mean template), which
   discards the template's DC part: loss = √(1 − (Σs)²/(N·Σs²)) = 0.962 for the 5 %
   Gaussian (grows with pulse width; depends on the real profile). With it the P_D theory
   agrees (−19 dB known 0.926 vs 0.883, −1.8σ; −18 dB unknown 0.94 vs 0.922, −0.9σ). The
   sweep's theory curves do not include it yet (optional fix). Real physics: any observer
   without a known baseline pays it.
3. pred/opt rises at low SNR (1.03 → 1.19): the predicted σ uses the fitted (noisy)
   amplitude, E[1/b̂²] > 1/b²; rms/pred stays 1.01–1.02, so the error bars remain honest.

**Turns per sub-int (design).** Weak signal: SNR_sub = SNR_turn·√N →
N = (SNR_target / SNR_turn)², SNR_turn ≈ ρ·√(B·σ_t·√π)·0.962 ≈ 373·ρ for this pulsar and
band. Time per TOA ∝ (target/ρ)² (−10 dB in ρ → 100× longer; target 10 → 7 saves 2×):

| ρ | SNR per turn | target 6 | target 7 | target 10 |
|---|---|---|---|---|
| −20 dB | 3.7 | 3 turns (30 ms) | 4 turns (40 ms) | 8 turns (80 ms) |
| −30 dB | 0.37 | 260 (2.6 s) | 350 (3.5 s) | 720 (7.2 s) |
| −40 dB | 0.037 | 2.6e4 (4.3 min) | 3.5e4 (5.9 min) | 7.2e4 (12 min) |
| −50 dB | 0.0037 | 2.6e6 (7.2 h) | 3.5e6 (9.8 h) | 7.2e6 (20 h) |

Total precision of an observation does not depend on the sub-int length (more, less
precise TOAs); shorter sub-ints give more frequent TOAs (motion tracking, outlier
robustness). Hour-long sub-ints need Doppler inside the phase model.

**NumPy validations (algorithm ports):** dispersion kernel group delays exact to 1e-4 µs,
leakage ~1e-12, overlap-add = direct convolution (~1e-7); forward → IQ → inverse round
trip ~2e-6; IQ tones ~1.5e-6, burst centroid shift 0.04 ns, power ratio 2.000;
detection channel mapping + Parseval exact; fold indexing and nearest/linear bias;
FFTFIT MC: bias < 0.1 ps (noise-free), σ predicted 0.469 vs empirical 0.46–0.47 µs
(0.383 without covariance); red. χ² excess reproduced (1.065 median, tail-driven);
mixed signal+noise variance formula within 1 %.

**Runtimes (L = 1 s, M-series Mac, 24 GB):** dispersion 81.5 s, IQ 46 s, dedispersion
7.4 s, detection 1.2 s, fold 0.05 s; generator dominated by random-number generation.

**Experiment 3a — detected power after blanking + per-channel dedispersion
(`tests/expBlankingVariance.m`, run by Claude and Jasper 6 Oct 2026, identical results).** Noise only,
bottom channel (1.2015625 GHz, 4.1667 MHz), 4-sample bins (0.96 µs), DM 5 (filter span
715 µs incl. guards) and DM 100 (2135 µs); masks: radar 4 µs at 373 Hz (0.2 %), random
50 µs blanks (10 %), 1 ms gaps every 5 ms (20 %). Valid fraction per output sample
w = (|h|² ∗ keep)/Σ|h|²; W = bin mean.
- Mean: P/W = 1 in every W group (E|y|² = w·m exactly).
- Variance: **exact** for Gaussian input from the sample covariance
  C_{a,a+τ} = Σ_l h(l)h*(l+τ)·keep(a−l) — a convolution of the mask with
  q_τ = h·h*(·+τ), one FFT per lag τ = 0…2n−1 → cheap for every bin (matches the direct
  2n×2n matrix to ≤ 7e-8 of var0). Measured / exact over ~1e6 bins: 0.9998, 1.0001,
  1.0002 (DM 5), 1.0018, 1.0027, 1.0019 (DM 100), ± 0.0019. Unblanked bin variance 0.302
  of m² = ν₀/(B·dt) as in §5.16.
- **Neither simple model holds**: at W 0.25–0.5 exact 0.078–0.088 vs w² model 0.041–0.044
  and w model 0.110–0.113 (DM 5 random/gaps, DM 100 gaps); DM 100 random 50 µs (blanks
  ≪ sweep): w² model nearly right (0.226 vs 0.228 at W 0.75–0.9). Physics: in a dispersed
  channel lag ↔ frequency (chirp), so a blank removes a frequency slice from the affected
  output samples (fewer independent frequencies → towards w), while with B·dt ≈ 3 the
  samples in a bin are partly correlated (towards w²); short blanks spread thinly only
  scale the amplitude (w²). Errors of the simple models up to ±45 %.
- Next-bin covariance at blanked edges stays ≈ 0.05·var0 (exact 0.050–0.057), not the
  w²-scaled 0.016–0.020.
→ Design consequence (unit 3): no g(w) model; carry exact per-time-bin variance and
lag covariances (from the mask convolutions) where a mask exists, constants from the
channel spectrum where not.

**B3 — excision in `main.m`, no RFI (seed 43, −5 dB, L = 0.1 s; Claude and Jasper 8 Oct,
identical).** Excision off = A4 (8 TOAs, 2.943 µs, SNR 92.3, total +0.12 ± 0.98 µs).
Excision on: 248 intervals, 0.0125 % of samples in 110 channels (noise ~5.4e-5, the rest
the bright pulsar on-pulse); blankingWeights 20 s, valid fraction 0.9999; 8 TOAs,
2.956 µs, SNR 91.9, total +0.06 ± 0.98 µs, all detected, no χ² flags. Per sub-int on − off:
mean −0.10 µs, rms 0.20 µs = 0.07σ; pulse amplitude 0.4 % lower in every sub-int
(baseline, amplitude error unchanged): truncation — at −5 dB the detector removes the
brightest on-pulse samples; symmetric, no TOA shift; absent at weak SNR.

**B4 — each RFI type on the channel path (`runRFITest.m`, 8 Oct; −5 dB, noise seed 43 in
every case, 'optimal'; ratio = rms / predicted TOA error, ±25 % with 8 TOAs, 0.84 for
this noise realization). Radar with instant edges here; with the realistic default
(B5a, 0.1 µs edges, rerun the same day): radar without excision 4/8 good, ratio 4.71,
χ² 33.8; with excision 0.034 % blanked, 8/8, ratio 0.81, χ² 1.01, +0.05 ± 0.98 µs; all
five with excision 0.077 % blanked, 8/8, ratio 0.76, +0.28 ± 1.01 µs (other rows
unchanged). With the frequency guard ±7 (B5b-2, rerun): blanked radar 0.085 %, impulses
0.054 %, all five 0.134 %; TOAs, SNR, ratios, χ² unchanged (radar 0.81, all five 0.76).**

| case | excision | blanked | good | SNR | err [µs] | ratio | red. χ² | offset [µs] |
|---|---|---|---|---|---|---|---|---|
| noise only | off / on | – / 0.0125 % | 8/8, 8/8 | 92.3 / 91.9 | 2.943 / 2.956 | 0.84 / 0.83 | 1.01 | +0.12 / +0.06 ± 0.98 |
| GNSS L1 | off / on | – / 0.012 % | 8/8, 8/8 | 91.4 / 91.0 | 2.973 / 2.984 | 0.75 / 0.73 | 1.02 | +0.01 / −0.04 |
| GNSS L2 | off / on | – / 0.012 % | 8/8, 8/8 | 91.1 / 90.8 | 2.984 / 2.993 | 0.89 / 0.87 | 1.01 | +0.28 / +0.24 |
| radar | off | – | **4/8** | 90.1 | 3.017 | **4.99** | **33.7** | −1.07 ± 0.99 |
| radar | on | 0.055 % | 8/8 | 91.8 | 2.958 | 0.82 | 1.01 | +0.03 ± 0.98 |
| carrier 1351.3 MHz | off / on | – / 0.0125 % | 8/8, 8/8 | 91.9 / 91.5 | 2.955 / 2.968 | 0.80 / 0.78 | 1.00 | +0.19 / +0.14 |
| impulses 50/s | off / on | – / 0.048 % | 8/8, 8/8 | 92.1 / 91.8 | 2.948 / 2.958 | 0.88 / 0.82 | 1.01 | +0.09 / +0.10 |
| all five | off | – | **4/8** | 87.0 | 3.129 | **5.06** | **33.7** | −1.20 ± 1.03 |
| all five | on | 0.098 % | 8/8 | 89.4 | 3.041 | 0.78 | 1.01 | +0.28 ± 1.01 |

Compared with the full band without excision (5 Oct, above): carrier SNR 74.1 / σ ×1.28
there vs 91.9 here — the 'optimal' fit weights channels by 1/level², a built-in notch for
narrowband RFI, so constant-envelope RFI needs no excision (decision 2 confirmed). The
radar still breaks the channel path without excision (ratio 5, χ² 34; full band 1941 /
1625: the weighting suppresses channels 32–33 but not the sidelobes in 27–39); with
excision fully restored. Impulses harmless either way. All five with excision: 8/8 good,
χ² 1.01, SNR −3 % (narrowband channels' lost weight + 0.1 % blanked).

**B5a — radar edges (`tests/testRadarEdges.m`, 8 Oct, ~5 s).** (1) `RiseTime` 0: all five
RFI types = the pre-B5a output (`data/mc/rfiRef_preB5a.mat`, `tests/makeRfiReference.m`,
code of f4181f5) bit for bit. (2) defaults: 'pulsed' 0.1 µs, others 0; RiseTime >
PulseWidth refused. (3) radar alone (noise + radar − noise, same seed) = an independent
formula to 1e-7 of the amplitude; envelope 0.500 at the nominal edge; energy / (amp²/2·
(PW − RiseTime/4)) = 1.00000. (4) energy farther than 10 / 25 / 50 MHz from the carrier:
instant edges 5.1e-3 / 2.0e-3 / 1.0e-3 (predicted 1/(π²F·PW): identical); 0.1 µs edges
7.4e-5 / 3.1e-7 / 1.1e-8 (predicted from two step edges smoothed by the half-sine kernel
H = cos(πfT)/(1 − 4f²T²): 6.8e-5 / 3.1e-7 / 1.1e-8; the chirp adds ~7 % at 10 MHz;
MATLAB's `integral` to ∞ failed on the oscillating cos², a 10 kHz grid works).
Downstream (`testDetectRFI` with the default radar): radar flagged in channels 30–35
(was 27–39), energy outside channels 32–33 0.6 % (was 1.3 %; mostly within ±5 MHz where
even smooth edges give 1/f²), left after excision 1.0e-4 (instant edges ≈ 1.6e-3) once each
channel's steady RFI level is subtracted (first printed as 3.3e-4 / 1.8e-3: these included
a ~2.2e-4 floor of always-on GNSS L1 sidelobes in the radar windows).

**B5b — radar locked to the pulsar (`runLockedRadar.m`, 8 Oct, ~7 min with the guard
sweep; it also plots the leftover profiles).** Radar 1300 MHz, 2 µs, +20 dB, PRF 400 Hz = 4 f0, one
pulse per turn on the pulse flank (+212 µs = +1σ after the 4.17 ms dedispersion shift of
its channels); −5 dB pulsar, noise seed 43. Reference (no radar) and radar runs with the
same noise; radar alone = difference per channel; all three processed with the same mask
and weights. Leftover L = folded radar power / noise baseline (independent of the pulsar);
TOA bias at weak SNR from noise-free folds ρ·template + L with the 'optimal' estimator.

| radar | excision | blanked | L max | bias −5 dB meas / pred | bias at −20 / −30 / −40 / −54 dB | 1 µs at |
|---|---|---|---|---|---|---|
| 0.1 µs edges | off | – | 9.2 | 18.9 / 19.0 µs | 172 / 208 / 212 / −2288 µs (locks on the radar) | brighter than −5 dB |
| 0.1 µs edges | on | 0.036 % | 4.9e-4 | 0.010 / 0.016 µs | 0.41 / 3.9 / 31 / 147 µs | −24 dB |
| instant edges | off | – | 9.2 | 20.0 / 20.1 µs | 174 / 208 / 211 / −2288 µs | brighter than −5 dB |
| instant edges | on | 0.057 % | 8.6e-4 | −0.18 / −0.19 µs | −5.5 / −64 / +662 / +1453 µs | −12.6 dB |
| 0.1 µs edges, freq. guard 3 | on | 0.055 % | 4.6e-6 | −0.002 / −0.000 µs | −0.02 / −0.18 / −1.8 / −41 µs | −37.4 dB |
| 0.1 µs edges, freq. guard 5 | on | 0.073 % | 1.2e-6 | −0.000 / −0.000 µs | −0.003 / −0.025 / −0.25 / −6.4 µs | −46.0 dB |
| 0.1 µs edges, freq. guard 7 | on | 0.090 % | 3.7e-7 | −0.000 / −0.000 µs | −0.001 / −0.008 / −0.08 / −2.0 µs | −51.1 dB |
| instant edges, freq. guard 5 | on | 0.074 % | 7.0e-4 | −0.14 / −0.18 µs | −5.2 / −63 / −362 / +817 µs | −12.8 dB |

Measured = predicted (reference + leftover) at −5 dB: cross terms negligible, the method
holds. Excision cuts the locked-radar bias ~2000× at −5 dB, but it scales as 1/ρ: with
realistic edges 1 µs at −24 dB, ~150 µs (saturating at the radar's offset) at −54 dB —
the leftover (4.9e-4 of the baseline) is ~120× the −54 dB pulsar peak (4e-6).
Where the leftover lives (the script's figure): each channel is dedispersed with its own delay, so
radar energy in a channel k channels away lands k × 59 µs (0.006 turns) from the radar's
phase — the phase axis of the fold is a channel axis for undispersed RFI. Realistic edges:
the flagged channels (30–35) are clean to 1e-13; the bumps of ~1e-4 at ±0.018 turns are
the channels ~3 away whose sidelobe energy per channel is just below the threshold.
Instant edges: far-channel splatter (1/f²) forms a ~1e-4 plateau at all phases, incl. the
pulse peak → worse at weak SNR. Options: a frequency guard (blank the same samples in
neighbouring channels of a strong detection), a periodic mask once a radar period is
known (B6), and Doppler decorrelation (D: an exact lock cannot persist over long folds;
a near-commensurate PRF drifts through the profile).
**Frequency guard (rows "freq. guard", detectRFI `FreqGuard`, rerun the same day):** every
2 extra channels widen the clean notch around the radar's phase by ±0.012 turns and cut
the bias ~3–4× (energy beyond offset F ∝ F⁻⁵ for 1/f⁶ sidelobes); data cost ~0.004 % per
channel for this radar (duty 0.08 %). Guard 5: 1 µs at −46 dB, 6.4 µs at −54 dB; guard 7:
1 µs at −51 dB, 2 µs at −54 dB (exact lock, worst placement, +38 dB per channel) → default
7 (Jasper). Instant
edges: no help (the 1/f² plateau comes from far channels) → periodic mask (B6) or a much
wider guard for such emitters.
**Periodic mask (B6-3, `runLockedRadar` cases 9–12):**

| radar (locked, 400 Hz, worst phase) | excision | periodic mask | blanked | L max | bias at −20 / −40 / −54 / −60 dB | 1 µs at |
|---|---|---|---|---|---|---|
| main beam, 0.1 µs edges | guard 7 | on | 0.127 % | 1.7e-7 | 0 / −0.016 / −0.41 / −1.6 µs | −57.9 dB |
| −35 dB sidelobes only (rotating, beam 5 s away) | off | – | – | 2.9e-3 | 3.8 / 163 / 210 / 212 µs | −14.2 dB |
| −35 dB sidelobes only | guard 7 | off | 0.015 % | 2.3e-3 | 1.9 / 124 µs / locks on the radar | −17.2 dB |
| −35 dB sidelobes only | guard 7 | **on** | 0.073 % | **1.2e-10** | 0 / 0 / −0.001 / −0.004 µs | not reached |

periodicRFI found the emitter in both (PRF 400.0009 Hz from 40 pulses; 400.0050 Hz from
the 25 detected sidelobe pulses). The periodic mask removes the locked-sidelobe problem
(leftover 2.3e-3 → 1.2e-10 of the baseline) and also improves the main-beam case (it blanks
the frequency-guard channels at every predicted pulse, not only at strong detections).

**B5c — rotating radar (8 Oct).** `tests/testRfiGating.m` (~10 s, Claude's run): no
rotation = pre-B5a reference bit for bit; bad rotations refused; radar pulses through two
beam passages (toy scan 1 ms, beam 100 µs, −25 dB floor): energy with / without rotation =
g averaged over each pulse to 1e-5; carrier local power likewise to 1e-5.
`runRFITest.m` cases 8–11 (scenario radar, 10 s scan, BeamWidth 39 ms; per-pulse ground
truth for pulsed sources):

| case | excision | blanked | good | ratio | red. χ² | pulses blanked | energy missed |
|---|---|---|---|---|---|---|---|
| beam passage (centre of the file, −30 dB floor) | off | – | 4/8 | 5.44 | 8.78 | – | – |
| beam passage | on | 0.077 % | 8/8 | 0.81 | 1.01 | 100 % | 0 |
| sidelobes only, −25 dB (+13 dB per channel) | off / on | – / 0.020 % | 8/8 | 0.85 / 0.82 | 1.01 | 100 % | 0 |
| sidelobes only, −30 dB (+8 dB) | off / on | – / 0.019 % | 8/8 | 0.84 / 0.82 | 1.01 | 100 % | 0 |
| sidelobes only, −35 dB (+3 dB) | off / on | – / 0.015 % | 8/8 | 0.84 / 0.82 | 1.01 | **39.5 %** | **61 %** |

At −5 dB the sidelobe radar is harmless with or without excision. But at −35 dB a 2 µs
pulse is only ~2× the noise per sample in its channels: most are missed per pulse. Over a
scan the sidelobes then dominate what a rotating radar leaves: the main beam (excised,
leftover ~0 with the frequency guard) carries ~41 ms × full power per 10 s scan, the
sidelobes at −35 dB ~3 ms × full power, of which ~60 % is missed → ~2 ms × full power per
scan stays. If locked to the pulsar, that is ~1.8e-3 of the baseline in the fold (scaled
from B5b: 9.2 × 10^−3.5 × 0.61) ≈ 450× the −54 dB pulsar. → per-pulse thresholds cannot
do this; a periodic mask can: the main-beam passage (~15–40 pulses at +38 dB) measures the
radar's PRF, pulse phase and channels precisely, so its weak sidelobe pulses can be
blanked where they are predicted to be (B6). Unlocked: phase-uniform noise.

**B5d — LTE-like noise (`'noise'` type, 8 Oct).** `tests/testRfiNoise.m` (~5 s, Claude's
run; Jasper's run 9 Oct: all passed): other types = pre-B5a reference bit for bit; BlockSize 1e6+3 = one block bit for bit;
power 0.9945 of INR × in-band noise (σ 0.0045); spectrum flat (in-band level / (power /
Bandwidth) 1.0078, bin scatter 0.036 vs 0.040 expected), out of band ≤ 1.8e-7; kurtosis
3.0040 (σ 0.016). `runRFITest` cases 12–13 (20 MHz at 1472 MHz, inside LTE band 32):

| case | excision | blanked | good | SNR | err [µs] | ratio | red. χ² | offset [µs] |
|---|---|---|---|---|---|---|---|---|
| LTE −10 dB (~+3 dB in its channels) | off / on | – / 0.0127 % | 8/8 | 90.1 / 89.7 | 3.017 / 3.030 | 0.82 / 0.81 | 1.01 | +0.06 / +0.03 ± 1.0 |
| LTE 0 dB (~+13 dB) | off / on | – / 0.0369 % | 8/8 | 89.5 / 89.1 | 3.036 / 3.049 | 0.84 / 0.83 | **1.04** | +0.14 / +0.11 ± 1.0 |

As expected: not detectable (−10 dB: blanked = noise only), handled by the 'optimal'
weighting (SNR −2.4 / −3 %, TOAs fine). But at 0 dB the excess flags (0.037 % vs 0.0125 %)
sit entirely in the two LTE edge channels (84: 16 % covered, 540 flagged windows; 91: 24 %,
367; fully covered 85–90: 0–4; others ~3): in a partly covered channel the RFI fills only
a slice of the channel band but dominates its power, so samples stay correlated over µs
— fewer independent samples per window than detectRFI's model (the channelizer's flat
spectrum) → heavier tail → false flags; and the detected-bin noise there exceeds the fold
model (V, X from a flat spectrum) → red. χ² 1.04. Fully covered channels are flat again.

**B5e — realistic scenario (`runRFITest` cases 14–15, 9 Oct; Claude's runs at Jasper's
request; −5 dB, noise seed 43, f_out 1e6).** Per-channel check (evaluation only): r = var /
mean² of the off-pulse fold bins (> 3 FWHM from the pulse) over the median channel's (1 =
as the model; valid only when little is blanked); error-bar factor √(Σ F_c r_c / Σ F_c),
F_c = 1/a_c² (the fit's channel weights): true / reported TOA error. Flat-channel formula
for RFI with PSD R × noise over a fraction f of a channel: L = 1 + fR,
r = (1 − f + f(1 + R)²)/L² (§9).

| case (with excision; periodic mask off) | blanked | good | SNR | χ² | r > 1.1 | error bars too small |
|---|---|---|---|---|---|---|
| noise only | 0.0125 % | 8/8 | 91.9 | 1.01 | 0 | 0 % |
| LTE 20 MHz, 0 dB (case 13) | 0.037 % | 8/8 | 89.1 | 1.04 | 2 (ch 84 r 3.41, 91 2.95) | 0.08 % |
| realistic, Inmarsat as 3 blocks (14) | 0.29 % | 8/8 | 82.0 | 1.06 | 8 | 0.39 % |
| realistic, Inmarsat as 10 narrow carriers (15) | 0.49 % | 8/8 | 80.5 | 1.22 | 16 | **3.4 %** |
| realistic (14), no excision | – | 0/8 | 80.3 | 17.4 | 17 | (radar) |

- Case 14: exactly the predicted 8 channels (LTE edges 81 / 86 / 89 / 94: r 4.54 / 1.79 /
  1.46 / 3.00; Inmarsat block edges 105 / 106: 1.16 / 1.20; L1 120 / 121: 2.40 / 1.69; the
  formula 3–20 % higher); error bars 0.39 % = predicted. Radar 1: 100 % of its pulses
  blanked, energy missed 0. SNR cost of the environment −11 % (~25 % longer observing),
  mostly LTE band 32 (~14 channels effectively lost by the weighting).
- Case 15 (ten 200 kHz carriers at −21 dB, one inside each of channels 105–114, each about
  as strong as its channel's noise = the worst case of §9): r 3.35–3.72 (formula 4.7),
  level 1.96–2.01, 280–730 false-flag windows per carrier channel; χ² 1.22 and TOA error
  bars 3.4 % too small → the per-channel noise calibration is worth doing.
- **With the periodic mask (main's default until 9 Oct; now off)** cases 14 / 15 blank **29 % / 32 %** of the
  data (SNR 69 / 66, χ² 1.19 / 1.40): periodicRFI accepts false emitters at ~14.1 kHz from
  the dense false flags (§9). Run 1 (cases 1, 13, 14) used runRFITest before its periodic
  hook (= periodic mask off); case 15 without the mask from a scratch copy.
- **Rerun 12 Oct (validation; Claude's run at Jasper's request):** `runRFITest` cases 1, 13, 14,
  15 with today's code (periodic mask off, `blankingWeights` long-bin fix), 9 min. Every number
  of the table above and of B4 / B5d for cases 1 and 13 reproduced exactly. New row, case 15
  without excision: 0/8 good, SNR 79.2, red. χ² 17.6 (radar), 25 channels with r > 1.1.

*(§7.1–7.6 added 23 Oct 2026 in the notes catch-up. Everything above is at DM 5 / L = 0.1 s; from 20 Oct the voltage
chain runs at DM 25 / 0.2 s. Docs: `results.html` §§11–15.)*

### 7.1 The default channel path over seeds (processIQ, 19–20 Oct)

**Monte Carlo on processIQ (runMonteCarlo, −5 dB; `2026-10-19_processIQ.md`, step 2):**

| Run | TOAs | rms / predicted | χ² | \|z\| < 1 | pChi2 | Whose run |
|---|---|---|---|---|---|---|
| channels, 10 seeds | 80, all good | 2.762 / 2.957 µs = **0.934** ± 0.074 | 69.9 / 80 | 66.2 % | mean 0.291, KS D 0.391 (not uniform) | Jasper's |
| full band, 10 seeds | 90 | 0.950 (= the old script) | 81.8 / 90 | 72.2 % | uniform (KS D 0.059) | Claude's |
| **A3b**: channels, 50 seeds | 400, all good | 2.821 / 2.950 µs = **0.956** ± 0.034; mean error −0.032 ± 0.148 µs | 366.2 / 400 | 67.0 % (< 2: 96.8 %) | mean 0.292, < 0.05: 0.205 | Claude's |
| channels, 10 seeds, −15 dB | 80 | 0.971 ± 0.077 | 77.3 / 80 | 68.8 % | uniform (KS D 0.090) | Claude's |

Seed 43 = main (8 TOAs, 2.956 µs); blanked 0.0126 % (A3b). → The default path's error bars are honest end to end over
seeds (both paths slightly below 1 with the fixed pulsar: its self-noise is not resampled); **A3b done 19 Oct.** The
pChi2 skew at −5 dB: off-pulse z² 0.9999 ± 0.0008 (noise model right), on-pulse 1.0046 ± 0.0021 rising with pulse
height, channels 1 and 128 at 1.193 and 1.167 → full-review item 3 (the simulation tapers only the pulsar at the band
edges, the fit assumes ChannelGain 1); ∝ SNR², gone at −15 dB. Item 3 and the per-channel calibration then parked as
one block (Jasper, 19 Oct).

**runH0, channel path, 100 passes (Claude's run at Jasper's request, 66 min):** 800 noise-only profiles: T0 mean
+0.033 (0 ± 0.035), std 1.023 (1 ± 0.025); exceedances at P_FA 0.1 / 0.01 / 0.001 known phase 87 / 10 / 2 (expected
80 / 8 / 0.8), unknown phase 66 / 6 / 1; normProfile lag 1 0.2567 vs model 0.2580, lags 2–3 0.0003 / −0.001; noise
ratio median 0.9966; blanked fraction on pure noise 0.0049 % (= detectRFI's false-flag rate) → detection statistics
calibrated end to end on the default path (`2026-10-19_processIQ.md`).

**Weak-regime channel sweep (runSNRSweep, 10 realizations, pulsar varied, default channel path with excision at every
point; Claude's run 20 Oct, ~2.5 h; `2026-10-20_blockC.md`):**

| ρ [dB] | SNR (mean T0) | P_D known / unknown | good TOAs (of 80) | \|z\| > 5 all / good | rms/pred all (good) |
|---|---|---|---|---|---|
| −25 | 1.11 | 0.013 / 0.000 | 0 | 53.8 % / – | 16.4 |
| −23 | 1.78 | 0.050 / 0.013 | 1 | 35.0 % / 0 | 15.3 |
| −21 | 2.83 | 0.525 / 0.087 | 7 | 18.8 % / 0 | 14.7 (1.03) |
| −19 | 4.50 | 0.838 / 0.688 | 55 (69 %) | 1.2 % / 0 | 5.66 (1.06) |
| −17 | 7.15 | 1 / 1 | 80 | 0 / 0 | 1.078 |
| −15 … −11 | 11.3 – 28.4 | 1 / 1 | 80 | 0 | 1.072 – 1.076 |

H0 (same seeds): T0 std 1.072 (± 0.079), no false alarms. → The design rule SNR ≥ 6–7 carries over to the channel path
(~5 % more SNR needed for the same ρ: item 3's edge channels and mean T0 vs the optimum).

### 7.2 Block C: the fast simulator against the voltage chain (20–23 Oct)

**C2, without RFI (`expSimVsChain`; Claude's run 20 Oct, Jasper's run 23 Oct):** 2000 one-turn sub-ints per point
against the full-band chain sweeps (90 TOAs per point), the chain's g 0.9958 and Bnoise 391.63 MHz:

| ρ [dB] | median σ chain / sim | rms/pred chain / sim | \|z\| > 5 chain / sim | P_D unknown chain / sim |
|---|---|---|---|---|
| −25 | 102.8 / 99.3 µs | 11.2 / 16.4 | 0.567 / 0.625 | 0.011 / 0.004 |
| −20 | 68.0 / 71.1 µs | 12.1 / 6.7 | 0.056 / 0.047 | 0.433 ± 0.052 / 0.361 |
| −15 | 24.53 / 24.91 µs | 1.030 / 1.006 | 0 / 0 | 1 / 1 |
| −5 | 2.907 / 2.916 µs | 1.053 / 1.002 | 0 | 1 |
| +20 | 0.4721 / 0.4722 µs | 1.036 / 0.995 | 0 | 1 |

H0: simulated T0 std 0.9925 ± 0.010, lag 1 0.2491 (chain runH0 1.008 ± 0.024, 0.2484). → The simulator reproduces the
chain from the threshold to high SNR (`2026-10-20_blockC.md`, C2; full table there and in docs `results.html` §12).
Jasper's run 23 Oct: every number as on 20 Oct; the −5 dB line 2.9148 µs / SNR 93.28 (main's fold now DM 25 / 0.2 s).

**C4a, channel path (expSimVsChain channel section, Claude's runs):** sim with the forward-taper g_c: σ 2.943 µs, SNR
92.3, rms/pred 1.039 ± 0.035, mean χ² 1.0069, pChi2 < 0.05 0.205; chain (A3b) χ² 1.0063, 0.205; with g_c = 1 the excess
and the pChi2 skew vanish (χ² 1.0001, 0.043) → item 3 is the whole cause. testSimulateFold 8: 128 channels σ 2.881 µs
vs one channel 2.907 µs.

**C4b, with RFI (`expSimRFI`).** Part 1, 0.1 s profiles against runRFITest (−5 dB, excision; chain one seed, 8 TOAs;
sim 160 TOAs; Jasper's run 23 Oct: identical to the last digit):

| Case | SNR chain / sim | median σ chain / sim | median χ² chain / sim |
|---|---|---|---|
| noise only | 91.9 / 92.3 | 2.956 / 2.942 µs | 1.008 / 1.006 |
| realistic (B5e) | 82.0 / 82.8 | 3.317 / 3.286 µs | 1.063 / 1.071 |
| Inmarsat narrow | 80.5 / 81.2 | 3.382 / 3.351 µs | 1.223 / 1.245 |

Part 2, 1 s profiles, 50 × 8 TOAs per case, the production numbers. **With the 21 Oct profiles (default since 23 Oct;
Claude's run 23 Oct, R1):** noise only SNR 92.4, σ 2.940 µs, rms/pred 1.004, χ² 1.0068; realistic 82.6 (×0.895), 3.293 µs,
**0.958**, **1.0778**; narrow 81.1 (×0.878), 3.359 µs, **1.083**, **1.3026**. With the 20 Oct profiles (Claude's run 20
Oct, Jasper's run 23 Oct): realistic 0.957 / 1.0733, narrow 1.069 / 1.2455 (σ 3.357 µs) — superseded. RFI left after
excision costs 10.5 / 12.2 % SNR (25 / 30 % more observing time for the same σ); the flat-channel observer's χ² excess
does not shrink with SNR (`2026-10-20_blockC.md`, C4b, parallel trial; `2026-10-23_review-C-D.md`, R1).

**The RFI model on the voltage chain (`testRFIChain`, slow, split halves of a 1 s pulsar-free run, DM 25).** Old code
(white thresholds, 7 lags): realistic all pass (noise/model 1.0715 real / 1.0702 sim); narrow Inmarsat FAIL at 1 turn
(channel 105 3.7248 / 3.4897, z +6.70; neighbour correlation 0.2873 / 0.2661), diagnosed 21 Oct as the lag-7 cut-off
(neighbour correlation) and data-dependent blanking by detectRFI's false flags (noise: blanked bins +4–9 %). New code
(per-channel thresholds, 30 lags): all pass — realistic 1.0729 / 1.0729, narrow 1.3286 / 1.3292 (Claude's run 21 Oct;
**Jasper's run 22 Oct**, 65.3 min) (`2026-10-20_blockC.md`). Channel 61's extra kurtosis: kurtosis decay 0 of 128
flagged (k4 0.0514 vs k1/4 0.0537) → harmless for long sub-ints, closed 20 Oct.

**Per-channel noise calibration on the chain (runRFITest cases 14–15 with a calibration pass, DM 25, L 0.2 s, −5 dB,
15 TOAs; Claude's run 20–21 Oct, saved as `runRFITest_results_cal_DM25_L0.2.mat`):**

| Case | excision / calibration | SNR | σ | rms/pred | red. χ² |
|---|---|---|---|---|---|
| realistic | off / off | 81.1 | 3.357 µs | 1.731 | 3.46 (3 of 15 good) |
| realistic | on / off | 82.0 | 3.319 µs | 0.789 | 1.07 |
| realistic | on / on | 81.9 | 3.324 µs | 0.808 | **1.00** |
| narrow Inmarsat | off / off | 79.4 | 3.433 µs | 1.983 | 3.65 (1 of 15 good) |
| narrow Inmarsat | on / off | 80.6 | 3.379 µs | 0.931 | 1.24 |
| narrow Inmarsat | on / on | 79.6 | 3.419 µs | 0.893 | **0.99** |

Reproduced by validation step 7 on the frozen code (21–22 Oct). Not yet rerun with the per-channel detectRFI
thresholds.

**New dataset DM 25 / L 0.2 s vs DM 5 / 0.1 s (main, −5 dB, channel path, excision; Claude's run 20 Oct):** 15 TOAs,
SNR 92.0, σ 2.951 µs, χ² 1.003, rms/pred 0.861 vs 8 TOAs, 91.86, 2.956 µs, 1.004, 0.825 → per turn identical
(`2026-10-20_blockC.md`, "New dataset").

**Multi-component profiles.** testSimulateFold 14 (§5.24); `expComponentsChain` (chain vs simulator within ~1 %, §5.39;
Claude's run 21 Oct, Jasper's run 23 Oct). Error bars at SNR ~7 (scratch expPullsSNR, fixed sub-ints, Claude's runs
20 Oct): B0329+54's five components at NBin 1024 pull std 1.822 / 1.190 / 1.092 / 1.028 / 0.987 at SNR 5 / 7 / 10 / 20 /
40 (single Gaussians 1.0–1.1 from SNR 7); at NBin 2048, 600 TOAs: 1.078 ± 0.031 at SNR 7 → mostly bin resolution →
the /10 rule (§5.8) and NBin 2048 for B0329+54. J0437's "too large error bars" retracted (40 simulated days: adaptive
1.094 ± 0.067, fixed 1.153 ± 0.074) (`2026-10-20_blockC.md`).

### 7.3 Scenario budgets (runScenario, 20–23 Oct; Claude's runs)

**Clean, 30 days, current profiles** (`2026-10-20_blockC.md`, "B0329+54 clean at NBin 2048", "Validation run
complete"):

| Case | TOAs/day | hours of data per TOA (10–90 %) | σ_TOA | std z | σ·√h |
|---|---|---|---|---|---|
| B0329+54 nominal (five components, NBin 2048) | 9.97 | 1.93 (1.30–2.67) | 734 µs | 1.048 (robust 1.018) | 1021 |
| B0329+54 worst | 1.97 | 10.0 (6.45–12.86) | 743 µs | 1.362 (1.100 without its one \|z\| > 4) | 2354 |
| J0437 nominal (eight components, NBin 1024) | 0.73 | 15.5 | 13.0 µs | 1.10 | 51.3 |
| J0437 worst | 0.07–0.13 | – | – | 2–4 TOAs: inconclusive | – |

Superseded on the way: single Gaussians (20 Oct) B0329+54 28.43 / 5.50 TOAs/day, 0.67 / 3.50 h, σ 534 / 543 µs; J0437
3.80 / 0.77, 3.17 / 15.17 h, 11.4 / 11.6 µs; five components at NBin 1024: 9.57 / 1.77 per day, 2.00 / 10.97 h, σ 729 /
734 µs. J0437's measured profile (60-day scratch run): ×5.3 data per TOA, ×2.5 σ·√h against the single Gaussian.

**100 days** (clean and rfiCalScint, the 21 Oct profiles; Claude's run 21–22 Oct; `2026-10-20_blockC.md`, "100-day runs
complete"): B0329+54 nominal clean 978 good TOAs (9.78/day, 1.97 h, 733.5 µs, std z 1.156, merit 1029), rfiCalScint 765
(7.65/day, 735.3 µs, 1155); worst clean 187 (1.87/day, 10.1 h, 740.5 µs, 2358), rfiCalScint 146 (1.46/day, 2695); J0437
nominal clean 76 (0.76/day, 16.0 h, 13.03 µs, 52.1), rfiCalScint 68; worst clean 14 (0.14/day, 82 h, 13.06 µs, 118),
rfiCalScint 12 (95 h). χ² 1.00 throughout. The core is honest (B0329+54 nominal MAD std 1.011); the tail is heavy:
1.94 % beyond 3σ (Gaussian 0.27 %), 0.31 % beyond 4σ, all at SNR 7.1–8.1 → navFit's outlier model ε 0.02, k 4.

**RFI variants, 30 days, rerun with the 21 Oct profiles (23 Oct, R2; old results in `data/scenario/profiles_20oct/`;
`2026-10-23_review-C-D.md`):**

| Case | TOAs/day old → new | σ old → new | σ·√h old → new | Note |
|---|---|---|---|---|
| B0329+54 nominal, RFI | 7.90 → 7.90 | 734 → 736 µs | 1130 → 1140 | χ² 1.07 → 1.08 |
| B0329+54 nominal, + calibration | 7.87 → 7.83 | 736 → 736 | 1129 → 1148 | flagged 7 → 2 % |
| B0329+54 nominal, + scintillation | 7.97 → 7.93 | 735 → 735 | 1139 → 1139 | |
| B0329+54 nominal, fixed groups | 8.10 → 8.10 | 745 → 746 | 1154 → 1156 | |
| B0329+54 worst, RFI | 1.53 → 1.53 | 741 → 740 | 2608 → 2607 | |
| B0329+54 worst, + calibration | 1.53 → 1.53 | 741 → 740 | 2627 → 2644 | rms/pred 1.24 → 1.76 (without outliers 1.06 → 1.01) |
| B0329+54 worst, + scintillation | 1.53 → 1.53 | 743 → 743 | 2649 → 2666 | rms/pred 1.04 → 1.83 (without outliers 1.05) |
| B0329+54 worst, fixed groups | 1.53 → 1.50 | 739 → 730 | 2636 → 2621 | rms/pred 1.32 → 1.00 |
| J0437 nominal, 4 variants | 0.57 → 0.57–0.60 | 13.0–13.5 µs | 57–62 → 57–61 | 17–18 TOAs |
| J0437 worst, 4 variants | 0.07–0.10 → 0.10 | 12.0–13.2 µs | 115–150 → 132–149 | 2–3 TOAs: scatter only |

Reading: the current profiles leave the budgets unchanged (B0329+54 within 2 %); realistic RFI costs ~21 % of the
TOAs (= (×0.895 SNR)²); the calibration brings χ² 1.07 → 1.00 at no cost; scintillation does not help B0329+54 (7 MHz
scintles average over 128 channels).

### 7.4 Block D: from TOAs to a position (21–23 Oct)

**A fixed site 100 km east, B0329+54 alone, 30 days from 52° N (runScenario motion, Claude's runs; navFit with averaged
rows by `expNavFit`, Jasper's run 23 Oct: every number as logged; `2026-10-20_blockC.md`, "Fixed-site reruns"):**

| Case | good TOAs | east (truth 100 km) | radial (truth 0) | polar, calibrated (truth 0) | Predict |
|---|---|---|---|---|---|
| nominal, perfect clock | 302 | 36.5 ± 29.6 km | +9.9 ± 37.2 km | −27.0 ± 16.7 km | 29.4 km |
| nominal, SDR clock tracked daily | 300 | 35.1 ± 29.7 km | – | – | – |
| worst, perfect clock | 59 | 82.2 ± 110.3 km | −123.8 ± 127.0 km | – | 109.1 km |

The nominal east value is 2.1σ low: one noise draw (1000 km with the same seeds: 947.2 ± 29.8 km; 100 days: 80.3 ± 16.4
km, days 31–100 alone 99.9 ± 19.7, the 4.9σ detection; the 100-day fit used point rows). The worst-case precision is
**±110 km** with averaged rows (±71 / ±82 km in the point-row runs, superseded; `2026-10-22_handover-D.md`, "Closed").
No motion = 299 good TOAs: the motion costs no TOAs.

**The SDR clock (crystal noise, true rate −1.17e-6; Claude's runs):** tracked daily: 300 TOAs, the unestimated clock
per week 151–855 µs rms (days 1–3 the port calibration ~1.05–1.29 ms), harmless for B0329+54's 6.6 ms pulse, too much
for J0437's 0.14 ms; not tracked: 213 TOAs (longer groups, T0 at the predicted phase lower), the clock drifting to
−6.65 ms (`2026-10-20_blockC.md`, "D4b results").

**Which pulsars help (`expNavPlan`, navFit 'Predict' on real passes from 52° N, nominal flux; Claude's run 22 Oct,
Jasper's run 23 Oct: every number as logged):**

| Set | 30 d east / radial / polar (cal) | polar, crystal clock | 100 d east / radial / polar | polar, crystal |
|---|---|---|---|---|
| B0329+54 alone | 29.6 / 34.1 / 16.3 km | 63.7 km | 16.2 / 18.7 / 8.9 km | 63.6 km |
| + B0950+08 | 28.6 / 28.9 / 16.0 | 49.1 | 15.8 / 15.7 / 8.8 | 34.3 |
| + B0950+08, B1642−03, B1929+10 | 28.2 / 26.3 / 15.9 | 39.8 | 15.4 / 13.7 / 8.7 | 23.7 |

Clock one day ahead 442–453 µs ("self") and 391–416 µs ("calibrated") in every set; the three without B0329+54: east
93 km, polar 297 km (30 d). Worst flux, 30 d:
B0950+08 4 TOAs, B1642−03 and B1929+10 none. → Extra pulsars add little to the 2-D position; their gain is the polar
component with a real clock (`2026-10-20_blockC.md`, D4c-0).

**The ship (runShip, 14 days, B0329+54 + B0950+08, SDR clock; Claude's runs):** nominal flux, 8 seeds × {self,
calibrated}, pulls at days 3, 7, 10, 14 (real / ideal twin): calibrated east 0.86 / 0.81, north 0.84 / 0.81; self east
0.80 / 0.86, north 1.27 / 0.67 (north worse than the twin in 4 of 8 ships: open, parked); median 2-D rms track error:
dead reckoning 379 km (644 km at day 14), self 102 km, calibrated 73 km (`2026-10-22_handover-D.md`). **Worst flux**
(22 Oct evening; `2026-10-22_handover-E.md`, update): median 2-D rms dead reckoning 372 km (end 644), self 358 (622),
calibrated 298 (499) km; B0329+54 gives 18–23 TOAs instead of ~115, B0950+08 1–3 → at the design point B0329+54 +
B0950+08 do not navigate a ship from 52° N. Jasper's run 23 Oct of seed 1, worst flux, calibrated: all 14 daily lines
identical; east 414.2, north 182.6 km (DR 355.1), stated 155.0 / 142.1 km, pulls rms 4.23 / 3.37; twin 259.9 / 40.2 km.

### 7.5 The exact Earth (D5, 22 Oct; testDelayModel 10–11, testLoadEphemeris; Jasper's runs 22 Oct)

| Check | Result |
|---|---|
| DE440 vs JPL Horizons, the geocentre at three epochs | 4.5 cm, 1.1e-7 m/s |
| a 52° N 5° E site with precession and nutation, 2026-03-01 00:00 / 06:00 TT | 28 m and 30 m (UT1 − UTC left out); 16.0 / 13.2 km without them |
| TDB − TT from DE440 vs the USNO series, 2000–2050 | rms 2.25 µs, max 7.07 µs (the analytic two terms: rms 16.5 µs) |
| the analytic Earth orbit vs DE440 | Earth–Sun within 15,465 km; Earth–SSB up to 3.2e5 km (Uranus, Neptune left out); a 100 km offset measured the same to 2.1e-12 s |

### 7.6 Validation status, 22–23 Oct

- **Jasper's run 22 Oct (~10:00–11:20):** runAllTests 22 of 22 (8.3 min) and runAllTests("testRFIChain") (65.3 min);
  every number identical to Claude's runs → validated the D1–D3 tests, testSimulateFold 16, testRFIModel 6,
  testDetectRFI 4, testGeneratePulsarSignal 7, testChannelTOA 7, testRFIChain (new code). Afternoon: testNavFit,
  testNavFilter (incl. check 6, tSub checks 11 / 7), testDelayModel (11), testLoadEphemeris (5): all passed
  (`2026-10-20_blockC.md`).
- **Validation run on the frozen commit 171a716 (Claude's run, 21–22 Oct, Jasper's MATLAB down):** 8 steps, all as
  expected (16 / 16 tests; main identical; expSimVsChain after a full-band main run; testRFIChain old code: the two
  diagnosed failures; runRFITest calibration pass; runScenario 20 cases).
- **Jasper's runs 23 Oct (`2026-10-23_review-C-D.md`):** runAllTests **25 of 25** (9.6 min; slowest testOptimalTOA
  141 s, testDetectRFI 123 s, testBlankingWeights 114 s, testSimulateFold 53 s, testNavFit 41 s); expNavFit,
  expNavPlan, expSimVsChain, expSimRFI (after the restoreDir fix), expComponentsChain, runShip worst flux seed 1:
  all reproduce → validated; testFoldPredictor 6 + testSimulateFold (A-1): identical to Claude's run; main.m after
  its fix: identical to 21 Oct (§4).
- Not rerun by Jasper: runShip with the self-calibrated start; runScenario's 30-day motion runs (expNavFit checks the
  fit on their files); the 21 Oct-profile reruns R1, R2 (Claude's runs). Nothing automatic runs main.m (§10 item 15).

---

## 8. Bugs found and fixed (lessons)

1. **Old dispersion kernel had the wrong sign**: τ(f) was put into the phase
   (exp(−i2πf·τ(f))), giving group delay −τ(f) (low frequencies arrived *earlier*),
   plus wrap-around inside the kernel. Hidden because the old inverse conjugated the
   same kernel (round trip still worked). Fix: standard chirp with correct group delay.
2. **fftshift offset**: the old causal mode added a bulk delay of Nfft/2 samples
   (8.4 ms) depending on kernel length; the "centered" mode was off by one sample.
3. **Hann window on the chirp** attenuated the low end of the band (time ↔ frequency
   mapping in a chirp). Fix: band-limit in frequency with raised-cosine edges, no time
   window.
4. **Out-of-band content** received the dispersive phase and wrapped in time. Fix:
   H = 0 outside the band.
5. **IQ low-pass group delay** (256 ns) was not removed. Fix: odd-length filter, delay
   removed exactly.
6. **IQ amplitude** halved (no factor 2). Fix: complex-envelope convention.
7. **Oversized blocks** (1e8–1e9 samples, ~10–30 GB). Fix: automatic block sizing.
8. **Missing covariance** of neighbouring phase bins (linear assignment) in fold
   uncertainties. Fix: `weightX`.
9. Main: `generate_new_data = false` crashed (info structs missing) → `loadInfo`;
   `mode` shadowed MATLAB's `mode()` → `detMode`; `run` shadowed `run()` → `runStage`;
   `fs = 500e9` typo → `500e6`.
10. **GNSS (`'bpsk'`) RFI crashed on first use** (5 Oct): `vals(sub2ind(...))` returns a
    column when `vals` has one column (one 65,536-chip chunk per 1 ms block, the normal
    case: chunks last 64 ms for L1, 6.4 ms for L2), because indexing a vector keeps the
    vector's orientation; `chips .* cos(...)` then expanded to 4e6 × 4e6. Fix:
    `reshape(..., size(nAbs))`. Lesson: code marked [written] is untested; NumPy ports
    cannot catch MATLAB indexing-shape bugs; test each branch once.
11. **Test scripts leaked state through the base workspace** (6 Oct, Jasper's runs of
    the unit tests one after another): `testDedisperseChannels` / `testDetectChannels`
    did `oldDir = cd(root); restoreDir = onCleanup(@() cd(oldDir))` as *scripts*; the
    next test's assignment to `restoreDir` destroyed the previous object, whose cleanup
    then ran at once and switched back to `tests/` → "Unrecognized function or variable
    'pipelineParams'". Claude's runs used a fresh MATLAB per test and never saw it. Fix:
    all tests are functions (own workspace; cleanup when the test ends; `run(...)`
    unchanged). Lessons: run tests the way Jasper does (several in one session); never
    run two test sessions at once — they share the files in `data/chan/` (an
    overlapping run gave garbage: noise 72× the radiometer value). Since 13 Oct (review
    item 3) the tests share `data/test/chan/` instead; the rule stands, but `main.m` at
    the same time is now safe (it does not touch `data/test/`).

*(Added 23 Oct 2026, from the logs of 20–23 Oct.)*

12. **main.m stopped after the IQ stage from 21 to 23 Oct** ("Unrecognized function or variable
    'profileComponents'" in `main>checkConsistency`): commit `95a93bc` (21 Oct) added `profileComponents` to the
    `checkSkyFiles` call inside main's *local function*, which does not see the script's variables; runMonteCarlo and
    runRFITest make the call at script level and were fine. Not noticed because `runAllTests` does not run main.m.
    Fix 23 Oct: passed as an input; Jasper's run identical to 21 Oct (`2026-10-23_review-C-D.md`). Lesson: a driver
    change is only seen when someone runs the driver (open, §10 item 15).
13. **mergeSubints tagged merged predictor folds with the f0 model** (review item A-1): off by ≈ (v·n̂/c)·t, 0.3 s per
    hour of recording for B0329+54; no current result affected (every merged fold came from simulateFold or the chain
    without a predictor). Fix 23 Oct: tRef from the member sub-int that holds turnRef; testFoldPredictor 6 (§5.25).
14. **The experiment scripts leaked `restoreDir` through the base workspace** (23 Oct: expSimRFI stopped after
    expSimVsChain, "Unrecognized function or variable 'pipelineParams'"): the same mechanism as #11, which made the
    *tests* functions; the `exp*` scripts kept the pattern. Fix: `clear restoreDir` before `cd(root)` in expSimVsChain,
    expSimRFI, expComponentsChain; checked by expComponentsChain running with a leftover in the workspace.
15. **runShip's merged TOAs tagged between their data** (22 Oct): mergeSubints tags a group at its middle turn; a
    B0950+08 TOA spanning two passes a day apart was tagged near anti-transit, where the daily position signal has the
    opposite sign, and the bookkeeping was evaluated there too → B0950+08's TOAs carried none of the position signal.
    Fix: per-sub-int bookkeeping and `sideTag` (runShip, runScenario), then navFit / navFilter rows averaged over the
    sub-ints (`tSub`). The first diagnosis ("straddling" the evening update) was too small to explain it
    (`2026-10-20_blockC.md`, "runShip bug: the real cause").
16. **navFilter's first velocity state in ECEF** (22 Oct): over 35° of longitude a constant east current got a 37 %
    vertical part, which the height constraint forbade → east pulls 31; fixed with states in the local frame of the
    DR track. Also the smoother gain divided by covariances spanning 15 orders → solved on a correlation matrix.
17. **foldProfile 'Predictor' clamped tRef to the span** (21 Oct, found by testFoldPredictor): a partial last
    sub-int was 0.39 turns off; now the phase continues linearly with the edge frequency.
18. **makePredictor's true-time origin computed as one absolute number** (21 Oct, found by trueResiduals check 7):
    a 7 ns constant phase error (rounding ~6e-8 s); fixed with the exact difference first.
19. **Two runs in one temp folder** (20 Oct): a smoke run of testRFIChain overwrote the running full run's
    `p_zero.dat` ("Unexpected end of p_zero.dat"), twice; testRFIChain, testRFIModel and testDetectRFI now make their
    own folder per run (`tempname`).
20. **simulateFold's info lacked fields foldProfile had gained** (`channelNoise` 20 Oct, `predictor` 21 Oct):
    testSimulateFold 1 checks that the field names match and failed (Jasper's run 20 Oct; Claude's regression run
    21 Oct); fixed both times by adding the
    field. Lesson: a change to foldProfile's info needs the same change in simulateFold.
21. **detectRFI's first per-channel version took the pass-2 baseline without the pass-1 flags** (21 Oct): the
    carrier channels then flagged ~2× at PFA 1e-3 (baseline ~9 % low); fixed before commit (§5.20).
22. **Docs formula:** formulas.html's one-pulsar precision lacked 1/cos δ (18.0 km written vs the row's own 31.1 km;
    fixed 23 Oct). The notes' §6 now has the corrected row.
23. **applyInverseDispersion's leakage check in single precision** (27 Oct, found by testApplyInverseDispersion
    check 6): `sum(abs(h).^2)` and 1 − inside/E in single resolve only 6e-8, so `info.leakage` was 0 or a multiple
    of 6e-8 (1.79e-7) instead of ~1.2e-12, and could not tell a good guard from a marginal one. Fix: the two sums
    in double; output bit-identical. Lesson: a diagnostic computed in the data's precision can hide in its noise.
24. **navFit's robust fit returned NaN for one far outlier** (24 Nov, found when a clock's wander was fitted without the
    clock model): `gamma = core ./ (core + wide)` is 0/0 once a TOA lies more than about 38.6 k σ from the fit (154σ for
    k = 4), because both exponentials underflow; one NaN weight makes the whole solution NaN, with only MATLAB's
    "matrix is singular" warning. Fix: a non-finite gamma becomes 0, the wide component (one line; testNavFit checks 1–11
    print identically; new check 12: one TOA 150, 160 and 500σ off). Not fixed: such a TOA still pulls with weight 1/k²,
    0.5 of the east error at 150σ and 1.9 at 500σ for one TOA in 300 (FM-26: a gate). Lesson: a ratio of two small
    probabilities needs its far tail checked; a false TOA at a random phase (up to 500σ) or a clock step is exactly there.

---

## 9. Known limitations and modelling gaps

- **Processing assumptions not checked**: DM correctness (a wrong DM leaves a residual
  sweep), fRef convention vs TOA definition (constant offset), receiver sideband /
  spectral inversion (assumed f_RF = fLO + f_bb), true fs (trusted via info chaining).
- **Ionosphere (noted 8 Oct 2026, Jasper: "we maybe need to take care of ionosphere
  effects as well"; not yet assessed in detail).** Not modelled. (1) Dispersive delay,
  same 1/f² law as interstellar dispersion: Δt = 40.3·TEC/(c·f²) ≈ 0.69 ns per TECU at
  1.4 GHz (1 TECU = 1e16 el/m² ≡ 3.2e-7 pc cm⁻³ of DM); TEC ~5–100 TECU → ~3–70 ns,
  varying with time of day, solar activity, elevation and site. Small against today's
  µs TOAs, but ns-level for navigation (1 ns ≈ 30 cm) and time-variable over a long fold;
  chromatic, so sub-band TOAs (DM fit) or GNSS TEC maps (e.g. IGS) could correct it.
  (2) Faraday rotation of the (partly linearly polarized) pulsar signal: with a single
  linear polarization (§9 Receiver) the received fraction changes with TEC × B∥ → profile
  amplitude / shape changes over a fold. (3) Ionospheric scintillation at L-band
  (equatorial and high-latitude sites): fading of signal amplitude. (4) Refraction: small
  apparent source-position shift. To do: size each effect for the target hardware and
  site, decide what the simulator and the processing must include (likely block D or
  later). (23 Oct: not in block D; it is in the sub-µs list of §10 item 13 = step E2 of the revised block E, and for
  real data block F; docs `roadmap.html` open items.)
- **Propagation**: no scattering (irreversible pulse broadening), no DM variations, no
  higher-order frequency terms, no scintillation.
  - DM variations: δDM = 1e-3 pc cm⁻³ shifts TOAs by ≈ 2.1 µs at 1.4 GHz (chromatic;
    needs sub-band TOAs, Block 2).
  - Scintillation/scattering (multipath; Δν_d ≈ 1/(2π·τ_d)). Empirical τ_d (Bhat et al.
    2004, ±1 dex): ≈ 0.4 ns at DM 5, 1.4 GHz → Δν_d ~ 0.1–1 GHz → only a few scintles in
    400 MHz → ~100 % band-averaged flux fading on minutes–hours timescales. Effect on the
    **SNR budget** (fading margin, missed TOAs), not on timing (ns). At DM ≳ 100: τ_d of
    a few µs → time-variable profile distortion = µs-level timing noise; Δν_d ~ 50 kHz,
    little fading. With a DM error or profile evolution, scintillation's random frequency
    weighting turns the chromatic error into TOA jitter.
  - Modelling choice: within a ≤ 1 s voltage simulation diffractive scintillation is
    static → a random frequency gain g(f) (correlation bandwidth Δν_d) multiplied into
    the forward filter, plus optionally an exponential multipath tail (not implemented).
    Long-term fading statistics, Doppler and DM(t) belong at the TOA/SNR level of a later
    mission simulation. A scintillated (or power-law) pulsar spectrum S(f) has signal
    bandwidth (∫S)²/∫S² < the receiver-noise B_n; optimal detection then weights channels
    by pulsar S/N (`detectPower` `NChan` > 1).
- **Realistic SNR regime**: −5 dB is a bright pulsar on a large dish. Small antenna
  (3 m, T_sys ≈ 30 K, SEFD ≈ 2e4 Jy): ρ ≈ −27 dB (Vela, peak ~40 Jy), ≈ −35 dB (J0437,
  peak ~6 Jy), ≲ −50 dB (typical MSP) → per-pulse SNR ≪ 1, TOAs need minutes–hours of
  folding, where motion, DM(t) and scintillation matter. Phase D should sweep below −30 dB.
  (Since 20 Oct the fast simulator covers this regime: the scenario runs at ρ −45.0 / −48.6 dB (B0329+54) and
  −51.2 / −54.8 dB (J0437), hours to days per TOA, §5.37, §7.3.)
- **Spectrum**: generator is white; real pulsars S ∝ f^α, mean α ≈ −1.6 (factor ≈ 1.6
  across 1.2–1.6 GHz) → pulsar B_n below the noise B_n; combined with profile evolution
  and a DM error this biases wideband TOAs.
- **Receiver**: ideal linear filters, infinite dynamic range; no amplifier compression,
  ADC quantization/clipping (2-bit costs ≈ 12 % SNR), intermodulation, bandpass ripple,
  gain drift; single polarisation (dual pol: √2 in SNR). Ideal I/Q (a digital downconverter):
  no I/Q imbalance (mirror image, −25…−40 dB uncorrected), DC offset / LO leakage, LO phase
  noise; our LO (1.3 GHz) lies inside the band, so a DC spike and imbalance ghosts
  (+f_bb ↔ −f_bb) would land in it (§10 item 11, I3; review 13 Oct).
- **Timing**: no clock jitter/drift, no relative motion (Doppler), single pulsar only.
  Earth's orbital v/c ≈ 1e-4 → ≈ 100 µs phase drift per second at f0 = 100 Hz: the
  navigation signal itself; needs Doppler terms in the fold phase model (Block 3).
  **No binary motion of the pulsar** (13 Oct, `2026-10-13_deep-analysis.md` §14): J0437
  (x = 3.37 lt-s, P_b = 5.74 d) moves its arrival time by ~3 s per 20 h fold (0.15 s/h), against
  a fold budget of W50/10 ≈ 14 µs; J2145−0750 and J1713+0747 are binaries too. The phase
  predictor (D) needs a binary model (ELL1 suffices for J0437 at µs), and tests of D need
  binary motion in the simulator. **Position prior**: δr gives ≤ δr/c, varying daily; J0437's
  fold needs ≲ 4 km, normal pulsars ~100 km. **First fix** (§15, §17; scenario numbers, no
  timing noise): ~300 km from 30° S after 184 h on source worst case (~2–3 weeks of calendar
  time), ~1500 km from 52° N.
  **Superseded by block D (21–22 Oct; `2026-10-22_handover-D.md`):** clock drift and wander (makeClock, the clock in
  navFit / navFilter), relative motion (delayModel, makePredictor + foldProfile 'Predictor', trueResiduals) and
  several pulsars (runShip two in simultaneous beams; navFit and navFilter any number) are modelled; the voltage
  chain still simulates one pulsar with a fixed period. The "~1500 km from 52° N" estimate is replaced by the
  simulations: B0329+54 alone finds a fixed site to ±31 km per equatorial component in 30 days at nominal flux,
  ±110 km at worst flux (§7.4). The 30° S estimate still uses J0437's catalogue hours per TOA (3.9 / 21 h); the
  simulation with its measured profile needs ~16 / 82–95 h (§7.3; review 22 Oct docs check: ~245–260 h / 46 h for the
  four-pulsar fix). The binary orbit is parked (J0437 never rises at 52° N).
- **Pulse**: stable Gaussian profile, no pulse-to-pulse jitter (a noise floor for bright
  MSPs, not in the low-SNR regime), no profile evolution with frequency, no polarisation. Gaussian-specific places to revisit for real data or other
  shapes: `ephem.profileFWHM` (→ template per pulsar), the generator and
  `expectedPowerModel` profile, the 1 %-of-peak on-pulse threshold in `estimateTOA`.
  (20–21 Oct: multi-component profiles in `gaussianTemplate`, `foldToTOA`, `simulateFold` 'Components' and the
  generator 'Components' (§5.1); `ephem.profileFWHM` takes the component matrix; B0329+54 five components at 1410 MHz,
  J0437 eight fitted to the Parkes 1369 MHz profile. Still single-Gaussian: `expectedPowerModel`. Not modelled:
  B0329+54's abnormal mode, ~15 % of the time.)
- **Estimator**: FFTFIT not optimal under self-noise (1.5× at +10 dB, 2.4× at +20 dB;
  §7 phase D); weighted (radiometer-model) fit not implemented. Below SNR ≈ 10 per
  sub-int TOAs have outliers; the good-TOA definition (detected + χ² ok, §5.13) removes
  them (§7 phase E). Detection P_FA validated down to 1e-2…1e-3 (900 H0 profiles, §7);
  smaller P_FA (e.g. 1e-6 for navigation) only by extrapolating Gaussian / Rice tails.
  **Not for every template (20–22 Oct):** with B0329+54's five components, TOAs just above the grouping threshold
  (SNR 7.1–8.1) form a heavy tail that the good-TOA rule does not remove: 1.94 % beyond 3σ (Gaussian 0.27 %), ~0.5 %
  one core width off (5–9σ), χ² cannot see them; with fixed groups below SNR ~5.7 a true jump to the template's side
  peak (z −19.3). Handled by navFit's / navFilter's robust mixture (ε 0.02, k 4), not by the TOA rule (§5.35, §7.3;
  `2026-10-20_blockC.md`). The threshold itself is SNR ≥ 6–7 (§7), not ≈ 10 as written above.
- **Edges**: last ~6.3 ms of each file not fully supported; partial first/last turns
  skipped (`MinCoverage` = 1). (At the default DM 25 since 20 Oct: the last ~31.5 ms, hence L = 0.2 s.)
- **Scale**: single-FFT coherent dedispersion becomes memory-limited for large DM
  (e.g. DM ≈ 71 → ~90 ms sweep); channelized (filterbank) dedispersion needed.
  Target DMs go up to ~100 → see §10 item 5 (memory-efficient FFT / alternatives).
- **Noise model in narrow channels (found 6 Oct 2026, §5.16)**: the radiometer model
  var = m²/(B·dt) per time bin with independent time bins assumes B·dt ≫ 1. In a
  3.125 MHz channel the detected power has a correlation time ~1/B_ch ≈ 0.33 µs: with
  0.96 µs bins the time-bin variance is 0.888 of m²/(B·dt) and neighbouring bins
  correlate (+0.052), measured 0.884 / 0.054. The two nearly cancel within a phase bin
  (predicted phase-bin variance 0.987 of the model at 10 ms / 2048 bins; more for
  shorter phase bins, e.g. J0437 at 2.8 µs). Full band: B·dt ≈ 400, no effect. Effect:
  error bars and P_FA slightly conservative. Fix with the weight plumbing (§10 item 1):
  include the time-bin autocovariance (known from the channel spectrum) in the fold
  noise model. **Fold part done 7 Oct 2026 (A1a, §5.7 `NoiseCoeffs`; measured fold
  noise matches).** `estimateTOA` (A2a, §5.8) and `detectPulsar`
  (A2b, §5.13) done 7 Oct: all lags, channels combined; the H0 noise ratio on the channel
  path is 0.997 ± 0.006 (old summed path 0.984).
- **Blanking: channel-input spectrum (7 Oct 2026, A3a, §5.18).** The mean W uses the
  true channel spectrum (fixed 7 Oct: the white-input form is off by ~1 % for nearly
  empty bins, ≤ 0.07 % for W ≥ 0.1). V and X still use white input (error bars only;
  within 1–2 % in heavily blanked bins; exact V, X would need ~20× the FFTs). An earlier
  note of a "~4 % deficit" at W < 1e-2 was over-stated: with the honest channel-scatter
  σ the measured value is −4 ± 4 % (bins inside a blank share their data, so bin-based
  errors were too small). Weak-signal context: the pulsar is ~4e-6 of the baseline
  (−54 dB), so any PHASE-DEPENDENT mean error from blanking must be ≪ 4e-6 of the
  baseline; phase-uniform errors only shift the baseline (harmless). Blanking is
  phase-dependent only if locked to the pulsar's barycentric phase (topocentric RFI
  drifts against it with Doppler). Remaining known limits of the mean: R_x cut at
  |R| < 1e-9; Gaussian, stationary input (the pulse modulates the power on 0.5 ms).
  Lags beyond Lmax (review 16 Oct, BW1): only X(1..Lmax = 7) is stored, the lag range of the
  unblanked channel (0.16 % of a long sum beyond it). Near a blank the dedispersion chirp no
  longer cancels at long lags: median 0.4–0.7 % of a bin's long-sum variance lies beyond lag 7,
  up to 1.3–1.6 % for bins with W ≥ 0.1 next to a 200-sample blank (Python check with the
  channel filter, bottom and top channel, blanks of 4–200 samples). Error bars only, same order
  as the white V, X above; consistent with `testBlankingWeights` test 3 (noise within ≤ 1.6σ).
- **Exclusion rule drops whole channels; equal channel weights (7 Oct 2026, A3a).** A
  channel with one empty phase bin in a sub-int is left out of it (no dips): with 1-turn
  sub-ints the 100 µs blanks in channels 110–115 removed them everywhere (more data lost
  than blanked). FFTFIT weights all bins and channels equally, so nearly empty bins
  (valid fraction ≪ 1, huge variance) add much noise (error bars honest, estimator not
  optimal). **Addressed 7 Oct (A2c-1, §5.8): `'Weighting', 'optimal'`** (weighted
  multi-channel fit, own a_c, common b·s_c and τ, weights 1/var; no exclusion; Monte
  Carlo: unbiased, honest, scatter 0.955–0.963 of 'equal' with light blanking).
  `detectPulsar` 'optimal' too (A2c-2, 8 Oct, §5.13).
- **RFI excision limits (8 Oct 2026, B2–B5, §5.20).** (a) Blanking is data-dependent:
  it removes the highest samples, so the kept noise is slightly truncated; with ~1e-4 of
  clean data flagged this is phase-uniform and negligible at weak SNR, but at −5 dB the
  pulsar triggers flags on-pulse (9e-4 vs 4.5e-5) → pulse amplitude −0.4 % (symmetric, no
  TOA shift). Brighter than −5 dB the pulse blanks itself (from 0 dB 10 % of the peak windows,
  almost all from +5 dB; noise-free: every on-pulse window), so amplitude, SNR and χ² are wrong;
  `main` warns since 14 Oct (§5.20). (b) Radar leftover after excision (energy, all channels): ≈ 0.16 % with
  instant edges (sinc sidelobes over tens of MHz), 0.010 % with the realistic 0.1 µs edges
  (default since B5a; within ±5 MHz, below threshold per channel), ~0 (< 1e-6) with the
  frequency guard ±7 (default since B5b-2). Unlocked: phase-uniform noise. Locked to the
  pulsar (B5b, §7): per-sample threshold excision alone leaves 1 µs bias at −24 dB,
  ~150 µs at −54 dB (below-threshold sidelobes in channels a few away); with the frequency
  guard ±7 1 µs at −51 dB, 2 µs at −54 dB (±5: −46 dB, 6.4 µs). Fixed-width guard, not scaled with the event's strength (sidelobe
  reach ∝ S^(1/6) for 1/f⁶); no help for instant-edge emitters (far-channel plateau).
  Remaining remedies: periodic mask (B6), Doppler decorrelation (D). Rotating radar
  (B5c): sidelobe pulses at −35 dB are mostly missed per pulse (39.5 % caught, 61 % of
  their energy missed) and dominate a rotating radar's leftover → periodic mask (B6):
  with it (`periodicMask`; off by default since 9 Oct) a locked radar seen only through −35 dB sidelobes leaves
  1.2e-10 of the baseline (bias 0.001 µs at −54 dB), a locked main-beam radar 0.41 µs at
  −54 dB. periodicRFI v1: fixed PRF only (staggered PRF unfitted, reported), short files
  (all pulse pairs; one mask row per pulse and channel), needs ≥ 6 detected pulses of an
  emitter in the same data. The 0.1 µs rise
  time is an assumption (check against ITU masks). (c) In channels dominated by a carrier
  or GNSS signal the baseline is 7–47× the noise, so impulses there are not caught (those
  channels have little weight). (d) Windows ≤ 16 samples (3.8 µs): weak bursts longer
  than that are found only if they exceed the 16-sample threshold (2.69×); no spectral
  kurtosis, no whole-channel flags, no periodicity search (B6 if needed). (e) Noise-like
  RFI (LTE / OFDM) is undetectable by any power or kurtosis test: it is extra noise in
  its channels, handled by the 'optimal' weighting.
- **Flat spectrum within a channel assumed (8 Oct 2026, B5d).** detectRFI's thresholds and
  the fold's V, X assume each channel's noise spectrum is the channelizer's (flat). A
  channel only partly covered by wideband RFI (the band edges of an LTE carrier) violates
  this: false flags (540 vs ~3 windows) and detected-bin noise above the model (red. χ²
  1.04 at LTE 0 dB). Possible remedies: per-channel noise calibrated on the data
  (measured off-pulse variance per channel → scales V, X and the weights), per-channel
  thresholds from the measured spectrum, or flagging such edge channels whole.
  Quantified 9 Oct (B5e, §7): χ² counts every channel equally, but the TOA error depends on
  the fit's weights F = 1/L², which are small where the RFI is: error bars too small by
  √(Σ F r / Σ F). Per channel F(r − 1) = f(1 − f)R²/(1 + fR)⁴, largest at R = 1/f (RFI power =
  the channel's noise): (1 − f)/(16 f). Worst case = narrow noise-like carriers about as strong
  as their channel's noise. Measured: LTE 0 dB 0.08 %; realistic scenario 0.39 %; with ten
  narrow Inmarsat-like carriers χ² 1.22, error bars 3.4 % too small (matters for navigation).
  **Remedies built 20–21 Oct (`2026-10-20_blockC.md`):** (1) the per-channel noise calibration as an option, off by
  default: `rfiProfile` 'OnPulse' on the observation's off-pulse bins → `foldProfile` 'ChannelNoise', switched by
  `processIQ` `proc.noiseCal` (pipelineParams `noiseCal = false`); on the chain χ² 1.07 → 1.00 (realistic) and 1.24 →
  0.99 (narrow Inmarsat), §7.2; in the simulator 'ObserverNoise' 'measured' (scenario 'rfiCal' variants); (2) per-channel
  detectRFI thresholds, default since 21 Oct (§5.20): they remove the false flags in partly covered channels. The
  flat-channel observer (calibration off) keeps the χ² excess: 1.0778 (realistic) and 1.3026 (narrow) in expSimRFI part
  2 with the 21 Oct profiles; its error bars honest in the realistic case (rms/pred 0.958 ± 0.035) and ~8 % too small
  with narrow carriers (1.083) (§7.2).
- **periodicRFI accepts false emitters when detections are dense (9 Oct 2026, B5e).** In the
  realistic scenario (§7) the lopsided channels produce hundreds of false flags each.
  periodicRFI then fitted 14108.5 Hz (70.88 µs = 2/29 of radar 1's period: every second radar
  sidelobe pulse on the grid, random flags fill in; 67 of 707, logChance −19.9) and
  14467.6 Hz (69.12 µs = exactly 288 channel samples: 86 of 2240 dense flags, 138 at the
  best phase where q predicts 70: confirmed, detectRFI's window steps put all pulse times on a
  4-sample grid, so the chance is (2·floor(TimeTol/4) + 1)·4/P = 12/P, not (2 TimeTol + 1)/P = 9/P) and blanked every predicted pulse (3.8–9.6 µs every ~70 µs) in channels
  22–121: 29–32 % of the data. Radar 1 itself (973 Hz) is not found: with ~7000 flags/s in
  its group the candidate gaps (next 3 pulses) are random flags. Causes: the significance
  test assumes sparse, uniformly random pulse times; no plausibility check (duty 3–14 %,
  PRF 14 kHz accepted; PeriodRange up to 20 kHz; false emitters had 4.7–5.9 % of their predicted
  pulses detected, real ones ≥ 40 %). **Periodic mask default off since 9 Oct (Jasper).** Fix
  designed, not implemented (grid-aware chance; minimum fraction of predicted pulses detected;
  candidates from strong pulses): `2026-10-09_handover-B-closed.md`; additions P1 (test cases),
  P2 (pair fits by construction) and P3 (groups chain across channels: the 9 Oct group spanned
  channels 29–94) in §10 item 11 (review 15–16 Oct). The per-channel calibration
  also removes the dense false flags. (Correction 23 Oct: the noise calibration changes the fold's noise model, not
  the flags; the dense false flags are what detectRFI's per-channel thresholds remove, default since 21 Oct, §5.20.
  runRFITest cases 14–15 have not been rerun with them, so whether the false emitters are gone is not measured; docs
  `limits.html`.)
- **Excision chain on long files (12 Oct 2026).** `channelizeIQ`, `blankChannels`,
  `dedisperseChannels`, `detectChannels` and `foldProfile` stream (memory set by the block size).
  Three excision stages do not: `detectRFI` reads each channel file whole (`readPower`; ~240 GB
  per channel for 1 h), `periodicRFI` uses all events and pulse pairs at once (short files only,
  §5.21), `blankingWeights` processes each blanked channel whole and holds the weight array
  (4.8 GB at L = 1 s: above its 4 GB default `MaxMemoryGB`, so L = 1 s fails on the channel path
  with excision unless it is raised). Fine for the 0.1 s simulations and for C (profile level);
  needed for real data or voltage simulations of seconds and more. Design for `blankingWeights`
  (§5.18): time blocks with an overlap of the filter reach, exact. `detectRFI`: blocks with an
  overlap of the longest window + guard. `periodicRFI`: sliding time window. Planned as one piece
  of work ("excision for long data"), when real data is close.
- **Covariance between consecutive sub-int profiles not stored (7 Oct 2026, A1a).** With
  correlated time bins (narrow channels) the last time bins of one sub-int correlate
  with the first of the next. Only the 2–3 phase bins at the sub-int boundary (phase 0.5,
  off-pulse) are affected, by ~1–4 % of their variance; consumers treat sub-ints as
  independent, and the total fold (sum over sub-ints) misses the same small terms.
  Negligible for TOAs (template derivative ≈ 0 there) and χ² / detection (~1e-5).

*(Added 23 Oct 2026: limits of blocks C and D. Docs `limits.html`, `simulator.html#limits`, `navigation.html`.)*

- **Fast simulator: what it assumes (block C; simulateFold.m:129–161, 181–184; `2026-10-20_blockC.md`).** Gaussian
  folds with the observer's noise model (so its pulls of 1 show consistency, not realism: at high ρ the chain gives
  rms/pred 1.04–1.06 from its exact taper coefficients and the pulsar's own noise, the simulator ~1.00: ~5 % optimistic
  at high SNR, fine in the weak regime; review T2-3). Sub-ints independent. RFI (C4b): stationary, correlations only
  over the measured lags, blanking spread evenly over pulse phase and independent of the data (the chain's
  data-dependent blanking made blanked bins +4–9 % noisier before the per-channel thresholds), RFI independent in the
  two polarizations (S2-4). At −5 dB the simulator's SNR is ~0.5 % high (the chain's excision clips pulse peaks).
  Scintillation: Gaussian ACFs, no refractive variation (S2-5: may understate long fades). The phase offset is constant
  within a sub-int (a drift warning in runScenario above 5 % of the FWHM). Not in the simulator (parked at the close
  of block C, 22 Oct): the time structure of rotating radars (C3d), refractive scintillation, excision of bright
  pulses, RFI locked to the pulsar's period, merging identical channels for very long runs.
- **Analytic Earth in the simulations (block D).** The default orbit is up to 3.2e5 km off the SSB (Roemer of B0329+54
  off by up to 0.66 s); truth and observer share it, so it cancels in every simulation; real data must use 'Ephemeris'
  (DE440, §5.30–5.31). Likewise every term missing from `delayModel` is missing on both sides and no run shows its
  effect (§10 item 13).
- **The clock model (block D).** The only noisy preset is the paper's 3e-11 crystal, steadier than a stock SDR TCXO
  (0.65 against ~3.6 µs per hour, a log estimate); the real oscillator is not characterized (measure on the device);
  navFit / navFilter leave the flicker term out (right for the crystal only); ADC aperture jitter is left out
  (handover-E, update; docs `limits.html`: 1 ps adds ~1e-4 of the input power as noise) → step E5.
- **Parked at the close of block D (22 Oct; `2026-10-22_handover-D.md`, "Parked"; §10 item 14):** J0437's binary orbit;
  real ship and probe trajectories; the Earth's real axis in navFit / navFilter rows (< ~6 km); the clock's wander inside
  a long TOA (testNavFilter 7 north pulls 1.19); stored profiles shifted instead of refolded (needed for MSPs); UT1 − UTC
  and polar motion; a probe's own clock; the current as a Gauss–Markov state; the self-calibrated ship's north error;
  a one-pass robust filter. Since 23 Oct navFilter and runShip as a whole are parked (§11).

---

## 10. Open items / immediate next steps

*(Tidied 6 Oct 2026: open items first, then deferred, then a short done list with
pointers; details of finished work are in §7 and the session logs.)*

**Status 23 Oct 2026 (added in the catch-up; the status paragraphs below are history).** Blocks A–D closed: A 8 Oct,
B 9 Oct, C 22 Oct afternoon (parked items §9), D 22 Oct evening (handover `logs/2026-10-22_handover-D.md`; item 14
below). The processing boundary `processIQ` / `foldToTOA` done 19 Oct (item 7). Block E revised on 23 Oct toward one
endpoint, a fixed position in the Netherlands from several pulsars (§11; handover `logs/2026-10-22_handover-E.md`,
read its late-evening update first); block F (real recordings through the same code) added 22 Oct. Now: the review of
C and D (E0; `logs/2026-10-22_review-C-D.md`, `logs/2026-10-23_review-C-D.md`; parts 2–3 done, observations in item
15), then a review week before E1. All 25 unit tests pass in Jasper's run of 23 Oct (§7.6); since 27 Oct there are 31,
each validated in Jasper's runs of that day.

**Status 8 Oct 2026: block A complete** (validated, committed `27b2367`; `main.m` runs the
channel path by default). Handover recap of 7–8 Oct: `logs/2026-10-08_overview.md`.
**Week of 12 Oct: review week (understand and refine the whole pipeline, stage by stage; C not
started): `logs/2026-10-12_handover-review-week.md`.** **Block B closed 9 Oct: `logs/2026-10-09_handover-B-closed.md`** (state, open items with ready
designs, periodic mask default off, pending runs). Earlier handover:
**`logs/2026-10-08_handover-B.md`** (state of block B,
the open decision "measure first or fix first", pending runs, how to run, conventions).
**Status 8 Oct 2026 (later): B1–B4 done** (log `2026-10-08_excision.md`): B1
`blankChannels` (§5.19) and B2 `detectRFI` (§5.20) validated (Jasper's runs); B3 excision
in `main.m` (default `excision = true`, Jasper) validated (Jasper's main run identical);
B4 `runRFITest.m` (§7: constant-envelope RFI harmless on the channel path; radar breaks
it without excision, fully restored with). **B5** realistic L-band scenario (design 8 Oct;
frequencies verified online: GPS L2 1227.6, GLONASS G2 ~1246, BeiDou B3 1268.52, Galileo E6
1278.75, ATC / long-range radar 1215–1400 (pulses ~1 µs, PRF ~1 kHz, 5–6 rpm), LTE band 32
1452–1492/1496 (EU SDL), Inmarsat downlink 1525–1559, BeiDou B1 1561.1, GPS L1 1575.42,
GLONASS G1 ~1598–1606 MHz; 1400–1427 MHz protected). **B5a radar rise time done**
(`RiseTime`, realistic 0.1 µs default; §5.3, §7). **B5b** locked radar done (`runLockedRadar.m`, §7:
excision leaves 1 µs bias at −24 dB, ~150 µs at −54 dB; leftover in channels ~3 away from
the flagged ones). **B5b-2** frequency guard in `detectRFI` done (`FreqGuard`
default 7 (Jasper), `FreqGuardMin` 100; §5.20, §7: 1 µs only below −51 dB). **B5c**
rotating antenna done (`rfiSource` `ScanPeriod` etc., `testRfiGating`, `runRFITest`
cases 8–11; §5.3, §7): sidelobes at −35 dB mostly missed → B6 periodic mask is needed.
**B6** validated 8 Oct (Jasper's run of `testPeriodicRFI`). B6-1/B6-2: `detectRFI` `info.events`, new `periodicRFI` (§5.21):
the −35 dB sidelobe radar found from 42 % of its pulses, then 100 % blanked, energy left
8.8e-6. B6-3: `periodicMask` (default true; false since 9 Oct) / `periodicArgs` in
`pipelineParams`, hook in `main.m` (no RFI: 0 emitters, identical TOAs); `runLockedRadar`
cases 9–12: locked −35 dB sidelobe radar leaves 1.2e-10 (bias 0.001 µs at −54 dB), locked
main beam 0.41 µs at −54 dB (§7). **B5d** `'noise'` type validated 9 Oct (Jasper's run of `testRfiNoise`; §5.3, §7):
LTE undetectable and down-weighted as expected; found: partly covered edge channels break
the flat-spectrum assumption (false flags, χ² 1.04; §9). **B5e** done 9 Oct, validated 12 Oct by a rerun (Jasper chose
"measure first"; log `2026-10-09_B5e.md`; §5.3, §7, §9): `rfiList` / `rfiRealistic` in
`pipelineParams`, `runRFITest` cases 14–15 + per-channel noise check + periodic hook.
Lopsided channels: error bars 0.39 % too small in the realistic scenario, 3.4 % with narrow
Inmarsat-like carriers (χ² 1.22). New: periodicRFI false emitters from dense false flags
blank ~30 % of the data when the periodic mask is on (§9). **Block B closed 9 Oct** (Jasper: "are we not
stuck in a very tiny hole about RFI?" — essentials done, the rest second-order against
estimated RFI): periodic mask default off; periodicRFI fix and per-channel noise calibration
parked with ready designs (`2026-10-09_handover-B-closed.md`). **Next block: C — started 20 Oct
(Jasper; §10 item 3).** Spectral kurtosis /
whole-channel flags only if needed. A3b (multi-seed Monte Carlo with blanking) optional.

**Simple labels (from 6 Oct 2026 evening; recap in `2026-10-06_phase-e.md`):**
A = finish the front end (item 1 below): A1 fold with channels and exact noise (old
"unit 3c"), A2 detection / TOA fit combining channels (3d), A3 fake-blanking test (3e),
A4 switch in `main.m`; B = RFI excision (item 2); C = fast simulator (item 3);
D = barycentric phase prediction (item 4); E = later (several pulsars, navigation
solution, 3×3 array, second polarization). (As built, 23 Oct: D = motion, phase prediction, the clock and the
navigation fit, steps D1–D5, item 14; E = the fixed-site endpoint, steps E0–E6 + E3b, §11; F = real recordings at
the Netherlands site. The 5–6 Oct "phase D / E / F" — SNR sweep, detection, weighted fit — are not these blocks.)
Done so far in A: channelizeIQ,
dedisperseChannels, blanking experiment, detectChannels + powerCovariance (validated);
A1 split (7 Oct) into **A1a** exact noise covariance in the fold (`NoiseCoeffs`, §5.7;
validated, Jasper's run) and **A1b** per-channel data weights
(`DataWeights`: weight file with W, V, X(L) per time bin and channel, §5.7; validated,
Jasper's run). A2a `estimateTOA` combining channels (§5.8; validated, Jasper's
run). A2b `detectPulsar` combining channels (§5.13; validated, Jasper's run).
A3a `blankingWeights` (§5.18) + fold rule "W = 0 adds no power" (§5.7) + mean with the
true channel spectrum: validated 7 Oct (Jasper's run). Open
from A3a (§9): exclusion rule drops whole channels / equal channel weights → A2c
weighted multi-channel fit (agreed 7 Oct): A2c-1 `estimateTOA` 'optimal' validated
(§5.8; Jasper's run); A2c-2 `detectPulsar` 'optimal' validated 8 Oct (§5.13; Jasper's
run). A4 (switch in main.m, `frontEnd` / `weighting` in `pipelineParams`) validated 8 Oct
(main.m run both ways by Claude and by Jasper, identical; default now 'channels', Jasper's
choice) (seed 43): full band unchanged (9 TOAs,
2.880 µs, SNR 93.4); channels 'optimal' 8 TOAs, 2.943 µs, SNR 92.3, red. χ² 1.008, all
detected, noise ratio 0.990, total offset +0.12 ± 0.98 µs (full band −0.21 ± 0.96); per
sub-int differences 0.26σ rms (χ² 12.7 / 8, inside the 99.8 % range). With A4, block A is
complete apart from the optional A3b (multi-seed MC with blanking). Next: B.

**Agreed order (6 Oct 2026, revised the same day: excision before the fast simulator).**
Why (Jasper): real data contains RFI, excision is mandatory, simulations without RFI are
not realistic. Physics: (a) at −54 dB one radar pulse ≈ 80,000 pulsar pulses (5 Oct: one
radar pulse ≈ one pulsar pulse at −5 dB) → even 99.9 % suppression leaves more than the
pulsar → excision must **blank** (weight 0), not subtract; (b) excision acts on voltages
before dedispersion (radar = 2 µs blip there; smeared over the 6–126 ms sweep after) →
the fast simulator (profile level) can only reproduce its *effects*, which must come from
a real excision stage; (c) blanking needs a data weight per time bin and channel → the
fold data product changes (today `fold.weight` is assignment-only and the same for all
channels) → fix the interface before writing a simulator that emulates it.
Decisions (Jasper): excision first; **channelized front end** (current full-band path
stays as validated reference); generic L-band RFI scenario until site measurements exist.
1. **Front-end architecture + data product** (done: block A, 6–8 Oct). Channelized coherent dedispersion as separate functions: channelizer (polyphase
   filterbank of the IQ stream, ~3 MHz channels) → RFI detection and blanking per channel
   (spectral kurtosis + robust power threshold; whole-channel flags for persistent
   narrowband) → per-channel coherent dedispersion (short kernels: intra-channel sweep ~ms
   at DM 100 → solves the processing side of item 5) → inter-channel delay alignment →
   `detectPower` / `foldProfile` carry a data-weight stream w(t, chan); `fold.weight`,
   `weight2`, `weightX` become [NBin × nSub × nChan]; `detectPulsar` / `estimateTOA`
   combine channels with these weights; nChan = 1 must reproduce today's results exactly.
   Also enables sub-band TOAs (DM check, Block 2).
   Progress (validated, Jasper's runs, 6 Oct): unit 1 `channelizeIQ`
   (§5.15, 128 × 3.125 MHz, oversampling 4/3); unit 2 `dedisperseChannels` + option
   `AllowRefOutsideBand` in `applyInverseDispersion` (§5.16, §5.5; decisions: common
   reference via the option, taper inside each channel).
   **Unit 3 design (agreed 6 Oct): power, data weights and an exact noise model through
   the fold.** Physics: (1) blanked samples carry no signal or noise; after dedispersion
   each output sample has a valid fraction w = (|h|² ∗ mask); detected power has mean
   w·m, so the fold keeps Σa·P and Σa·w separately (unbiased even for phase-correlated
   blanking); variance σ²·g(w) with g between w² and w → decided by experiment (3a).
   (2) Narrow-channel time-bin covariance ν_l (ν₀ 0.888, ν₁ 0.046, Σ = 1): the fold
   accumulates time-bin pairs at lags l weighted by ν_l into weight2/weightX (exact;
   ν = [1] → unchanged). (3) Channels combined as the sum of channel profiles; variance =
   sum of per-channel variances (own baseline a_c, B_c); a channel missing in some phase
   bins of a sub-int is excluded from that sub-int (no dips). Decisions (Jasper):
   weights per phase bin × sub-int × channel (exact; sub-band grouping option later for
   long runs); equal-weight channel sum (SNR weighting later, with scintillation);
   exclusion rule; exact lag terms; per-channel b_c by a linear fit with τ fixed.
   Sub-units: 3a experiment `tests/expBlankingVariance.m` (g(w), ν at blanked edges);
   3b `detectChannels` + helper `powerCovariance` (power file [nChan × nBins] + weight
   file, ν from the channel spectrum); 3c `foldProfile` (weight file, per-channel
   weights, `NoiseCoeffs`); 3d `detectPulsar` + `estimateTOA` (per-channel variance sum,
   a_c/b_c, exclusion); 3e `tests/testChannelWeights.m` (became `tests/testBlankingWeights.m`; synthetic masks: unbiased TOAs,
   honest error bars). Full-band path bit-identical throughout. Then a switch in main.
   **Revised after 3a (6 Oct, agreed):** no g(w) model (experiment §7: errors up to ±45 %);
   each time bin carries W (valid fraction), V (variance) and X(L) (lag covariances),
   relative to m²/(B·dt) — constants from the channel spectrum without blanking (3b),
   per-bin streams from the mask convolutions with blanking (computed in step 2, where
   the kernel h and the mask are known; the fold only has to accept them in unit 3).
   Progress: 3a done (§7), 3b done (§5.17, Lmax 7 at 0.96 µs bins), 3c part 1 = A1a
   done 7 Oct (§5.7 `NoiseCoeffs`), part 2 = A1b validated 7 Oct (§5.7 `DataWeights`).
   A2a (`estimateTOA`) validated 7 Oct (§5.8); A2b (`detectPulsar`) validated 7 Oct
   (§5.13). A3a (`blankingWeights`, 3e) validated 7 Oct (§5.18).
2. **RFI excision on short voltage data**, one function at a time. Characterize per RFI
   type: flagged fraction, residual noise ratio, TOA ratio and χ², false-flag rate on
   clean noise (the pulsar at weak SNR must never trigger flags); compare with the 5 Oct
   no-excision table (§7). Include a harmonic-PRF radar (400 Hz, folds coherently) and an
   extended generic L-band scenario: ATC radar with antenna rotation (new gating option in
   `rfiSource`), GNSS L1/L2/E6, Inmarsat, LTE (frequencies from memory → verify).
   **Done 8 Oct: B1 `blankChannels`, B2 `detectRFI`, B3 main hook, B4 `runRFITest`,
   B5a–B5d, B6 `periodicRFI` (§5.19–5.21, §7); B5e realistic scenario 9 Oct (§5.3, §7).
   Closed 9 Oct (periodic mask default off); parked with designs: periodicRFI false
   emitters, per-channel noise calibration (§9; `2026-10-09_handover-B-closed.md`).**
3. **Fast simulator for long observations** (`simulateFold`). Hours cannot be simulated
   at voltage level (~61 GB per second of data). Draws the fold struct directly (same
   fields as `foldProfile`, so `detectPulsar` / `estimateTOA` run unchanged), plus a
   separate `truth` struct. Design draft (6 Oct):
   - Units: SEFD units, baseline 1, pulse S(φ)/SEFD; SEFD = 2k(T_rx + T_sky)/A_eff.
   - Mean of bin j: 1 + (S_mean/SEFD)·⟨f(φ − Δφ)⟩, f = true shape with mean 1 over a turn
     (S_mean = catalogue flux, no W_eq rule); ⟨⟩ over the linear-assignment triangle
     kernel and the drift of Δφ(t) = φ_true(t) − φ_ephem(t) within the sub-int (hook for
     step 4).
   - Noise: per time bin σ² = m²/(n_pol·B·binDt) (dual pol = factor n_pol; observer
     passes Bnoise = n_pol·noiseBandwidth); per phase bin var σ²·W2/W², neighbour
     covariance σ_jσ_{j+1}·WX/(W_j W_{j+1}); drawn with the Cholesky factor of the circular
     tridiagonal correlation matrix; optional exact taper coefficients [css csn cnn].
   - Weights: 'asymptotic' W = n, W2 = 2n/3, WX = n/6 (lag-1 correlation 0.25, as `runH0`
     measured), n = sub-int time/(NBin·binDt), binDt bookkeeping only (default 1 µs); or
     copied from a voltage-chain fold (validation).
   - Time: `obs.passes` [N × 2] start/end, `obs.subintTime` ~60 s (whole turns);
     turnFirst/Last/Ref, tRef, fRef from the observer's ephemeris as in `foldProfile`.
   - Inputs: psr (shape, S_mean, true phase model or φ_true(t), optional FluxScale(t) for
     scintillation), rx (T_rx, T_sky, A_eff, B, n_pol), obs, ephem.
   - Validation: reproduce §7 numbers with weights copied from a voltage fold (H0 T0 std
     1.008, lag-1 0.2484; −20 dB P_D 0.711 / 0.433, TOA rms/pred 1.12; −5 dB SNR 93.4,
     σ 2.880 µs).
   - Added by the reorder: RFI/excision-effects model calibrated from step 2 (per-channel /
     time weight loss, excess noise, corrupted-sub-int rate, topocentric periodic RFI that
     smears under the barycentric fold); writes the per-channel fold struct of step 1.
   The adaptive sub-int length (item 6) fits here.
   **Started 20 Oct 2026 (Jasper: "start C")**, stages C1 single channel (full-band
   equivalent) → C2 validation vs the voltage chain → C3 time structure (passes, scintillation,
   adaptive sub-ints) → C4 channels; ρ in the simulator's snrDB convention (scenario conversion
   later; the W_eq rule makes the scenario's ρ 2.7 dB lower, deep analysis §8). **C1 written
   20 Oct**: `functions/simulateFold.m` ([info, fold, truth] = simulateFold(f0, rhoDB, nTurns,
   ...); mean = 1 + g·ρ·p̃, p̃ the unit-peak periodic Gaussian smoothed by the time bin and the
   linear-assignment triangle, exact in Fourier space (p_k·sinc(k·binDt·f0)·sinc²(k/NBin));
   asymptotic weights n, 2n/3, n/6 (or copied from a voltage fold); noise
   m²/(B_n·binDt)·W2/W², neighbour correlation WX/√(W2W2′) = 0.25, circulant → drawn by FFT
   (copied weights: sparse Cholesky); info holds only foldProfile's fields (no truth); truth
   with T and pulseCenters for validateTOA) + `tests/testSimulateFold.m` (in runAllTests).
   Claude's run: all passed — noise-free mean vs foldProfile on a synthetic erf-averaged power
   series 5.3e-5 of the peak; H0 variance 0.9999, lag 1 0.2497; foldToTOA at −5 dB: SNR 93.5,
   σ 2.907 µs (voltage chain full band: 93.4, 2.880), pulls std 0.997; H0 T0 std 1.000; 20 h in
   60 s sub-ints: 0.05 s. Jasper's run pending. Log `2026-10-20_blockC.md`.
   **C2 20 Oct** (`tests/expSimVsChain.m`, Claude's run): against the saved full-band chain
   sweeps (−25…+20 dB, threshold sweep −20…−15 dB) with the chain's g 0.9958 and B_n: median σ
   within 0–4 %, P_D and outlier rates within the chain's binomial errors, H0 T0 std 0.9925 ±
   0.010 (chain 1.008 ± 0.024), lag 1 0.2491 (0.2484) → the simulator reproduces the chain.
   C1 has no RFI / excision (Jasper asked): on clean data excision only removes false flags
   (weights −5e-5); with RFI its effects are C4.
   Order C4a → C4b → C3 (Jasper: "most sensible option"). **C4a 20 Oct**: simulateFold with
   'NChan', 'ChannelGain', 'NoiseCoeffs' (closed-form asymptotic weights for correlated time
   bins: weight2 = n·Σc(L)K(Lδ), weightX(d) = n·Σc(L)K(d − Lδ)); NChan 1 = C1 bit for bit;
   tests 6–8 (weights vs foldProfile 2e-5; channel noise; 128-channel optimal fit). Against the
   chain's channel path with g_c from the forward taper: σ 2.943 µs, SNR 92.3, mean χ² 1.0069
   (chain 1.0063), pChi2 < 0.05 0.205 (0.205); with g_c = 1 the excess vanishes → item 3 is the
   whole cause of the channel-path pChi2 skew. Next C4b (RFI/excision model).
   **C4b 20 Oct** (option a, Jasper): `rfiProfile.m` measures per channel, on a voltage-chain
   run without pulsar (zero sky + noise + RFI, excision), level L_c, true noise coefficients
   V_c, X_c(L) and valid fraction; `runRFIProfile.m` makes profiles (realistic, Inmarsat
   narrow, noise only; 0.1 s = runRFITest's settings, 1 s steady part); simulateFold 'RFI'
   (fold carries the observer's clean model, noise drawn with the measured coefficients).
   vs runRFITest at 0.1 s: SNR / σ / χ² within ~1 % (realistic 82.0/82.8, 1.063/1.071; narrow
   80.5/81.2, 1.223/1.245). A strong carrier's channel is quieter than the model ((1+2I)/(1+I)²).
   Docs page `docs/simulator.html` (20 Oct; figure gen_simvschain.py). Weak-regime channel
   sweep (runSNRSweep −25…−11 dB, 10 realizations, 20 Oct): 69 % good TOAs at SNR 4.5, 100 %
   from 7.2, no outliers among good TOAs → the design rule SNR ≥ 6–7 carries over to the
   channel path (~5 % more SNR needed for the same ρ: item 3). processIQ: optional
   proc.weightsArgs (blankingWeights options; runRFIProfile needs MaxMemoryGB 8 at 1 s).
   **C3a 20 Oct** (Jasper: recommendations, C3a first): simulateFold 'Passes' [nPass × 2] s and
   'SubintTime' (whole turns), complete turns/sub-ints inside passes only, absolute tRef,
   truth.pass, info.passes (the schedule is observer knowledge); one pass = the nTurns
   interface bit for bit (test 10). J0437 settings in the help: f0 173.6879 Hz, FWHM 0.0245
   turns, NBin 512, ρ −51.0 / −47.4 dB (sim convention), dual pol = Bnoise × 2.
   **C3b 20 Oct**: literature — J0437 at 1.4 GHz Δν_d ≈ 740 MHz, Δt_d ≈ 2290 s (IAR campaign,
   arXiv:2010.00010, rescaled from Keith et al. 2013); rescaled 327 MHz values (Gwinn et al. 2006)
   ~515 s and ~5727 s; notable epoch-to-epoch variation. simulateFold 'FluxScale' ([nSub × 1|NChan])
   or 'Scintillation' (struct bandwidth, timescale, band): F = |g|², g complex Gaussian field with
   Gaussian correlations (intensity ACF 1/e at Δt_d, ½ at Δν_d), own random stream, at mid sub-int,
   channel-averaged; test 11 (amplitude ratio 0.250; field exponential, ACFs 0.363 / 0.490). Docs:
   physics.html §10 "Interstellar scintillation" (Jasper asked; figure gen_scint.py), simulator,
   tests, limits, roadmap. Switch: pipelineParams scintOn (false), scint, scintSim.
   **Validated 20 Oct**: Jasper's run of testSimulateFold tests 1–11 (C1, C4a, C4b, C3a, C3b):
   all passed. **C3c 20 Oct**: `functions/mergeSubints.m` (exact merge of runs of consecutive
   sub-ints; = foldProfile's longer sub-ints to 1e-12) and `functions/adaptiveSubints.m` (merge
   until T0 at the predicted phase ≥ 7, never across a gap; leftover group kept); test 12 (Claude's
   run): TOA pulls unbiased (−25 dB: 109 groups, mean +0.15 ± 0.10, std 0.975; with scintillation
   147 groups, −0.08 / 1.04). **RFI model check (20 Oct)**: `tests/testRFIModel.m` (synthetic, closed-form
   truth: carrier, narrowband noise-like RFI, blanked impulses; Claude's run, all passed): rfiProfile
   recovers level / V / X / valid fraction (≤ 2.1σ); foldProfile folds of that data vs simulateFold with
   the measured profile agree in level, weight, noise/model, neighbour correlation and TOAs (≤ 2.6σ);
   a negative control (AR(1) RFI beyond the measured lags) is detected (3.3×). Assumptions of the model:
   stationary RFI, correlations only over the measured lags, Gaussian folds, blanking not phase-locked.
   `tests/testRFIChain.m` (20 Oct): the same comparison on a voltage-chain run (split halves). First full
   run (realistic, DM 25): second moments hold (noise/model 1.0715 / 1.0702 at 1 turn, 1.0699 / 1.0702 at
   10); 1-turn kurtosis excess in partly covered channels and the carrier channel 61 (unexplained: a
   carrier should make it more Gaussian) → checks revised (kurtosis decay over 4 turns, one-sided
   flatness/blanking pooled over the channel average); rerun pending. Next: the
   scenario runs — Jasper (20 Oct): location the Netherlands (52° N; the array will go on a ship, steered),
   so **B0329+54** (J0437 and Vela never rise there), plus **J0437 at −30°** (a ship that sailed south);
   needs simulateFold 'NPol' and adaptiveSubints 'AcrossGaps' — **both done 20 Oct** (NPol: average of NPol
   polarizations, variance / NPol = Bnoise × NPol for the observer, works with RFI profiles; AcrossGaps:
   groups continue over gaps, 'TargetSNR' Inf + 'MaxSubints' = fixed groups; testSimulateFold 13, Claude's
   run, all 13 pass). **Parallel workflow trial (20 Oct, Jasper)**:
   main session + role agents (`.claude/workflow.md`, `.claude/agents/*.md`, `059e0d5`) — stopped the
   same hour (Jasper: "go back to the old development routine ... I liked the visibility of the
   development in the old form"); log `2026-10-20_blockC.md`. **expSimRFI part 2 (20 Oct, 1 s
   profiles, −5 dB, 400 TOAs each)**: noise only SNR 92.4, σ 2.940 µs, rms/pred 1.004, χ² 1.0068;
   realistic 82.6 (×0.895), 3.293 µs (×1.120), rms/pred 0.957 ± 0.035, χ² 1.073; narrow Inmarsat
   81.1 (×0.878), 3.357 µs (×1.142), 1.069, χ² 1.246 [superseded 23 Oct with the 21 Oct profiles: realistic rms/pred
   0.958, χ² 1.0778; narrow 1.083, χ² 1.3026, σ 3.359 µs; SNR and σ unchanged; §7.2] → RFI after excision costs 25–30 % observing
   time for the same σ; error bars honest within ~7 %; the χ² excess (noise mis-modelled in the
   partly covered channels) does not shrink with SNR, so pChi2 < 0.05 for every TOA with RFI (the
   drop rule MaxRedChi2 2 is unaffected) — an argument for the parked per-channel noise calibration.
   **Evening 20 Oct (log 2026-10-20_blockC.md for numbers):** default DM 25 and L 0.2 s (DM-5 dataset in
   data/ref_DM5_L0.1, per-turn results identical); simulateFold 'NPol', 'AcrossGaps', scintField grid
   fix, 'Components' (+ gaussianTemplate/foldToTOA component templates), 'ObserverNoise'; per-channel
   noise calibration on the chain (rfiProfile 'OnPulse', foldProfile 'ChannelNoise', processIQ
   proc.noiseCal, off by default) — all validated by Jasper's runs (testSimulateFold 1–15, testRFIModel
   1–5) except the chain check (runRFITest narrow Inmarsat with noiseCal: next). runScenario (clean,
   30 d): B0329+54 with its five components 9.6 / 1.8 TOAs per day (nominal / worst), 2.0 / 11.0 h each,
   σ 730 µs; J0437 3.7 / 0.73, 3.25 / 16.5 h, σ 11.5 µs [superseded: B0329+54 at NBin 2048 9.97 / 1.97 per day, 1.93 /
   10.0 h, σ 734 / 743 µs; J0437 with its measured eight-component profile 0.73 per day (nominal), 15.5 h, 13.0 µs; §7.3]. testRFIChain: second moments hold on the chain
   (realistic case); checks revised (kurtosis decay, one-sided pooled flatness/blanking), rerun pending.
   Open: channel 61's extra non-Gaussianity (carrier and impulses each ruled out; partly blanked bins
   tested), error-bar honesty at SNR ~7 (fat tail with B0329+54's components, too large for J0437).
   **Status 23 Oct (catch-up; `2026-10-20_blockC.md`):** the pending items above are done — C1 and all later stages
   validated by Jasper's runs (testSimulateFold 1–15 on 20 Oct, 16 on 22 Oct; testRFIModel 1–6); testRFIChain passes
   on the new code (per-channel thresholds, 30 lags; Jasper's run 22 Oct); the chain check of the calibration done
   (narrow Inmarsat χ² 1.24 → 0.99, Claude's run, §7.2); channel 61 closed 20 Oct (its excess kurtosis falls as
   1/turns); "too large for J0437" retracted 20 Oct (a fluctuation); the components' fat tail at SNR ~7 was mostly bin
   resolution → NBin 2048 for B0329+54 and the resolution rule tightened to /10 of the spectral width (§5.8), the rest
   (~2 % beyond 3σ) handled by navFit's robust mixture. Also 21 Oct: J0437's measured eight-component profile in
   runScenario, per-channel detectRFI thresholds, rfiProfile 'Lmax', the generator 'Components', the RFI variants and
   100-day runs (§7.3). **Block C closed 22 Oct** (Jasper), parked: C3d radar time structure, refractive
   scintillation, bright-pulse excision, RFI locked to the pulsar, merging identical channels. Entries §5.24–5.28,
   results §7.2–7.3.
4. **Relative motion / barycentric phase prediction** (Block 3) — a **hard requirement**
   since §11: a TOA is folded across passes, so the phase must stay coherent over days.
   Doppler in the generator and in the fold phase model (~100 µs/s drift at Earth's
   orbital speed); Earth rotation; station position as input. **[done in block D, 21–22 Oct]**: delayModel (Roemer,
   Einstein, Shapiro, Earth rotation; DE440 for real data), makePredictor + foldProfile 'Predictor' (the fold phase
   model with Doppler), trueResiduals (the truth), makeTrajectory (station position, ship, probe) — item 14, §5.29–5.34.
   Not done: Doppler in the voltage generator (fixed period); J0437's binary orbit (parked).
In parallel / later: generator-side DM memory (item 5); rest of Block 2 (DM check from
sub-band TOAs, clock jitter); Block 3 further (multiple pulsars from the §11 table,
barycentric corrections, navigation solution).

**Open items**
- **[todo] Ionosphere (8 Oct 2026, Jasper).** Assess dispersive delay (~3–70 ns at
  1.4 GHz, time-variable), Faraday rotation (single polarization), ionospheric
  scintillation and refraction for the target hardware / site; decide what to model and
  correct (§9). Likely with block D (time-dependent corrections) or later. (23 Oct: not in D; step E2 for the
  sub-µs list of item 13, and block F for real data.)
- **[todo] Doppler-shifted dispersion delay (22 Oct 2026; real data only).** The dispersion
  delay K·DM/ν² holds at the frequency in the frame of the interstellar medium (≈ the SSB),
  ν_SSB ≈ ν_obs(1 − v·n̂/c); TEMPO/TEMPO2 evaluate it at the barycentric frequency.
  `delayModel` has no dispersion term, and `makePredictor` takes the DM delay at refFreq as a
  constant (absorbed in the phase reference). Missing at the observer: ≈ 2(v·n̂/c)·K·DM/ν_ref²,
  an annual term. B0329+54 (DM 26.8, ν_ref = fHigh 1.6 GHz: 43.4 ms; v·n̂/c up to 8.2e-5):
  ±7.1 µs; Earth rotation adds ~0.05 µs daily. J0437 (DM 2.64: 4.3 ms; 3.7e-5): ±0.3 µs. The
  in-band sweep scales by (1 + v·n̂/c): ±2.6 µs over 1.2–1.6 GHz at DM 25 after dedispersion
  with the catalogue DM (negligible smearing). No effect in the simulator (truth and
  prediction both leave the term out). Against real data the navigation fit would read the
  annual term as position or clock. Small against B0329+54's ~500 µs per TOA. Fix when needed:
  a DM term in `delayModel` at the barycentric frequency (psr.DM, ν_ref).
5. **[todo] DMs up to ~100 (Jasper, 5 Oct: 60; raised to 100 on 6 Oct for Vela, DM 67.8,
   and margin): FFT memory.** The single-FFT dispersion
   kernels grow with the sweep (∝ DM). Minimum FFT sizes (sweep 1.2–1.6 GHz + guards):

   | DM | sweep | forward dispersion (real, 4 GHz, 44 B/sample) | dedispersion (complex, 800 MHz, 56 B/sample) |
   |---|---|---|---|
   | 5 (the default until 20 Oct) | 6.3 ms | 2^26 → 3 GB (run uses 2^28, 11.8 GB) | 2^24 → 0.9 GB |
   | 25 (the default since 20 Oct; row added 23 Oct) | 31.5 ms | 2^28 → 11.8 GB (kernel 126 M samples) | 2^26 → ~3.8 GB (under the 4 GB default) |
   | 30 | 37.8 ms | 2^29 → 24 GB | 2^26 → 3.8 GB |
   | 60 | 75.6 ms | 2^30 → **47 GB** (kernel design grid alone ~17 GB) | 2^27 → 7.5 GB (above the 4 GB default `MaxMemoryGB`) |
   | 100 | 126 ms | 2^30 → **47 GB** (as at DM 60: the minimum 2·Nk − 2 = 1.008e9 still fits 2^30) | 2^28 → 15 GB |

   (DM 100 row corrected 13 Oct 2026: it said ~2^31 → ~94 GB, "extrapolated ×2"; the code's own sizing
   rule gives 2^30 for every DM from ~54 to ~106. Same conclusion: above the 24 GB machine.)

   → the forward dispersion in `applyDispersionStream` is the blocker on the 24 GB
   machine; dedispersion is feasible with a raised `MaxMemoryGB`. Also: L must be well
   above the sweep (L = 0.1 s at DM 60 leaves only ~24 ms fully supported); Jasper: switch
   to 1–2 s test data when needed (disk ≈ 61 GB per second of data at fs = 800 MHz).
   Option (Jasper): a **memory-efficient FFT** (e.g. out-of-core / four-step FFT that
   works on disk-backed chunks, real-to-complex and single-precision transforms).
   Alternatives to weigh: forward dispersion at complex baseband (5× fewer samples than
   at 4 GHz RF); channelized (sub-band) dispersion and dedispersion with short per-channel
   kernels (standard in pulsar software). **Processing side decided (6 Oct): channelized
   front end** (agreed order item 1; per-channel kernels ~1e4 samples instead of ~1e8).
   **Generator side still open** (forward dispersion ~47 GB at DM 60–100): memory-efficient
   FFT, dispersion at complex baseband, or per-channel generation; only a simulation
   problem.
6. **[done 20 Oct as C3c: `mergeSubints` + `adaptiveSubints`, greedy merging of short sub-ints until
   T0 ≥ 7; test 12 of testSimulateFold] Adaptive sub-int length (6 Oct).** `subintPeriods` is fixed by hand in
   `pipelineParams` (foldProfile also accepts `'SubintTime'`). Observer-only choice from the
   data: fold a first chunk or the whole observation, measure its SNR (`toa.total.snr` or
   `detection.total.T0`), SNR_turn ≈ SNR_total/√N_total, N = (SNR_target/SNR_turn)² with
   `SNR_target` (~7) as the parameter instead of `subintPeriods`. Adapts to scintillation
   (flux varies ~100 % over minutes–hours, §9). Helper e.g.
   `chooseSubintPeriods(...)`. Belongs with the fast simulator (item 3: long
   observations, varying SNR). Optional: include the baseline loss (0.962) in the
   `runSNRSweep` P_D theory curves.
7. **[done 19 Oct: `processIQ` + `foldToTOA`, steps 1–3 and A3b below; §5.22–5.23, §7.1] Factor the receiver/processing chain into one function.** The same stage
   calls appear in `main`, `runMonteCarlo`, `runSNRSweep` and `runH0` (noted 6 Oct); also
   `runRFITest` and `runLockedRadar` (channel path). **Connected to A3b (review 16 Oct,
   Jasper: "note the connection"):** with one chain function the three statistical scripts
   (full band only today) get the default channel path (excision, 'optimal') almost for free,
   and A3b (multi-seed Monte Carlo with blanking, "optional" when block A closed) becomes a
   run. Today the default path's error-bar honesty and false-alarm rates are validated in
   pieces (noise model vs data: `testFoldWeights` 3, `testBlankingWeights` 3; estimator vs
   profiles drawn from the exact covariance: `testOptimalTOA` 4, 8, 9) and by single-seed
   `main` runs, never end to end over seeds. Priority vs block C: Jasper.
   **Redesigned 16–19 Oct (Jasper): `processIQ`, processing only — next, before C.** A sky →
   TOA chain function rejected (Jasper: real IQ data enter between simulation and
   processing; the operational processing will run on an FPGA/GPU, not in MATLAB). Three
   roles: *simulate* (truth; stand-in for antenna + ADC/DDC: generate → disperse →
   addNoiseAndRFI → applyIQmodulation, stays as calls in the scripts); *process*
   `out = processIQ(info_IQ, rx, ephem, proc, files, 'Reuse', tf)` up to the fold (cut at
   `info_IQ`, whose fields are receiver settings only; both front ends; reuse checks
   `checkProcessing` / `checkFold` move in; returns the fold, the intermediate infos,
   Bnoise and weighting), then `[toa, detection] = foldToTOA(fold, info_fold, profileFWHM,
   Bnoise, 'Weighting', w)` as its own function (Jasper 19 Oct: "keep runTOA as a separate
   function"; template, estimateTOA, detectPulsar, `toa.good`); main's switches
   `runStage.process` (now incl. the fold; `runStage.fold` removed, Jasper) and `runStage.toa`;
   *evaluate* (truth vs result: validateTOA, expectedPowerModel, check plots; the
   bright-excision warning and checkConsistency stay in main, they need truth). Jasper's
   choices 19 Oct: boundary at IQ (a channel-data entry point later if the FPGA does the
   filterbank), both front ends. Why: the ground-truth rule holds by the signature; A3b =
   simulate(seed) → processIQ → evaluate; C is validated against that path and its
   `simulateFold` output feeds the fold → TOA part; D's imperfect ephemeris goes in through
   `ephem`; real recordings go in unchanged; MATLAB reference ("golden model") for the
   FPGA/GPU port. Steps: (1) processIQ + main + rx/proc/files structs in pipelineParams
   (old variables kept), main outputs bit-identical for both front ends; (2) runMonteCarlo
   on the channel path (A3b); (3) runSNRSweep, runH0, runRFITest one at a time;
   runLockedRadar stays (difference channels by superposition). Roadmap page updated 19 Oct.
   **Step 1 done and validated 19 Oct** (`processIQ.m`, `foldToTOA.m`, main, pipelineParams structs):
   old vs new main bit-identical for both front ends (fold, toa, detection, data files) and on
   the reuse path, no warnings (Claude's batch run at Jasper's request, accepted by Jasper;
   log `2026-10-19_processIQ.md`). Next: step 2, runMonteCarlo on processIQ (A3b).
   **Step 2 (19 Oct): runMonteCarlo on processIQ/foldToTOA** (both front ends). Jasper's run,
   channels, 10 seeds, −5 dB: seed 43 = main; ratio 0.934 ± 0.074, |z| < 1 66 % → error bars
   honest on the default path; **pChi2 not uniform** (mean 0.29, KS D 0.39). Investigated
   (Claude): off-pulse χ² 0.9999 ± 0.0008 (noise model right), on-pulse excess rises with pulse
   height and sits in channels 1 and 128 (1.19, 1.17) = full-review **item 3** (pulse-only
   band-edge taper vs ChannelGain 1); at −15 dB pChi2 uniform (KS 0.090), ratio 0.971 → the
   excess ∝ SNR², irrelevant at the weak-signal target. Item 3 now also explains the −5 dB
   pChi2 alarm rate on the channel path. Full band, 10 seeds (Claude, at Jasper's request):
   ratio 0.950, χ² 0.909, 72.2 % = the old script exactly; pChi2 uniform (KS 0.059).
   **A3b done 19 Oct**: channel path, 50 seeds, −5 dB: 400 TOAs all good, mean −0.03 ± 0.15 µs,
   **ratio 0.956 ± 0.034**, χ² 366/400, |z| < 1 67.0 %, < 2 96.8 %; blanked 0.0126 %; pChi2
   non-uniform (item 3). **Step 3 done 19 Oct** (Claude's runs at Jasper's request): runH0,
   runSNRSweep, runRFITest on processIQ / foldToTOA (processIQ also returns rfiMask, info_rfi,
   info_per, info_chanD); full band old vs new bit-identical (runH0 10 passes, runSNRSweep 1
   realization −5/+10 dB), runRFITest cases 1 and 3 bit-identical. runH0 channel path 100
   passes: T0 +0.033 ± 0.035, std 1.023 ± 0.025, false alarms at design, lag 1 0.2567 vs model
   0.2580, false flags on pure noise 0.0049 %. runSNRSweep channel path: excision off above
   −5 dB, SNR axis = measured mean T0 (no optimum, item 8); smoke test only (the full channel
   sweep, ~1.5 h, not run). runLockedRadar stays. Only main and the run scripts call the
   stages now. (20 Oct: the weak-regime channel sweep, −25 … −11 dB, 10 realizations, was run; §7.1.)
8. **[todo] Second polarization in the voltage chain** (hardware is dual pol, §11): two
   independent noise streams per element, |X|² + |Y|² after detection. The fast simulator
   (item 3) covers it statistically first — done 20 Oct: simulateFold 'NPol' (the voltage chain
   itself stays single-pol). (23 Oct: the voltage-level polarizations are part of step E4 — two beams with the same
   steering weights, detected and added; §11.)
   **To do, 23 Nov 2026 (Jasper: "put the addition of this function on the todo list").** The hardware of 23 Nov delivers four
   analogue outputs, two beams × two polarizations (§11), so the two streams are per beam, not per element. `processIQ` takes one
   stream and gives one fold; four outputs are four runs of it. Missing: **one new function that adds the two polarization folds
   of a beam into one fold** (working name `addFolds`). Sums and weights of a fold add, as `mergeSubints` uses across time: `sum`,
   `weight`, `weight2` and `weightX` add, `prof = sum ./ weight`, and the noise model then takes the plain Bnoise, not Bnoise × 2.
   It must refuse folds whose sub-int grid, bins, channels or predictor differ. With it a unit test: two streams with independent
   noise against one stream (√2 in SNR) and against `simulateFold` 'NPol' 2; different blanking masks in the two streams; unequal
   noise levels. A scratch check of the adding on the fast simulator's folds passed (added / one stream 1.414; added / 'NPol' 2
   1.008; spread of error / σ 1.10; Claude's run, `2026-11-23_array-3m2-analog-beams.md`). The two beams are not added: they are
   separate observations, and their TOAs share a pulsar's constant in `navFit` only if the delay between the two beam paths is
   known (risk register R12). Not built: physics and plan first, then Jasper's OK.
9. **[done 12 Oct] Legacy `envelopeReconstruction` and `plotEnvelope`**: kept in `old/` as
   legacy (Jasper), with the other `old/` files; no active code calls them and `old/` is not on
   the path. Not updated (`binTime0`, `'ieee-le'`).
10. **[done 12 Oct] Bug in `blankingWeights`: crash for long time bins (found 9 Oct, f_out sweep).**
   `fft(q, M)` of the scalar q at τ = numel(h) − 1 returned a row → an M×M array. Fixed with
   `fft(q, M, 1)`; `tests/testBlankingWeights.m` test 4 (long bins) added; Claude's and Jasper's
   runs 12 Oct: all passed (§5.18); validated. Lag-array memory (∝ bin length) also fixed 12 Oct
   (bit-identical, Jasper's run, §5.18). Left open: run time ∝ bin length and whole-file processing (§9, design ready).
11. **[todo] Generator refinements (review week, stage 1, 12 Oct; Jasper: note only, the week
   is for understanding).** Agreed in principle, not started: (Labels: since 23 Oct the docs write these review items
   with an R- prefix — R-D1, R-D2, R-N1, R-I1–4, R-C1, R-E1, R-V1–2 — so they do not collide with the block steps C1–C4,
   D1–D5 and E0–E6; here they keep their old names. `docs/roadmap.html`, open items.)
   - **R1** unit test `tests/testGeneratePulsarSignal.m`: **done 13 Oct** (§5.1; all passed,
     validated by Jasper's run). Block-size independence confirmed (bit for bit). Overlap
     warning lowered from > 50 % to > 20 % duty (Jasper, 13 Oct; test 6 checks 25 / 20 %).
   - **R2** remove the legacy `'amplitude'` mode. Touches the generator, `genEnvMode` in
     `pipelineParams` (+ the caveat at `ephem.profileFWHM`), the `'EnvelopeMode'` argument in
     `main`, `runH0`, `runSNRSweep`, and the `info.envelopeMode` branches in `addNoiseAndRFI`,
     `expectedPowerModel`, `plotFoldCheck` (2×), `plotIQCheck`, `plotDetectedPower`. Option:
     input side first (keep `info.envelopeMode = 'power'`), drop the downstream branches per stage.
   - **R3** true pulse offset unknown to the observer: today `ephem.TRef = T/2` is the exact
     true epoch, so every end-to-end run has true TOA offset 0 (navigation's unknown). Design:
     generator option `'TimeOffset'` [s] (default 0 = bit-identical, G(t − Δt), truth in
     `info.timeOffset`), `pipelineParams` `toaOffset`, `main` passes it; `validateTOA` already
     matches TOAs to the nearest true centre, but must compare `toa.total.timeOffset` with
     `info_gen.timeOffset` (missing field = 0). Test offsets near ±T/2 (sub-int boundary,
     phase wrap).

   Stage 2, dispersion (`applyDispersionStream`, review 13 Oct; note only):
   - **D1** unit test `tests/testApplyDispersionStream.m`: **done 27 Oct** (§5.2; (a)–(f)
     below all covered, plus the full transfer function from an impulse; validated: Jasper's
     run 27 Oct). Spec as noted 13 Oct (the stage-2 part of item 12's
     item 30; own files in tempdir like the generator test; short file, small DM e.g. 0.1 →
     kernel ~0.5 M samples): (a) Gaussian tone bursts at a few frequencies arrive at
     τ(f) − τ(refFreq); (b) output = direct convolution for 2–3 `BlockLen` values, incl. a
     short last block and a file shorter than s0; (c) DM = 0 → zero delay, pure band-pass;
     (d) output/input power ≈ `kernelEnergy`; (e) output length = input length; (f) `leak`
     < 1e-10 for a few DM / `EdgeFrac` values (the guard 20/edgeW is empirical). Replaces
     the NumPy ports (§7), which are not in the repo and cannot be rerun.
   - **D2** truth convention coupled to a processing choice: one `refFreq`
     (`pipelineParams`, "same as generation") sets both where the simulation leaves out the
     bulk delay τ(refFreq) and the frequency the observer dedisperses to; `pulseCenters` is
     the truth only because the two are equal (same kind as R3 and item 12's item 24). The
     sky has no reference frequency. Option for phase D (TOAs at infinite frequency):
     simulate the full delay τ(f), or a separate `simRefFreq`, and let `validateTOA` convert
     the truth with `bulkDelayRef`.
   - DM up to 100 (item 5): this stage is the blocker (~47 GB at DM 100; was written ~94 GB, corrected 13 Oct); nothing new.

   Stage 3, receiver noise and RFI (`addNoiseAndRFI`, `rfiSource`, review 13 Oct; note only):
   - **N1** unit test `tests/testAddNoiseAndRFI.m`: **done 27 Oct** (§5.3; (a)–(d) below covered,
     `pulsed` power left to testRadarEdges 3, which takes its amplitude from INR; plus whiteness,
     input independence and the 0 dB prediction; validated: Jasper's run 27 Oct).
     Spec as noted 13 Oct (the stage-3 part of item 12's item 30):
     (a) measured in-band PSD ratio pulsar peak / receiver noise vs ρ (the SNR definition,
     σ_n = A/√ρ); (b) power of each RFI type vs INR·P_band (`cw`, `bpsk`, `pulsed` while on,
     `impulse`'s in-band share; `noise` is in `testRfiNoise`); (c) `BlockSize` 1e6 + 3 vs one
     block, bit for bit, all types with noise on (today only `'noise'` is checked); (d)
     `predictPerformance` vs 388·ρ for weak pulses. Today the older types are only checked
     as "same as the pre-B5a reference" (`testRadarEdges` / `testRfiGating` / `testRfiNoise`
     test 1), validated once by runs (5 Oct, §7); N1 checks them against formulas.
   - Already recorded, links only: receiver noise not band-passed (Deferred below; full-review
     item 4); no ADC (§9); `'noise'` RFI speed (item 12's item 10b); `predictPerformance` =
     flat-band copy of `expectedPowerModel` with an `envelopeMode` branch (R2, item 20e).

   Stage 4, IQ conversion (`applyIQmodulation`, review 13 Oct; noted; I2 fixed 14 Oct):
   - **I1** unit test `tests/testApplyIQmodulation.m`: **done 27 Oct** (§5.4; the spec below all
     covered, plus the DC tone, the warnings and the refusals; validated: Jasper's run
     27 Oct). Spec as noted 13 Oct (the stage-4 part of item 12's item 30):
     tones above / below fLO → f − fLO with amplitude A and phase φ (no inversion, factor 2);
     Gaussian burst keeps its centroid time (G = 1024 removed); in-band white noise power
     ratio 2.000; mirror tone and a tone past the stopband suppressed ≥ 80 dB; several
     `BlockLen` equal to rounding, sample k at k/fs. Replaces the NumPy ports (§7).
   - **I2 done 14 Oct** (text only, Jasper: "fix I2 now"): §5.4 had the 30 Sep setup (fLO 1.4 GHz, fs 500 MHz, D = 8,
     cutoff 225 MHz, r = 0.35, 500,000,001 samples per s); current (`pipelineParams`, §4):
     fLO 1.3 GHz, fs 800 MHz, D = 5, cutoff 360 MHz, flat to ±355 MHz, stopband from 365 MHz,
     band at −100…+300 MHz, r = 0.325 = 13/40, 800,000,001 per s. Text only.
   - **I3** (physics gap, for §9) ideal I/Q: a real zero-IF receiver adds I/Q imbalance (mirror
     image, typically −25…−40 dB uncorrected), DC offset / LO leakage, LO phase noise and
     frequency error. Our LO (1.3 GHz) lies inside the band: the DC spike would land in the
     band, and imbalance folds +f_bb onto −f_bb (RFI at 1.35 GHz → ghost at 1.25 GHz). For
     hardware: LO outside the band (low-IF) or imbalance calibration. Added to §9 "Receiver"
     and the docs limits page 14 Oct.
   - **I4** (added 14 Oct, seen in the stage-4 walk-through but not noted then) remove the legacy
     `'Gain','unity'` option (no factor 2, amplitudes halved): no caller passes `'Gain'`.
     Touches `applyIQmodulation` (option, help, switch), §5.4 (one line), `docs/receiver.html`
     (one sentence), `docs/api.html` (regenerated). Keep `info.gainFactor` (= 2), which
     `expectedPowerModel` reads. Same kind as R2.
   - Checked, nothing to note: the filter's 256 ns transient at both file ends (the first and
     last 1024 input samples see zeros); negligible next to the 6.3 ms end edge (§9 "Edges").
   - Links only: LO recomputed per block (item 11), filtering at 4 GHz before decimation
     (item 12), `kaiserLowpass` copies (item 20c), out-of-band receiver noise fills the
     ±360 MHz passband (full-review item 4).

   Stage 5, channelizer (`channelizeIQ`, review 14 Oct; note only):
   - **C1 done 27 Oct** (§5.15, tests 4–7; also a fractional β = 0.18 and T0; validated: Jasper's run
     27 Oct). Spec as noted 14 Oct: extend `tests/testChannelizeIQ.m` (same tone method; today it only runs the
     current grid: fs 800 MHz, fLO 1.3 GHz, β = ½, oversampling 4/3): (a) a β = 0 grid (fLO on
     a channel centre; that path has never run; real hardware may put the LO there);
     (b) oversampling 2 (D = 128); (c) `BlockOut` e.g. 333 vs 1024, bit for bit (measured once,
     item 12's item 16, not in the test); (d) the refusals: fs/ChanWidth or K/Oversampling not
     an integer, fLow ≥ fHigh, band not a whole number of channels, band + transitions outside
     fLO ± fs/2.
   - Links only: `kaiserLowpass` copies (item 20c); the 6 edge channels inside the stage-2
     8 MHz taper with equal channel gain (full-review item 3, the 2.2 % channel-vs-full-band
     error-bar gap; it acts in the weights and TOA stages); a fixed-point FPGA filterbank adds
     quantisation (§9 "Receiver", ADC).

   Stage 6, RFI excision (review 14–15 Oct; note only). 6a `detectRFI`:
   - **E1 done 27 Oct** (§5.20, tests 5–6; validated: Jasper's run 27 Oct). Spec as noted 15 Oct:
     extend `tests/testDetectRFI.m`: (a) a slow gain ramp and a small gain step in the
     channel data: false flags stay near the expected count (the reason for the 16 ms
     `BaselineTime` blocks; the simulation has no gain drift, §9 "Receiver", so it has never
     been exercised). Estimate: a baseline 1.6 % off (a 10 % ramp over 50 ms, at a block end)
     raises false flags ~25 % for 1-sample windows, ~60 % for 16-sample windows; (b) `Passes`
     1 vs 2 with dense impulses (what pass 2 gains; test 1 uses 1 pass, test 3 uses 2, never
     compared).
   - Remark for "excision for long data" (§9 "Excision chain on long files"): the memory
     check counts 48 B per channel sample; by count (not measured) the 1-sample window step
     makes several file-length temporaries and `blkOf` is a double per sample, so the peak is
     likely higher. Measure in that work.
   - Links only: §9 "RFI excision limits" (a)–(e) incl. the fixed-width frequency guard; flat
     spectrum per channel (B5d, per-channel calibration); per-channel loops (item 12's item 15).

   6b `periodicRFI` (review 15 Oct; off by default since 9 Oct). Additions to the parked fix
   (§9; design a/c/b in `2026-10-09_handover-B-closed.md`, open item 1), done with it:
   - **P1** more synthetic-event test cases in `tests/testPeriodicRFI.m` (beyond the fix's
     dense-flag cases): two radars in one channel group (the "remove inliers, search again"
     loop, never run), a staggered-PRF radar (→ `info.unfitted`; its detected pulses are still
     blanked by `detectRFI`; today only random impulses reach that path), more than
     `MaxEmitters` (5) emitters.
   - **P2** (fix a; by reasoning, not tested) candidate periods come from pulse pairs, so the
     pair's second pulse fits by construction, yet the chance n·P(Bin(n−1, q) ≥ m−1) counts it
     as a chance hit. Against the exact count at that phase, P(Bin(n−2, q) ≥ m−2), the factor
     is ≈ (m − 1)/(n(n − 1)q): ~1.5 for 20 pulses at q ≈ 0.01; ~50× too optimistic for 10 pulses
     at P = 2 ms (q ≈ 1e-3), where both (1e-10 vs 2e-12) are far below the threshold. Matters
     only near the threshold; fix c (plausibility) catches those cases too.
   - **P3** (added 16 Oct, second 6b walk-through; a fix item d next to a/c/b) groups chain
     across channels: step 2 links strongest channels within `ChanGroup` (2) of the previous
     one (single linkage), so dense flags can join a wide range into one group, and an
     emitter's blanked range is the union of its inliers' channels. Seen 9 Oct
     (`2026-10-09_B5e.md`): the 14.1 kHz group spanned channels 29–94 (radar 1's sidelobe
     pulses + flags from the LTE edge channels 81 / 94). Fixes a and c reject the false
     emitter but not the merging, which also hides radar 1's period behind other channels'
     flags (fix b's aim). Options: cap a group's channel span; or after the fit keep only the
     inliers' main channel cluster for `blankChannels`. Step 1's time grouping chains the
     same way (`GroupTime` 8 samples; matters less). Test with fix b's radar + dense flags.
   - **P4** (added 16 Oct; minor, text only) "the mask does not depend on the noise values, so
     blankingWeights stays exact" (`periodicRFI` help step 4, §5.21, `docs/excision.html`
     "Unconditional blanking"): what it guarantees is no threshold truncation, i.e. a predicted
     window does not depend on the noise values inside it, so the kept noise is not selected
     (what `blankingWeights` assumes). The windows still depend on the data through t0 and P,
     fitted from the detections (weakly: many pulses). `docs/history.html` 8 Oct stays as
     history.
   - Links only: O(n³) period search (item 12's item 14); long files (§9 "Excision chain on long
     files"); staggered PRF and a strength-scaled frequency guard (handover 9 Oct, other items).

   6c `blankChannels` (review 15 Oct): nothing of substance (tests complete; copies of all
   channels needed anyway, noise false flags hit every channel). **B-text done 16 Oct** (Jasper:
   "fix it"): help said the in-channel sweep is "~60 us per channel"; now "32-75 us" (1.6 → 1.2
   GHz, as §5.19); `docs/api.html` regenerated (`--worktree`; rerun after the commit to stamp it).

   Stage 7, per-channel dedispersion (`dedisperseChannels` → `applyInverseDispersion`, review
   16 Oct):
   - **V1 done 16 Oct** (text only, Jasper: "fix V1"): §5.5 had the 30 Sep set-up (500 MHz: nPast
     1250, nFuture 3,152,472, Nfft 2^26 in 8 blocks, fullySupported [1251, 496,847,529]); now the
     current numbers (800 MHz, 0.1 s: 2001, 5,043,956, 2^25 in 3 blocks, [2002, 74,956,045]),
     checked against the saved run `data/mc/mc_dedisp_info.mat`; the old ones kept as history.
     Docs already correct (`fullband.html`).
   - **V2 done 27 Oct** as a new test, `tests/testApplyInverseDispersion.m` (§5.5; testDedisperseChannels
     left unchanged): (a)–(c) below all covered, plus the transfer function and the leakage check, which
     it found broken (§8 #23, fixed); validated: Jasper's run 27 Oct. Spec as noted 16 Oct:
     extend `tests/testDedisperseChannels.m`: (a) absolute round trip forward → IQ →
     inverse = the band-limited input (W²-filtered), replacing the NumPy round trip (2e-6, not in
     the repo); today the channel path is only compared with the full-band path, which is
     regression-protected against a frozen file (could be part of D1); (b) a `RefFreq` inside
     the band on the channel path (channels above it need past overlap, nPast > guard; only the
     top-of-band reference has run); (c) DM = 0 (pure taper).
   - Checked, not a candidate: the per-channel guard 20/edgeW = 320 µs (1334 samples) is longer
     than the in-channel sweep (32–75 µs); cheap (Nfft ≤ 2^18), trims 320 µs off the start.
   - Links only: D2 (one `refFreq`); DM 100 (item 5: processing side solved here, stage 2 is the
     blocker); per-channel loops (item 12's item 15); the 6 edge channels in the stage-2 taper
     (full-review item 3; stages 9–11).

   Stage 8, detection (`detectChannels` + `powerCovariance`, engine `detectPower`, review 16 Oct):
   well covered by `testDetectChannels`, no test candidate. **S1 done 16 Oct** (text only, Jasper:
   "fix S1"): §5.6 had binLen 500 (500 MHz); now 800, 100,000 bins per 0.1 s, binTime0 0.4994 µs,
   fullySupportedBins [4, 93,695], checked against `data/mc/mc_envelope_info.mat`. A sweep of §5
   found no other 500 MHz numbers. Links only: flat spectrum per channel (B5d, §9); narrow-channel
   noise model (§9); per-channel loops and temporaries (item 12's item 15).

   Stage 9, data weights (`blankingWeights`, review 16 Oct): tests thorough, no code or test
   candidate. **BW1 noted 16 Oct** (note only, Jasper: "add BW1"): covariance beyond the stored
   Lmax = 7 lags near blanks (0.4–0.7 % median, ≤ 1.6 %) recorded in §9 next to the white V, X.
   Links only: long files (§9, design ready; item 12's item 32); run time ∝ lags (§5.18); V, X
   white form; pulse stationary over the filter reach (§9).

   Stage 10, fold (`foldProfile`, review 16 Oct): tests thorough (`testFoldWeights` 1–7), no code
   or test candidate. **FP1 done 16 Oct** (text only, Jasper: "fix FP1"): §5.7 described only
   1024 phase bins (default, 30 Sep run); now NBin with both values (pipeline 2048 = 4.88 µs,
   checked in `data/test_fold_chan.mat`) and the variance example for both; `docs/fold.html`
   callout the same. Links only: sub-int covariance not stored (§9); R3; memory ∝ sub-ints →
   fast simulator (§10 item 3).

   Stage 11, TOA fit and detection (`estimateTOA`, `detectPulsar`, review 16 Oct): nothing new;
   thorough tests (`testChannelTOA` 1–7, `testOptimalTOA` 1–10). Open decisions from the deep
   analysis act here (Jasper): ~~the χ² threshold (2 = 130σ on the channel path)~~ (decided 16
   Oct: option C, keep 2 + report `pChi2`, §5.8), full-review items 3, 4, 8. Links: R3, D2, phase F, template exact by design (§12).

   Drivers (`pipelineParams`, `main`, run scripts; review 16 Oct): nothing new. Five values feed
   both sides (T → f0/TRef, DM, dutycycle → template, refFreq, fLow/fHigh), all recorded (R3,
   §9, §12, D2, item 3). Connection noted at item 7: one chain function + A3b.
12. **Code review of the whole codebase (Claude, 12 Oct; 33 candidates; full list with status:
   `logs/2026-10-13_code-review.md`).** 13 Oct, Jasper: implement the minor and simple ones,
   validate each. **Done and validated 13 Oct** (Claude's checks; Jasper's run of `testRadarEdges`,
   `testRfiGating`, `testRfiNoise`, `testBlankingWeights`, `testChannelTOA`: all passed, same numbers): stale or wrong
   text in `blankingWeights` (~4 % → ~1 %), `dedisperseChannels`, `detectChannels`,
   `estimateTOA`, `pipelineParams`, `main`, `rfiSource` (`StartTime` is a phase); warning
   `addNoiseAndRFI:weak` removed (no float32 floor, §5.3); `main` disk estimate per path (§3);
   `estimateTOA` `fitOne` indentation; `'noise'` filter spectrum cached (§5.3); generator
   neighbour rule (§5.1); `blankingWeights` unique temp files (§5.18). All bit-identical.
   Measured and dropped: a larger `channelizeIQ` `BlockOut` (3 %, not worth it). **Item 2 done
   13 Oct, validated** (Jasper's `main` run 13 Oct with only `runStage.toa`: `checkFold` silent,
   `checkProcessing` warned "test_rx_IQ_chan_blanked older than its input": the old unit
   tests had rewritten `data/chan/test_rx_IQ_chan_*` at 12:31, after main's 12:05 blanking.
   Same contents: all 53.3 M unblanked samples equal the rewritten file bit for bit (Claude's
   check); TOAs as at 12:05. Cannot recur: the tests now use `data/test/`): `main` checks
   reused processing and fold files (`checkProcessing`, `checkFold`, §3). **Live case it found:** main's channel-path
   products in `data/` (blanked power, weights, `test_fold_chan.mat`, 9 Oct 10:49) are from the
   f_out study at ~99 kHz, not today's f_out 1 MHz → rerun `runStage.process`. **Open, for
   Jasper to choose:** ~~unit tests read main's data files, which `main` rewrites~~ (item 3, done below); and the
   performance, structure and validation items of the log. **Item 1 measured, not changed:**
   `foldProfile` with `DataWeights` grows mildly faster than linear (18× for 10× the data at
   128 channels), bounded by its 2 GB cap; a touched-cells-only `addTo` (bit-identical) was 35 %
   slower at 0.1 s and 22 % faster at 1 s → reverted (log: better design if ever needed).
   **Item 34 done 13 Oct:** `main` no longer stops in `validateTOA` when no TOA is valid (prints a
   note). `data/` remade at 1 MHz by Jasper's `main` run 13 Oct 12:05 (8 TOAs, 2.956 µs).
   **Item 30 done 13 Oct:** `tests/runAllTests.m` (one session, dependency order, summary table;
   all 13 passed, 6.3 min, Claude's run in an isolated copy). **R1 done 13 Oct:**
   `tests/testGeneratePulsarSignal.m` (§5.1), first in `runAllTests`. Both validated (Jasper's run 13 Oct: the 13 tests and testGeneratePulsarSignal all passed).
   **Item 3 done and validated 13 Oct** (Jasper's run: `makeTestData`, then `runAllTests` 14/14 in 6.8 min): the unit tests no
   longer read main's files. `tests/testParams.m` = their frozen settings (the seed-43
   reference: the same values as `pipelineParams` on 13 Oct), all paths under `data/test/`;
   `tests/makeTestData.m` (run once) checks that `data/` is that reference (9 checks of the
   info chain) and copies it there (infos rewritten to `data/test/`; 272 files, 2.2 GB:
   IQ, full-band dedispersed, envelope, the two channel sets, the channel power file, the
   three frozen references of `data/mc/`). The 12 tests that read data call `testParams`
   instead of `pipelineParams`. Effect: `main` runs and `pipelineParams` edits no longer
   change what the tests check (the cause of the 9 Oct f_out mix-up of item 2). The
   `make*Reference` scripts still write to `data/mc/`; re-freeze with
   `makeTestData('Overwrite', true)` only on purpose. `testFoldWeights` now compares the
   fold info's `sourceFile` by file name (the folds stay bit-identical). Claude's validation
   in an isolated copy: `runAllTests` 14/14 with everything but `data/test/` moved out of
   `data/` and `pipelineParams` changed (−20 dB, RFI on, fs 500 MHz, nBin 1024); refusals
   (`exists`, `source` with `data/test/` untouched, `testParams:noData`) as designed.
   Jasper made `data/test/` in the repo (13 Oct) and ran `runAllTests` on it: 14/14.
   Item 2 then validated by Jasper's `main` run (above); item 34 (no valid TOA) checked by
   Claude only (it does not occur in a normal run).
   **Full read-through 13 Oct** (`2026-10-13_full-review.md`, 9 findings beyond the 33): **items 1
   and 2 done 13 Oct** (Claude's checks; item 1 in `main` validated by Jasper's `main` run 13 Oct:
   no warnings; the script parts of items 1–2: Claude's checks only). Item 1: `checkConsistency` now
   checks every sky and receiver parameter (new `functions/checkSkyFiles.m`, also used by
   `runMonteCarlo`, `runRFITest`, `runLockedRadar`, which stop on a mismatch; §3). Item 2:
   `runMonteCarlo`, `runSNRSweep`, `runH0` run the full band only and now warn when `frontEnd`
   is not `'fullband'` or RFI is on (no excision); their headers no longer claim to match
   `main.m` with the channel path. Then (Jasper: "continue the quick fixes"), text only:
   item 6 (parameters page commit line), item 7 (§3 IQ rate 800 MHz; §4 rewritten around the
   seed-43 set, the 30 Sep plan kept as one paragraph), item 8 in part (`main.m`: which plot
   switches are full band only); item 5's fact documented (§4, parameters page: why 9 vs 8
   complete turns; Jasper's question, checked on the fold files). Open, for Jasper: items 3
   (edge-channel taper), 4 (out-of-band receiver noise), 5 (whether to shorten the per-channel
   guard), 8 (a channel-path optimum, needs a per-channel `expectedPowerModel`). Item 9 done 13 Oct
   (Jasper: "delete the orphan files"): `data/test_dispersed_IQ_modulated.dat` + info (30 Sep,
   nothing reads it) and `data/chan/test_dedispFB_chan_*` (129 files, old tests' 12:31 run; the
   test now writes to `data/test/chan/`), 789 MB, moved to the Trash
   (`~/.Trash/PulsarSimMatlab-orphans-2026-10-13`, restorable until emptied). Kept:
   `data/chan/test_dedisp_chan_*` is not an orphan (the source `makeTestData` copies when
   re-freezing, and `makeFoldReference` reads it); `data/mc/` kept.
   **Deeper analysis 13 Oct** (`2026-10-13_deep-analysis.md`; read-only, independent numpy
   checks, nothing changed). Findings:
   - item 3 explains the whole 2.2 % channel-vs-full-band error-bar gap (pulsar-only taper
     1.1 % + `ChannelGain` 1 in six edge channels 1.0 %; a realistic receiver: 0.37 %);
   - default excision blanks bright pulsars (≥ 0 dB) and noise-free runs (**done 14 Oct**: limit
     in `detectRFI`'s help, warning `main:brightExcision`; log `2026-10-14_small-fixes.md`;
     validated 15 Oct, Jasper);
   - `MaxRedChi2` 2 is 130σ on the channel path (B5e's χ² 1.22 passes; decided 16 Oct: keep 2,
     report `pChi2`, §5.8);
   - "−54 dB" is −51 dB for J0437 in `snrDB` terms (the simulator at −54 dB: ~62 h per TOA);
   - the Rice factor is misread as a trial count on three docs pages (true ~60 trials);
   - item 5: no usable guard recovers turn 0;
   - `fitOptimal`'s convergence flag is dropped (**done 14 Oct**: `toa.converged`, counted in the
     summary; bit-identical otherwise; validated 15 Oct, Jasper's `runAllTests`);
   - SNR per turn 360·ρ on the default path (the rule says 373·ρ).

   Confirmed: every key constant, the formulas page, the ground-truth rule, no timing offset,
   full determinism. For Jasper to choose.
   Wider round (same log, §13–17):
   - the Rice threshold is exact by a 10⁶-profile Monte Carlo with the fold's bin correlation
     (P_FA 1.00e-3 at η 4.155; 0.95e-4 at the Rice 1e-4 threshold);
   - **block D must model the pulsar's binary orbit** (J0437: ~3 s per 20 h fold; §9);
   - the fold needs a position prior of ≲ 4 km for J0437;
   - a first 4-pulsar fix is ~300 km after ~2–3 weeks (30° S, worst case);
   - all 109 option defaults, 407 docs links, the docs' recomputable numbers and the figures
     check out.

   Docs errors fixed in `27ce31f` / `ac9ae3f` (Rice factor, LTE "planned", 800 MHz, limits
   "< 1 %", channels result, scenario ρ conventions, 373·ρ, sweep file names). Open:
   - the roadmap's "commit pending": fixed 13 Oct (docs rewrite session, `2026-10-13_docs-rationale.md`);
   - whether the 1 Oct noise runs validate the noise versions of `plotDetectedPower` /
     `plotFoldCheck` (Jasper);
   - items 3, 4, 8 (Jasper; the χ² threshold decided 16 Oct, §5.8). (The bright-pulsar excision warning: done 14 Oct.)
     (Status 23 Oct: item 3 parked together with the per-channel noise calibration as one block, Jasper 19 Oct
     (`2026-10-19_processIQ.md`); the calibration was then built as an option on 20 Oct (§9 "Flat spectrum"); items 4
     and 8 still open.)

13. **[todo, later] Every TOA correction in the timing model (Jasper, 23 Oct 2026: "we need to take into
   account all corrections for the toa, as every missing piece will disrupt the timing"; fix block D's
   timing limitations after the review of C and D).** Log: `2026-10-23_review-C-D.md`.

   **Why.** The navigation fit reads every unmodelled delay as position or clock: 1 µs is 300 m of light
   travel. A TOA folded across passes also needs the phase to stay coherent over the gap. Today's TOAs
   (~700 µs for B0329+54) hide the sub-µs terms. Millisecond pulsars (µs TOAs) and real data (block F) do not.

   **Simulation caveat.** The truth (`trueResiduals`) and the observer (`makePredictor`) use the same
   `delayModel`. A term missing from `delayModel` is therefore missing on both sides, and no run shows its
   effect. Each fix has two halves:
   - (a) the observer's model gets the term (needed for real data);
   - (b) the truth gets it too, with an option to leave it out of the observer, so a run measures what
     the omission costs.

   **End-to-end check (proposal).** Compare `delayModel`'s total delay with PINT or TEMPO2 for the same
   site, times and pulsar. Whatever the difference shows is a term still missing, including ones not in
   this list.

   **Modelled now:**

   | Term | Size | Where |
   |---|---|---|
   | Roemer: Earth's orbit, Earth's rotation, ship motion | ±499 s; ±21 ms | `delayModel`, `makeTrajectory` |
   | Einstein: TDB − TT, plus the site term | 1.66 ms; ~1 µs | `delayModel` (from DE440 with `'Ephemeris'`) |
   | Shapiro delay of the Sun | −17 … +6 µs (B0329+54) | `delayModel` |
   | Wave-front curvature | ~1 µs (B0329+54) | `delayModel`, only when `psr.distance` is given |
   | Precession, nutation, apparent sidereal time | ~40 km at the site since J2000 | `delayModel`, with `'Ephemeris'` only |
   | Receiver clock | ms | `makeClock`; the clock states in `navFit` / `navFilter` |
   | Spin-down F1 | – | `makePredictor` (`runShip` sets F1 = 0) |

   **Missing, 1 µs and above:**

   | Term | Size | Status | Fix would go in |
   |---|---|---|---|
   | Pulsar position at the epoch: proper motion, parallax | 1 mas gives up to 2.4 µs (annual). B0329+54 moves ~19 mas/yr (VLBI, Brisken et al. 2002; to check): ~47 µs per year since the position epoch | not modelled: `psr` holds raDeg, decDeg only | `delayModel` (pmRA, pmDec, posEpoch, parallax) |
   | Pulsar binary orbit (J0437) | ~3 s per 5.74 days (projected size 3.37 lt-s; ~0.15 s per hour, ~3 s within one 20 h fold, §9) | parked (handover-D) | `makePredictor`, `trueResiduals` (ELL1) |
   | Doppler-shifted dispersion delay | ±7.1 µs (B0329+54) | open, §10 "Open items" (after item 4) | `delayModel`: DM term at the barycentric frequency |
   | DM variations | 2.1 µs per 10⁻³ pc cm⁻³ | not modelled (§9) | sub-band TOAs, DM fit |
   | Spin ephemeris age, timing noise, glitches | unknown: needs a literature number per pulsar | not modelled; not listed before (context check 22 Oct) | truth: a red-noise phase; observer: a current ephemeris |
   | UT1 − UTC | ≤ 0.9 s of rotation: up to ~260 m east at 52° N (~0.9 µs) | parked (`'DeltaT'` is one number) | IERS Bulletin A |
   | Instrumental delays (cables, mixer, SDR, channelizer filters) | unknown. The constant part merges into the clock offset; the frequency-dependent part looks like DM | not modelled | calibration (block F) |
   | Absolute time stamps of the SDR (UTC → TAI → TT, leap seconds) | seconds, if wrong | not modelled: the simulation runs in TT | block F |
   | Earth orientation in the navigation rows | < ~6 km on the fitted offsets | parked (handover-D) | `navFit`, `navFilter` |
   | Clock wander inside a long TOA | a few hundred µs over a day (crystal) | parked (handover-D) | an extra variance per averaged TOA |
   | Analytic ephemeris (the default) | Earth up to 3.2e5 km off; B0329+54's Roemer delay up to 0.66 s off | shared by truth and observer in the simulations | real data must use `'Ephemeris'` |

   **Missing, below 1 µs (matter for millisecond pulsars):**

   | Term | Size | Status | Fix would go in |
   |---|---|---|---|
   | Solar-wind dispersion | ~0.1–0.5 µs away from the Sun; µs within ~10° of it | not modelled; not listed before | `delayModel` DM term with a solar-wind density model |
   | Shapiro delay of the planets | ≤ ~0.2 µs (Jupiter), usually tens of ns | not modelled; not listed before | `delayModel` shapiro |
   | Ionosphere | 3–70 ns | open, §10 "Open items" (after item 4) | GNSS TEC maps, or the sub-band DM fit |
   | Troposphere | ~8 ns at zenith; ~22 ns at 20° elevation | not modelled; not listed before | a mapping function of elevation |
   | Polar motion | ~10 m: ~33 ns | parked (handover-D) | IERS Bulletin A |
   | Antenna position on the ship (lever arm, attitude) | a few m: ~10 ns | not modelled | `makeTrajectory` offset (E3) |
   | Scattering | ~0.4 ns at DM 5; µs at DM ≳ 100 | not modelled (§9) | – |

   **Roadmap (23 Oct):** this item is step E2 of the revised block E (§11).

   **Order when fixing (proposal, for Jasper).** First the µs terms that hit today's pulsars and the real
   data: the pulsar's position at the epoch, the Doppler-shifted dispersion term, UT1 − UTC, and
   timing-noise numbers. Then the sub-µs terms for millisecond pulsars. Each term follows the usual rule:
   physics first, one function at a time, a test against a closed form or the PINT/TEMPO2 reference.

14. **[done, closed 22 Oct] Block D: motion, barycentric phase prediction, the clock and the navigation fit**
   (added 23 Oct in the catch-up; handover `logs/2026-10-22_handover-D.md`; history `logs/2026-10-20_blockC.md`, D
   sections; docs `prediction.html`, `clock.html`, `simulator.html#truth`, `navigation.html`, `localisation.html`).
   Decisions (Jasper, 21 Oct): (1) the analytic Earth orbit first, DE440 at the end of D behind the same interface;
   (2) a phase predictor built from the timing model, delayModel and a trajectory provider (the entry point for sensor
   fusion: planetary plus vehicle motion, a Kalman-like predictor); (3) first deliverable: the 2-D equatorial offset of
   a fixed site from B0329+54; the observer folds with its own clock estimate (D3c option (a)); several pulsars in
   simultaneous digital beams; the 'Start' switch "self" / "calibrated".

   | Step | What | Status |
   |---|---|---|
   | D1 | makeTrajectory, delayModel (§5.29–5.30) | validated (Jasper's runs, 22 Oct) |
   | D2 | makePredictor, foldProfile 'Predictor' (§5.33, §5.7) | validated |
   | D3 | trueResiduals, makeClock, the simulator's truth in runScenario (motion) (§5.34, §5.32, §5.37) | validated; runScenario motion: Claude's runs |
   | D4a, D4b | navFit (robust batch fit, the clock as correlated noise; 'Predict') (§5.35) | validated |
   | D4c | planning study expNavPlan; 'ClockPrior' (§5.39, §5.36) | validated |
   | D4d | navFilter (Kalman filter + smoother); runShip (closed loop) (§5.36, §5.38) | navFilter validated; runShip: Claude's runs (seed 1 worst flux reproduced by Jasper 23 Oct) |
   | D4 fix | TOAs as time-averages: toa.tSub in navFit / navFilter | validated (Jasper's run, 22 Oct) |
   | D5a–d | loadEphemeris (DE440), delayModel 'Ephemeris' (TDB − TT from DE440, precession + nutation), 'DeltaT' (§5.30–5.31) | validated |

   (Table from handover-D, "State".) Results: §7.4–7.5. Parked: §9 "Parked at the close of block D". Since 23 Oct
   navFilter and runShip are parked as a whole; the trajectory interface stays (§11).

15. **[open, noted not implemented] Observations of the review of C and D (22–23 Oct)** (added 23 Oct in the catch-up;
   `logs/2026-10-22_review-C-D.md`, `logs/2026-10-23_review-C-D.md`; review-week rule: refinements noted, minor ones
   fixed). Review status: parts 2–3 done (fast simulator, RFI in the simulator); to go: part 1 (processing boundary,
   short) and parts 4–8 (geometry and time, clock, prediction and truth, navigation, scenario drivers) — agenda in the
   22 Oct log.

   | # | Where | Observation | Weight / where it goes |
   |---|---|---|---|
   | S2-1 | simulateFold.m:489 | `permute(WX, [1 2 3 4])` is a no-op | minor cleanup |
   | S2-2 | noise model | the variance uses the bin mean m_j², not the mean of m² over its time bins (as estimateTOA) | 2nd order, bright pulses only |
   | S2-3 | simulateFold.m:289–291 | with 'RFI', defaults recognised by value (BinDt 1e-6 given explicitly = not given) | harmless |
   | S2-4 | 'NPol' | RFI taken as independent in the two polarizations; real RFI often correlates | optimistic; E4 |
   | S2-5 | scintField | Gaussian ACFs; real ones heavier-tailed; no refractive variation | may understate long fades (B0950+08 in E) |
   | S2-6 | time base | turns on a regular time grid; real sub-ints hold whole predicted turns (length off by v/c ~1e-4) | understanding, no effect |
   | T2-1 | tests | agreement with the voltage chain rests on experiments without PASS/FAIL; nothing flags a drift between chain and simulator | the main gap; a regression check from the weak-regime numbers is an option |
   | T2-2 | tests 1, 14 | the smoothing kernels are not resolved by the wide test profiles (leaving out the assignment triangle changes the peak by 4.4e-5 / 2.8e-4, under the 5e-4 limit; J0437 at NBin 512: 2.9e-3) | low; a narrow-pulse case would close it |
   | T2-3 | tests 4, 8, 12, 14, 15 | pulls of 1 show consistency, not realism (the simulator draws the observer's model) | fine in the weak regime; ~5 % optimistic at high SNR |
   | T2-4 | tests | not tested: coverage and scintillation warnings, the memory limit, copied weights with several channels, scintillation with RFI, the scintillation stream leaving the noise draws unchanged | minor |
   | A-1 | mergeSubints.m | merged predictor folds tagged with the f0 model | **fixed 23 Oct** (§8 #13) |
   | A-2 | adaptiveSubints.m:91 | T0 at the predicted phase: with a phase error ~ the pulse width, groups grow or never close; harmless for B0329+54, matters for J0437 (FWHM 0.141 ms = 42 km of light travel) | for E (MSPs) |
   | A-3 | 'AcrossGaps' default false | an incomplete last group of a pass is not continued; merging over a gap needs a phase model that holds across it (item 13) | design note |
   | A-4 | adaptiveSubints.m:90 | `oneSubint` gives detectPulsar the last member's times; detectPulsar does not read them | harmless |
   | P3-1 | RFI profiles | two generations; drivers read the old one | **done 23 Oct** (option a; §5.28, §7.3) |
   | P3-2 | rfiProfile | the lags' estimation noise is taken as real per-channel noise: ±0.5 % (7 lags) to ±1 % (30 lags) in the long-run noise ratio at 1 s | low; more lags only in RFI channels, or calibrate longer |
   | P3-3 | rfiProfile 'OnPulse' | finds the pulse with the f0 / F1 model; on real data Doppler moves it ~1e-4·t (0.36 s per hour) | for F (a predictor in processIQ; family of A-1) |
   | P3-4 | profile files | do not record the excision settings that made them | minor |
   | known | blanking | data-dependent blanking (false flags cut narrow carriers' peaks: blanked bins +4–9 %); halved by the per-channel thresholds; simulateFold assumes independent blanking | recorded 21 Oct |
   | — | drivers | nothing automatic runs main.m (bug #12 went unseen for two days) | options: main.m in the validation list, or a short-L test of the drivers' local functions |
   | — | runScenario | reruns need edits in the file (variants, motion) | a settings hook as in runShip (proposed) |
   | — | runAllTests.m:4, docs tests.html | "6–9 min for all 25" | 9.6 min in Jasper's run (23 Oct) |

   From the late update of `logs/2026-10-22_handover-E.md` (context check, worst-flux ship, code map), for E: E1 as
   first drafted was off the critical path (expNavPlan already answers what extra northern pulsars add); D's 73 km is a
   smoothed (hindsight) number; runShip has no RFI or scintillation and B0950+08 is a single Gaussian; navFilter puts
   the port's 1 km prior at the first TOA (9–14 h after departure at worst flux); runShip's file tag would overwrite
   D's files in runs with another clock, RFI or scintillation; navFit / navFilter leave out the clock's flicker. Most
   of these are parked with the ship since 23 Oct.

16. **[todo, draft] Actions from the risk register (2 Nov 2026; Jasper: "can you think of all scenarios in which
   something goes wrong in this pipeline, rate their probability x impact, and put tests + developments on the to-do
   list if they require action").** Register: `logs/2026-11-02_risk-register.md`, 39 scenarios FM-1…FM-39 rated
   P × I (1–5 each), highest first. The ratings are a draft for Jasper's review. The actions below are new; the
   register's other scenarios are already on this list (items 11, 13, 15, the review list D1-x / D2-x) or need none.
   In order of priority, none built:

   | # | Risk | Kind | What | Fits in |
   |---|---|---|---|---|
   | 1 | FM-11 | test | Daily (solar-day) rate term in `makeClock`, 10⁻⁹–10⁻⁷; `expNavFit` 30/100 days: position bias per amplitude (D1-17 raised; a TCXO's ±1 K daily swing ≈ 70–700 km on B0329+54, estimate). Then OCXO or temperature as a regressor; for F, log the SDR's board temperature. **Test written** (`testNavFitFaults` 1, Claude's run 2 Nov): the bias matches c A sinc(Δω T/2)/cos δ to 0.1 %; 2.3 σ (30 d) and 3.7 σ (100 d) at 10⁻⁸; χ² blind at 30 d; the crystal clock model absorbs none | before E5 |
   | 2 | FM-8 | dev + test | Inverted-band switch in `processIQ` + test; for F, check mapping, band edges and sample rate with a known line (GPS L1) | before F |
   | 3 | FM-9 | dev + test | F ingest: SDR time stamps and overflow flags, gaps zero-filled and blanked, absolute time; test now with clock steps in `trueResiduals` → `expNavFit` | F (test in E) |
   | 4 | FM-10 | test, then dev | `runScenario` with an uncalibrated ±2 ppm clock; if no TOAs, a rate search at acquisition (~40 trials), trials in the false-alarm budget | E3, E5 |
   | 5 | FM-33 | test | `expSimVsChain` and `expSimRFI` as PASS/FAIL tests in `runAllTests` (T2-1) | day 5, or E3 |
   | 6 | FM-3 | test | B0329+54's abnormal mode (15 %, spells of hours) in `simulateFold`: TOA offset and position bias with one template | E1, then E3 |
   | 7 | FM-4 | test | A spin-rate error and a glitch in one pulsar of a multi-pulsar `navFit`: bias, or a visible trend | E2, E3 |
   | 8 | FM-18 | dev | RFI survey at the site with the real hardware (a day of spectra and time series); extends `rfiRealistic`, settles D2-22 | F, early |
   | 9 | FM-2 | dev | Tsys(t) in the simulator: the Sun (main beam, sidelobes) and the sky toward each pulsar | E3 |
   | 10 | FM-24 | dev, small | `processIQ` warns or refuses when real data come without `'Ephemeris'` | before F |
   | 11 | FM-17 | dev, small | `processIQ` warns when the blanked fraction is above a limit (e.g. 5 %) | any time |
   | 12 | FM-26 | test, then dev | Random-phase TOAs injected into `testNavFit` / `expNavFit`; a long `simulateFold` H0 run to 10⁻⁴–10⁻⁶; if needed a uniform outlier component or a residual gate in `navFit` (low after the check: adaptive groups leave ~0.1 noise false TOAs per 30 days) | E3 |
   | 13 | FM-12 | test | ADC bits, clipping and LNA compression with a strong radar through the excision (D1-11) | E4, F |
   | 14 | FM-15 | test | Polarized profile, parallactic rotation, X/Y gain imbalance: position bias | E4 |
   | 15 | FM-34 | test | Pulsar-free real recordings through `processIQ`: χ² and false alarms on real noise (T2-3) | F, first test |
   | 16 | FM-27 | dev, low | Per-pulsar error scale (EFAC) and outlier fraction estimated in `navFit` | E3 |

   **Hold (2 Nov):** Jasper: "let's hold off on the navigation tests, because we'll redesign that part next week, I have
   some changes in the project final deliverable". The navigation-side items (the FM-9 test, FM-4, FM-26, FM-27; FM-29 and
   FM-31 in the register) wait for that redesign; the FM-9 case design is kept in the register log.

17. **[todo, draft] Actions from the real-hardware review of the existing stages (3 Nov 2026; Jasper: "can you look for
   possible problems after real implementation in the design of the existing stages (except the nav filter) and write
   tests for them? Take your time, go autonomously for now, I am studying").** Log: `logs/2026-11-03_real-hardware-faults.md`.
   Three new scenarios (FM-40 quantization, FM-41 the bandpass against the fit's equal channel amplitudes, FM-42
   common-mode gain noise) are in the register. Two new test files cover them and FM-8, FM-9 (its processing half), FM-13
   (DC) and FM-39: `testFrontEndFaults` (voltage chain, ~7 min) and `testFoldFaults` (fast simulator, ~3 min). Both
   pass in Claude's runs and wait for Jasper's run. No code changed. None of the actions below is built:

   | # | Risk | Kind | What | Fits in |
   |---|---|---|---|---|
   | 1 | FM-42 | measure, then dev | The receiver's total-power stability (Allan variance on a load or cold sky, 0.1–100 Hz) gives the 1/f knee. With a knee above ~1 Hz: a noise check per harmonic band in `detectPulsar`, and the lowest harmonics left out or whitened. With a 10 Hz knee, B0329+54's unknown-phase false alarms go from 10⁻³ to 0.36 per sub-int. In E4, independent element LNAs average down; common parts do not | before F; E4 |
   | 2 | FM-41 | dev, small | `foldToTOA` passes `ChannelGain` = each channel's mean power (normalized), × the pulsar's spectrum when known. Today it stays 1: SNR ×0.93 for a 6 dB bandpass tilt, ×0.84 for 10 dB. The test shows the measured gains restore the flat SNR | any time |
   | 3 | FM-40 | decision | Transport format: sc16, or sc8 with the noise at ≥ 2–4 LSB (×0.93 at 1 LSB, the level with room for a +40 dB radar), plus a clip flag | before F |
   | 4 | FM-12 | dev | The SDR's overflow and clip flags into the F ingest (with FM-9's gaps). A saturated ADC suppresses the noise in every channel during a radar pulse, unflagged outside the frequency guard | F |

   FM-9's planned ingest (zero-fill the gap and blank it) already works with today's `blankChannels`/`blankingWeights`
   (test 3b). FM-8's switch and known-line check stay item 16's action 2; its test now exists.

 18. **[todo] Actions R1–R21 of the risk register (research of 21–24 Nov 2026; Jasper, 10 Dec 2026: "i think all of them are
     reasonable points, keep them").** Full text in `logs/2026-11-02_risk-register.md`; the same list is on the roadmap
     page ("Open items"). By where they fit:
     - **Navigation (first):** R1 a pass through a fixed beam in the fast simulator, then the position fit for one beam, two
       beams and a mount; R2 `navFit` with a phase and a rate per pulsar and a clock segment per restart; R4's test (the
       cost of a daily clock term, in `testNavFitFaults`).
     - **Software before real data:** R3 (one par file per pulsar converted to TDB, proper motion, UT1 from Bulletin A, the
       PINT check); R6's model (mobile blocks, DME, a long-pulse radar; longer windows in `detectRFI`); R9 (polarization
       gain imbalance, with item 8); R10 (slow refractive gain); R11 (public voltages; the Dwingeloo file is in
       `data/camras_B1642-03/` since 10 Dec); R18's software part (the confirmation set, on that file).
     - **First light or the antenna team:** R5 (lock status and temperature in the data), R6's survey, R12 (SEFD on the Sun
       or Cas A), R13 (what the SPDT does), R17 (total-power spectrum), R20 (tilt and rotation as mounted).
     - **A rule:** R21, every S/N names its convention (ours: the matched filter on the full profile).
     - **Closed:** R7 (in the Task 2.4 requirements), R8 (dropped 23 Nov), R14 (fixed for now, 24 Nov; the 2.6° tilt still
       goes to the team), R15 (design point of 23 Nov), R16 (measured on the sky; the path-length tolerance is still to
       ask), R19 (10 Dec: an external 10 MHz and PPS for the first detection).

**Deferred / low priority**
- **Phase F**: weighted radiometer-model fit in `estimateTOA` — only gains at high SNR
  (§7), not for the weak-signal target. (Not block F, the real implementation.)
- **Receiver noise does not pass W_f** in the simulation (real noise passes the same
  analog bandpass as the sky signal); < 1 % in SNR; fix by making the dispersion band
  slightly wider than the analysis band if needed (`2026-10-05_fidelity.md`). (On the default channel path the
  same effect is the full-review item 3 edge-channel mismatch: +2.5 % in σ_TOA against +0.4 % on the full band, the
  whole 2.2 % channel-vs-full-band gap; docs `limits.html`, "Signal and receiver"; parked with the calibration, 19 Oct.)
- **Real data**: the receiver bandpass is not ideal (ripple, slopes) and not known
  exactly → measure W² from the off-pulse spectrum (or off-pulse var/mean²) and multiply
  it into W for the statistical bandwidth (∫W²)²/∫W⁴ (§6).
- **Idea: fold and correlate in the dispersed domain (Jasper, 9 Oct 2026; investigated,
  parked — not to be implemented yet).** Skip coherent dedispersion: per channel, the
  delay to `refFreq` goes into the fold or the template (exact, free), the in-channel smear
  into the template. Estimate (`2026-10-09_dispersed-domain.md`): TOA error ×1.003 (simulated
  pulsar) / ×1.012 (J0437) at 3.125 MHz channels, Vela needs ≤ 0.8 MHz channels;
  arithmetic about halves (the filterbank then dominates); bigger gains in memory, file
  size and `blankingWeights`. Needs independent channels (cheap trim), per-channel delay and
  smeared template.
- Optional percentile colour limits in the RFI check figures.

**Done (details in §7 and the logs)**
- Phase C refactor (`pipelineParams`, helpers in `functions/`): `main.m` runs; bit-identity
  vs before not checkable (no earlier numbers kept), the first noisy run after it is the
  reference (`2026-10-01_session.md`).
- −5 dB / L = 1 s run (phase B): confirmed by Jasper, numbers never recorded; superseded
  by the L = 0.1 s reference (seed 43: SNR 93.4, σ 2.880 µs) and the Monte Carlo.
- `runMonteCarlo.m` (ratio 0.950, χ²_red 0.91, 72 % within 1σ); seed 43 = main
  (built-in check, §7).
- −20 dB reference test (`subintPeriods = 10`, L = 1 s): superseded by the phase D/E SNR
  sweep and the TOA threshold sweep at −20…−15 dB (§7).
- Phases D (SNR sweep) and E (noise normalization, NP detector, `flagChi2`, good TOAs,
  long H0 run); TOA threshold (SNR per sub-int ≥ 6–7); centroid offset (fluctuation of
  seed 43). Block 1 closed 6 Oct.
- Bandpass filtering / noise bandwidth review (5 Oct, `2026-10-05_fidelity.md`): all
  effects ≤ 1.5 %; flat-band prediction fixed in `expectedPowerModel`.
- RFI types observed and validated (5 Oct, §7); red. χ² flag done in phase E; RFI
  excision moved to Block 2.
- Reference scenario (6 Oct, §11): questions answered, psrcat table, DM target 100,
  T_sky in T_sys.
- `MaxMemoryGB` default 16 GB in `applyDispersionStream`; generator progress print per
  ~10 %; `*.asv` git-ignored.
- (Added 23 Oct.) Block A (8 Oct), block B (9 Oct), the processing boundary (19 Oct, item 7), block C (closed 22 Oct,
  item 3), block D (closed 22 Oct, item 14); results §7.1–7.6.

---

## 11. Roadmap

**New objective, 2 Nov 2026 (Jasper), for the navigation redesign in the week of 9 Nov:** "the new objective is to
estimate the location of a static array somewhere on earth, locking onto multiple pulsars using digital beamforming, and
estimating the location of the antenna in this static setting (but the Earth moves, of course)". It keeps the 23 Oct
endpoint's static array, several pulsars and beamforming, and the full Earth motion. What is new is "somewhere on earth":
the site is not known beforehand. The test will probably still be done in the Netherlands (Jasper: "the test will
probably be done in the netherlands, yes"). The dead-reckoning navigation filter (`navFilter`, `runShip`), parked
since 23 Oct, stays parked (Jasper: "but this means we can later park the DR nav filter"). The ship stays the next
goal after the field test: "let's not develop for that now, as we first want static positioning as a field test. Do
keep all of the documents for it though, it is the next goal in the succession of this project." The ship's code,
docs, notes and tests are kept as they are. [Update 20 Nov 2026, Jasper: "the end goal right now is just a static site". The ship is
not a stated goal at present; its code is archived in `old/moving_platform/` since 5 Nov.] Points for the redesign (not decisions):
- The pulsar set depends on the latitude (J0437 only from the south); the worst-case design may need a range of sites.
- An unknown site means a large position prior (FM-23 rises). An equatorial offset of up to 12,700 km gives B0329+54 a
  daily sine of up to ~25 ms, changing by up to 1.8 µs/s, so an hour's fold smears by ~6.5 ms, B0329+54's pulse width.
  Acquisition then needs short folds or a search over trial sites. A millisecond pulsar is ambiguous beyond ±863 km
  (J0437), so slow pulsars would narrow the site first.
- A full 3-D position needs the polar component, which `navFit` "self" cannot see: it merges with the per-pulsar
  constants c_k. With the pulsars' absolute phases known (the profile's reference point tied to the timing model), only
  the common clock offset stays unknown, and pulsars at different declinations give the polar component (FM-29).

**Revised 23 Oct 2026 (Jasper): block E leads to one endpoint, a fixed position on Earth from several pulsars.**
Jasper: "I have a clear endpoint of the development pipeline for now: estimating a fixed position on earth using multiple
pulsars. We can develop towards that point, and refine as much as possible." Decisions the same day:
- site: the Netherlands (~52° N), where it will be tested;
- flux: "design for worst-case, get more ToA's if better";
- the Earth–pulsar motion stays in full; the navigation filter (navFilter, runShip) and the vehicle-motion uncertainty
  in the fold are parked;
- all 18 data streams (9 elements × 2 polarizations) are processed, with digital beamforming (20 Nov 2026: the array is 4×4,
  so 16 elements and 32 streams if every element stays dual-polarised; "Array layout" below);
- integration time: as short as possible; the fast simulator may run as long as needed;
- later: the target precision and the array hardware.

Steps (docs/roadmap.html#blockE; log 2026-10-23_review-C-D.md):

| Step | Content |
|---|---|
| E0 | review week, five sessions, more if needed (agreed 26 Oct), in the order of docs/pipeline.html's stage table (stages 1–3 done by Jasper): day 1 stage 4 applyIQmodulation, 4a makeClock, 5 applyInverseDispersion, 6 detectPower; day 2 the channel path (5a channelizeIQ, detectRFI/periodicRFI, blankChannels, 5b dedisperseChannels, 6b detectChannels, blankingWeights); day 3 7a prediction (makeTrajectory, delayModel, loadEphemeris, makePredictor), 7 foldProfile (+ 'Predictor'), processIQ; day 4 8–9 TOAs (foldToTOA, estimateTOA, detectPulsar, validateTOA), 10 navFit (navFilter briefly); day 5 the simulator rows (trueResiduals; simulateFold etc. reviewed 23 Oct), main.m run control and drivers, speed, main.m smoke run, end-to-end walk, housekeeping, choice of refinements; every smaller detail on one running list |
| E1 | the pulsar set from 52° N: catalogue values with sources, measured profiles; expNavPlan on them picks the beams |
| E2 | the complete Earth–pulsar timing model (§10 item 13), each term switchable in the observer; PINT/TEMPO2 check |
| E3 | the multi-pulsar fixed-site solution in the fast simulator (beams, shared clock, RFI, scintillation; joint navFit; Monte Carlo); precision against integration time at worst-case flux |
| E3b | extra beams and sub-threshold pulsars: long coherent folds, a direct position fit to all folded profiles |
| E4 | the array: all data streams at voltage level (32 for the 4×4 array of 20 Nov 2026 if it stays dual-polarised; 18 for the 3×3 array before), the beamformer (per-channel steering weights after channelizeIQ, simultaneous beams), polarizations (two beams with the same weights, detected and added), element calibration; then E3 rerun with the measured beam properties |
| E5 | the oscillator (TCXO, OCXO, Rb) and the clock's flicker term in the fit |
| E6 | the shortest integration time for a target precision; the levers |
| F | real recordings at the Netherlands site through the same code |

Status (docs `roadmap.html#blockE`, 23 Oct): E0 under way (review parts 2–3 done; §10 item 15); E1 next; E2–E6 open.
Physics answers given on 23 Oct (`2026-10-23_review-C-D.md`): polarizations in E4 as two beams with the same steering
weights, detected and added (√2), not coherent X+Y and not a TOA per polarization; integration time: the equatorial
components go as 1/√T (B0329+54 alone ±31 km east at 30 d, ±16 km at 100 d nominal; ±80 / ±43 km worst), the polar
component with the crystal clock flat in time (64 km nominal); extra beams cost computation, not observing time:
B0950+08, B1642−03, B1929+10 add ~16, 19 and 4 % of B0329+54's information, mainly the polar component (64 → 40 km in
30 d); at worst-case flux the two weak ones give no TOA → E3b.

The plan of 6 Oct below is kept for its history; most of it is done or part of E or F. (Status 23 Oct: block 1 done;
block 2 — excision done (blocks A, B), DM check from sub-band TOAs open, the station clock done in D (makeClock), ADC
clock jitter left out; block 3 — relative motion in the fold phase model, the barycentric timing corrections (Roemer,
Shapiro, Einstein) and the navigation solution done in D, several pulsars in runShip / navFit, the infinite-frequency
conversion and the voltage generator's Doppler open; block 4 — the array (4×4 since 20 Nov 2026) and the polarizations are step E4, real IQ
recordings block F.)

**Block 1 – noise and detection (closed 6 Oct 2026; phase F and adaptive sub-int length deferred)**
- Receiver noise + RFI [noise validated at −5 dB (MC); all RFI types validated 5 Oct]
- TOA quality flag (red. χ² ≫ 1 → invalid; RFI-locked TOAs have small error bars)
  [validated: `flagChi2`, good TOAs, 6 Oct]
- Noise normalization (baseline, variance → SNR units) [validated: `detectPulsar`]
- Sub-integration length as a design parameter [validated 6 Oct: SNR per sub-int ≥ 6–7,
  N = (SNR_target/SNR_turn)²; adaptive choice from the data: §10 item 6]
- NP detector (matched filter on folded profile, threshold from false-alarm rate)
  [validated: `detectPulsar`; P_FA nominal down to 1e-2…1e-3, `runH0.m`]
- Re-evaluate TOA estimator under noise; weighted radiometer-model fit
- Monte Carlo harness: over noise seeds [validated: `runMonteCarlo.m`]; TOA error vs SNR
  vs exact optimum, pulsar seed varied [validated: `runSNRSweep.m`, phase D]

**Block 2 – processing robustness**
- DM check: sub-band TOAs (`NChan`), fit vs 1/f² → DM correction ± error
- Convention assertions: dedispersion takes `info_IQ` (fLO, fs, mapping, fRef)
- RFI excision before dedispersion (e.g. spectral kurtosis, time-frequency blanking of the
  radar); test harmonic-PRF radar. Baseline without excision: §7 RFI test.
  **Moved ahead (6 Oct 2026)**: now §10 agreed order items 1–2, with a channelized front
  end (filterbank → blanking per channel → per-channel coherent dedispersion → data
  weights per time bin and channel through the fold), before the fast simulator.
- Clock jitter in the generator and its TOA effect

**Block 3 – navigation physics**
- Relative motion: Doppler/period change in the generator; Doppler/orbital terms in the
  fold phase model; acceleration/period search
- Multiple pulsars (≥ 4) with realistic P, DM, flux, profiles
- Timing corrections: barycentric (Roemer, Shapiro, Einstein), clock corrections,
  infinite-frequency conversion (`bulkDelayRef`)
- Residuals vs timing model; navigation solution (least squares → Kalman)

**Block 4 – later**
- the array (3×3 when written, 4×4 since 20 Nov 2026): element signals with geometric delays; beamforming at IQ level before
  dedispersion
- Scattering, DM variations; polarisation
- High DM (target up to ~100): processing side solved by the channelized front end
  (§10 agreed order item 1); generator side (forward dispersion) still open (§10 item 5;
  needed before realistic pulsars)
- Performance of generation for long simulations; optional fold-in-detection fusion for
  millisecond pulsars
- Real IQ recordings from the hardware into `processIQ` (§10 item 7); the FPGA/GPU port of
  the processing, checked stage by stage against `processIQ` as the MATLAB reference
  (Jasper, 16 Oct 2026)

**Open design decision:** a **reference scenario** (specific millisecond pulsar(s) with
P, DM, flux, profile; receiver: antenna/array gain, T_sys, bandwidth; ground vs
spacecraft; affordable observation time). It fixes realistic noise levels, sub-int
lengths, and turns Monte Carlo curves into "X ns per pulsar after Y minutes". (Decided since: the draft and
answers of 6 Oct below, the Netherlands site of 20 Oct, and the endpoint of 23 Oct at the top of this section.)

**Reference scenario – draft (6 Oct 2026, from Jasper's hardware; questions answered below).**

*Receiver.* 3×3 array (4×4 since 20 Nov 2026, the same area; "Array layout" below), **0.61 m²** (effective or physical: open), **T_sys 60–80 K**, band
**1.2–1.6 GHz** (B = 400 MHz), **ground station**, observation time "as good as possible
for navigation". SEFD = 2kT_sys/A_eff = 2·1.38e-23·70/0.61 ≈ **3.2e5 Jy** (2.7–3.6e5 for
60–80 K; Parkes ~30 Jy, 25 m dish ~1000 Jy).

*Array layout, update 20 Nov 2026 (Jasper: "the array will be still the same area, but now 4x4!").* 16 elements on the same
0.61 m², instead of 9. The collecting area is unchanged, so A_eff, the SEFD, the array gain (~22 dBi), the beam (~15°) and every TOA
and position budget in these notes stay as they are. The fast simulator knows only A_eff, T_sys and n_pol, and no live code depends on
the number of elements (the array is step E4). What changes, all of it Claude's estimate for a square grid that fills the area, not
measured and not simulated:
- streams: 32 instead of 18, if every element stays dual-polarised. **Not yet confirmed by Jasper for the 4×4 array** (item 2 below
  was confirmed for the 3×3 array). The Task 2.4 front-end candidates of 19 Nov were sized for 18.
- element pitch: side √0.61 = 0.78 m, so 0.195 m instead of 0.26 m. In wavelengths over 1.2–1.6 GHz: 0.78–1.04 instead of 1.04–1.39.
- grating lobes: the 3×3 pitch is above one wavelength over the whole band, so it always has them. With 4×4 one appears beyond a
  steering angle of asin(λ/d − 1): about 16° at 1.2 GHz and 6° at 1.4 GHz; at 1.6 GHz one is still present at broadside, 74° off
  axis. A pitch of λ/2 (9.4 cm at 1.6 GHz) would be free of them at every steering angle.
- element gain 4πA/λ² at 1.4 GHz: 10.2 dBi instead of 12.7 dBi (element area 0.038 m² instead of 0.068 m²). The element beam is
  about 4/3 wider, so the array steers further off its axis before the gain drops.
- per-element signal-to-noise: 9/16 of before (−2.5 dB). This matters for calibrating the elements on a sky source, not for the
  beamformed sum.
Jasper also announced, the same day, an update on "the ways digital beams are coming in"; not received yet. It may change where the
beamforming happens and so step E4. Log: `2026-11-20_array-4x4.md`.

*Array, update 23 Nov 2026 (Jasper, after talking with the antenna engineering team: "we have about a 3m^2 effective area array!").*
This supersedes the 0.61 m², the 16 or 32 streams and the digital beamformer of the paragraphs around it; their numbers stay as the
record of what every budget in these notes and in the docs was computed with. Nothing has been rerun.
- The hardware, as Jasper described it: a 4×4 grid of tiles ("patches"), each with 4×4 dual-polarized bowtie elements (256
  elements). Analogue delay-and-sum in two stages, inside each tile and again across the 16 tiles, hardwired to two directions:
  (θ, φ) = (0°, 0°) and (20°, 45°), the second tilted 20° along the grid's diagonal. Two beams × two polarizations = **4 analogue
  outputs** for the whole array. The delays are "fixed for good". So there is no digital beamforming and no electronic steering;
  four inputs fit one RFSoC 4x2.
- Measured, per Jasper: "about 70K of system temperature at the total output". Band still 1.2–1.6 GHz, but with the RFI "about
  150 MHz of 'free area' with Tsys actually at 70K".
- In the team's terms (they specify the receiver by SEFD and sensitivity, not SNR): sensitivity A_eff / T_sys = 3 / 70 =
  0.043 m²/K (was 0.0087); **SEFD = 2kT_sys / A_eff = 6.4·10⁴ Jy** (was 3.2·10⁵); G/T at 1.4 GHz 10.7 dB/K (was 3.8). Time per TOA
  goes as SEFD² / B, a position error as SEFD / √B.
- Claude's arithmetic from 3 m² and 256 elements, not from the team: pitch 0.108 m (half a wavelength at 1.4 GHz), side 1.73 m,
  final beam 7.3° / 6.3° / 5.5° at 1.2 / 1.4 / 1.6 GHz, directivity 29.2 dBi. No grating lobes at this pitch (FM-43's cause is gone).
- The team's goal (Jasper: "ideally, they want to detect a pulsar within a single pass through the beam"). Scaled from the
  simulated 1.93 h per SNR 7 TOA at 3.2·10⁵ Jy, not simulated: B0329+54 drifts through the beam in 0.72 h (FWHM), worth 0.55 h at
  the peak; one pass gives SNR 18 with 400 MHz and **SNR 11 with 150 MHz** at the beam centre (TOA 460 µs), 7 for a zenith-facing
  panel without a tilt (2.6° off centre), 5 on a low-flux day. SNR 7 per pass with 150 MHz needs SEFD ≤ 1.0·10⁵ Jy.
- Position: a pulsar seen at one fixed hour angle gives a TOA per day and **no position** (the site's delay is then a constant that
  merges with c_k). Scale estimates for 30 days and 150 MHz: both fixed beams on B0329+54 (the second catches it 2.2 h from
  culmination) about 120 km, east–west only; the panel on a tracking mount about 10 / 16 km east / north.
- Working assumption (Jasper, 23 Nov: "i think assuming a decent power splitter is okay, beams are on continuously without
  switching"): the two beams come from a power splitter, so both are live all the time with no loss of SNR or integration time.
  Not confirmed by the team: Jasper saw "SPDT" (a switch) in a diagram, role unknown; an alternating switch would halve the time
  per beam.
- Open, with the team: a fixed panel or a mount ("still open to decide"); a measured SEFD or G/T per beam; where the LNAs sit;
  what the second beam is for; what the SPDT switches.
- For the project: the 2 Nov objective's "digital beamforming" and step E4 do not fit this hardware; a reference scenario at
  6.4·10⁴ Jy, 150 MHz and fixed beams needs new runs; the fast simulator has no drift through a beam. None of this is decided.
Log: `2026-11-23_array-3m2-analog-beams.md`.

*The new array as the default design point, later on 23 Nov 2026 (Jasper: "Yes, make default"; "you can still include RFI to make
sure that chain remains tested").* `runScenario.m` has a third design point, `"array3m2"`, as the default of `fluxes`: SEFD
6.44·10⁴ Jy on channels 33–80 of the 128 (1300–1450 MHz, Claude's assumed place for the clean 150 MHz); the RFI profile and the
scintillation band are cut to those channels, so the RFI variants run. `"nominal"` and `"worst"` are unchanged, bit for bit (the
committed script against the edited one: identical TOAs). ρ: B0329+54 −37.98 dB, J0437−4715 −44.22 dB. The script still follows the
pulsar through its pass, which for this hardware is the array on a tracking mount. Jasper's decisions the same day: one design point
(no worst case for the new array); two figures of merit that are not mixed, the integration time per TOA (followed) and the SNR per
pass (a fixed beam); the docs' −54 dB target replaced by the new levels. Results, all Claude's runs:
- followed, clean, 30 d: B0329+54 0.23 h of data per TOA, 86.5 TOAs per day, σ 705 µs (was 1.93 h, 10 per day, 734 µs);
  J0437−4715 1.75 h, 6.9 per day, 12.8 µs (was 15.5–16 h, 13.0 µs). With the modelled RFI and noise calibration 85.2 per day; with
  scintillation 91.4 per day. J0437−4715's error bars are 23–33 % small in the clean runs, and with scintillation 10–11 % of
  B0329+54's TOAs have pChi2 < 0.05: both not looked into.
- a fixed site, B0329+54 alone, followed: ±9.4 km east and ±11.9 km radial after 30 d (was ±29.6 / ±37.2 km), ±5.1 / ±6.5 km after
  100 d. The standard runs' estimates are 26–27 km low for a truth of 100 km and of 1000 km: one shared noise draw, since they
  share their seeds; eight independent draws average 93.2 ± 3.5 km.
- a single pass through a fixed beam (scratch copy; the simulator has no drift through a beam): SNR 11.5 and 459 µs per pass for
  a 6.3° beam, 17.4 and 303 µs if the beam is 15° (Jasper wrote 15°; 3 m² implies about 6°; to be confirmed with the team). One beam
  gives no position; both beams on B0329+54 give 108 km (71 km) along one axis in 30 d.
The docs were moved to this design point on every page the same day (two docs subagents, checked by the main session); what could not
be replaced is listed in `maintenance.html`'s changelog and in the log. `tests/expNavFit.m` and `tests/expNavPlan.m` take the design
point from a `fluxes` setting. Log: `2026-11-23_array-3m2-analog-beams.md`.

*Working assumptions, 24 Nov 2026 (Jasper).* The beam: "3 m^2 in a square array implies 6 deg, thats okay as a working assumption
for now". The mount: "its fixed for now, but we can still show tracking as a what-if scenario". The beams: "splitter is an okay
working assumption". So the fixed panel is the case: B0329+54 at SNR 11.5 per pass (TOA error 459 µs; scratch runs), no position
from one beam, 108 km along one axis from both beams in 30 d. The runs with the pulsar followed (0.23 h per TOA, ±9.4 km east in
30 d, the planning study) are a what-if for a tracking mount. With the panel fixed the array detects and times B0329+54 every day
but does not locate itself; the simulator's drift through a fixed beam (risk register R1) is now the main missing piece. The same
day two observations of the reruns were explained from the saved files: J0437−4715's spread of 1.23–1.33 is a tail of wrong-peak
fits about ±57 µs off (2.5 % of TOAs at SNR 7.3; the core is honest), and B0329+54's 10–11 % with pChi2 < 0.05 under scintillation
comes from channels of unequal pulse amplitude against a fit that assumes equal ones, visible now that a TOA (10–12 min) is shorter
than the scintillation time. Tail fractions at the design point, B0329+54: 1.34 % beyond 3σ, 0.36 % beyond 4σ, 0.14 % beyond 5σ.
Log: `2026-11-24_fixed-panel-and-two-findings.md`.

*Measured on the sky, 24 Nov 2026 (Jasper).* Asked whether the 3 m² and the 70 K were measured for the whole beamformed panel on
the sky: "yes". So the sensitivity 0.043 m²/K (SEFD 6.4·10⁴ Jy) is a measurement of the panel as built, with the analogue sum's
losses inside it. How it was measured (source, date, which beam, which band) is not known here. From the literature research of
the same day: with the array term measured, the remaining published loss terms (residual interference, digitisation, template and
polarization) leave 0.90 (0.74–0.98) of nominal, SNR 10.4 (8.6–11.3) per pass instead of the simulated 11.5 (estimate; before red
noise, for which no published figure exists for a fold with an ephemeris, and before the pulsar's own ±50 % per pass). SNR 7 per
pass needs an SEFD of at most 1.05·10⁵ Jy. The clock for the first detection (external reference, or the crystal with a period
search) is open: Jasper, "not sure yet, will provide later". Log: `2026-11-24_detection-literature.md`; risk register, section of
24 Nov.

*Time per TOA* (radiometer equation SNR = (S_mean/SEFD)·√(n_pol·B·t)·√((P − W_eq)/W_eq),
n_pol 2, B 400 MHz, target SNR 7 from the threshold sweep). P, DM, W50, S₁₄₀₀ from the
**ATNF catalogue v2.6.5** (queried 6 Oct 2026; all pulsars with S₁₄₀₀ > 25 mJy plus MSPs
> 4 mJy). Rules: **W_eq = 2·W50** (Gaussian matched filter gives 1.5·W50; factor 2 as
margin for wings/components, e.g. J0437 W10 = 1.02 ms); ρ = S_peak/SEFD_nom with
S_peak = S·P/W_eq; σ_TOA = √2·(W50/2.355)/7; visible = max. elevation ≥ 20° → station
latitude within dec ± 70°. Catalogue S₁₄₀₀ are averages; low-DM pulsars scintillate
(factor ~2 or more either way). Uncertainty of t: ~×2.

| Pulsar | dec | P [ms] | DM | W50 [ms] | S₁₄₀₀ [mJy] | ρ [dB] | t nom / **worst** [h] | σ_TOA [µs] (c·σ) | latitudes |
|---|---|---|---|---|---|---|---|---|---|
| **J0437−4715** (MSP) | −47 | 5.76 | 2.6 | 0.141 | 150 | −50 | 3.9 / **21** | **12** (3.6 km) | < 23° N |
| **J0835−4510** (Vela) | −45 | 89.3 | 67.8 | 1.7 | 1050 | −41 | 0.1 / **0.3** | 146 (44 km) | < 25° N |
| **J0332+5434** (B0329+54) | +55 | 714.5 | 26.8 | 6.6 | 203 | −45 | 0.8 / **4.2** | 566 (170 km) | > 15° S |
| J0953+0755 (B0950+08) | +8 | 253.1 | 3.0 | 8.6 | 100 | −53 | 12 / 67 | 738 (221 km) | 62° S–78° N |
| J1752−2806 (B1749−28) | −28 | 562.6 | 50.3 | 6.6 | 48 | −52 | 18 / 96 | 566 (170 km) | < 42° N |
| J1645−0317 (B1642−03) | −3 | 387.7 | 35.8 | 3.8 | 26 | −54 | 52 / 278 | 326 (98 km) | 73° S–67° N |
| J1932+1059 (B1929+10) | +11 | 226.5 | 3.2 | 5.6 | 29 | −57 | 106 / 571 | 480 (144 km) | 59° S–81° N |
| J1939+2134 (B1937+21, MSP) | +22 | 1.56 | 71.0 | ~0.05 | 13.9 | −62 | 670 / 3600 | 5 (1.4 km) | > 48° S |
| J1713+0747 (MSP) | +8 | 4.57 | 16.0 | 0.112 | 8.3 | −63 | 1300 / 6800 | 9.6 | |
| J2145−0750 (MSP) | −8 | 16.05 | 9.0 | 0.40 | 5.5 | −65 | 3000 / 16000 | 34 | |

J1713+0747's row, corrected 10 Dec 2026: W50 0.112 ms is the measured width (Dai et al. 2015, Table 3: 8.8° at 20 cm), not the
catalogue's coarse 0.3 ms; the row was 0.30, −67, 3700 / 20000, 26, and the new values follow from Eq. (R.1) (own arithmetic). At the
array's design point of 23 Nov (docs scenario page): ρ −56 dB, 140 h per TOA, 9.6 µs.

**Simulated since (superseding the J0437 and B0329+54 rows' times; §7.3):** with measured profiles the fast simulator
needs more data per TOA than this table's W_eq = 2·W50 estimate. J0437 (eight components fitted to the Parkes 1369 MHz
profile, ρ −51.2 / −54.8 dB): 15.5–16 h (nominal) and 82–95 h (worst) per TOA, σ_TOA 13.0 µs; B0329+54 (five
components, ρ −45.0 / −48.6 dB): 1.93 / 10.0 h, σ 734 / 743 µs (`2026-10-20_blockC.md`; docs `scenario.html`). The
single Gaussian with the catalogue W50 left out J0437's wings (W10 1.02 ms against 0.26 ms for the Gaussian) and
overstated B0329+54's peak by 3 dB.

Bright but DM far too high for now: J1644−4559 (DM 479), J0738−4042 (161), J1935+1616
(159), J0837−4135 (147). Corrections to the earlier from-memory draft: B1929+10 is
29 mJy (not ~35–200), normal-pulsar times are 1–100 h nominal (not 0.5–10 h).

*Figure of merit for navigation* = σ_TOA·√t (µs·√h, smaller is better; σ after time T
is this/√T). Worst case: J0437 55, **Vela 80**, B0329+54 1160, B1749−28 5550, B0950+08
6040, B1642−03 5440. **Vela is as good as J0437** (bright: TOA in ~20 min; wider pulse) —
but DM 67.8 (now within the DM ≤ 100 target, §10 item 5) and glitches / timing noise
(ephemeris must be recent). Both are southern (visible < ~25° N); for northern sites
**B0329+54** is the only source with TOAs within a pass (~70 km per day of observation).
*Decided (Jasper, 6 Oct 2026):*
- **High-DM target 100** (was 60): includes Vela (67.8), B1937+21 (71.0), B0740−28 (73.8)
  and margin; needs the memory-aware FFT anyway (§10 item 5: sweep 126 ms at DM 100).
- **Sky temperature in T_sys**: T_sys = T_rx (60–80 K, assumed to exclude sky) +
  T_sky(direction). The array beam is wide (~λ/D ≈ 0.21/0.8 m ≈ 15°) → T_sky is the
  beam-averaged sky: ~3–5 K off the Galactic plane (CMB 2.7 K + Galactic), ~5–20 K for
  plane sources (Vela, B1749−28), more towards the Galactic centre. Per pulsar a T_sky
  value (from a 1.4 GHz sky map, e.g. Haslam 408 MHz scaled with spectral index ~−2.6).

t ∝ S⁻² (15× fainter → 225× longer) → **J0437 is the only realistic MSP**; it resembles the
simulated pulsar (P 5.8 ms vs 10 ms, DM 2.6 vs 5) at ρ ≈ −50 dB (deep weak-signal regime).
Normal pulsars are brighter but have wider pulses (worse TOA precision) and more timing
noise (glitches, red noise). J0437 TOA precision: main-peak FWHM ~0.14 ms → σ_t ≈ 60 µs →
σ_TOA ≈ √2·60/7 ≈ **12 µs per ~4 h TOA** (c·σ ≈ 3.6 km along the line of sight; ~1.5 km
per day).

*Consequences.*
1. A 3-D fix needs ≥ 4 pulsars (position + clock); with one MSP not directly possible →
   options: (a) J0437 + bright normal pulsars, (b) known ground position (demonstrate the
   timing chain), (c) more collecting area (10× area → 100× shorter integrations).
2. The fast simulator (§10 agreed order item 3) becomes essential (hour-long sub-ints).
3. Motion (§10 agreed order item 4) becomes urgent: within a 4 h sub-int, Earth rotation
   (~0.3 km/s at mid-latitudes) and orbit (30 km/s) shift the phase far beyond the pulse
   width → full barycentric phase prediction (TEMPO2-like) from the start.
4. Scintillation: J0437 (low DM) has scintles of hundreds of MHz and ~100 % flux
   variation over minutes–hours → SNR budget risk and opportunity (integrate longer when
   bright) → adaptive sub-int length (§10 item 6).
5. DM ≤ 100 (decided below) covers J0437, Vela and all feasible candidates; the bright
   pulsars above it (DM 147–479) stay out.
6. The simulation is single-polarization; dual pol gives √2 in SNR (2× in time). The
   hardware is dual pol (answer 2 below) → add the second polarization.

*Answers (Jasper, 6 Oct 2026) and design point.*
1. **Area unknown → design for the noisy case.** Two design points:
   - *nominal*: A_eff = 0.61 m², T_sys 70 K → SEFD ≈ 3.2e5 Jy (table above);
   - *worst case (design point)*: 0.61 m² physical × aperture efficiency ~0.5 →
     A_eff ≈ 0.3 m², T_sys 80 K → SEFD = 2·1.38e-23·80/0.3 ≈ **7.4e5 Jy** (2.3× nominal).
   t ∝ SEFD² → **5.3× longer**: J0437 ≈ **20 h per TOA** (SNR 7, dual pol),
   ρ ≈ −54 dB; normal pulsars 4 h (B0329+54) to hundreds of h (table above). [Superseded by the simulations with
   measured profiles: J0437 82–95 h per TOA at the worst case (ρ −54.8 dB), B0329+54 10.0 h; §7.3.] σ_TOA per TOA unchanged (fixed SNR 7);
   per unit time √5.3 = 2.3× worse. The pipeline must work at the worst case; nominal is
   the bonus.
2. **Dual polarization on all 9 elements** (confirmed for the 3×3 array; for the 4×4 array of 20 Nov 2026 assumed, to be confirmed): n_pol = 2 in the radiometer
   equation (already in the table). Simulator: two independent noise streams per element,
   beamformed per polarization, total intensity |X|² + |Y|² after detection. Fast
   detected-power simulator: n_pol = 2 in the noise variance.
3. **Site-independent ("should work anywhere").** Station position (latitude, longitude,
   height) is an input parameter, needed anyway for the barycentric correction; no pulsar
   hard-coded; source list from visibility (elevation mask) at the site. J0437 (dec −47°)
   is never visible north of ~43° N → from Europe / most of North America **no feasible
   MSP**. Pipeline generic in P (ms to ~1 s).
4. **Normal pulsars are needed** (Jasper can advise the project): (a) geometry — one
   pulsar constrains position along one direction; 3-D position + clock needs ≥ 4 well-
   separated directions (3 with a known clock); (b) visibility — item 3. Cost: wide pulses
   → σ_TOA 0.3–0.7 ms at SNR 7 (100–220 km) vs J0437 ~12 µs (~3.6 km), Vela 146 µs;
   plus timing noise and glitches.

*Consequences of the worst-case design point.*
- A 20 h TOA is longer than one J0437 pass → **fold across passes with gaps** (TOA from
  several days of data). The fold phase must stay coherent over days → barycentric phase
  prediction (§10 agreed order item 4) is a hard requirement, not a refinement.
- Sub-ints within a pass (hours) are far below SNR 6–7 → combine folded profiles across
  sub-ints/passes with the phase model before the TOA fit; detection on the combined
  profile.
- Scintillation (J0437, B0950+08: low DM) dominates the per-pass SNR → weight passes by
  measured SNR.

*Deployment and scenario sites (Jasper, 20 Oct 2026; superseded: since 2 Nov 2026 the array is static at a site not known
beforehand, and on 20 Nov Jasper: "the end goal right now is just a static site").* As stated on 20 Oct: the array (3×3 then, 4×4 since 20 Nov 2026) will eventually go on a
**ship**: not a static installation (steered/stabilized → constant gain over a pass assumed), and
the station position is a moving input (the thing being navigated). Scenario location **the
Netherlands (52° N)**: J0437 (max. elevation −9°) and Vela (−7°) never rise; **B0329+54** is
circumpolar (19.6 h/day above 20°): ρ −41.9 / −45.5 dB (nominal / worst, simulator convention),
SNR 7 after ~0.6 / 3.2 h, σ_TOA ~0.5 ms (~170 km). [Single-Gaussian values, superseded 20 Oct: with the five
components ρ −45.0 / −48.6 dB, 1.93 / 10.0 h of data per TOA, σ_TOA 734 / 743 µs (~220 km); §7.3.] Scenario runs: B0329+54 from the Netherlands and
J0437 at −30° (12.3 h passes; a ship that sailed south). On a ship its own Inmarsat terminal
(uplink 1626.5–1660.5 MHz) transmits just above the band — front-end/RFI point for later.

*B0329+54 parameters for the scenario (20 Oct 2026, Claude's literature search).* ATNF (6 Oct table):
P 714.5 ms, DM 26.8, W50 6.6 ms (FWHM 0.0092 turns), S1400 203 mJy, dec +54.6. Profile: five
emission components (Gangadhara & Gupta 2001, astro-ph/0103109), abnormal mode ~15 % of the time
(Chen et al. 2011, arXiv:1107.4676; switches simultaneously at 1.4 and 9 GHz) → the single-Gaussian
template is a first approximation (changes σ_TOA, not feasibility). Scintillation, same
definitions as simulateFold (bandwidth = HWHM of the frequency ACF, time = 1/e of the time ACF):
ATA 2025 (ApJ, doi 10.3847/1538-4357/ae0fff, 900–1956 MHz) Δν_d 2.64 ± 1.26 MHz at 1140 MHz and
14.7 ± 9.1 MHz at 1668 MHz → ~6.5–6.8 MHz at 1.4 GHz (ν^4.4); Wang et al. 2005 (MNRAS 358, 270;
Urumqi 1540 MHz) 5–15 MHz and 10–30 min (index ~3.6, wide epoch variation); timescale: about 1 ks in the literature and
675 s from NE2001 (both quoted in the ATA paper, which measured no time scale itself); 780 s is the simulation's choice between them
(corrected 10 Dec 2026). **Simulation values: bandwidth ~7 MHz,
timescale ~780 s** (vary ×2–3 between epochs). Consequences: ~30–60 scintles across 400 MHz →
band-averaged fading small (~15 %), but each 3.125 MHz channel is modulated ~100 %; sub-ints
must be ≲ 150 s (timescale/5) → ~10× more sub-ints than planned (memory: chunk a day into hours);
simulateFold's scintField evaluates one frequency point per channel at 128 channels — fine at
7 MHz, too coarse below ~3 MHz (channel average needed). (Since 20 Oct: the five components are used in runScenario
with NBin 2048 and 120 s sub-ints; scintField's grid fixed the same day — points per channel max(1, ceil(64/NChan),
ceil(4·channel width/bandwidth)), the channel average; `2026-10-20_blockC.md`, "scintField frequency grid".)

---

## 12. Design rationale (why things are the way they are)

- **Complex data until detection**: coherent dedispersion needs phase; beamforming and
  RFI excision are linear and must precede squaring.
- **Square-law, then fold, then template match**: the pulsar signal is noise; information
  is in the variance → energy detection + profile weighting is optimal (NP).
- **Noise after dispersion**: physical order (sky → receiver); noise and RFI are never
  dispersed; dedispersion inverse-chirps them, as with real data.
- **Band-limited dispersion kernel**: models the receiver bandpass; exact because
  dispersion is phase-only and commutes with the bandpass (see 5.2).
- **fRef = fHigh**: top of the band keeps its time; bulk τ(fRef) recorded for later
  infinite-frequency conversion.
- **Linear phase assignment** in the fold: unbiased at sub-bin level; its neighbour
  covariance is tracked explicitly.
- **FFTFIT**: standard, continuous shifts, fast, ML for white noise; uncertainties from
  an observer-usable noise model incl. covariances.
- **Sub-integrations**: validation of error bars, drift detection (the navigation signal
  itself), outlier detection.
- **Ground-truth separation**: every processing stage must work unchanged on real data.
- **Parameters in one script** (`pipelineParams.m`): main and the MC cannot drift apart.
  Later split into simulation vs observation parameters for real data.
- **MC on separate files** (`data/mc/`): a later main run with skipped stages never
  picks up an MC realization (`checkConsistency` checks the noise seed only since 13 Oct).

Added 13 Oct (docs rewrite of the sky page; reasons reconstructed by Claude, confirmed by
Jasper; docs `sky.html`, "Design choices"):
- **A voltage at real RF, not detected power or baseband**: the processing must run
  unchanged on real data, which starts as an antenna voltage; a power-only simulator would
  skip dispersion, the I/Q receiver, coherent dedispersion and blanking. Real RF also tests
  the I/Q stage itself (the off-centre LO check depends on it). Price: the slowest stage,
  and its memory limits the DM.
- **f_in = 4 GHz**: real sampling needs > 2·1.6 GHz = 3.2 GHz; 4 GHz leaves 0.4 GHz margin
  and decimates by whole numbers to 800 MHz (D = 5) and the original 500 MHz (D = 8).
- **One Gaussian component**: the template is known exactly, so TOA errors come from the
  pipeline, not from template mismatch; real profiles only need another template.
- **Kernel designed in frequency** (not a time-domain chirp formula, which is a
  stationary-phase approximation with the taper built in by hand); grid ≥ 2·Nk so wrapped
  ringing lands in an empty zone; `leak` measures the cut.
- **Overlap-add in the forward stage**: the kernel reaches only forward (fRef at the top),
  each input sample is read once; the inverse reaches 6.3 ms into the future and uses
  overlap-save. Whole-file FFT ~189 GB, direct convolution ~10¹⁷ multiply-adds per second
  of data.
- **Late tail dropped**: mirrors a real observation that stops mid-sweep; the processing
  marks `fullySupported` samples and the fold uses only those.

Added 13 Oct (docs rewrite of the remaining stage pages; reasons reconstructed by Claude,
confirmed by Jasper; the "Design choices" boxes of each page):
- **Noise and RFI added at RF, not after the I/Q stage** (receiver): added at baseband they
  would bypass the I/Q filter, which a real receiver's noise and interference pass through.
- **SNR as a ratio of spectral densities at the pulse peak** (receiver): an SNR per sample,
  per time bin or after folding depends on choices made later (bandwidth, bin width, fold
  length); the PSD ratio describes only the sky and the antenna.
- **INR relative to all receiver-noise power in the band** (receiver): total power is the one
  measure that means the same for a carrier (infinite per Hz, one channel), an LTE block and a
  200 ns burst; it is also what a link budget gives (the realistic list's levels).
- **A few simple RFI types, not a recording** (receiver): a recording has no ground truth;
  each type isolates one time-frequency signature, matching how the processing treats it:
  intermittent (pulsed, impulse) → blanked; continuous (cw, bpsk, noise) → down-weighted.
- **I/Q as mix–low-pass–decimate, not a whole-file FFT** (receiver): bounded memory and
  streaming like every stage, and the receiver's timing conventions (LO phase, filter delay,
  sample grid) stay explicit; an unremoved 256 ns delay was a real bug (#5).
- **I/Q low-pass: 80 dB, 2049 taps** (receiver): the receiver noise is white over all
  frequencies, so this filter limits it; after decimation by 5 four alias copies fold onto
  each in-band frequency (unfiltered: 5× the noise), at −80 dB each adds ≤ ~10⁻⁸. 2049 taps
  give a 9.8 MHz transition (flat to ±355 MHz), cheap with FFT convolution.
- **Only fully supported samples folded** (full band): a partly supported sample lacks part of
  its sweep (low frequencies), so folding it would bias the profile there.
- **128 channels of 3.125 MHz** (channels): a trade-off. Narrower channels blur short RFI in
  time (~1/B) and lower B·Δt (correlated bins); wider ones cost more band per down-weighted
  carrier/GNSS channel and lengthen each channel's filter. At 3.125 MHz a 2 µs radar pulse is
  ~8 samples in ~2 channels, a carrier costs 1/128 of the band, 800 MHz/3.125 MHz = 256 slots.
- **Turns cut halfway between pulses** (fold): with `ephem.TRef` at a pulse centre the cut at
  φ = k + ½ is off-pulse, so every sub-int holds whole pulses and the pulse sits at phase 0.
- **The fold stores weights, not σ²** (fold): `weight`, `weight2`, `weightX` describe how the
  data were combined; the consumers apply their own noise model (radiometer or off-pulse), so
  one fold serves both and never needs the true noise level.
- **Monte Carlo runs and sweeps, not one `main.m` run, validate error bars** (validation): the
  rms ratio is uncertain by ~1/√(2n): ±25 % with 8 TOAs, ±7.5 % with 90.

Added 14 Oct (docs rewrite of the remaining pages; reasons reconstructed by Claude, confirmed by
Jasper; docs `physics.html`, `tests.html`, `conventions.html`):
- **A template fit, not the highest bin** (physics): the highest bin is limited to the bin width
  and jumps with the noise; the centroid weights the noisy wings and is ~2× noisier than FFTFIT.
- **Test pass criteria from the predicted σ** (tests): a hand-picked tolerance can be loose enough
  to hide a real error or tight enough to fail a correct code by chance.
- **A private stream per random process, not the global generator** (conventions): with one global
  stream every draw would depend on every other draw.
- **Headerless float32, not a self-describing format** (conventions): the description of each file
  (rate, size, format, what it was made from) lives in its `_info.mat`.
- **Detect → fold → template is also the cheapest order** (physics): detection cuts the data rate
  ~800× on the full band, and folding turns hours of data into one profile before the fit.

Added 23 Oct (the choices of 19–22 Oct, each with its decision; sources: the logs named, the help headers):
- **The processing cut at IQ, both front ends** (`processIQ`; Jasper 16–19 Oct): real IQ data enter between the
  simulation and the processing, and the operational processing will run on an FPGA or GPU; a sky-to-TOA chain
  function was rejected. The TOA step stays a separate function (`foldToTOA`, Jasper 19 Oct) so the fast simulator's
  folds go through the same code.
- **Draw the fold, not the voltages** (`simulateFold`): hours cannot be simulated at ~61 GB per second; the fold's
  statistics are known exactly, so it is drawn from them and the same TOA code runs on it; its agreement with the
  chain is the validation (C2, C4a, C4b).
- **RFI in the simulator from a measured profile** (C4b, Jasper's "option a"): the effects of excision (blanked
  fraction, leftover noise, its spectrum) come from a real voltage-chain run, not from a model of each emitter.
- **Adaptive SNR-7 groups kept, outliers handled in the fit** (Jasper 21 Oct, "do it that way so we have more TOAs"):
  more TOAs per day; the ~0.5 % one-core-width outliers of multi-component templates go into the navigation fit's
  robust likelihood, not into fixed groups.
- **NBin 2048 for B0329+54 and the /10 resolution rule** (the rule: Jasper 20 Oct; NBin 2048 proposed 20 Oct and used in
  runScenario since): the low-SNR pull excess was bin resolution.
- **A phase predictor from a trajectory** (decision 2 of block D, 21 Oct): polyco-like Chebyshev segments from the
  timing model, delayModel and any trajectory (fixed site, ship, probe, a filter's state) — the entry point for sensor
  fusion; the fold only evaluates them.
- **Analytic Earth first, DE440 behind the same interface** (decision 1 of block D): the simulations need only
  differences, which the analytic model gives exactly; real data use 'Ephemeris'.
- **The observer folds with its own clock estimate** (D3c, option (a)): the data's time stamps are clock readings;
  an uncorrected ±2 ppm would smear a fold like Doppler.
- **The clock as correlated noise in one GLS fit** (D4 design, 21 Oct): free per-day offset-and-rate segments would
  absorb part of the daily position sine; the physical clock model separates red clock from daily position.
- **The 'Start' switch "self" / "calibrated"** (Jasper 21 Oct, "keep a switch"): start from a known position and time,
  or estimate the per-pulsar constants.
- **Simultaneous digital beams** (Jasper 21 Oct): extra pulsars take no time from B0329+54.
- **A TOA as a time-average** (`tSub`, 22 Oct): a TOA merges hours of sub-ints, sometimes two passes; one time tag damps
  or flips the daily signal.

---

## 13. File list

| File | Role | Status |
|---|---|---|
| `main.m` | pipeline driver: run control, stages, `checkConsistency` (sky part via `checkSkyFiles`, all sky and receiver parameters since 13 Oct), `checkProcessing` / `checkFold` (13 Oct); channel path (default) or full-band path (`frontEnd`, A4 8 Oct); RFI excision on the channel path (`excision`, B3 8 Oct); periodic mask (`periodicMask`, B6-3; default off since 9 Oct). Since 19 Oct: the processing through `processIQ` / `foldToTOA` (`runStage.fold` removed; `checkProcessing` / `checkFold` moved into processIQ; only `checkConsistency` stays local) | current; A4, B3, B6 validated (8 Oct); processIQ 19 Oct; Jasper's run 23 Oct after the profileComponents fix (§8 #12) |
| `pipelineParams.m` | all parameters + `ephem` (script, shared); `frontEnd`, `weighting`, `chanWidth`, channel file names (A4); `excision`, `excisionArgs`, excision file names, `rfiScenario` (B3/B4); `rfiList`, `rfiRealistic` (B5e); since 19–21 Oct the structs `rx`, `proc`, `files`, `profileComponents`, `noiseCal`, `scintOn` / `scint` / `scintSim`; DM 25 and L = 0.2 s since 20 Oct (§4) | current |
| `runRFITest.m` | B4: each RFI type on the channel path without / with excision, table (`data/rfi`); stops if main's sky files do not match (`checkSkyFiles`, 13 Oct); B5c-2: rotating radar cases, per-pulse blanked fraction and missed energy; B5d-2: LTE cases; B5e: realistic cases 14–15, per-channel noise check, periodic hook (`runCases` picks a subset) | run 8 Oct; cases 1, 13–15 9 Oct; rerun 12 Oct, identical (validated, §7) |
| `runLockedRadar.m` | B5b (stops if main's sky files do not match, `checkSkyFiles`, 13 Oct): radar locked to the pulsar, leftover profile in baseline units, TOA bias vs SNR (`data/locked`); frequency-guard sweep; B6-3: −35 dB sidelobe radar, periodic mask (`runCases` subset) | run 8 Oct (§7) |
| `runMonteCarlo.m` | noise-seed Monte Carlo, pooled validateTOA; full band only (warns otherwise, 13 Oct) — since 19 Oct on processIQ / foldToTOA, both front ends (§5.11); sky files checked (`checkSkyFiles`) | validated (−5 dB); channel path 10 seeds Jasper's run 19 Oct, A3b 50 seeds Claude's run |
| `runSNRSweep.m` | phase D SNR sweep (pulsar + noise varied), summary + figure; full band only (warns otherwise, 13 Oct) — since 19 Oct on processIQ / foldToTOA, both front ends (§5.12) | validated (−25…+20 dB); channel weak sweep 20 Oct (Claude's run) |
| `loadInfo.m` | reload a stage's `_info.mat` | moved from main |
| `gaussianTemplate.m` | periodic Gaussian TOA template | moved from main |
| `noiseBandwidth.m` | (∫W²)²/∫W⁴ of the band tapers | moved from main |
| `checkSkyFiles.m` | sky parameters in which reused sky files differ from `pipelineParams` (T, f_in, L, A, dutycycle, envelope mode, seed, DM, band, refFreq, dispersion input); used by `main` (warning) and `runMonteCarlo`, `runRFITest`, `runLockedRadar` (stop) | 13 Oct, full read-through item 1; Claude's checks; in `main` validated by Jasper's run 13 Oct (no warnings) |
| `generatePulsarSignal.m` | pulsar signal + ground truth | validated |
| `applyDispersionStream.m` | ISM dispersion (incl. `makeDispersionKernel`, `chooseBlockSize`) | validated |
| `addNoiseAndRFI.m` | receiver noise + RFI at RF, SNR predictions | noise validated (−5 dB, MC); RFI validated (5 Oct) |
| `rfiSource.m` | RFI source definitions; `RiseTime` for 'pulsed' (B5a, default 0.1 µs); rotating antenna for any type (B5c-1); 'noise' type (B5d) | validated (5 Oct; B5a, B5c-1 8 Oct; B5d 9 Oct) |
| `tests/makeRfiReference.m` | saves the pre-B5a addNoiseAndRFI output (`data/mc/rfiRef_preB5a.mat`) | run 8 Oct |
| `tests/testRadarEdges.m` | B5a: regression (RiseTime 0 bit for bit), defaults, envelope vs formula, spectrum vs edge model | passes (Jasper's run, 8 Oct) |
| `tests/testRfiNoise.m` | B5d: 'noise' type: regression, block-size independence, power, spectrum, kurtosis | passes (Jasper's run, 9 Oct) |
| `tests/expSamplingRate.m` | experiment (9 Oct): sample rate vs matched-filter SNR (√(2E/N0) with the N0 the filter sees) and the square law (radiometer bound independent of f_out) | passes (Claude's run, 9 Oct) |
| `tests/demoBinningMatchedFilter.m` | demo (9 Oct): matched filter on the detected power at 100 MHz vs 10 kHz bins vs 1-in-10,000 decimation (SNR 21.5 / 21.4 / 0.23) | demo, no PASS/FAIL |
| `tests/testRfiGating.m` | B5c-1: rotating antenna: regression (off = bit for bit), checks, radar and carrier envelopes vs g(t) | passes (Jasper's run, 8 Oct) |
| `applyIQmodulation.m` | downconversion to complex baseband | validated |
| `applyInverseDispersion.m` | coherent dedispersion | validated |
| `detectPower.m` | square-law detection, optional channels | validated |
| `foldProfile.m` | folding with phase model; `NoiseCoeffs`: exact phase-bin covariance for correlated time bins (A1a, 7 Oct); `DataWeights`: per-channel data weights (A1b, 7 Oct); `foldProfile:coverage` warning (9 Oct) | validated (A1a, A1b: 7 Oct; coverage warning 9 Oct) |
| `estimateTOA.m` | FFTFIT TOAs + uncertainties; channels combined with per-channel noise, all lags (A2a, 7 Oct); 'Weighting','optimal' weighted multi-channel fit (A2c-1, 7 Oct); `estimateTOA:resolution` warning (9 Oct) | validated (noise-free; −5 dB MC; A2a, A2c-1 7 Oct; resolution warning 9 Oct) |
| `validateTOA.m` | TOA vs ground truth, MC pooling | validated |
| `detectPulsar.m` | NP detection (known / unknown phase), noise normalization, noise check; channels combined, all lags (A2b, 7 Oct); 'Weighting','optimal' weighted matched filter (A2c-2, 8 Oct) | validated (6 Oct; P_FA via `runH0.m`; A2b 7 Oct; A2c-2 8 Oct) |
| `combineChannels.m` | channels used for a profile (exclusion rule), their sum and weights; shared by estimateTOA / detectPulsar (A2) | tested via `testChannelTOA` |
| `blankingWeights.m` | blanking mask → exact W, V, X(L) per detected bin; mean with the true channel spectrum (A3a); long-bin fix (12 Oct) | validated (7 Oct; long-bin fix 12 Oct, Jasper's run) |
| `blankChannels.m` | mask → blanked copies of the channel IQ files (B1) | validated (8 Oct) |
| `detectRFI.m` | per-channel multi-scale power threshold, exact thresholds, guard → mask (B2); frequency guard for strong events (B5b-2); event list for periodicRFI (B6-1) | validated (8 Oct; B6-1 with B6) |
| `periodicRFI.m` | B6-2: periodic emitters from detectRFI's events (significance-tested period fit), mask of all predicted pulses | validated (8 Oct, Jasper's run of testPeriodicRFI) |
| `tests/testPeriodicRFI.m` | B6-2: noise / impulses (no emitter), scenario radar (PRF, predicted times), −35 dB sidelobes (100 % blanked) | passes (Jasper's run, 8 Oct) |
| `tests/testBlankChannels.m` | B1: exactness, mask normalization, block size, empty mask, dedispersion interface | passes (Jasper's run, 8 Oct) |
| `tests/testDetectRFI.m` | B2: false flags / thresholds on noise, the −5 dB pulsar on / off pulse, real RFI scored with the RFI-only signal; 3d frequency guard (B5b-2); since 27 Oct (R-E1) 5 gain ramp / step, 6 one pass vs two under dense bursts (tests 5–6: Jasper's run, 27 Oct) | passes (Jasper's run, 8 Oct; incl. 3d: Jasper's run, 12 Oct) |
| `runH0.m` | long noise-only run: T0/Tmax statistics, exceedances, bin-bin correlation; full band only (warns otherwise, 13 Oct) — since 19 Oct on processIQ, both front ends (§5.14) | validated (6 Oct); channel path 100 passes 19 Oct (Claude's run at Jasper's request) |
| `expectedPowerModel.m` | shared ground-truth power/variance model | written |
| `channelizeIQ.m` | oversampled polyphase filterbank, IQ → per-channel IQ files (channelized front end, unit 1) | validated (6 Oct) |
| `tests/testGeneratePulsarSignal.m` | R1 (13 Oct): format / ground truth, power profile vs an exact periodic sum (5 % power, amplitude mode, 20 % = the widest real pulses), reproducibility and block size, input checks | passes (Jasper's run, 13 Oct; 20 % case and the > 20 % warning: Jasper's run of `runAllTests`, 13 Oct) |
| `tests/testApplyDispersionStream.m` | R-D1 (27 Oct): impulse response vs the help-text transfer function (3 RefFreq, DM 0, 3 EdgeFrac), tone-burst delays at DM 5, overlap-add vs one double FFT (5 BlockLen, a file shorter than s0), kernelEnergy and output power, leakage (and its warning), 8 refusals (§5.2) | passes (Jasper's run, 27 Oct) |
| `tests/testAddNoiseAndRFI.m` | R-N1 (27 Oct): the SNR definition (in-band power ratio = ρ, noise level, whiteness, input independence), cw / bpsk / impulse against INR, block size bit for bit (noise + six sources), predictPerformance against quadrature and the 388·ρ weak form, 7 refusals (§5.3) | passes (Jasper's run, 27 Oct) |
| `tests/testApplyIQmodulation.m` | R-I1 (27 Oct): six tones = the complex envelope (mapping, factor 2, LO phase, timing), burst centroid (G removed), power ratio 2, mirror / stopband / alias suppression, 3 BlockLen, 3 warnings, 8 refusals (§5.4) | passes (Jasper's run, 27 Oct) |
| `tests/testApplyInverseDispersion.m` | R-V2 (27 Oct): impulse response vs the formula (5 RefFreq incl. above / below the band, DM 0), round trip RF → dispersion → IQ → dedispersion = input × W², dedisperseChannels with RefFreq inside the band (4 fake channels, DM 25 and 0), overlap-save vs one double FFT (4 Nfft), leakage vs its formula (found §8 #23), 10 refusals (§5.5) | passes (Jasper's run, 27 Oct) |
| `tests/testDetectPower.m` | D2-18 (27 Oct): bins = mean of I² + Q² (double), bin times and a burst's centroid, BlockSamples byte for byte, white and taper-shaped noise mean / variance / lag-1 against the exact prediction, the unused sub-band mode (Parseval, a tone in its channel), :rate warning, refusals (§5.6) | passes (Jasper's run, 27 Oct) |
| `tests/testNoiseBandwidth.m` | D2-17 (27 Oct): noiseBandwidth = the closed form for one and two sin² tapers (full band and one channel), 128 × channel = full band, unequal widths = quadrature, no taper / widest taper / RF vs baseband | passes (Jasper's run, 27 Oct) |
| `tests/runAllTests.m` | (since 27 Oct: **31** unit tests, testApplyDispersionStream … testDetectPower second to sixth, testNoiseBandwidth seventh; list at runAllTests.m:34–38, plus `testRFIChain` only when named; 25 / 25 in Jasper's run 23 Oct, 9.6 min) runs the 14 unit tests in one session in dependency order (generator first, then the channel-file writers), each in try/catch; table PASS / FAIL, time, first error line; errors at the end if any failed; subset by name; new test*.m run last (13 Oct, review item 30) | passes: all 13 in 6.3 min (Claude's run in an isolated copy, 13 Oct); validated by Jasper's run 13 Oct (all 13 + the generator test); on the frozen data `data/test/`: 14/14 in 6.8 min (Jasper's run, 13 Oct) |
| `tests/testParams.m` | the unit tests' frozen settings (script; the tests' `pipelineParams`): the seed-43 reference of 13 Oct, files under `data/test/`; errors `testParams:noData` if that folder is missing (13 Oct, review item 3) | used by the 12 data tests; validated by Jasper's run of `runAllTests` 13 Oct (14/14) |
| `tests/makeTestData.m` | run once: checks that `data/` is the seed-43 reference of `testParams` (9 checks along the info chain) and copies it to `data/test/` (infos rewritten; 272 files, 2.2 GB); refuses if `data/test/` exists unless `'Overwrite', true` (13 Oct, review item 3) | run 13 Oct (Claude in an isolated copy; Jasper in the repo, then `runAllTests` 14/14) |
| `tests/testChannelizeIQ.m` | unit tests: tones, white noise, real-data Parseval; since 27 Oct (R-C1) also the LO position (β = 0, 0.18; LO invariance), oversampling 2, BlockOut byte for byte, T0, 7 refusals | passes (Jasper's run, 6 Oct); tests 4–7 pass (Jasper's run, 27 Oct) |
| `dedisperseChannels.m` | coherent dedispersion per channel, common reference (channelized front end, unit 2) | validated (6 Oct) |
| `tests/testDedisperseChannels.m` | regression, commutation, end-to-end TOAs, time-bin noise | passes (Jasper's run, 6 Oct) |
| `tests/expBlankingVariance.m` | experiment 3a: detected-power variance after blanking (exact via mask convolutions) | passes (Jasper's run, 6 Oct) |
| `powerCovariance.m` | exact variance / lag covariances of detected time bins from the channel spectrum (unit 3b) | validated (6 Oct) |
| `detectChannels.m` | detectPower per channel → one [nChan × nBins] power file + noise stats (unit 3b) | validated (6 Oct) |
| `tests/testDetectChannels.m` | spectrum vs filter, layout, fold compatibility, measured V / X | passes (Jasper's run, 6 Oct) |
| `tests/makeFoldReference.m` | saves the pre-A1 reference folds (`data/mc/foldRef_pre3c.mat`) | run 6 Oct |
| `tests/testFoldWeights.m` | A1a: regression vs reference folds, A'CA algebra, measured fold noise; A1b: constant / random weight streams, fake blanking; test 7: coverage warning (9 Oct); since 13 Oct the regression compares the fold info's `sourceFile` by file name (inputs moved to `data/test/`) | passes (Jasper's run, 7 Oct; test 7: Jasper's run, 9 Oct; 13 Oct on `data/test/`: Jasper's run) |
| `tests/makeToaReference.m` | saves pre-A2 estimateTOA / detectPulsar outputs (`data/mc/toaRef_preA2.mat`) | run 7 Oct |
| `tests/testChannelTOA.m` | A2a: full-band regression, error bars vs explicit covariance, per-channel vs summed, blanked TOAs; A2b: detection regression, explicit H0 covariance, noise ratio; test 7: resolution warning (9 Oct) | passes (Jasper's run, 7 Oct; test 7: Jasper's run, 9 Oct) |
| `tests/testBlankingWeights.m` | A3a: exact vs direct covariance, consistency, channel spectrum, end-to-end voltage blanking (means, noise groups, channel use, TOAs); test 4: long time bins (12 Oct) | passes (Jasper's run, 7 Oct; with test 4: Jasper's run, 12 Oct) |
| `tests/testOptimalTOA.m` | A2c-1: default unchanged, FFTFIT equivalence, explicit sandwich, Monte Carlo (bias, pulls, gain), blanked data; A2c-2 (tests 6–10): detection default, explicit H0 matrices, H0 / H1 Monte Carlo, blanked data | passes (Jasper's run, 7 and 8 Oct) |
| `plotDispersionCheck.m`, `plotIQCheck.m`, `plotDetectedPower.m`, `plotFoldCheck.m` | checks | noise-free validated; noise versions written |
| `old/envelopeReconstruction.m`, `old/plotEnvelope.m` | legacy | kept in `old/` as legacy (Jasper, 12 Oct; §10 item 9; was "to retire/update") |
| `docs/` | documentation site (29 pages since the 26 Oct merges; `api.html` generated by `docs/tools/make_api.py`; checklist in `docs/maintenance.html`) | current |
| other `old/` files (`applyDispersion.m`, `process_large_baseband_file.m`, `read_baseband_chunk.m`, `stream_pulsar_baseband_to_file.m`, `test.m`, `test_pipeline.m`) | legacy, unused | – |
| *Rows added 23 Oct (19–22 Oct work; entries in §5.22–5.39)* | | |
| `functions/processIQ.m`, `functions/foldToTOA.m` | the processing chain IQ → fold; fold → TOAs, detection, good TOAs (§5.22–5.23) | validated 19 Oct |
| `functions/simulateFold.m` | fast simulator: folds drawn from their statistics (§5.24) | validated (testSimulateFold 1–16, Jasper's runs 20 / 22 Oct) |
| `functions/mergeSubints.m`, `functions/adaptiveSubints.m` | exact merging of sub-ints; adaptive sub-int length to SNR ~7 (§5.25–5.26) | validated (Jasper's runs 20 Oct; predictor branch 23 Oct) |
| `functions/rfiProfile.m`, `runRFIProfile.m` | per-channel RFI statistics after excision, for simulateFold 'RFI' (§5.27–5.28) | validated (testRFIModel, testRFIChain; Jasper's runs 20 / 22 Oct); profiles Claude's runs |
| `functions/makeTrajectory.m`, `delayModel.m`, `loadEphemeris.m` | receiver trajectory; delay to the SSB; DE440 reader (§5.29–5.31) | validated (Jasper's runs 22 Oct) |
| `functions/makeClock.m`, `makePredictor.m`, `trueResiduals.m` | clock error (truth); phase predictor; true residuals (truth) (§5.32–5.34) | validated (Jasper's runs 22 Oct) |
| `functions/navFit.m`, `functions/navFilter.m` | fixed-site batch fit; Kalman filter + smoother for a moving receiver (§5.35–5.36) | validated (Jasper's runs 22 Oct); navFilter parked 23 Oct |
| `runScenario.m`, `runShip.m` | scenario TOA budgets and fixed-site motion runs; the ship's closed loop (§5.37–5.38) | Claude's runs; runShip seed 1 worst reproduced by Jasper 23 Oct; runShip parked |
| `tests/testSimulateFold.m` (16), `testRFIModel.m` (6), `testRFIChain.m` (slow, only when named) | block C tests (§5.24, §5.27) | pass (Jasper's runs 20 / 22 Oct; 23 Oct in runAllTests) |
| `tests/testMakeTrajectory.m` (7), `testDelayModel.m` (11), `testLoadEphemeris.m` (5), `testMakeClock.m` (5), `testMakePredictor.m` (8), `testFoldPredictor.m` (6), `testTrueResiduals.m` (7), `testNavFit.m` (11), `testNavFilter.m` (7) | block D tests (§5.29–5.36, §5.7) | pass (Jasper's runs 22 Oct; testFoldPredictor 6 on 23 Oct; all in runAllTests 25 / 25, 23 Oct) |
| `tests/expSimVsChain.m`, `expSimRFI.m`, `expComponentsChain.m`, `expNavFit.m`, `expNavPlan.m` | experiments of C and D, no PASS/FAIL (§5.39) | validated by Jasper's runs 23 Oct |
| data (git-ignored; this list is the record) | `data/rfi/profile/` (the 21 Oct 1 s profiles + the 20 Oct 0.1 s ones), `data/rfi/profile_20oct/`, `data/rfi/runRFITest_results_cal*.mat`; `data/scenario/` (+ `profiles_20oct/`, `pre-22oct-tag/`, `ship-pointrows/`); `data/ephem/de440s.bsp`; `data/profiles/J0437-4715_20cm_dhm+15.txt` (EPN, Dai et al. 2015, CC BY 4.0); `data/ref_DM5_L0.1/` (the DM 5 / 0.1 s main dataset); `data/compchain/` | logs of 20–23 Oct |
