# 10 Dec 2026 — the open points gone through with Jasper

Jasper: "I finally have time to check all the open points; afterwards we can go over navigation and continue the
development there". The list is `logs/2026-11-25_pending-okays.md`; its letters are used below. First the list was
checked against today's files (section "Check of 10 Dec" in that file), then he answered, and the answers were carried out.

## His answers, and what was done

| Item | Jasper | Done |
|---|---|---|
| Push of `9c7da50` | "push that commit" | Already on `origin/main` when I pushed ("Everything up-to-date"); another session had pushed it |
| The `.gitignore` edit of another session | "editing, is fine, let that session handle it" | Not touched |
| Paper skeleton | "still working on it" | Nothing |
| Task 2.4 writeup not compiled | "noted" | Nothing |
| B1–B15 | "double-check, and if minor and reasonable, all yes" | Double-checked, all 15 applied (below) |
| D1 clock for the first detection | "not sure, let's discuss" | Open; my recommendation given (below) |
| D2 who ran the fault tests | "not sure, can run it again if we need to" | A full `runAllTests` settles it; his to run |
| D3 the 17 Nov paper | "explain, idk" | Explained; proposed to close it |
| E1 public voltages | "yeah, go ahead" | The Dwingeloo recording of B1642−03 downloaded (below) |
| F1, F2 | "do i need to run?" | Answer: one `runAllTests` covers both, and D2 |
| F3 | "if its important to check every time, leave it in" | `testFrontEndFaults` stays in the default run; nothing changed |
| F4 | "what do i do?" | The steps given; my advice: only `runAllTests` now, the scenario runs after the navigation work |
| G3 | "what are these?" | Explained; still his to decide |
| G6a | "yeah, update that we are using the RFSoC and add that crystal" | Done in the docs (below) |
| G6b | "sure, but where does the threshold come from?" | Explained and added to the detection page (below) |
| G6c | "also from the RFSOC?" | No; and the page's ±7.1 µs turned out to be right as it stands. Not changed (below) |
| G8 | "yeah scout some sources for citations" | A literature search started (result in the section at the end) |
| G12 | "sure, but you can also run" | Two levels added to `runLockedRadar.m`; my run (section at the end) |
| A, G1, G2, G4b, G7, G9, G10, G11 | "keep there points as open, we'll go over the navigation soon" | Open |
| H, the parked items | "check if they can remain parked, and if so, act accordingly" | Checked; all stay parked, two with a remark (below) |
| The items I had not rechecked | "why did we leave them as 30 nov left them? explain" | My omission; all rechecked now (below) |

## B: the reference mismatches, double-checked and applied

The verdicts are those of `logs/2026-11-24_reference-mismatches-review.md`. What I checked on 10 Dec, and how:

- All of its arithmetic, recomputed: the two K (ratio 1.000137; 0.87 µs at DM 5, 4.3 µs at DM 25, 12.3 µs at DM 71); 8.8° of
  4.57 ms = 0.112 ms; the scintle scalings (9.9 MHz and 15 min from Wang; 6.7 MHz from Brown's two bands); 0.2 mas at 1 au =
  145 m = 0.48 µs; the GNSS margins of 11 to 17.5 dB. All agree.
- The catalogue, queried today (v2.7.0): J1713+0747's W50 is 0.3 ± 0.1 ms, J0437's 0.1410 ms. So the page copied a
  coarse catalogue value, as the review says.
- The record of Vallisneri et al. 2020 in Crossref and on arXiv (ApJ 893, 112; 64 authors).
- From what I know of the sources, not opened again: the terms of Kaplan's eq. (2.6) (22 µs is the second largest, and the
  planets' terms add up to about 35 µs, so "60 µs" cannot hold); L_C from IAU 2000 B1.5 and Irwin & Fukushima 1999; Rice's
  Section 3.3 in the 1945 instalment; the minimum received powers in the GNSS interface documents.
- Not checked by me: the text of Dai et al. 2015, Brown et al. 2025, Park et al. 2021 and the five interface documents. The
  review session read them on 24 Nov.

The only numbers that changed: J1713+0747's row on the scenario page, from Eq. (R.1) with W50 = 0.112 ms (own arithmetic;
the formula reproduces the other rows): ρ −60 → −56 dB, 400 → 140 h per TOA, σ_TOA 26 → 9.6 µs, figure of merit
520 → 110 µs·√h; its point in Figure R.1 moved (script rerun; only that point differs). Notes §11: the same row at the old
design points (−63 dB, 1300 / 6800 h, 9.6 µs), with a line on the correction.

Everything else is text: the note on the two K (physics P3, formulas, limits, a roadmap row); a sentence on the catalogue
fluxes and on J1713's width under the pulsar table; "the two terms of the Earth's own orbit" and 33 µs (localisation,
formulas, `delayModel.m`, `loadEphemeris.m`); DE440 "a few hundred metres, about 0.5 µs" (fold, localisation, glossary,
`loadEphemeris.m`); B0329+54's scintles reworded; L_C's resolution (`loadEphemeris.m`, a citation on the localisation page,
notes); "the usual convention" and the papers' names (parameters, `pipelineParams.m`, `simulateFold.m`); the GNSS levels
(receiver); Rice 1945 (detection). Code: comments only (checked in the diff: every changed line is a comment).
`api.html` was regenerated with `--worktree`, so it states "from working tree" until it is rerun after a commit.

References: [60] Vallisneri et al. 2020, [61]–[64] the Galileo, BeiDou B1I, BeiDou B3I and GLONASS interface documents,
[65] the RFSoC 4x2 reference manual. [15], [28], [47] are now "source read"; the page counts 26 / 8 / 31, 65 in all. The
register `logs/references.md` has a section "10 Dec 2026". Not done from the review's list: Kulkarni 2020 did not get a
number (the new note cites [1] and [16]). The roadmap row "Reference mismatches" is marked "fixed 10 Dec". The link of [15]
(iauarchive.eso.org) still answers 502; the entry says so.

## G6a: the receiver is the RFSoC 4x2

The pages no longer say "a commercial SDR's oscillator is specified to ±2 ppm". They now say: the board is the Real Digital
RFSoC 4x2; its own reference is a 48 MHz crystal listed at ±15 ppm, ±25 ppm over temperature [65]; it takes an external
10 MHz; the simulations draw the rate within ±2 ppm. Changed: receiver 4a (two places), fold 7a, simulator, glossary, and
"the project's receiver" on the scenario page. Own arithmetic: 15 ppm is 1.3 s a day, 54 ms an hour, 1.8 ms in a 120 s
sub-int. Left as they are, because they describe what the runs used: navigation, scripts, results, receiver 4a.5, roadmap
(FM-10), localisation, history. **No run was redone at 15 ppm**, and `makeClock.m` keeps its ±2 ppm; with the bare crystal
the fold correction and the rate search of FM-10 face a rate 7 to 12 times larger. That belongs with D1.

## G6b: where the unknown-phase threshold comes from

`detectPulsar` solves Q(η) + (√λ₂/2π)·exp(−η²/2) = P_FA for η, with λ₂ the second spectral moment of the template (Rice's
up-crossing rate). A narrower template varies faster with the shift, so the search holds more independent trials and the
threshold is higher. Computed in Python with the code's formula (own computation, not a MATLAB run):

| Template | Rice factor | η at P_FA 10⁻³ | P_FA / Q(η) |
|---|---|---|---|
| Gaussian, 5 % of a turn (the page's example) | 5.51 | 4.15 | 61 |
| J0437, eight components, 1024 bins | 9.82 | 4.29 | 112 |
| B0329+54, five components, 2048 bins | 21.5 | 4.47 | 253 |

The first row reproduces the page. The detection page now says the threshold belongs to the template and gives the other two.

## G6c: ±7.1 µs is right as the page has it

The Doppler-shifted dispersion delay is 2(v/c)·K·DM/f². The limitations page computes it "at the 1.6 GHz reference
frequency" (43 ms for B0329+54, so ±7.1 µs), and the pipeline refers its TOAs to `refFreq = fHigh` = 1.6 GHz. The
researcher's ±9.3 µs of 21 Nov is the same effect at 1.4 GHz. Both are right arithmetic (recomputed). So this was not an
outdated number; which one applies depends on the frequency a TOA is referred to, and the page states its choice. Nothing
changed. It has nothing to do with the RFSoC.

## E1: the Dwingeloo recording

`data/camras_B1642-03/` (git-ignored), from https://data.camras.nl/pulsars/, CC BY 4.0 (credit CAMRAS, the page and the
observers): `2023-01-08_1328_B1642-03.sigmf-data` (12 000 000 000 bytes), its `.sigmf-meta`, the observatory's fold
(`.ar.clfd`, 16 MB), `.ar_header`, `.dada-header`, `.npy` (31 MB) and the profile image. From the metadata: 8-bit complex,
20 MS/s, 438 MHz, 300 s, a USRP B210 on the 25 m dish with an external reference, start 2023-01-08 13:28:30 UTC (1 s
resolution). Nothing was run on it. Using it is risk-register action R11; it needs a plan first (a type conversion, the
band and DM of this recording, a fold with a predictor).

## D1, D3, F, G3: what I told him

- **D1.** My recommendation: an external 10 MHz and PPS for the first detection too. The board's crystal is ±15 ppm, which is
  40 ms of drift over a 45 min pass against B0329+54's 6.6 ms pulse, so the bare crystal needs a period search and a higher
  threshold (about 5.3, risk register R19) and loses the period test. A GPS-disciplined reference gives both signals for the
  first detection; GNSS independence is a later step with an oven crystal or rubidium. His decision.
- **D3.** On 17 Nov he was reading a paper that claims 0.3 km from J0437 after 1 h with 30 m². It was never named, so its
  T_sys, threshold and pulse model could not be compared with ours. If he no longer knows which paper, the item closes.
- **F.** "Validated" is his own rule: a result counts after his run. One `run('tests/runAllTests.m')` (about 20 min with the
  fault tests) covers F1, F2 and D2. The scenario runs of F4 reproduce mine bit for bit (seeded); they are what-if runs for a
  tracking mount and will be replaced by the fixed-beam development (G9), so they can wait.
- **G3.** R1–R21 are the actions of the risk register: what to build, test, decide or ask to lower each risk. The question
  was only whether to copy them into notes §10 and the roadmap so that they are planned work.

## H: the parked items

All five stay parked; nothing was changed for them.

| Item | Why it can stay parked | Remark |
|---|---|---|
| Periodic-mask fix | Its risk (FM-19) is rated 2: a locked radar leaves 2 µs at −54 dB with the guard alone; the design point is 10 to 16 dB brighter | The run of G12 gives the bias at −38 and −44 dB |
| `noiseCal` | Needs the real bandpass and real RFI | Comes back with the first recording |
| J0437's binary orbit | Cancels in simulation; needed only for real J0437 data | The recorded reason, "the scenario was 52° N", no longer holds since the site can be anywhere (2 Nov). The new reason: no southern hardware data in sight |
| UT1 − UTC | — | Not really parked any more: it is an assumption of the D6 plan and part of action R3. Moved to the navigation discussion |
| Polar motion; clock wander inside a long TOA | Metres; and small with an external reference | The second depends on D1 |
| Excision limit D2-22 | "Note until real RFI data" still holds | The research of 21 Nov weakened "a stress case": solid-state radars run at 4–10 % duty. The first item to reopen at a site survey |
| Ship, Kalman filter, sensor fusion | Archived; the goal is a static site | — |

## The items I had left unchecked in the morning

I rechecked only what a grep on a wording could settle, and listed twenty items as "stand as 30 Nov left them". That was
my omission, not a decision. Checked now:

| Item | Checked against | State |
|---|---|---|
| B1, B2, B4, B8, B11, B14, B15 | the pages, the register | applied today |
| D3 | the 17 Nov log, to its end | still "not named or read" |
| E1 | `data/` | downloaded today |
| F1, F2 | `tests.html` | both fault tests and check 12 of `testNavFit` are still "Claude's run" |
| F4 | scenario and home page | the design-point runs are "Claude's runs, 23 Nov" |
| G1 | `navFit.m` | a mixture, no gate; its help says so |
| G3 | the register | explained above |
| G4c | `delayModel.m` | no proper motion, no TCB conversion; UT1 − UTC left out by a stated default |
| G4d, G4e, G5 | their logs | nothing built; nothing newer |
| G8 | `references.html` | three of four rows open; the GNSS one closed today; search started |
| G9 | `runScenario.m`, `simulateFold.m` | no beam gain against time |
| G10 | the code | none of the three options built |
| I2, I6, I8 | the Task 2.4 writeup of 9 Dec | still listed there as not confirmed |
| I3, I5, I7 | no newer source exists | open, for the antenna team |

## Checks

- Docs: 15 changed pages fetched in the preview; tags balance; every in-site link and anchor resolves, the six new reference
  anchors included; no KaTeX error on the physics and scenario pages; Figure R.1 and the new note box looked at.
- Code: comment-only diff in `delayModel.m`, `loadEphemeris.m`, `simulateFold.m`, `pipelineParams.m`; one settings line
  in `runLockedRadar.m`. `checkcode` was not run; no test was rerun for the comment edits.
- Nothing is committed.

## G8: sources scouted for the statements without one (a researcher's first round; not verified by a second reader)

One read-only literature researcher, 6 web searches, the rest direct fetches of the documents. Its states: A = text opened
and the statement found; B = record plus a second source; C = record only. I rechecked three of its sums (40.308/c =
1.3445·10⁻⁷; 0.686 ns per TECU at 1.4 GHz; 10 %–90 % of an amplitude raised cosine = 0.59 of the ramp). I opened none of
the documents myself. **No page and no register entry was changed for this**; the candidates wait for Jasper's word.

| Statement on the pages | Stands? | Candidate source (state) |
|---|---|---|
| Troposphere: about 8 ns at the zenith, 44 ns at 10° (localisation) | Yes: 7.8–8.4 ns at the zenith, 43–47 ns at 10° | IERS Conventions (2010), TN 36, ch. 9, Eq. (9.11), the working version of 2013 (A); Rec. ITU-R P.834-9, Eqs. (18)–(20) (A) |
| Sky temperature 3–5 K off the Galactic plane at 1.4 GHz (scenario) | Yes, the CMB included; the lower edge is nearer 3.3 K | Calabretta et al. 2014, PASA 31, e007: minimum 3.3 K, median 3.6 K (A); Reich & Reich 1986 (B) |
| The constant 40.3 of the ionospheric delay (limits, formulas) | Yes; the source prints 40.308 | IERS Conventions (2010), ch. 9, Eq. (9.41) (A); Rec. ITU-R P.531-16, Eq. (6), the same law as 1.345·10⁻⁷ (A) |
| First-order error propagation | — | JCGM 100:2008 (the GUM), clauses 5.1.2 and 5.2.2, Eqs. (10) and (13) (A) |
| The matched filter maximises the SNR in white noise | — | Turin 1960, IRE Trans. Inf. Theory 6, 311 (B, paywalled); North 1963, Proc. IEEE 51, 1016 (C); Oppenheim & Verghese, MIT course notes 6.011, ch. 14, where the statement was read (A) |
| Radar: 2 µs pulses, 1 MHz chirp, 0.1 µs edges (receiver 3.4) | In part; see below | Rec. ITU-R M.1463-3, Table 1 (A for pulse width, PRF, chirp); nothing for the edges |

**The radar is a mismatch, not a confirmation.**
- Rec. ITU-R M.1463 (radars at 1215–1400 MHz) has no rise or fall times in any revision. So "to be checked against ITU
  emission masks" cannot be done with it. Rec. SM.1541 Annex 8 sets the allowed −40 dB bandwidth from the rise time; it
  prescribes none.
- 2 µs is in the table, but for tube radars with plain pulses (klystron, magnetron; and the ARSR-3 measured at Green Bank).
  The solid-state radars in the table use long chirped pulses, 14 to 410 µs. A 1 MHz chirp on a 2 µs pulse is not one of them.
- Edge times found: 0.2 to 0.5 µs for solid-state short pulses at S band (Rec. M.1464-2), and 0.5 µs for the one L-band
  solid-state transmitter (a patent on the ARSR-4). 0.1 µs is the fast end (a travelling-wave tube's "typical").
- A definition differs: the sources give 10 %–90 % of the amplitude; `RiseTime` is the whole raised-cosine ramp. So the
  page's 0.1 µs is 0.059 µs in their terms, and a published 0.2 µs would be `RiseTime` 0.34 µs, 0.5 µs would be 0.85 µs.
- What it means here: slower edges put less radar energy outside its own channels, so the default is on the pessimistic
  side for excision. That is my reading; nothing was simulated.

Not opened by the researcher: Turin and North (paywall), the printed IERS TN 36, Reich & Reich 1986, Saastamoinen 1972,
and the three textbooks (records only). The Inmarsat levels were not part of the search.

## G12: the locked radar at the design-point levels (Claude's run, not Jasper's validation)

Change: one line of `runLockedRadar.m`, `rhoDB = [-5 -10 -20 -30 -38 -40 -44.2 -50 -54 -60]` (was without −38 and −44.2).
The levels only set where the noise-free fold ρ·template + leftover is evaluated; the "1 µs at" column is interpolated
between neighbouring levels, so it can shift a little with the finer grid.

The run: `matlab -batch runLockedRadar`, 1036 s, all 12 cases, at today's `pipelineParams` (**DM 25, 0.2 s**). The docs
table of excision E6 is at DM 5 on 0.1 s, so this is the DM 25 rerun that the page said was missing, not new columns for
the DM 5 table. Output: `.claude/runs/2026-12-10_lockedradar/runLockedRadar.txt`; results `data/locked/
runLockedRadar_results.mat`; the file it replaced (cases 9–12 of 8 Oct only) is kept as
`runLockedRadar_results_before_2026-12-10.mat`.

TOA bias [µs] with the pulsar at the given level (radar +20 dB, PRF 400 Hz = 4 f0, one pulse on the flank):

| Radar | Excision | Guard | Per. mask | Blanked | −30 | −38.0 | −40 | −44.2 | −54 | 1 µs at |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.1 µs edges | off | – | – | 0 | 206 | 211 | 212 | 212 | 212 | −5 dB |
| 0.1 µs edges | on | 0 | – | 0.034 % | −0.13 | −0.82 | −1.3 | −3.5 | −1249 | −38.9 dB |
| 0.1 µs edges | on | 3 | – | 0.054 % | −0.057 | −0.36 | −0.57 | −1.5 | −15.8 | −42.4 dB |
| 0.1 µs edges | on | 5 | – | 0.071 % | −0.007 | −0.046 | −0.073 | −0.19 | −1.8 | −51.3 dB |
| 0.1 µs edges | on | 7 (default) | – | 0.089 % | −0.004 | **−0.023** | −0.036 | **−0.095** | −0.91 | −54.4 dB |
| 0.1 µs edges | on | 7 | on | 3.59 % | 0 | −0.001 | −0.002 | −0.005 | −0.048 | none |
| instant edges | on | 0 | – | 0.056 % | −2.9 | −18.8 | −29.4 | −1599 | −2658 | −25.3 dB |
| instant edges | on | 5 | – | 0.073 % | 8.8 | 40.5 | 54.5 | 87.1 | 130 | −20.3 dB |
| sidelobes −35 dB | off | – | – | 0 | 34.8 | 136 | 160 | 190 | 210 | −14.5 dB |
| sidelobes −35 dB | on | 7 | – | 0.014 % | 34.8 | 136 | 160 | 190 | 210 | −14.5 dB |
| sidelobes −35 dB | on | 7 | on | 2.29 % | 0 | 0 | 0 | 0 | 0.001 | none |

What it says:
- With the default guard a locked radar in the main beam costs 0.02 µs for B0329+54 and 0.10 µs for J0437 at the design
  point: nothing against their TOA errors (about 566 µs and 12 µs at SNR 7).
- At DM 25 the bias with guard 7 is about half of the DM 5 table's (−0.91 against −2.0 µs at −54 dB).
- The sidelobe radar is too weak to flag, so excision changes nothing: 136 µs at −38 dB. Only the periodic mask removes
  it. A radar cannot stay locked to a pulsar seen from the moving Earth over a long fold (the page says so); this case is
  the bound, not an expectation.
- **A finding on the parked periodic mask:** `periodicRFI` reported PRF 7599.99 Hz (from 81 pulses) and 7600.01 Hz (43
  pulses) for the 400 Hz radar: 19 times the true rate. The mask then blanked 3.59 % and 2.29 % of the data, against
  0.127 % and 0.073 % in the 8 Oct run at DM 5. The bias still vanished, because the true pulses are a subset of the
  predicted ones. I did not look into why; it fits the parked item ("accepts false emitters when detections are dense")
  and the mask is off by default. Noted for the day that item is reopened.

Docs: the DM 5 note at the top of the excision page now gives the rerun (the default-guard numbers, the sidelobe case and
the 7600 Hz), and Section E6's sentence points to it; a changelog row; `api.html` regenerated (`--worktree`). The DM 5
tables are unchanged. For columns at −38 and −44.2 dB in the DM 5 table the DM 5 sky files (`data/ref_DM5_L0.1/`) would
have to be put back in place for a run; not done, not asked.

## Second round of answers (10 Dec, later)

| Item | Jasper | Result |
|---|---|---|
| D1 | "sure!" (to my recommendation) | **Decided: an external 10 MHz and PPS for the first detection too.** This is action R19 of the risk register. Which reference (a GPS-disciplined one for the first detection, an oven crystal or rubidium later) is not chosen |
| D2, F1, F2 | "you can run it this one time, by matlab is being annoying again"; "can include it with the d2 run" | A full `runAllTests` started by me in his place (result in the next section) |
| D3 | "ye close it" | Closed: the paper of 17 Nov stays unnamed |
| E1 | "sure, that will come" | The plan for the Dwingeloo file comes later |
| F3 | "yup" | Stays in the default run |
| F4 | "sure, go ahead" (to my advice) | Only the test run now; the scenario runs wait for the fixed-beam development |
| G3 | "let's evaluate them, can you list them?" | R1–R21 listed with their state and my suggestion; his evaluation is open |
| G6a | "okay, but let's revisit this in the navigation part" | Added to the navigation list: what a ±15 ppm crystal, or the external reference, means for the fold and the fit |
| G6b, G6c, G12, the parked items | agreed | — |
| Navigation list | "yes, keep open" | Open |
| G8 | asked for the implications again | Explained; the citations are not added yet |

The state of R1–R21 as given to him (my reading of the logs; the register itself was not edited):
decided or answered: R8 (dropped 23 Nov), R14 (fixed for now, 24 Nov), R15 (one design point, 23 Nov; runs are mine),
R16 (measured on the sky, 24 Nov; the path-length tolerance is still a question), R19 (today), R7 (covered by the Task 2.4
requirements); navigation work: R1 (= G9), R2 (= G4b), R4's test; real-data software: R3, R6's model, R10, R11 (file
downloaded today), R18's software part, R9 with G2; first light or the team: R5, R6's survey, R12, R13, R17, R20; a rule:
R21.

## Third round (10 Dec): the citations of G8, and R1–R21 kept

Jasper: "g3: i think all of them are reasonable points, keep them"; "you can add the g8 citations and reword the radar
sentence"; on the unchecked items: "if nothing is needed now, thats fine isn;t it?" (yes: they are sorted into the lists).

- **G8, done.** Seven references, [66] to [72] (register `logs/references.md`, section "10 Dec 2026, second part"):
  the IERS Conventions 2010 ch. 9 for the troposphere's zenith delay and the constant 40.3; ITU-R P.834-9 for 44 ns at 10°;
  Calabretta et al. 2014 for the sky temperature; the GUM for first-order error propagation; Turin 1960 for the matched
  filter (through MIT course notes); ITU-R M.1463-3 and M.1464-2 for the radars. Cited on localisation, limits, formulas,
  scenario, toa 8.3, physics P4 and receiver 3.4. The scenario sentence gained "with the cosmic background included".
  Before adding them I confirmed in the researcher's extracted texts: 0.0022768 and 40.308 (IERS), "first-order Taylor
  series" (GUM), the matched-filter sections (MIT notes), no "rise" in any M.1463 revision, and the rise/fall row of
  M.1464-2. Not confirmed by me: the values of Calabretta et al. (only the title) and of P.834.
- **The radar sentence** on receiver 3.4 now says: 0.1 µs is an assumption on the fast side; the band's table has no
  edge times; 0.2–0.5 µs (10 %–90 %) for solid-state radars at 2.7–2.9 GHz, a `RiseTime` of 0.34–0.85 µs; sharper edges
  are the harder case; and the list has no long chirped pulses (14–410 µs) yet. No code or default changed.
- "Not confirmed yet" on the references page: two rows left (the edge time in this band; the Inmarsat levels). Counts
  32 / 9 / 31, 72 in all.
- **R1–R21:** a table on the roadmap page ("Open items", under the sixteen actions of 2 Nov) and item 18 of notes §10,
  sorted as navigation, software before real data, first light or the team, a rule, and closed. The register itself was
  not edited.
- Checks: tag balance and citation anchors on the eleven pages touched in this round; the roadmap table and the radar
  paragraph looked at in the preview.

## Commits (Jasper: "commit and push")

- `0a60e12`: the code (comments in four files; the level list of `runLockedRadar.m`).
- `api.html` then regenerated from that commit (it no longer says "from working tree"), and a second commit with the docs,
  the notes, the register and this log.
- Not in the repository: `logs/2026-11-25_pending-okays.md` (git-ignored since `9c5f46c`, another session's commit) and
  everything under `data/` and `.claude/runs/`.
- The full `runAllTests` was still running at the time of the commits; its result and the tests page follow.

## The full test run (D2, F1, F2; Claude's run in Jasper's place)

Jasper: "D2: you can run it this one time, by matlab is being annoying again"; "f1/2: can include it with the d2 run".
`matlab -batch "run('tests/runAllTests.m')"`, on the code of commit `0a60e12` (the run started before the commit; the files
were the same): **33 of 33 passed, 29.4 min**. Longest: `testOptimalTOA` 327 s, `testFrontEndFaults` 287 s, `testDetectRFI`
272 s, `testBlankingWeights` 238 s, `testFoldFaults` 206 s, `testSimulateFold` 120 s, `testNavFit` 105 s. `testRFIChain`
(slow) was skipped as designed. Output: `.claude/runs/2026-12-10_runAllTests/runAllTests.txt`.

It also covers the comment-only edits of today in `delayModel.m`, `loadEphemeris.m`, `simulateFold.m` and `pipelineParams.m`.

Tests page: the badges of `testNavFitFaults`, `testFrontEndFaults` and check 12 of `testNavFit` went from "Claude's run"
(written) to "Claude's run in Jasper's place, 10 Dec" (validated). That label is my reading of his "this one time"; the
earlier case of this kind is notes §5.22 (19 Oct). The question of D2 itself, whether his run of 5 Nov was the full set,
is not answered by this; it no longer matters, since every test has now passed in one run.

## Navigation: the overview given to Jasper (10 Dec; nothing built or changed)

Read for it: the proposal of 4 Nov, the handover of 13 Nov, the logs of 23 and 24 Nov, `navFit.m` as it is. The point made:
the D6 plan was written for the old array following its pulsars; with the fixed panel each beam sees a pulsar at one hour
angle a day. A covariance sum of my own (Python; the daily-sine model, one constant, a perfect clock; B0329+54 at 52° N; TOA
errors 461 and 492 µs per pass) reproduces the simulated two-beam results (110 km at 30 d against 108; 61 km at 100 d
against 59) and gives, not simulated: the panel turned 180° halfway through 60 days (three hour angles) east 60 km, radial
271 km, north about 340 km with the height known; two beams tilted to ±16.7° over 60 days, 77 km east only; a one-axis
mount with five hour angles between ±60° over 30 days, east 31 km, radial 94 km, north about 120 km. The reason for the weak
north: both beams look within 20° of the zenith, and a pulsar overhead measures height, not horizontal position.

Suggested to him: keep the known-height step of D6, shelve the cold-start search, the no-threshold fit and the geocentre
predictor (each pass gives a TOA at SNR 11; the site is known to the beam width, since B0329+54 only crosses the beam if
the tilt is right to about 3°); order: (1) a geometry study with `navFit` 'Predict', (2) the fixed-beam pass in the fast
simulator (G9 / R1), (3) `navFit` for that input (height prior, per-pulsar rate, the gate). His answer is open.

## Later on 10 Dec: repository housekeeping and the docs as a website

- `b26b405`: `CLAUDE.md` and `.gitignore` taken out of the repository (Jasper: "can you put the claude.md in gitignore?",
  "and also hide the gitignore on git?", "Yes, push it"). Both stay as local files; `.gitignore` lists itself and
  `CLAUDE.md`, so the rules still work on this Mac. A fresh clone has no ignore rules. Earlier commits still show both
  files. `PulsarSimMatlab/.claude/.gitignore` and the agent files there are still tracked (not asked).
- `936e21f`: the docs are published with GitHub Pages at https://jrbrinkgreve.github.io/pulsarnavigation/ (Jasper: "can i
  view the docs on my phone?", "Yes, set it up"). `.github/workflows/docs-pages.yml` uploads `PulsarSimMatlab/docs` on
  every push to `main` that changes it (and by hand from the Actions tab); Pages was switched on for the repository
  with the build type "workflow". First run succeeded; the home page, three stage pages, the stylesheet, `nav.js` and
  the formula library answer 200, and the changelog rows of 10 Dec are on the live site. Not checked: the look on an
  actual phone.
- For the maintenance page later: the site now has a public address, and a push is a publication.
