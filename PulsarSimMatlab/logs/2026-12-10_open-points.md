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

## Navigation from the beginning: the objective, and a check of a blind fit (10 Dec, evening; nothing built or changed)

Jasper: "For the navigation, can we start from the beginning? It's full of outdated stuff, partially because the objective
switched midway through." I gave him the objective with nine assumptions. His answers:

| Assumption | Jasper |
|---|---|
| Static panel; the hardware as given | "yes" |
| The mount is a what-if | no objection; and: "Sorry update, it's 5^m2, just got the update. Let's also discuss the beamwidth: i have included an image below" (**the image did not arrive**) |
| The site is roughly known beforehand | "I think it's not feasible otherwise. check at these specs whether we can even confidently fit a non-initialised location, and if we indeed cannot, we can assume the initialised position for a first test." |
| Height known | "yeah, on land" |
| External reference | "yes, we have a 10 mhz reference clock" |
| B0329+54 first | "can we test this in the Netherlands? If yes, sure, if no, search then for the strongest feasible pulsar" |
| Test in the Netherlands | "yes" |
| Target precision | "target precision is to get an as low error as possible" |

And on the page: "Also include more equations and visualisations in a textbook-style, this page is a lot of 'straight up
text' now."

**The panel at 5 m² (own arithmetic in Python; scaled from the simulated single pass of 23–24 Nov, nothing simulated
today; 70 K and 150 MHz assumed unchanged, a filled square aperture assumed for the beam):**

| | 3 m² | 5 m² |
|---|---|---|
| SEFD at 70 K | 6.44·10⁴ Jy | 3.87·10⁴ Jy |
| Beam, 0.886 λ/D at 1.4 GHz | 6.3° | 4.9° |
| B0329+54's pass between half-power points | 43 min | 34 min |
| SNR per pass at beam centre | 11.5 (simulated) | 16.9 |
| TOA error per pass | 459 µs (simulated) | 313 µs |
| Horizontal panel at 52.0° N (pulsar 2.58° off the beam) | gain 0.63, SNR 7.2 | gain 0.46, SNR 7.7 |
| Both beams, 30 d / 100 d / 365 d, one axis (mostly east) | 110 / 61 km / — | 75 / 41 / 21 km |
| Panel turned 180° halfway, 60 d (three hour angles) | east 60, north 340 km | east 40, north 233 km |

SNR per pass goes as A^0.75: the area lowers the SEFD, and the narrower beam shortens the pass.

**Can a site that is not initialised be fitted? No, for two separate reasons.**
1. Reception. A fixed beam sees B0329+54 only if the pulsar's track crosses it. With a horizontal panel the gain stays
   above one half between 52.1° and 57.0° N, and SNR 7 per pass needs the pulsar within 2.7° of the beam centre. So the
   latitude has to be known to about ±2.7° (±300 km) before anything is received; the longitude then only sets when to look.
2. Timing. The Earth is 42.5 ms of light time across, 0.06 turns of B0329+54, so there is no ambiguity. But two beams give
   two hour angles a day and one unknown constant, which leaves one equation for two horizontal unknowns: the fit returns a
   line on the map (75 km wide after 30 days), not a point. This does not depend on the starting position.
So the first test assumes an initialised position, as he said, and what timing adds to it is one axis.

**A side result, an estimate only:** the time at which the pulsar is strongest in a pass measures the longitude by itself.
For a Gaussian beam the centre of a pass of SNR 16.9 is known to ±72 s, which is ±0.30° of longitude, 20 km at 52° N per
pass and 3.7 km after 30 passes; a pointing error of 0.1° is 12 km. That is better than timing in this geometry, but it is
a direction measurement that needs the panel's tilt surveyed, and any radio source gives it. Not simulated; the 4 Nov
proposal had the same idea at 50 km for the old array.

**B0329+54 from the Netherlands: yes.** It culminates 2.6° from the zenith at 52° N (1.8° at 52.8°), gives SNR about 17
per pass with the panel tilted onto it, and is the strongest pulsar of the scenario table that the north can see
(203 mJy; the next ones need hours where it needs a pass).

Not done: `runScenario.m`'s design point ("array3m2") and the docs numbers are still at 3 m². Memory updated (area, the
objective's assumptions, the page-style request).

## The beam pattern Jasper sent (10 Dec, evening): read from the image

A plot titled "Normalized Farfield Pattern at 1.4 GHz of 4x4 Array (Phi = 0°)", two curves: broadside and a scan angle
of 20°. Read from the picture by its pixels (1052 × 886; 2.31 px per degree, 4.16 px per dB; the curves are about 3 px
thick and blurred, so angles are good to about ±0.5° and widths read too wide). I have only the picture, not the data;
whether it is a simulation or a measurement is not stated.

| Feature | Broadside | Scan 20° |
|---|---|---|
| Peak | 0° | −20.4° |
| −3 dB width, read directly (too wide by the line's thickness) | 6.6° | 6.9° |
| First sidelobes | −13 dB at ±8.3° | −13 to −14 dB at −12.5° and −29° |
| Deep nulls | ±11.0° and +16.6° | — |
| Level at 25–40° | −21 to −26 dB | −22 dB |
| Level at 40–70° | −26 to −36 dB | −21 to −33 dB |
| Level near the horizon (70–110°, left side; the legend covers the right) | −42 to −49 dB | −37 to −48 dB |
| Back lobe (150–180°) | up to −22 dB | up to −22 dB |

What it says (own arithmetic):
- The nulls fit a uniformly lit aperture 2.24 m across: nulls at 5.5°, 11.0°, 16.6° and the first sidelobe at 7.9°, −13 dB.
  That is a 5 m² square, so the new area and this pattern agree. Its half-power width is 0.886 λ/D = 4.9°. For 1.73 m
  (3 m²) the nulls would be at 7.1°, 14.3°, 21.7°, which the picture does not show.
- The direct reading of 6.6° is an upper limit. So the beam is 4.9° if the nulls are trusted, and at most about 6°.
- Scanned to 20° the beam is 4 % wider in the picture (1/cos 20° = 6 %), with the same sidelobes and no grating lobe
  above −21 dB.
- Peak gain for 5 m² is 31.4 dBi, so the horizon is at about −11 to −18 dBi and the sky between 25° and 70° at +10 to −5 dBi.
  The receiver page's link budget assumed −10 dBi towards the horizon and 0 to 3 dBi for the rest of the sky.
- The plot is one plane (φ = 0°). The hardware's second beam is at φ = 45°, along the diagonal; not shown.
- −13 dB first sidelobes mean no taper: full sensitivity, and a strong source 8° from the pulsar is only 13 dB down.

## Evening of 10 Dec: the three tracks started (Jasper: "yeah, start writing. You can continue these four steps ... I think you can go parallel a bit now: 1) have the docs being updated for how far you can, 2) run the required runs, 3) build the beam-passthrough")

His four choices on the outline: the section list "is good"; the old material to the history page "yup"; numbers labelled
as predictions "yes"; the beam-maximum note box "go ahead".

**Track 1, the page.** One docs subagent drafts `docs/navigation_new.html` (not linked from the sidebar): the skeleton and
Sections 10.1, 10.2 and 10.5, with new figure scripts `gen_navnew_*.py`. I told it that the outline's Eq. (10.2) has the
sign of the east term wrong (the code and `gen_navlos.py` give east +193 µs · sin H) and to check every equation
numerically. Its result is reviewed by me before anything is shown as done.

**Track 3, first step: `functions/beamGain.m`** (new) with `tests/testBeamGain.m` (new).
- Physics: a fixed beam points along a unit vector b in the site's east-north-up frame; the pulsar's direction there is
  n_L = E' R_z(θ)' n with θ the Earth rotation angle of `delayModel`; ψ = angle(b, n_L); g = exp(−4 ln 2 (ψ / FWHM)²).
  Outputs g and, in `info`, ψ, the local hour angle, the pulsar's zenith angle and azimuth, the drift rate
  15.04° cos δ per hour and the pass length FWHM / drift. Left out: precession and nutation (as in `navFit`'s rows),
  refraction, sidelobes, the beam's change with frequency.
- It serves both sides: the truth (true site, real pointing) and the observer (assumed site, nominal pointing). Both are
  ephemeris and receiver settings, so the ground-truth rule holds.
- `testBeamGain` (Claude's run, 10 Dec; not Jasper's): 7 checks, ALL PASSED. Culmination 6·10⁻¹¹° off the axis; zenith
  angle against the textbook formula 2·10⁻¹³°; angle from the axis against the law of cosines 1·10⁻¹¹°; half power at
  ψ = FWHM / 2 and a pass of 0.5576 h (0.5575 h by the small-angle rule); the second beam 20° along the track at
  H = 34.868°, 2.318 h later; the sidereal period to 1·10⁻¹⁰; refused inputs. `checkcode` clean on both files.
- Note: the second beam on the pulsar's track is at H = 34.9°, not the 33.5° used since 23 Nov. 33.5° is where the pulsar
  is 20° from the zenith; with the panel's normal tilted onto the culmination point the beam is 20° from that point.

**Track 2: `tests/expNavPanel.m`** (new; an experiment, not a unit test): the geometry study with `navFit` 'Predict' at
5 m². One TOA per pass; SNR_pass = K √(∫g² dt), with K = 26.0 per √h scaled from the simulated pass of 24 Nov
(11.5 and 459 µs at 3 m²). A schedule with one or two hour angles is rank-deficient, so four extra TOAs with an error of
1 s keep the matrix invertible (a prior of about 5·10⁵ km; an axis above 10⁴ km is reported as not determined). My first
version read garbage from the singular inverse (0.0 km for one beam); the weak prior fixed that.

Results (Claude's run; predictions on a scaled sensitivity, a perfect clock, B0329+54, 52° N):

| Configuration | TOAs | Result |
|---|---|---|
| One pass | — | 33.5 min between half-power points, worth 0.420 h, SNR 16.8, TOA 314 µs; beam 2: SNR 15.8, 334 µs |
| One beam, 30 d | 30 | no axis determined |
| Two beams, 30 / 100 / 365 d | 60 / 200 / 730 | 72.2 / 39.5 / 20.7 km along [east 0.954, radial 0.300]; the other axis not determined |
| Panel turned 180° halfway, 60 / 200 / 365 d | 120 / 400 / 730 | east 39.0 / 21.4 / 15.8 km; radial 170 / 93 / 69 km; north 216 / 118 / 88 km |
| Five hour angles a day (a mount), 30 d | 150 | east 20.9, radial 64.0, north 81.2 km |
| Followed above 20° (19.6 h a day), 30 d | 8070 | east 5.7, radial 7.2, north 9.1 km |

Sensitivities of the two-beam case (noise-free fits): a delay between the two beams' paths moves the estimate by 0.86 km
per µs; a daily clock line by up to 0.51 km per µs over 30 days, 0.39 over 100, 0.00 over a year (it slips through a full
cycle against the sidereal day). With the constant known and the height known: one beam gives 382 km along north only;
two beams 51 km along [east 0.93, north −0.36] and 409 km across after 30 days, 14.7 and 117 km after a year.

These replace my Python arithmetic of the afternoon (75 / 41 / 21 km; 40 / 184 / 233 km): the same within 8 %, the
difference being the second beam's hour angle.

**Next in track 3, not started:** the pass in `runScenario` (truth: `simulateFold` 'FluxScale' = g at the true site;
observer: the pass's sub-ints weighted by the expected g and merged into one TOA), which needs one more small function
to weight sub-ints exactly, and a design point for 5 m².

**Track 3, second step: `functions/weightSubints.m`** (new) with `tests/testWeightSubints.m` (new).
- Physics: when the pulsar's strength per sub-int is predictable (the beam's gain g_j), the best linear sum weights each
  sub-int by g_j. A fold stores sums, so a weight is a scaling: sum and weight by w, weight2 and weightX by w². After
  `mergeSubints` the merged profile is Σ w sum / Σ w weight and the noise model holds with weight2 = Σ w² weight2, so the
  stated error bar stays exact.
- `testWeightSubints` (Claude's run, 10 Dec): 4 checks, ALL PASSED. Weights of 1 change nothing, bit for bit. The merged
  sums equal the formulas to rounding. 300 simulated passes through a Gaussian beam (41 sub-ints over twice the half-power
  width, −30 dB at the peak): SNR 14.3 weighted against 12.1 equal, ratio 1.182 where √(Σg²)·√N / Σg = 1.185; the spread
  of (TOA − truth)/σ is 0.928 weighted and 0.986 equal; no bias (mean z −0.06). `checkcode` clean.
- A first version of the header said "27 % more" for the wide window; the number is 17 % (computed, then corrected).

**Track 3, third step, running:** a coder subagent wires the pass into `runScenario.m` from a written spec (a `beam`
settings struct, default off and bit-identical; truth by `simulateFold` 'FluxScale' = g at the true site; the observer
weights by g at the assumed site, merges a pass into one TOA; a design point "array5m2", not the default). Its acceptance
tests: a regression against the committed script with the mode off, and a 30-day two-beam run that must reproduce
`expNavPanel` (60 TOAs, SNR about 16.8 and 15.8, 314 and 334 µs, the axis to about 72 km). I review its diff before
anything is called done.

**Track 1, the first draft came back and was reviewed.** `docs/navigation_new.html`: Sections 10.1, 10.2 and 10.5 in full
(818 words of text, 11 numbered equations, 4 figures), the other five as a heading with their question. New figure scripts
`gen_navnew_los.py`, `gen_navnew_day.py`, `gen_navnew_fit.py`, `gen_navnew_mix.py`. My review: I read all three sections
and looked at the four figures in the preview; the formulas render (no KaTeX error), and the signs follow the code. The
subagent checked (10.2) against `navFit`'s rows numerically (1·10⁻¹⁹ s) and found the same sign error in the outline's
(10.8). Its further findings, kept for later:
- Figure 10.6 shows the run of 23 Nov (3 m², the pulsar followed), labelled as such; it should be replaced by the
  two-beam run once that exists.
- `navFit` uses the plain Earth rotation angle with J2000 coordinates, while `delayModel` with 'Ephemeris' uses the
  precessed axis: about 0.35° of hour angle in 2026, by its estimate 0.6 km on a 100 km offset; not run. This is the parked
  item "the Earth's real axis in the fit's rows".
- The scripts' README and the changelog have no rows for the new figures yet (outside its brief).
The same subagent was then asked for Sections 10.3, 10.4, 10.6, 10.7 and 10.8 with the numbers of `expNavPanel`, all
labelled predictions.

Tooling: port 8765 was taken by another project's docs server, so `.claude/launch.json` got a second entry, `docs-alt`
on port 8766.

**Track 3, third step, back and reviewed: the pass in `runScenario.m`** (coder subagent; I read its whole diff, 155 lines
added and 18 removed apart from indentation, and its three validation outputs).
- What it added: the design point "array5m2" (3.87·10⁴ Jy, channels 33–80; not the default); a settings struct `beam`
  (off by default: `fwhmDeg` 4.86, `hourAngleDeg` [0 34.87], `gain` [1 cos 20°], `windowFWHM` 1); with `beam.on` (it needs
  `motion.on`) one window per day and beam, centred on the hour angle at the assumed site; truth by `simulateFold`
  'FluxScale' = beam gain × `beamGain` at the true site; the observer weights by `beamGain` at the assumed site
  (`weightSubints`), merges the window into one TOA (`mergeSubints`), `foldToTOA` as before; the result file tagged
  `_beams`; each TOA records `beam` and `wSub`. Two local functions, `beamWindows` and `mergeWindow`.
- Regression with the mode off (the committed script against the new one, B0329+54, 2 days, with and without motion):
  every common field of every group identical; file names unchanged. `checkcode`: no message before or after.
- The 30-day two-beam run at 5 m² (true site 100 km east, perfect clock; scratch output, Claude's run):

  | | Predicted (`expNavPanel`) | Simulated |
  |---|---|---|
  | TOAs | 60 | 60, all good |
  | SNR per pass, beam 1 / 2 | 16.8 / 15.8 | 16.65 / 15.48 |
  | TOA error, beam 1 / 2 | 314 / 334 µs | 317 / 342 µs |
  | Spread of (TOA − truth)/σ | 1 | 1.16 (60 values); 1.06 ± 0.035 on 400 TOAs of a 200-day run |
  | Axis | [east 0.954, radial 0.300] | the same |
  | Stated error along it | 72 km | 73.8 km |
  | Estimate | truth 95.4 km | 71.8 km, 0.32 stated errors low; on the true residuals 95.31 km |

- **A fix of mine after the review.** My spec had the TOA's time tag averaged with the true gain in the weights. The fit
  takes that time, so truth leaked into an observer quantity. It is now the observer's own: the sub-ints' times weighted
  by the expected gain squared. The true residual's average keeps the true gain, which is the simulator's bookkeeping.
  The validation is being rerun on the edited file.
- **An open point the coder found and left for a decision.** `makeTrajectory('fixed', …, 'OffsetENU', …)` moves the
  point but keeps the east-north-up frame of the base latitude and longitude. So the true site 100 km east carries the
  assumed site's frame, and the gain at the true site equals the expected one: the pass that the true site has 6 minutes
  earlier is not in the truth. A scratch what-if with the true site's own frame gives SNR 15.96 / 14.82 (4 % lower),
  331 / 357 µs, a stated error of 77 km, and the true signal 2.9 minutes before the observer's tag; the noise-free fit
  is then 0.26 km off on 95.4 km, which a second pass from the new site would remove. Two ways to close it: the frame at
  the offset point inside `makeTrajectory` (a validated function; today only `navFit`, on assumed sites without an offset,
  and `beamGain` read that frame), or a local frame in `runScenario`. Neither is done; Jasper's decision.
- Not run: the SDR clock with beams; J0437 in beam mode.
- The rerun after my time-tag fix (`validate_after_timetag.txt`, Claude's run): the same numbers as before the fix, as
  they must be while the true gain equals the expected one (71.8 km against 95.4 km with a stated 73.8 km; the noise-free
  fit 95.31 km; with no offset SNR 16.65 / 15.48 and 317 / 342 µs).

## Later on 10 Dec: the frame of an offset site, the full draft of the page

**`makeTrajectory`: an offset site carries its own frame** (Jasper: "yeah, fix that in maketrajectory").
- Physics: a site moved by 'OffsetENU' has its own horizon. 100 km east at 52° N is 1.46° of longitude, so its east,
  north and up are turned by that much and its zenith points 0.90° away from the base's. A beam fixed to the ground at the
  true site is fixed in that frame.
- Change: after the point is moved, `enu` is the frame at the moved point (a local function `frameAt`: geodetic latitude
  by the fixed-point iteration, and the longitude). With no offset the code path and the frame are the old ones, bit for
  bit. `params` keeps the inputs. Header updated.
- `beamGain`: the hour angle it reports now uses the site's own longitude, read from its east vector, instead of
  `params.Lon` (the same number for a site without an offset).
- `testMakeTrajectory`, new check 4: a site built directly at the moved point's coordinates (from the test's own inverse,
  a different iteration) has the same point to 1·10⁻⁹ m and the same frame to 1·10⁻¹⁶, for three offsets; longitude
  +1.4557° (1.4561° by the arc formula), zenith turned 0.8964°; no offset: bit-identical. ALL PASSED, with `testBeamGain`
  (7 checks) and `testNavFit` (12 checks) in the same session (Claude's runs). `checkcode` clean.
- Who reads that frame: `navFit` (assumed sites, which have no offset) and `beamGain`. So no existing result moves.
- `runScenario.m`: the header's "Open point" is replaced by what now happens.

**The two-beam run again, with the true site's own frame** (`validate_after_frame.txt`, Claude's run; 30 days, 5 m², the
true site 100 km east, perfect clock): 60 TOAs, all good; SNR 15.96 / 14.82 (4 % below the run without an offset: the
true pass is about 6 minutes before the one the observer weights for; SNR with these weights over SNR with the true gain
as weights = 0.960); TOA errors 331 / 357 µs; spread of (TOA − truth)/σ 1.16; the fit states 77.0 km along
[east 0.954, radial 0.300] and finds 70.6 km for a truth of 95.4 km (0.32 stated errors low); on the noise-free residuals
95.67 km, 0.26 km off, because the observer's time tag sits 2.9 minutes after the signal's own; a second pass from the
fitted site would remove that. With no offset: 16.65 / 15.48, 317 / 342 µs, stated 73.7 km, as before. These reproduce the
coder's scratch what-if to the digit.

**The page draft is complete** (`docs/navigation_new.html`, not linked, not pushed): eight sections, 22 numbered equations,
9 figures (`gen_navnew_los`, `_day`, `_sky`, `_map`, `_axis`, `_fit`, `_mix`, `_bars`, `_budget`), about 2080 words of
running text, a Symbols table and a Summary box. My review: I read every section's text and looked at all nine figures in
the preview; no KaTeX error; I added the simulated check run to 10.7 and the new state of the beam pass to 10.8, and
split Eq. (10.11) over two lines so that no equation overflows a narrow window. The subagent's notes, kept:
- (10.17) is 287 m per second of UT1 with the WGS84 radius (286 with a sphere of 6371 km).
- The oscillator bars of Figure 10.8 use the 24 Nov log's microsecond ranges times 0.51 km per µs (70–701 km for a
  temperature-compensated crystal, 0.15–0.77 km for an oven oscillator): estimates, not the panel's reference.
- Figure 10.6 still shows the followed run of 23 Nov at 3 m², labelled so.
- Three figure scripts hold numbers typed in from `expNavPanel.txt` (`_map`, `_bars`, `_budget`).
- Not done yet, on purpose: the scripts' README rows and a changelog row (when the draft replaces the page); the old
  page's what-if and ship material to the history page; the roadmap has no anchors on the R rows.
- Every other docs page still says about 3 m².

A full `runAllTests` on the evening's code was started after these changes; its result follows.

## The draft becomes the navigation page (Jasper: "you can commit it to the main docs, it will be better than the old ones anyway. We can iterate from there. Make sure to remind me to read it when i chat again tomorrow")

- `docs/navigation.html` is now the page written today. The page before it is `docs/navigation_old.html`, with an
  "archive" badge and a note box that says what it was written for; it is not in the sidebar, and the new page's History
  box and note box link to it.
- Links from other pages: 19 links to the old page's ship, filter, planning and first-result sections now point to the
  archive. The new page has anchors for the four ids that still apply (`navfit`, `averaged`, `fixedbeams`, `next`), so
  every link into either page resolves (checked by script: no broken link, tags balanced, no duplicate id).
- Figure list: rows for the nine `gen_navnew_*.py`; the six older navigation scripts are listed under the archive.
- Tests page: rows for `testBeamGain` and `testWeightSubints` ("Claude's run, 10 Dec").
- Commits: `d666c70` the code (`beamGain`, `weightSubints`, the beam mode of `runScenario`, `makeTrajectory`'s frame,
  the tests, `expNavPanel`); then `api.html` regenerated from it (45 functions) and a second commit with the docs, this
  log, the outline and the second preview entry in `.claude/launch.json`. Not pushed: he said commit, and a push now
  publishes the docs.
- Left for the iteration, known: the tests page still counts 33 tests and its Figure 2 lists 33; other pages still say
  about 3 m² and describe the followed pulsar; the roadmap's R1 row is not updated; Figure 10.6 shows the run of 23 Nov;
  about a dozen pages still mention the ship's filter in their text, with their links now going to the archive.
- A reminder for the next session is in the memory: remind him to read the new page.
- Another session's untracked log (`logs/2026-12-10_dm-limits.md`) was left alone.

**Paused (Jasper: "can you pause the project for an hour? I need to drive home").** The full `runAllTests` on the
evening's code was stopped by me at test 14 of 35 (13 had passed, none failed); it has to be run again from the start.
The docs preview on port 8766 was stopped. Nothing of mine is left running. The two commits of the evening (`d666c70`,
`56f6311`) are not pushed; this paragraph is not committed.

**Resumed (Jasper: "Yes, push and rerun").** `d666c70` and `56f6311` pushed; the docs workflow published them, and the new
page is live at https://jrbrinkgreve.github.io/pulsarnavigation/navigation.html (the archive answers at
`navigation_old.html`). The full `runAllTests` was started again from the beginning. At that moment another session had
an uncommitted edit in `tests/testDedisperseChannels.m` (not mine), so this run tests that file as it stands in the
working tree, not as committed.

## A simulated year of both beams, and the new Figure 10.6 (Jasper: "continue!")

- Run: the repository script with its settings changed in a scratch copy (pulsars "B0329", fluxes "array5m2", nDays
  365, `motion.on`, `beam.on`; the true site 100 km east, perfect clock), output in `data/scenario/
  scenario_B0329_array5m2_clean_365d_motion_perfect_beams.mat`; then the fit after the first N days
  (`.claude/runs/2026-12-10_beam/fit365.m`, output `fit365.txt` and `data/scenario/navpanel_fit_365d.txt`). Claude's run;
  it ran beside the full test run.
- Result: 730 TOAs, all good; SNR 16.11 / 15.22; TOA errors 328 / 348 µs; spread of (TOA − truth)/σ 1.034 (beam 1
  1.007, beam 2 1.062), one beyond 3σ; reduced χ² 0.998; pChi2 < 0.05 for 5.1 %. The day's difference beam 2 − beam 1:
  mean 88.8 µs (true 110.8 µs), scatter 485 µs against a stated 478 µs.

  | Days | Estimate along the axis | Stated error | Off by (stated errors) |
  |---|---|---|---|
  | 10 | −18 km | 135 km | −0.84 |
  | 30 | 71 km | 77 km | −0.32 |
  | 60 | 124 km | 54 km | +0.52 |
  | 100 | 109 km | 42 km | +0.32 |
  | 200 | 83 km | 29 km | −0.42 |
  | 365 | 75 km | 22 km | −0.96 |

  The truth along the axis is 95.4 km. The stated errors follow the prediction (72 / 40 / 21 km) with the 4–7 % of the
  offset site's weaker pass; every estimate lies within 1.2 stated errors. One draw of the noise, so no more than that.
- Figure 10.6 is now this run (`gen_navnew_fit.py` rewritten: it reads the text file, no scipy): the day's difference in
  blocks of 15 days against its true value, and the offset along the axis against N with the stated error and the
  predicted one. Section 10.7's paragraph on the simulated check and the gap table in 10.8 follow it. Checked in the
  preview: nine figures, no KaTeX error.
- Not done, because another session has uncommitted edits in the same files (`tests.html`, `roadmap.html`,
  `maintenance.html`): the tests page's count of 33 and its Figure 2, the roadmap row of the beam pass, a changelog row
  for this figure.

**The full test run on the evening's code: 35 of 35 passed, 28.6 min** (Claude's run, started after the push of
`56f6311`; output `.claude/runs/2026-12-10_beam/runAllTests_evening2.txt`). The two new tests are among them
(`testBeamGain` 0.1 s, `testWeightSubints` 4.1 s), and so are `testMakeTrajectory` with its new check and every test
that uses a site. Two remarks: the run tested `tests/testDedisperseChannels.m` as another session had it on disk,
uncommitted (it passed, 15.6 s); and the year-long two-beam simulation ran beside it for part of the time, which touches
no test file. Neither new test is in `runAllTests`' ordered list yet, so they run at the end with a note.

## 11 Dec 2026: the docs site taken offline again (Jasper: "maybe we can pull that github page, no need to update it online every time")

The workflow `.github/workflows/docs-pages.yml` is removed from the repository and GitHub Pages is switched off for it,
so a push no longer publishes anything and https://jrbrinkgreve.github.io/pulsarnavigation/ no longer exists. The docs
are read locally again: the `docs` preview (port 8765), or `docs-alt` (8766) when that port is taken. The reminder to
read the new navigation page was given on 11 Dec and its memory entry removed.
