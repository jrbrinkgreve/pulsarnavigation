# 24 Nov 2026: the reference mismatches, reviewed (proposals only; nothing changed)

Jasper: "note the mismatches for later", then a separate session to go over them. This file takes the twelve points of
`logs/2026-11-24_docs-references.md` ("Mismatches and open points") and gives each a verdict and a proposed change.
**No docs page, no code, no register and no other log was changed. MATLAB was not run. Nothing is committed.** The edits
wait for Jasper's OK, one by one (questions at the end).

How it was done: every sentence was read again in its page and in the code, and every source was opened again today.
Nothing is from memory. Where a number below is computed and not quoted, it says "own arithmetic".

The four verdicts: **page wrong**; **right but imprecise**; **convention** (both are fine, the page should say which
it uses); **source not opened**.

## Overview

Ordered by how much it matters for the physics. "No." is the number in the reference log.

| # | No. | Mismatch | Verdict | Files the proposal touches | Size of the change |
|---|---|---|---|---|---|
| 1 | 4 | Two values of the dispersion constant K | Convention | `physics.html`, `formulas.html`, `limits.html`, `references.html`, `roadmap.html`; optional comment in two functions | Text only. No number in code or figures changes |
| 2 | 12 | J1713+0747's W50: 0.30 ms on the page, 0.112 ms measured | Page wrong (it copies a coarse catalogue value) | `scenario.html` (table row, figure, one sentence), `docs/tools/figures/gen_scen.py`, notes | **Numbers change**: one table row, one point in a figure, one figure of merit. No code result changes |
| 3 | 2 | "The two largest terms" of TDB − TT, and "up to 60 µs" | Page wrong on both | `localisation.html`, `formulas.html`, `delayModel.m`, `loadEphemeris.m` (then `api.html`) | Text; one number in text (60 → 33 µs). No code number changes |
| 4 | 7 | DE440 "accurate to centimetres" for the Earth | Page wrong (by a factor of about 10⁴) | `fold.html`, `localisation.html`, `glossary.html`, `loadEphemeris.m` (then `api.html`), `references.html` | Text only |
| 5 | 5 | B0329+54's scintles "7 MHz × 13 min" credited to two papers | Right but imprecise; the 13 min has no source | `scenario.html`, notes §11; later `toa.html` | Text only, unless the simulation values are changed |
| 6 | 3 | L_C credited to the IAU resolution of 2006 | Page wrong (code comment); the number is right | `loadEphemeris.m` (then `api.html`), optional citation in `localisation.html`, notes | One comment line |
| 7 | 6 | "HWHM" and "1/e" for J0437's scintles | Right but imprecise | `parameters.html`, `pipelineParams.m` | A few words |
| 8 | 11 | GNSS levels "published minimum received power" | Right; now confirmed for all six signals | `receiver.html`, `references.html`, the register | Text and four new references |
| 9 | 1 | Rice's formula dated 1944 | Page wrong (the year) | `detection.html` | One digit |
| 10 | 8 | "IAR 2020", "ATA 2025" | Convention (informal names) | `parameters.html`, `scenario.html`, comments in `pipelineParams.m` and `simulateFold.m` (then `api.html`) | Names only |
| 11 | 9 | The Handbook's year, 2004 or 2005 | Convention | none | none |
| — | 10 | The catalogue version | Closed on 24 Nov | — | — |

Also in No. 12: the catalogue fluxes that rest on one paper (section 2, second half).

## 1 · The dispersion constant has two values (No. 4)

**The physics.** What a telescope measures is the sweep: the delay between two frequencies, D = Δt / Δ(f⁻²). The
dispersion measure is that sweep times a constant, DM = D / K. So a DM is only meaningful together with the K it was
made with. Two values of K are in use, and they differ by 1.4·10⁻⁴.

**What the pages and the code say.** K = 4.148808·10³ s MHz² pc⁻¹ cm³ everywhere (`physics.html:215`, `sky.html:414`,
`fullband.html:53`, `formulas.html:26`, `applyDispersionStream.m:376`, `applyInverseDispersion.m:137`, eight figure
scripts, six tests). No page mentions a second value.

**What the sources say** (both read today, arXiv HTML):
- Kulkarni 2020, section 2: the Handbook quotes a = 4.148808(3) GHz² cm³ pc⁻¹ ms. Manchester & Taylor 1972 fixed
  DM = 2.41000·10⁻¹⁶ × the sweep in Hz, and "this suggestion took traction within some precision pulsar timing groups".
  His warning: within one school the choice does not matter, "difficulty will arise if one uses the published DM
  without knowing the associated K".
- Edwards, Hobbs & Manchester 2006 [16], text after eq. (38): "The value of k_D used by tempo2 (and tempo) is
  k_D ≡ 2.410×10⁻¹⁶ cm⁻³ pc". In the pages' units that is K = 1/(2.41·10⁻⁴) = 4.149378·10³.
- The catalogue's own help page does not name a constant (read today). Its DMs come from timing solutions, which are
  made with tempo or tempo2. That the catalogue values follow 1/(2.41·10⁻⁴) is therefore my inference, not a quote.

**How much it is** (own arithmetic, band 1.2–1.6 GHz, K ratio 1.000137):

| DM | Sweep across the band | Error of the sweep with the other K |
|---|---|---|
| 5 (the docs' example) | 6.30 ms | 0.87 µs |
| 25 (the default) | 31.5 ms | 4.3 µs |
| 26.8 (B0329+54) | 33.8 ms | 4.6 µs |
| 71.0 (B1937+21) | 89.5 ms | 12.3 µs, a third of its 38 µs pulse |

**Verdict: convention.** In the simulator the choice cancels exactly: the same K makes the sweep and removes it. Against
real data, with a DM from the catalogue, the K must be the one the DM was made with. For B0329+54 (pulse 6.6 ms) the
4.6 µs is nothing. For a narrow millisecond pulsar at a high DM it smears the pulse.

**Proposal: text only; the code keeps its K, so every validated number stays.**
- `physics.html`, after the symbol list of Eq. (P.3), a new note box:
  > Two values of K are in use. This site and the code use the one that follows from the physical constants [1].
  > Pulsar-timing software fixes K at 1/(2.41·10⁻⁴) = 4.149378·10³ instead [16], which is 1.4·10⁻⁴ larger, and
  > catalogue DMs are made with that value. In the simulator the choice cancels, because the same K makes the sweep
  > and removes it. Real data need the K that the DM was measured with. With the other one the sweep across the band
  > is off by 0.9 µs at DM 5, and by 4.3 µs at DM 25.
- `formulas.html:26`, row "Dispersion delay", add to "In words": "This K follows from the physical constants; timing
  software uses 1/(2.41·10⁻⁴), which is 1.4·10⁻⁴ larger (physics, P3)."
- `limits.html`, the table that holds "Doppler shift of the dispersion delay" (line 116): a new row "Dispersion
  constant", with the two values, "cancels in the simulator", and "real data: use the K of the DM's source".
- `roadmap.html`: one row under the real-data items: "K must follow the DM's source".
- `references.html` and the register: Kulkarni 2020 gets a number (it is a helper inside [1] now); [16] gains the pages.
- Optional, one comment line each in `applyDispersionStream.m:376` and `applyInverseDispersion.m:137`: "from the
  physical constants; tempo and tempo2, and so catalogue DMs, use 1/2.41e-4".

How sure: sure of both values and of what tempo2 uses (quoted). The step "catalogue DM = timing convention" is inferred.

## 2 · J1713+0747's pulse width, and the catalogue fluxes (No. 12)

**The width.** `scenario.html:157` gives W50 = 0.30 ms, from the catalogue. Dai et al. 2015 [49], Table 3 (read today,
arXiv HTML): W50 = 16.4°, 8.8° and 8.3° at 50, 20 and 10 cm. At 20 cm, 8.8° of the 4.57 ms period is **0.112 ms**
(own arithmetic). The catalogue's help page says of W50: "quoted widths are indicative only. Refer to the original
reference" (read today). The catalogue's 0.30 itself was not queried again today; it is as the research of 21 Nov
found it.

**The physics.** A narrower pulse is a sharper time mark. At a fixed mean flux the time for one TOA and the TOA error
both scale with the width.

**Verdict: page wrong**, by a factor 2.7 in the width, because it copies a value the catalogue itself calls indicative.

**Proposal: numbers change, on the scenario page only.** With the page's own scaling (t ∝ W, σ ∝ W at a fixed SNR; own
arithmetic, to be recomputed with the script that made the table):

| | W50 [ms] | ρ [dB] | t per TOA [h] | σ_TOA [µs] | σ·√t [µs·√h] |
|---|---|---|---|---|---|
| Now | 0.30 | −60 | 400 | 26 | 520 |
| Proposed | 0.11 | −56 | about 150 | about 9.7 | about 120 |

- `scenario.html:157`: the row. `scenario.html:270`: "J1713+0747 520" → "J1713+0747 120".
- `docs/tools/figures/gen_scen.py:8`: `('J1713+0747', 400, 26, …)` → `(…, 150, 9.7, …)`, and the figure block on the
  page replaced. That folder is being edited by the main session now, so this waits.
- Notes §11, the same row.
- The research report quotes 1300 h for this pulsar. That is at another design point; it is not the number for this
  table.
- Not reopened today: the report's two other widths (B1937+21 38 µs against "~0.05 ms"; J1012+5307 0.61 ms). They rest
  on EPN profiles measured by the researcher on 21 Nov.

**The fluxes.** The page's S₁₄₀₀ values are the catalogue's, and each is one paper's number. Checked today in the
compilation the report used: Johnston & Kerr 2018 give 29.0 ± 6.0 mJy at 1360 MHz for B1929+10, which is the page's
29 mJy. The same paper gives 11 ± 2 mJy for B1642−03, where the page has the catalogue's 26 mJy from another paper
(not traced today). Verdict: the page is right about the catalogue; the catalogue value is one measurement of a source
that varies. Proposal: no number changes; one sentence under the table: "Each S₁₄₀₀ is one paper's value. The low-DM
pulsars vary by a factor of 2, which is a factor of 4 in the time per TOA."

## 3 · "The two largest terms" of TDB − TT (No. 2)

**The physics.** A clock on the Earth runs at a rate that changes along the orbit, so TDB − TT is a sum of periodic
terms. Kaplan 2005 [13], eq. (2.6) (read today), in seconds, T in centuries:

| Amplitude | Argument | Period | What it is |
|---|---|---|---|
| 1657 µs | 628.3076 T + 6.2401 | 365.26 d | the Earth's elliptical orbit, sin g |
| 22 µs | 575.3385 T + 4.2970 | 398.88 d | Jupiter: 575.3385 = 628.3076 − 52.9691, the Earth's rate minus Jupiter's |
| 14 µs | 1256.6152 T + 6.1969 | 182.63 d | the same ellipse, sin 2g (twice the first argument, to the last digit) |
| 5 µs | 606.9777 T + 4.0212 | 378.09 d | Saturn: 628.3076 − 21.3299 |
| 5 µs, 2 µs | 52.9691 T, 21.3299 T | 11.9 y, 29.5 y | Jupiter's and Saturn's own periods |
| 10 µs · T | 628.3076 T + 4.2490 | 1 y | slow change of the first term |

The periods and the reading of the arguments are own arithmetic. The 14 µs term is 1657 µs × e/2 with e = 0.0167
(13.8 µs): the second term of the same ellipse. The 22 µs term has Jupiter's synodic period. Jupiter moves the Sun about
the barycentre, and with it the Earth's speed.

**What the pages say.** `localisation.html:464`, `:492`, `formulas.html:102`, `delayModel.m:154`, `loadEphemeris.m:38`:
the analytic model keeps "its two largest terms". (`fold.html:339`, named in the reference log, gives the two terms
without calling them the largest. It needs no change.)

**Verdict: page wrong.** The model keeps the first and the third largest. What it keeps is consistent, though: the two
terms of the Earth's own orbit about the Sun, with no planets. That is the right description.

**The "up to 60 µs".** `localisation.html:465`, `:493` and `loadEphemeris.m:39` say the two terms are up to 60 µs off.
The unit test says 33 µs: `fold.html:435` and `results.html:716` give "16.5 µs rms and 33 µs at most" against the USNO
series, 2000–2050. Recomputed today from the series, in Python: 16.5 µs rms and 33.2 µs at most; 36 µs over the whole
file (1850–2150). The 60 comes from a scratch run in `logs/2026-10-20_blockC.md:1600` ("vs the integral rms 24.9, max
59.9 us"). It cannot hold together with test 4: the integral is within 7.1 µs of the series, so the two terms are
within 33.2 + 7.1 = 40.3 µs of the integral over those years. I could not rerun it (no MATLAB). **Verdict: page wrong,
most likely**; the pages contradict each other in any case.

**Proposal: text only.**
- `localisation.html:463–465`. Old: "The analytic model keeps its two largest terms: 1.657 ms over a year and 14 µs
  over half a year. The Moon and the planets add many smaller terms, up to about 60 µs together." New: "The analytic
  model keeps the two terms of the Earth's own elliptical orbit: 1.657 ms over a year and 14 µs over half a year. The
  Moon and the planets add more terms. The largest is Jupiter's, 22 µs with a period of 399 days [13]. Together they
  reach about 33 µs."
- `localisation.html:492–493`. Old: "By default only the two largest terms of TDB − TT." and "Up to 60 µs with the two
  terms; about 2 µs with DE440." New: "By default only the two terms of the Earth's own orbit." and "Up to 33 µs with
  the two terms; about 2 µs with DE440."
- `formulas.html:102`. Old: "These are the two largest terms;" New: "These are the two terms of the Earth's own orbit;
  the planets' terms are left out, the largest being Jupiter's 22 µs;"
- `delayModel.m:154`. Old: "its two largest terms (the clock's varying rate along the Earth's eccentric orbit; …)".
  New: "the two terms of the Earth's own eccentric orbit (the clock's varying rate along it; …). The planets' terms are
  left out; the largest is Jupiter's, 22 us (Kaplan 2005, eq. 2.6)."
- `loadEphemeris.m:38–39`. Old: "delayModel's analytic model keeps only its two largest terms, up to 60 us off." New:
  "delayModel's analytic model keeps only the two terms of the Earth's own orbit, up to 33 us off that series." Then
  `api.html` by `make_api.py`.
- No number in the code changes: `1.657e-3` and `1.4e-5` stay. No figure changes.

How sure: sure of the series and of the wording. Fairly sure of 33 µs; a MATLAB check of the two terms against
`eph.tdbMinusTT` would settle it.

## 4 · DE440's accuracy for the Earth (No. 7)

**What the pages say.** "accurate to centimetres" (`fold.html:351`, `glossary.html:34`), "well below a metre"
(`fold.html:408`, `loadEphemeris.m:7`), "a few centimetres" (`localisation.html:491`), "Real data need the Earth to
centimetres" (`fold.html:407`).

**What the sources say.**
- Park et al. 2021 [18], now read in full (JPL's own copy, all 15 pages): it gives no accuracy for the Earth. It gives
  these: the orientations of the inner planets' orbits are tied to the sky's reference frame "with an average accuracy
  of about 0.2 mas"; range residuals are about 0.7 m for Mercury and Mars and 8 m for Venus; DE440 and DE441 differ by
  less than 1 m; against DE430 the barycentre moved by about 100 km when Kuiper-belt objects were added.
- Vallisneri et al. 2020, arXiv:2001.00595 (read today; two of the DE440 authors are co-authors; journal record not
  looked up), on DE430: the frame tie of "≲ 0.2 mas … represents the limiting error source for the inner planets,
  corresponding to orbit uncertainties of a few hundred meters". And: "the absolute location of the SSB is degenerate
  with the initial phase of the pulses for each pulsar".

**The physics.** Three different things are mixed up on the pages.
1. How well the code reads the file: 4.5 cm against Horizons (test 1). That is arithmetic, not accuracy.
2. The shape of the Earth's orbit, its distances: about a metre, from spacecraft ranging.
3. Where that orbit sits on the sky: 0.2 mas. At 1 au that is 145 m, or 0.48 µs of light time (own arithmetic). This
   is what a pulsar's Roemer delay feels.
The 100 km shift of the barycentre is a constant offset. It goes into each pulsar's phase reference and does no harm.

**Verdict: page wrong**, by about four orders of magnitude. For the project nothing changes: 150 m is far below the
100 km that navigation is after, and 0.5 µs is far below a TOA's error.

**Proposal: text only.**
- `fold.html:351`. Old: "Real data need DE440, accurate to centimetres, plus precession and nutation of the Earth's
  axis." New: "Real data need DE440, which places the Earth to a few hundred metres [18], plus precession and nutation
  of the Earth's axis."
- `fold.html:407–408`. Old: "Real data need the Earth to centimetres, which the analytic orbit cannot give. JPL's
  planetary ephemeris DE440 can: it gives the positions of the Sun, the Earth and the Moon relative to the barycentre;
  for the Earth today it is accurate to well below a metre." New: "Real data need the Earth's true position, which the
  analytic orbit cannot give. JPL's planetary ephemeris DE440 can. It gives the positions of the Sun, the Earth and the
  Moon relative to the barycentre. For the Earth its error is a few hundred metres. The limit is how well the orbits
  are tied to the sky's reference frame, 0.2 mas [18]. That is about 0.5 µs of light time, far below a TOA's error."
- `fold.html:424` and `:426` ("checks the result to centimetres", "agrees … to a few centimetres") stay: they are
  about reading the file, and they are right.
- `localisation.html:491`. Old: "With DE440: a few centimetres." New: "With DE440: a few hundred metres, about 0.5 µs."
- `glossary.html:34`. Old: "accurate to centimetres for the Earth". New: "accurate to a few hundred metres for the
  Earth".
- `loadEphemeris.m:7`. Old: "JPL's DE440 gives it to well below a metre for the present era." New: "JPL's DE440 gives
  it to a few hundred metres for the present era (the frame tie of 0.2 mas, Park et al. 2021; about 0.5 us)." Then
  `api.html`.
- `references.html` [18]: the note becomes "The whole article was read. It gives no single accuracy for the Earth; its
  frame tie of 0.2 mas is about 150 m at 1 au." Vallisneri et al. 2020 as a new reference next to it.

How sure: sure that "centimetres" has no source and mixes up check 1 with accuracy 3. The replacement, "a few hundred
metres", is Vallisneri's wording for DE430; for DE440 the 145 m is my arithmetic from Park's 0.2 mas.

## 5 · B0329+54's scintles (No. 5)

**What the page says.** `scenario.html:307`: "scintles of about 7 MHz × 13 min (ATA 2025 [47], Wang et al. 2005 [48])".
The simulation uses 7 MHz and 780 s (`runScenario.m:129`).

**What the sources say.**
- Wang et al. 2005 [48] (read today): Table 2, 16.9(5) min and 14(1) MHz at 1540 MHz; over 64 epochs the values range
  over 12–30 min and 5–34 MHz; the bandwidth scales with an index of about 3.6. Scaled to 1.4 GHz: 9.9 MHz and 15 min
  (own arithmetic, ν^3.6 and ν^1.2).
- Brown et al. 2025 [47], now read in full at the publisher's open page: 2.64 ± 1.26 MHz at 1140 MHz and 14.7 ± 9.1 MHz
  at 1668 MHz. A power law through those two gives 6.6 MHz at 1.4 GHz (own arithmetic). The paper did **not** measure a
  time scale: its scans of about 600 s were "short … compared to the approximate 1 ks scintillation timescale" from
  earlier work. It quotes a model value of 675 s near 1500 MHz. "780 s" and "1426 MHz", which notes §11 credit to this
  paper, are not in its text. Its figures were not read.

**Verdict: right but imprecise.** 7 MHz is a fair value at 1.4 GHz: Brown's two bands give 6.6, Wang gives 9.9. The
13 min lies between the model's 11 min and the measured 15–17 min, but no source read gives it, and the sentence reads
as if both papers gave both numbers.

**Does it matter?** The scenario's finding rests on a TOA (10–12 min) being shorter than the scintillation time. With
15–17 min that holds even more. Both scales vary by a factor of 2 to 3 between epochs, so 780 s is inside the spread.

**Proposal: text only; the simulation values stay.**
- `scenario.html:307`. Old: "…and S₁₄₀₀ 203 mJy; scintles of about 7 MHz × 13 min (ATA 2025 [47], Wang et al. 2005
  [48]); five profile components [38], and an abnormal mode about 15 % of the time [44]." New: "…and S₁₄₀₀ 203 mJy. It
  has five profile components [38], and an abnormal mode about 15 % of the time [44]. Its scintles are set to
  7 MHz × 13 min in the simulation. The measured bandwidth is 2.6 MHz at 1140 MHz and 14.7 MHz at 1668 MHz (Brown et
  al. 2025 [47]), which gives about 7 MHz at 1.4 GHz. Wang et al. 2005 [48] measured 14 MHz and 17 min at 1540 MHz.
  The 13 min lies between that and a model value of 11 min [47]. Both scales change by a factor of 2 to 3 between
  epochs."
- Notes §11 (`current_project_notes.md:4388`): "timescale literature average ~780 s at 1426 MHz (ATA paper; NE2001
  ~675 s)" → "timescale: about 1 ks in the literature and 675 s from NE2001 (both quoted in the ATA paper); 780 s is
  the simulation's choice between them".
- `scenario.html:436`, `:464`, `toa.html:396`, `simulator.html:366`, `history.html:441` use 7 MHz, 780 s and 13 min as
  the simulation's values. They can stay. (`toa.html` is with the main session.)
- The register: [47] goes from "through a second source" to "source read".

## 6 · L_C is from the resolution of 2000 (No. 3)

**The physics.** The code integrates d(TDB − TT)/dt = (v²/2 + U)/c² − L_C. L_C is the long-term mean of the first
term at the geocentre. Taking it off leaves only the periodic part, so that TDB keeps pace with TT. The number is right.

**What the sources say.**
- IAU 2000 Resolution B1.5, note 3, as reprinted in Kaplan 2005 [13] (read today): "The most recent estimate of LC is
  (Irwin, A. and Fukushima, T., Astron. Astroph., 348, 642–652, 1999) L_C = 1.48082686741×10⁻⁸ ± 2×10⁻¹⁷."
- IAU 2006 Resolution B3 [15], the resolution itself (read today, both pages): it defines TDB through
  L_B = 1.550519768·10⁻⁸, T₀ = 2443144.5003725 and TDB₀ = −6.55·10⁻⁵ s. Its note 2 names L_C only as an ingredient of
  L_B, without a value.

**Verdict: page wrong** in the attribution (`loadEphemeris.m:33`, shown in `api.html:1881`). The value is exact.

**Proposal: one comment line.**
- `loadEphemeris.m:33`. Old: "with L_C = 1.48082686741e-8 the IAU's mean rate (Resolution B3, 2006), so that TDB keeps
  pace with". New: "with L_C = 1.48082686741e-8 the IAU's mean rate (IAU 2000 Resolution B1.5, from Irwin & Fukushima
  1999), so that TDB keeps pace with". Then `api.html`.
- Optional: `localisation.html:452` gets "[13]" after "the IAU's mean rate". Notes line 1865 says "(IAU 2006 B3)" too.
- The register: [15] goes to "source read". Its link, `iauarchive.eso.org/…/IAU2006_Resol3.pdf`, answered "502" today;
  the same file was read from the web archive. The link on `references.html` should be tried again before it is kept.

How sure: sure.

## 7 · "HWHM" and "1/e" for J0437's scintles (No. 6)

**What the page says.** `parameters.html:262` and `pipelineParams.m:107`: 740 MHz is the half-width at half maximum,
2290 s the 1/e time.

**What the sources say.** Sosa Fiscella et al. 2021 [10], section 3.2, gives the two numbers without a definition.
Keith et al. 2013 [11] calls them "scintillation bandwidth (ν₀) and time scale (τ_diff)" and does not define them
either. But Keith uses them in two formulas that fix the meaning: D_φ(τ) = (τ/τ_diff)^(5/3), and t₀ = 1/(2πν₀). The
intensity correlation is exp(−D_φ), so it is 1/e at τ_diff. And 2πν₀t₀ = 1 is the relation written for the half-width
at half maximum (Brown et al. 2025 state it so). Wang et al. 2005 call exactly these two definitions the convention
(Cordes 1986). The reading of Keith's formulas is mine.

**Verdict: right but imprecise.** The definitions are the usual ones and Keith's formulas agree with them, but neither
cited paper states them. The simulator uses the same two definitions (`simulateFold.m:71–73`), so nothing is
inconsistent. For scale: the two definitions differ by 17 % for a Gaussian, the scintles by a factor 2–3 between epochs.

**Proposal: a few words.**
- `parameters.html:262`. Old: "scintle bandwidth (HWHM) and time (1/e) of J0437 at 1.4 GHz". New: "scintle bandwidth
  and time of J0437 at 1.4 GHz, taken in the usual convention: half-width at half maximum, and 1/e [48]".
- `pipelineParams.m:107`. Old: "scintle bandwidth ~740 MHz (HWHM), scintle time ~2290 s (1/e)". New: "scintle
  bandwidth ~740 MHz, scintle time ~2290 s (taken as HWHM and 1/e, the usual convention; the source does not say)".

## 8 · The GNSS levels (No. 11)

**What the page says.** `receiver.html:589`: "GNSS levels are the published minimum received power [28] + ~3 dB, summed
over the visible satellites." Only GPS L1 C/A had been confirmed, second hand.

**What the sources say.** All five interface documents were opened today, from the systems' own sites:

| Signal | Published minimum on the ground | Document | Level in the list (INR − 124 dBW) | Over minimum + 3 dB |
|---|---|---|---|---|
| GPS L1 C/A | −158.5 dBW | IS-GPS-200N (1 Aug 2022), Table 3-Va | −138 dBW | 17.5 dB |
| GPS L2 P(Y) | −164.5 dBW (IIR), −161.5 dBW (IIR-M and later) | same table | −146 dBW | 15.5 or 12.5 dB |
| Galileo E6 | −155.25 dBW (B + C) | OS SIS ICD, Issue 2.1 (Nov 2023), Table 12 | −141 dBW | 11.3 dB |
| BeiDou B1I | −163 dBW | B1I ICD, Version 3.0 (Feb 2019), 4.2.5 | −147 dBW | 13.0 dB |
| BeiDou B3I | −163 dBW | B3I ICD, Version 1.0 (Feb 2018) | −147 dBW | 13.0 dB |
| GLONASS G2 | −167 dBW, "with the subsequent increasing to … −161 dBW" | ICD Edition 5.1 (2008), 3.3.1.6 | −153 dBW | 11.0 or 5.0 dB |

The carriers on the page are confirmed in the same documents: 1575.42 and 1227.6 MHz, 1278.750 MHz, 1561.098 MHz,
1268.520 MHz, and 1246 + 0.4375·K MHz. The last column is own arithmetic: what is left for the number of satellites in
view and the antenna's gain towards them. It is 11 to 17 dB, which fits 10 to 30 satellites at 0 to 3 dBi. Which
minimum the budget of 9 Oct used for each signal is not recorded, so "consistent with", not "equal to".

**Verdict: right.** Not confirmed today and outside this point: the radar's characteristics (the page says so itself)
and the Inmarsat levels.

**Proposal: text and references only.**
- `receiver.html:589`. New: "GNSS levels start from the published minimum received power of one satellite. That is
  −158.5 dBW for GPS L1 C/A [28], and down to −167 dBW for GLONASS G2 [n]. Each level adds ~3 dB to it, and 11 to 17 dB
  for the satellites in view and the gain towards them."
- `references.html` and the register: [28] becomes "source read", with its revision and table. Four new references:
  the Galileo, the two BeiDou and the GLONASS documents. The row "GNSS received levels" leaves the "not confirmed" table.

## 9 · Rice's formula is in the 1945 instalment (No. 1)

Read today: both Crossref records (Bell Syst. Tech. J. 23(3), 282–332, July 1944; 24(1), 46–156, January 1945) and both
texts at the Internet Archive. The 1944 instalment holds Parts I and II and ends "(To be concluded)". In the 1945 one,
Section 3.3 gives the zeros per second, eq. (3.3-11), and then: the expected number of passages through the value I
with positive slope per second is exp(−I²/2ψ₀) × ½ × the zeros per second, eq. (3.3-14). That is the page's Eq. (D.3).

**Verdict: page wrong** (the year). **Proposal:** `detection.html:73`, "Rice (1944) [8]" → "Rice (1945) [8]". Nothing
else: the other pages say "Rice's formula" without a year, and entry [8] already names both instalments. Sure.

## 10 · Informal citations (No. 8)

"IAR 2020 (arXiv:2010.00010)" is Sosa Fiscella et al. 2021, ApJ 908, 158. "ATA 2025" is Brown et al. 2025, ApJ 995,
120. Both records were confirmed again today. **Verdict: convention**; the numbers [10] and [47] already lead to the
right entries. **Proposal, names only:**
- `parameters.html:262`: "IAR 2020 (arXiv:2010.00010) [10]" → "Sosa Fiscella et al. 2021 [10]".
- `scenario.html:307`: "ATA 2025 [47]" → "Brown et al. 2025 [47]" (already in the new wording of section 5).
- `pipelineParams.m:107–108` and `simulateFold.m:77–78`: "(IAR 2020, arXiv:2010.00010, …)" → "(Sosa Fiscella et al.
  2021, arXiv:2010.00010, …)". Then `api.html`.

## 11 · The Handbook's year (No. 9)

Read today: the Open Library record for ISBN 0 521 82823 6 gives the publication date 27 December 2004. Kulkarni 2020
cites the book as 2004. The copyright page (2005) was not opened again; the publisher's page refused the request.
**Verdict: convention**: published in the last days of 2004 with a 2005 copyright. **Proposal: no change.** Entry [1]
already says "often cited as 2004; its copyright page says 2005".

## What could not be read, and what was not done

- The Handbook itself and Taylor 1992 stay behind a paywall. The Handbook's constant is still second hand (Kulkarni).
- The figures of Brown et al. 2025 and of Park et al. 2021 were not read, only the text.
- The catalogue was not queried again for J1713+0747's W50, and the catalogue's DM convention is inferred.
- The 60 µs of section 3 was not rerun; that needs MATLAB and the ephemeris file.
- The radar characteristics and the Inmarsat levels (receiver 3.4 and 3.5) were not looked up.
- After the edits, the roadmap row "Reference mismatches (24 Nov)" has to shrink or go, and the reference log's point 2
  should lose `fold.html:339`.

## Questions for Jasper (yes or no)

1. **Dispersion constant.** Add the note on the two values of K to the physics, formulas and limits pages, and leave
   the code's K as it is? (Recommended: yes.)
2. **Dispersion constant, later.** Add a roadmap row: for real data, K follows the source of the DM? (Recommended: yes.)
3. **J1713+0747.** Change its W50 to 0.11 ms and recompute its table row, its point in the figure and its figure of
   merit? (Recommended: yes; these are the only numbers that change in this whole list.)
4. **Catalogue fluxes.** Add one sentence under the pulsar table that each S₁₄₀₀ is one paper's value, with no number
   changed? (Recommended: yes.)
5. **TDB − TT, the wording.** Replace "the two largest terms" by "the two terms of the Earth's own orbit" on two pages
   and in two code comments? (Recommended: yes.)
6. **TDB − TT, the 60 µs.** Replace "up to 60 µs" by the unit test's 33 µs without a new run? (Recommended: yes. Say no
   if you first want to run the two terms against `eph.tdbMinusTT` yourself.)
7. **DE440.** Replace "centimetres" by "a few hundred metres, about 0.5 µs" on the fold, localisation and glossary
   pages and in the function's help, with Vallisneri et al. 2020 as a new reference? (Recommended: yes.)
8. **B0329+54's scintles.** Reword the sentence so that it gives what each paper measured, and keep 7 MHz and 780 s in
   the simulation? (Recommended: yes. No rerun.)
9. **L_C.** Correct the comment in `loadEphemeris.m` to IAU 2000 Resolution B1.5? (Recommended: yes.)
10. **HWHM and 1/e.** Add "in the usual convention" on the parameters page and in `pipelineParams.m`? (Recommended: yes.)
11. **GNSS.** Add the four interface documents as references and the reworded sentence? (Recommended: yes.)
12. **Rice.** Change 1944 to 1945 on the detection page? (Recommended: yes.)
13. **Names.** Replace "IAR 2020" and "ATA 2025" by author and year, on the pages and in the two code comments?
    (Recommended: yes.)
14. **Handbook.** Leave the year at 2005? (Recommended: yes.)
15. **Register.** Raise [15], [28] and [47] to "source read", and correct the note of [18]? (Recommended: yes.)

## Files

- New: this file. Nothing else in the working tree was touched.
- Sources fetched today went to the session's scratch folder, outside the repository.
