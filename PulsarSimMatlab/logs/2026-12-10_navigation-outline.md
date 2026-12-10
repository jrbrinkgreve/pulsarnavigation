# 10 Dec 2026 — outline of a new navigation page (a draft for Jasper's OK; no page written, no code changed)

Jasper: "For the navigation, can we start from the beginning? It's full of outdated stuff, partially because the objective
switched midway through", then "Also include more equations and visualisations in a textbook-style, this page is a lot of
'straight up text' now", then "Yes, draft it".

## What the page is built on (his answers of 10 Dec)

A static panel on land, height known. The hardware as given: a fixed panel of 5 m², two analogue beams 20° apart, about
150 MHz, an external 10 MHz reference. The first test starts from an initialised position, in the Netherlands, on
B0329+54. The aim is the lowest error the hardware allows. A mount is a what-if.

## The line of the argument

One question per section; each section ends on the question the next one answers.

| § | Question | Answer in one line |
|---|---|---|
| 10.1 | What does one TOA say about where I am? | The offset along the line of sight, plus a constant |
| 10.2 | How do many TOAs separate the three coordinates? | The Earth's rotation turns two of them into a daily sine |
| 10.3 | What does a fixed panel sample of that sine? | One hour angle per beam per day: two points |
| 10.4 | What do two points determine? | One line on the map; and why north is weak |
| 10.5 | How is it fitted, with an honest error? | `navFit`: weighted least squares with an outlier model |
| 10.6 | What besides noise moves the answer? | The clock's daily term, the Earth's angle, the delay between the beams |
| 10.7 | What does it add up to for this panel? | The budget, and what a third hour angle or a mount buys |
| 10.8 | What is not built, and what was set aside? | The gaps, and the history |

## Section by section

Equation numbers (10.n) and figure numbers are the ones proposed for the page. "Exists" means validated code or a figure
script that is in the repository today. Numbers marked *arithmetic* are mine of 10 Dec, scaled from the simulated single
pass of 23–24 Nov; they are placeholders until the simulator has the fixed-beam pass.

### 10.1 One TOA: a distance along the line of sight
- (10.1) r = t_obs − t_pred(x_a) = −n̂·δx / c + b + ε, with δx the true site minus the assumed one, n̂ the unit vector to
  the pulsar, b a constant (clock offset and the pulsar's phase reference), ε the TOA's noise.
- The scale: 1 µs is 300 m along n̂, and nothing across it.
- **Figure 10.1** pulse fronts crossing two sites (exists: panel a of `gen_navlos.py`).
- Rests on: `delayModel`, `makePredictor`, `trueResiduals` (validated).

### 10.2 The Earth's rotation: a daily sine
- (10.2) r(H) = −(cos δ / c)·(ρ cos H + e sin H) − (sin δ / c)·z + b, with H the pulsar's local hour angle, ρ, e, z the
  radial, east and polar components of δx, δ the declination.
- (10.3) H = θ(t) + λ − α, the Earth rotation angle plus the longitude minus the right ascension.
- (10.4) c_k = b − z sin δ_k / c: the polar component is a constant per pulsar and merges with b.
- Worked number: 100 km east gives a sine of 193 µs for B0329+54.
- **Figure 10.2** the residual against hour angle for an east, a radial and a polar offset (exists: panel b of
  `gen_navlos.py`, redrawn against hour angle with the two beams' hour angles marked).

### 10.3 What a fixed panel samples (new)
- (10.5) cos ζ = sin φ sin δ + cos φ cos δ cos H: the pulsar's zenith angle ζ at hour angle H, latitude φ. For the beam at
  20° this gives H₂ = ±33.5° at 52° N; the other beam sees culmination, H₁ = 0.
- (10.6) g(t) = exp(−4 ln 2 · ψ(t)² / θ_b²), the beam's power gain as the pulsar drifts through at 15° cos δ per hour, ψ
  the angle from the beam centre, θ_b the half-power width (4.9° for 5 m²).
- (10.7) SNR_pass² = SNR_1h² · ∫ g(t)² dt: the pass is worth 0.75 of its half-power duration at the peak gain.
- Worked numbers (*arithmetic*): a pass of 34 min, SNR 17, a TOA of 313 µs; within 2.7° of the beam centre for SNR 7.
- **Figure 10.3** (new) the sky above the panel: the pulsar's daily track through the two beams, and under it the gain
  and the SNR building up through one pass.
- Rests on: nothing built. The gap is the fixed-beam pass in the fast simulator (roadmap R1).

### 10.4 Two hour angles give a line (new)
- (10.8) Δr = r(H₂) − r(H₁) = −(cos δ / c)·[ρ (cos H₂ − 1) + e sin H₂]: the difference of the day's two TOAs has no
  constant. For B0329+54: 1.07 µs per km east, 0.32 µs per km radial.
- (10.9) σ_axis = σ_Δ / (|a| √N), with a the coefficient vector of (10.8) and N the days: 75 km after 30 days, 41 km
  after 100, 21 km after a year (*arithmetic*).
- (10.10) ∂r / ∂(horizontal offset) = sin ζ / c: a pulsar overhead senses height, not horizontal position. Both beams
  look within 20° of the zenith, so at most 0.34 of the 3.3 µs per km along the line of sight.
- (10.11) δρ = −n sin φ + u cos φ, δz = n cos φ + u sin φ: with the height known (u = 0) the radial component gives north,
  n = −δρ / sin φ. It is one relation; it does not add a second equation to (10.8).
- **Figure 10.4** (new) a map of the Netherlands with the band that two beams leave after 30, 100 and 365 days, and the
  ellipse that a third hour angle would give.
- **Figure 10.5** a section through the Earth's axis with the site, its radial, polar and north directions (exists: panel
  c of `gen_navlos.py`).

### 10.5 The fit
- (10.12) r = A p + ε, p = (δX, δY, c₁ … c_K) or with the calibrated start (δX, δY, δZ).
- (10.13) p̂ = (Aᵀ W A)⁻¹ Aᵀ W r, cov(p̂) = (Aᵀ W A)⁻¹, W = diag(1/σ_i²) times the outlier weights.
- (10.14) a_i = Σ_j w_j a(t_j) / Σ_j w_j: the row of a TOA that spans a pass is the average over its sub-ints. Today the
  code averages them equally; through a beam the weights follow g². **Gap.**
- (10.15) the mixture weight γ_i of the outlier model, and what it does to one TOA far off (the guard of 24 Nov; no gate).
- The known height as a prior: one extra row, u = 0 ± σ_u. **Gap.**
- **Figure 10.6** residuals and the fitted sine on a simulated run (exists: `gen_navfit.py`, to be redrawn for two beams
  once simulated).
- Rests on: `navFit` (validated, `testNavFit` 1–12), with the two gaps named.

### 10.6 What besides noise moves the answer
- (10.16) r ← r + b₀ + b₁ (t − t₀) + A_d cos(Ω_d t + φ_d): the reference's offset, rate and a daily term. The offset is in
  c_k; the rate is fitted; the daily term is not separable from the position with one pulsar. Its cost: up to 0.46 km of
  the axis per µs of A_d (the run of 24 Nov; to be redone at 5 m², the coefficient does not depend on the area).
- (10.17) δe = ω R cos φ · δUT1 = 286 m per second at 52° N: an error in the Earth's angle is a longitude error.
- (10.18) Δr ← Δr + d₁₂: the delay between the two beams' paths enters the difference directly, 0.94 km east per µs.
  It has to be measured once; a question for the antenna team.
- **Figure 10.7** (new) a bar chart: each term as kilometres along the axis, next to the noise after 30 and 365 days.
- Rests on: `makeClock`, `navFit` 'Clock' (validated); the UT1 number is the toy calculation of 9 Nov; d₁₂ is not in
  the code.

### 10.7 The budget for this panel
- A table: per pass, and the axis after 30, 100 and 365 days, for the panel as built; then the what-ifs.

  | Configuration | East | North | State |
  |---|---|---|---|
  | Both beams, 30 d / 100 d / 1 y | 75 / 41 / 21 km along one axis | — | *arithmetic* |
  | Panel turned 180° halfway, 60 d | 40 km | about 230 km | *arithmetic* |
  | One-axis mount, ±60° of hour angle, 30 d | to be computed at 5 m² | | — |
  | Full tracking, 30 d | to be rerun at 5 m² | | simulated at 3 m²: 9.4 / 11.9 km |

- **Figure 10.8** (new) the error against the number of days for each configuration, both axes logarithmic.
- A note box, not a result: the time of the beam maximum in a pass gives the longitude to about 20 km per pass. It is a
  direction measurement that needs the panel's tilt surveyed to 0.1°, and any radio source gives it.

### 10.8 What is not built, and what was set aside
- The gaps, each linked to its roadmap row: the fixed-beam pass in the simulator (R1); gain-weighted rows; the height prior;
  the gate (FM-26); a phase and rate per pulsar (R2); the sum of the two polarizations; the runs at 5 m².
- A History box: the ship's filter (archived 5 Nov), the cold-start search and the geocentre predictor (proposed 4 Nov,
  shelved 10 Dec: each pass gives a TOA and the site is known to the beam width), extra pulsars each in its own beam (a
  what-if that needs tracking).

## What happens to the current page

- Sections 10.1 and 10.2 of today: their physics moves into the new 10.1, 10.2 and 10.5, rewritten around the equations.
- "What if on a tracking mount", the SDR-clock run, 10.3 (extra pulsars) and 10.4 (`navFilter`, the ship): to the history
  page, with their figures (`gen_navplan.py`, `gen_navship.py`, `gen_navavg.py`), unchanged and dated.
- 10.5 of today (status): replaced by the new 10.8.

## Size

About 1900 words of text, 18 numbered equations, 8 figures (4 exist, 4 new), one symbols table, one summary box.

## Order of work (each step shown to Jasper before the next)

1. Sections 10.1, 10.2 and 10.5: they rest on validated code, so they can be written now.
2. The geometry study with `navFit` 'Predict' at 5 m² (no new function): it fills 10.4 and 10.7 with the fit's own
   covariance in place of my arithmetic.
3. Sections 10.3, 10.4, 10.6, 10.7 with those numbers, labelled as predictions.
4. The fixed-beam pass in the simulator (R1), with its own physics and plan; it turns the predictions into simulated results.

The draft is written as `docs/navigation_new.html`, not linked from the sidebar, until Jasper says it replaces the page.
Since 10 Dec a push publishes the docs folder, so an unlinked draft is still reachable by its address once pushed.

## Open choices for Jasper

1. The section list above.
2. The old what-if and ship material moves to the history page (not deleted).
3. Numbers at 5 m² appear as *arithmetic* or *prediction* until the simulator catches up, or the page waits for it.
4. The beam-maximum longitude: a note box, as proposed, or left out.

## Corrections after the first evening's work (10 Dec)

- **Eq. (10.2), the sign of the east term.** The code (`navFit.m`, `gen_navlos.py`) gives, for B0329+54 and 100 km:
  east +193.3 µs · sin H, radial −193.3 µs · cos H, polar −271.8 µs. So (10.2) reads
  r(H) = (cos δ / c)·(e sin H − ρ cos H) − (sin δ / c)·z + b, and (10.8) Δr = (cos δ / c)·[e sin H₂ − ρ (cos H₂ − 1)].
- **The second beam's hour angle is 34.9°, not 33.5°.** With the panel's normal on the pulsar's culmination point, the beam
  20° from it lies on the pulsar's track at H₂ = acos((cos 20° − sin² δ) / cos² δ) = 34.87° (`testBeamGain`, check 5).
  33.5° was where the pulsar is 20° from the zenith. The coefficients of (10.8) become 1.105 µs per km east and
  0.347 µs per km radial.
- **The numbers of 10.4 and 10.7 now come from `tests/expNavPanel.m`** (the fit's own covariance, Claude's run): two beams
  72 / 40 / 21 km after 30 / 100 / 365 days along [east 0.954, radial 0.300]; the panel turned halfway: east 39, radial
  170, north 216 km after 60 days; five hour angles a day on a mount: 21 / 64 / 81 km after 30 days; the pulsar followed:
  5.7 / 7.2 / 9.1 km after 30 days. A delay between the beams' paths: 0.86 km per µs. A daily clock line: up to 0.51 km
  per µs over 30 days. They stay labelled as predictions until the simulator's fixed-beam run exists.
- **Eq. (10.14) is half closed:** `weightSubints` (new, tested) forms the gain-weighted sum of a pass exactly; the fit's
  row still uses one time per TOA (the gain-squared-weighted mean time), which is right to about 0.1 % of the offset for
  a pass of half an hour.

