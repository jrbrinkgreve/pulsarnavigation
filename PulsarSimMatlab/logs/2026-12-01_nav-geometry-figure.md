# 1 Dec 2026 — docs: from a TOA to a position (navigation page, new Figure 10.1)

Jasper: "how do we go from a ToA in seconds to a location estimate on Earth?", then "add this to the
docs with a figure. Both the line of sight-explanation, as well as the 3d estimation after that".
No code change; nothing was run in MATLAB. Read for it: `functions/navFit.m` (header, as of 3c69b9f),
`docs/navigation.html`, the caption of Figure P.1 in `docs/physics.html`.

## What the page had, and what was missing

Sections 10.1 and 10.2 already state the model in text (the offset projected onto the pulsar's
direction, the daily sine, the constant along the axis, the 'Start' switch), and Figure P.1 on the
physics page shows the line of sight for several pulsars at one moment. No figure showed the
geometry for one pulsar and a turning Earth, which is how the project gets a position.

## What went in

`docs/navigation.html`, at the start of Section 10.1 (`#signal`):

- Three paragraphs: a TOA against its prediction gives a residual, and the residual is the offset
  along the line of sight, r = −δx·n/c plus a constant (1 µs = 300 m); the Earth's rotation turns an
  equatorial offset into a daily sine (amplitude: offset × cos(dec) / c), so time takes the place of
  more pulsars; the component along the axis is a constant, separated either by a calibrated start
  (`navFit` 'Start', "calibrated"; built) or by a site on the Earth's surface (the redesign; not built).
- Figure 10.1, by the new `docs/tools/figures/gen_navlos.py`:
  - (a) pulse fronts and two sites in a plane: along n 100 km = 334 µs earlier, across n no change;
  - (b) the site at four hour angles seen from above the pole, with the same offset to the east
    (0, +193 µs, 0, −193 µs), and the residual of each component over a sidereal day;
  - (c) a section through the Earth's axis with the site at 52° N and its radial, polar and north
    directions, and a small flow of the two routes to the polar component.
- The six existing figures are renumbered: the old Figures 10.1–10.6 are 10.2–10.7, in the page (11
  places), in the captions of `gen_navsignal.py`, `gen_navavg.py`, `gen_navfit.py`, `gen_navplan.py`
  and `gen_navship.py`, and in the figures' README. No other docs page referred to these numbers.
  Logs written before today keep the old numbers.
- `docs/maintenance.html`: a changelog row.

## Numbers in the figure (computed in the generator from navFit's model)

For 100 km of offset and B0329+54 (declination 54.5787°), signs as in navFit, r = a·δx with
a = −R_z(θ)ᵀ n / c, H the hour angle:

| Component | Residual |
|---|---|
| along the line of sight | 333.6 µs |
| east | +193.3 µs · sin H |
| radial (away from the axis) | −193.3 µs · cos H, the east sine 6 h later |
| polar (along the axis) | −271.8 µs, constant |

On the surface at 52° N: ρ = 6371 km · cos 52° = 3922 km (a sphere), and 1 km to the north brings
the site sin 52° = 0.79 km closer to the axis.

Checked in the docs preview, light and dark: the figure and the formulas render, the links to
`fold.html#prediction`, `#navfit` and `#next` resolve, seven captions numbered 10.1 to 10.7 in
order, no console errors. Two rounds of label overlaps in the figure were fixed.

## State

Not committed. Not checked: logs after 25 Nov for newer navigation results (none exist in the
folder besides today's).
