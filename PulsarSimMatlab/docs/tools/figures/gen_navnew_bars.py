import numpy as np
# What besides noise moves the answer (navigation_new.html, Figure 10.8): each term as kilometres along the axis that the two
# beams determine, next to the noise. Numbers typed in from .claude/runs/2026-12-10_beam/expNavPanel.txt (tests/expNavPanel.m,
# Claude's run of 10 Dec 2026: predictions and noise-free sensitivities, B0329+54, 52 N):
#   noise along the axis: 72.2 km after 30 days, 20.7 km after 365 days
#   a daily (solar-day) line in the clock: up to 0.51 km per us over 30 days, 0.39 over 100 days, 0.00 over 365 days
#   a delay between the two beams' paths: 0.86 km per us
# and for scale (logs/2026-11-24_fixed-panel-and-two-findings.md): the daily term of a temperature-compensated crystal,
# 138-1375 us for +-1 K, and of a single-oven oscillator, 0.3-1.5 us; here times 0.51 km per us (30 days).
# The Earth's angle: delayModel takes UT1 = TT - 69.184 s and leaves UT1 - UTC, below 0.9 s, out; an error dUT1 moves the
# site east by omega N cos(lat) dUT1 (Eq. 10.17), of which 0.954 lies along the axis.
lat = np.radians(52.0)
a, f = 6378137.0, 1 / 298.257223563; e2 = f * (2 - f)
Ncos = a / np.sqrt(1 - e2 * np.sin(lat)**2) * np.cos(lat)           # distance from the Earth's axis [m]
omega = 2 * np.pi * 1.00273781191135448 / 86400                     # rad/s
perSec = omega * Ncos                                               # m east per second of UT1
k30, k100, d12 = 0.51, 0.39, 0.86
ut = 0.9 * perSec / 1e3
print(f'{perSec:.0f} m east per second of UT1 at 52 N; 0.9 s: {ut:.2f} km east, {0.954 * ut:.2f} km along the axis; '
      f'crystal {138 * k30:.0f}-{1375 * k30:.0f} km, oven {0.3 * k30:.2f}-{1.5 * k30:.2f} km (30 days)')
rows = [  # label, low, high (None: one value), class, value text
    ('Noise, both beams, 30 days', 72.2, None, 's1', '72.2 km'),
    ('Noise, both beams, 365 days', 20.7, None, 's1', '20.7 km'),
    ('Daily clock line of 1 µs, 30 days', k30, None, 's2', f'{k30:.2f} km'),
    ('Daily clock line of 1 µs, 100 days', k100, None, 's2', f'{k100:.2f} km  (365 days: 0.00 km)'),
    ('Crystal’s daily term, ±1 K: 138–1375 µs, 30 days', 138 * k30, 1375 * k30, 's2', f'{138 * k30:.0f}–{1375 * k30:.0f} km'),
    ('Oven oscillator’s daily term: 0.3–1.5 µs, 30 days', 0.3 * k30, 1.5 * k30, 's2', f'{0.3 * k30:.2f}–{1.5 * k30:.2f} km'),
    ('Earth’s angle: UT1 − UTC left out, up to 0.9 s', 0.954 * ut, None, 's2', f'{0.954 * ut:.2f} km  ({ut:.2f} km east)'),
    ('Delay of 1 µs between the beams’ paths', d12, None, 's2', f'{d12:.2f} km'),
]
o = []
def txt(x, y, t, cls='sub', anchor='start'):
    return f'<text class="{cls}" x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}">{t}</text>'
x0, x1, y0, dy = 330, 700, 50, 30
lo, hi = np.log10(0.1), np.log10(1000)
X = lambda v: x0 + (np.log10(v) - lo) / (hi - lo) * (x1 - x0)
yb = y0 + dy * len(rows) + 6
o.append(txt(10, 18, 'Shift of the estimate along the axis of the two beams', 'ttl'))
for v in (0.1, 1, 10, 100, 1000):
    o.append(f'<path class="grid" d="M{X(v):.1f} {y0 - 8} V{yb}"/>'); o.append(txt(X(v), yb + 18, f'{v:g}', 'sub', 'middle'))
o.append(f'<path class="axis" d="M{x0} {yb} H{x1}"/>')
o.append(txt((x0 + x1) / 2, yb + 36, 'kilometres along the axis (logarithmic)', 'sub', 'middle'))
for i, (lab, a_, b_, cls, val) in enumerate(rows):
    y = y0 + dy * i + 8
    o.append(txt(x0 - 12, y + 4, lab, 'sub', 'end'))
    if b_ is None:
        o.append(f'<path class="{cls}" style="stroke-width:7;stroke-linecap:butt" d="M{x0} {y} H{X(a_):.1f}"><title>{lab}: {val}</title></path>')
        xe = X(a_)
    else:
        o.append(f'<path class="thin" d="M{x0} {y} H{X(a_):.1f}"/>')
        o.append(f'<path class="{cls}" style="stroke-width:7;stroke-linecap:butt" d="M{X(a_):.1f} {y} H{X(b_):.1f}"><title>{lab}: {val}</title></path>')
        xe = X(b_)
    o.append(txt(xe + 8, y + 4, val, 'lbl'))
    if i == 1: o.append(f'<path class="grid" d="M10 {y + dy / 2:.1f} H{x1 + 150}"/>')
ly = yb + 62
o.append(f'<path class="s1" style="stroke-width:7;stroke-linecap:butt" d="M20 {ly} h22"/>' + txt(50, ly + 4, 'noise of the TOAs (prediction)'))
o.append(f'<path class="s2" style="stroke-width:7;stroke-linecap:butt" d="M270 {ly} h22"/>' + txt(300, ly + 4, 'a term that the error bar does not count, for the size named in its row'))
svg = '''<figure class="scroll">
<svg class="wide" viewBox="0 0 860 %d" role="img" aria-label="A bar chart on a logarithmic axis of kilometres along the axis that the two beams determine. Noise: 72.2 km after 30 days and 20.7 km after 365 days. A daily clock line of one microsecond: 0.51 km over 30 days and 0.39 km over 100 days. A crystal's daily term: 70 to 701 km. An oven oscillator's: 0.15 to 0.77 km. The Earth's angle with UT1 minus UTC left out: 0.25 km. A delay of one microsecond between the beams' paths: 0.86 km">
  ''' % (ly + 16) + '\n  '.join(o) + f'''
</svg>
<figcaption><b>Figure 10.8.</b> The shift of the estimate along the axis of the two beams for each term of Eqs. (10.16) to (10.18), for the size
named in its row, next to the noise of the TOAs after 30 and 365 days. The sensitivities per microsecond and the noise are from
<code>expNavPanel</code> (Claude's run, 10 Dec 2026; predictions). The two oscillator ranges are estimates of the daily term for a temperature
swing of ±1 K, not measurements of the panel's reference.</figcaption>
</figure>'''
open('navnew_bars.svg', 'w').write(svg)
