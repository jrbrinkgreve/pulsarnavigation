import numpy as np
from plotsvg import Ax
# The budget for the panel (navigation_new.html, Figure 10.9): the predicted error against the number of days for every
# configuration of tests/expNavPanel.m. Numbers typed in from .claude/runs/2026-12-10_beam/expNavPanel.txt (Claude's run of
# 10 Dec 2026: navFit 'Predict', the fit's own covariance on a sensitivity scaled from one simulated pass, a perfect clock,
# B0329+54, 52 N; predictions, nothing simulated). North = radial / sin(52 deg): the height known.
#   two beams:              30 / 100 / 365 d   72.2 / 39.5 / 20.7 km along the axis [east 0.954, radial 0.300]
#   panel turned halfway:   60 / 200 / 365 d   east 39.0 / 21.4 / 15.8 km, north 216.2 / 118.4 / 87.7 km
#   a mount, five hour angles a day (what-if): 30 d   east 20.9 km, north 81.2 km
#   the pulsar followed above 20 deg (what-if): 30 d  east 5.7 km, north 9.1 km
two = ((30, 100, 365), (72.2, 39.5, 20.7))
turnE = ((60, 200, 365), (39.0, 21.4, 15.8)); turnN = ((60, 200, 365), (216.2, 118.4, 87.7))
mount = (30, 20.9, 81.2); track = (30, 5.7, 9.1)
for (d, v), nm in ((two, 'two beams'), (turnE, 'turned, east'), (turnN, 'turned, north')):
    print(nm + ': error x sqrt(days) = ' + ', '.join(f'{b * np.sqrt(a):.0f}' for a, b in zip(d, v)) + ' km sqrt(d)')

lo, hi = np.log10(20), np.log10(520)
A = Ax(80, 50, 470, 300, (lo, hi), (3, 400), logy=True)
LX = lambda d: float(A.X(np.log10(d))); LY = lambda v: float(A.Y(v))
o = []
def txt(x, y, t, cls='sub', anchor='start'):
    return f'<text class="{cls}" x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}">{t}</text>'
o.append(txt(10, 18, 'Predicted 1σ error against the number of days, B0329+54 at 52° N', 'ttl'))
for v in (5, 10, 20, 50, 100, 200):
    o.append(f'<path class="grid" d="M{A.x0} {LY(v):.1f} H{A.x0 + A.w}"/>')
o.append(A.frame(yticks=[5, 10, 20, 50, 100, 200], xlab='days of passes', ylab='error [km]'))
for d in (30, 60, 100, 200, 365):
    o.append(f'<path class="axis" d="M{LX(d):.1f} {A.y0 + A.h} v5"/>'); o.append(txt(LX(d), A.y0 + A.h + 18, f'{d}', 'sub', 'middle'))
def line(d, v, cls, dash=False):
    st = ' style="stroke-dasharray:6 4"' if dash else ''
    return f'<path class="{cls}"{st} d="M' + ' L'.join(f'{LX(a):.1f} {LY(b):.1f}' for a, b in zip(d, v)) + '"/>'
def mark(d, v, cls, filled, title):
    c = f'class="{cls}f"' if filled else f'class="{cls}" style="fill:var(--bg)"'
    return f'<circle {c} cx="{LX(d):.1f}" cy="{LY(v):.1f}" r="5"><title>{title}</title></circle>'
o.append(line(*turnN, 's2', True)); o.append(line(*turnE, 's2')); o.append(line(*two, 's1'))
for d, v in zip(*two): o.append(mark(d, v, 's1', True, f'both beams, {d} days: {v} km along the axis'))
for d, v in zip(*turnE): o.append(mark(d, v, 's2', True, f'panel turned halfway, {d} days: east {v} km'))
for d, v in zip(*turnN): o.append(mark(d, v, 's2', False, f'panel turned halfway, {d} days: north {v} km'))
o.append(mark(mount[0], mount[1], 's3', True, f'a mount, five hour angles a day, 30 days: east {mount[1]} km'))
o.append(mark(mount[0], mount[2], 's3', False, f'a mount, five hour angles a day, 30 days: north {mount[2]} km'))
o.append(f'<circle class="ah" cx="{LX(track[0]):.1f}" cy="{LY(track[1]):.1f}" r="5"><title>the pulsar followed, 30 days: east {track[1]} km</title></circle>')
o.append(f'<circle class="frame" style="stroke-width:2" cx="{LX(track[0]):.1f}" cy="{LY(track[2]):.1f}" r="5"><title>the pulsar followed, 30 days: north {track[2]} km</title></circle>')
xr = A.x0 + A.w + 10
o.append(txt(xr, LY(turnN[1][-1]) + 4, f'panel turned halfway, north: {turnN[1][-1]} km'))
o.append(txt(xr, LY(two[1][-1]) - 3, f'both beams, along one axis: {two[1][-1]} km'))
o.append(txt(xr, LY(turnE[1][-1]) + 11, f'panel turned halfway, east: {turnE[1][-1]} km'))
o.append(txt(LX(30) - 10, LY(two[1][0]) + 4, f'{two[1][0]} km', 'sub', 'end'))
o.append(txt(LX(30) + 10, LY(mount[2]) - 6, f'mount, north: {mount[2]} km'))
o.append(txt(LX(30) + 10, LY(mount[1]) + 14, f'mount, east: {mount[1]} km'))
o.append(txt(LX(30) + 10, LY(track[2]) - 2, f'followed, north: {track[2]} km'))
o.append(txt(LX(30) + 10, LY(track[1]) + 10, f'followed, east: {track[1]} km'))
ly = A.y0 + A.h + 62
key = ((20, 's1', True, 'both beams'), (140, 's2', True, 'panel turned halfway'), (320, 's3', True, 'what-if: a mount, five hour angles a day'))
for x, cls, fl, t in key:
    o.append(f'<circle class="{cls}f" cx="{x}" cy="{ly}" r="5"/>' + txt(x + 10, ly + 4, t))
o.append(f'<circle class="ah" cx="600" cy="{ly}" r="5"/>' + txt(610, ly + 4, 'what-if: the pulsar followed'))
o.append(f'<circle class="ah" cx="20" cy="{ly + 22}" r="5"/>' + txt(30, ly + 26, 'filled: east, or the one axis of both beams'))
o.append(f'<circle class="frame" style="stroke-width:2" cx="320" cy="{ly + 22}" r="5"/>' + txt(330, ly + 26, 'open, dashed: north, from the radial error with the height known'))
svg = '''<figure class="scroll">
<svg class="wide" viewBox="0 0 860 %d" role="img" aria-label="The predicted error against the number of days on logarithmic axes. Both beams: 72.2, 39.5 and 20.7 km along one axis after 30, 100 and 365 days. The panel turned halfway: east 39.0, 21.4 and 15.8 km and north 216.2, 118.4 and 87.7 km after 60, 200 and 365 days. A mount with five hour angles a day after 30 days: east 20.9 km, north 81.2 km. The pulsar followed for 30 days: east 5.7 km, north 9.1 km">
  ''' % (ly + 40) + '\n  '.join(o) + f'''
</svg>
<figcaption><b>Figure 10.9.</b> The predicted error of the position against the number of days, for the configurations of the table. Filled
marks are the east error, or the error along the one axis that both beams determine. Open marks are the north error, which follows from
the radial error with the height known. All points are predictions from <code>expNavPanel</code> (Claude's run, 10 Dec 2026); the mount
and the followed pulsar are what-ifs.</figcaption>
</figure>'''
open('navnew_budget.svg', 'w').write(svg)
