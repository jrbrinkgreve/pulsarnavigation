import numpy as np
# One TOA measures the offset along the line of sight (navigation_new.html, Figure 10.1): Eq. (10.1),
#   r = -(n . dx) / c + b + noise     (navFit.m: a = -R_z(theta)' n / c; trueResiduals.m: a receiver closer to the
#   pulsar than assumed gives r < 0).
# Left: pulse fronts (planes, seen edge-on) crossing the assumed and the true site; the drawn offset has 100 km along
# the line of sight and 57 km across it. Right: the arrival at the true site against the prediction, on a ruler that
# reads the same length in kilometres and in microseconds (1 us = 299.8 m). The drawing code of panel (a) of
# gen_navlos.py, extended with the ruler.
c0 = 299792.458                      # km/s
along = 100.0                        # km of the drawn offset along the line of sight
r = -along / c0 * 1e6                # us
pxkm = 1.4                           # px per km in the left drawing
xa, ya, xt, yt = 140, 200, 140 + along * pxkm, 120
across = (ya - yt) / pxkm
print(f'{along:.0f} km along the line of sight: r = {r:.1f} us; 1 us = {c0 * 1e-6 * 1e3:.1f} m; drawn offset {np.hypot(along, across):.0f} km, '
      f'{across:.0f} km of it across')

o = ['<defs>\n    <marker id="ar-n1" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">\n'
     '      <path class="ah" d="M0 0 L10 5 L0 10 z"/>\n    </marker>\n  </defs>']
def arrow(d, cls='line'):
    return f'<path class="{cls}" marker-end="url(#ar-n1)" d="{d}"/>'
def txt(x, y, t, cls='sub', anchor='start'):
    return f'<text class="{cls}" x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}">{t}</text>'

# ---- left: the fronts and the two sites ------------------------------------------------------------------
o.append(txt(10, 18, 'The pulse fronts cross two sites', 'ttl'))
for x in (70, 140, 210, 280, 350):                                   # fronts 50 km apart, moving to the left
    o.append(f'<path class="thin" d="M{x} 46 V240"/>')
o.append(arrow('M404 64 H356')); o.append(txt(410, 60, 'pulse fronts,')); o.append(txt(410, 74, 'moving at c'))
o.append(arrow('M300 266 H400')); o.append(txt(294, 270, 'n: the direction to the pulsar', 'sub', 'end'))
o.append(f'<path class="s2" d="M{xa} {ya} H{xt:.0f}"/>')
o.append(f'<path class="dash" d="M{xt:.0f} {ya} V{yt + 6}"/>')
o.append(arrow(f'M{xa} {ya} L{xt - 5:.1f} {yt + 3}', 'curve'))
o.append(txt(196, 148, 'offset δx', 'lbl', 'end'))
o.append(f'<circle class="frame" cx="{xa}" cy="{ya}" r="5"/>'); o.append(f'<circle class="dot" cx="{xt:.0f}" cy="{yt}" r="5"/>')
o.append(txt(xa, ya + 22, 'assumed site', 'sub', 'middle')); o.append(txt(xt + 10, yt - 2, 'true site'))
o.append(txt(194, ya - 7, f'n · δx = {along:.0f} km'))
o.append(txt(xt + 8, 164, 'across n:')); o.append(txt(xt + 8, 178, 'no effect'))

# ---- right: the arrival against the prediction, on a ruler in km and in us -------------------------------
o.append(txt(510, 18, 'The arrival at the true site, against the prediction', 'ttl'))
x0, x1, yr = 540, 820, 150                                           # the ruler: -350 us ... 0 us
X = lambda us: x1 + us / 350 * (x1 - x0)
o.append(f'<path class="axis" d="M{x0 - 14} {yr} H{x1 + 14}"/>')
for us in (-300, -200, -100, 0):
    o.append(f'<path class="axis" d="M{X(us):.1f} {yr - 5} v10"/>')
    o.append(txt(X(us), yr + 22, f'{us:g}'.replace('-', '−'), 'sub', 'middle'))
    o.append(txt(X(us), yr - 12, f'{-us * 1e-6 * c0:.0f}', 'sub', 'middle'))
o.append(txt(x0 - 14, yr - 30, 'n · δx [km]')); o.append(txt(x0 - 14, yr + 40, 'arrival − prediction [µs]'))
o.append(f'<circle class="frame" cx="{X(0):.1f}" cy="{yr}" r="5"><title>the predicted arrival at the assumed site</title></circle>')
o.append(f'<circle class="dot" cx="{X(r):.1f}" cy="{yr}" r="5"><title>the arrival at the true site: {r:.1f} µs</title></circle>')
o.append(txt(X(0), yr - 58, 'predicted,', 'sub', 'end')); o.append(txt(X(0), yr - 44, 'assumed site', 'sub', 'end'))
o.append(txt(X(r), yr - 58, 'observed,')); o.append(txt(X(r), yr - 44, 'true site'))
o.append(f'<path class="s2" marker-end="url(#ar-n1)" d="M{X(0) - 7:.1f} {yr + 62} H{X(r) + 2:.1f}"/>')
o.append(txt((X(0) + X(r)) / 2, yr + 82, f'r = −n · δx / c = −{-r:.1f} µs: early', 'lbl', 'middle'))
o.append(txt(510, 270, f'One microsecond is {c0 * 1e-6 * 1e3:.0f} m along the line of sight.', 'lbl'))

svg = '''<figure class="scroll">
<svg class="wide" viewBox="0 0 860 290" role="img" aria-label="Pulse fronts cross an assumed site and a true site. The true site lies 100 km closer to the pulsar along the line of sight, so the pulse arrives there 333.6 microseconds before the prediction. The part of the offset across the line of sight has no effect">
  ''' + '\n  '.join(o) + f'''
</svg>
<figcaption><b>Figure 10.1.</b> Left: pulse fronts, seen edge-on, crossing the assumed site and the true site. The offset is drawn with
{along:.0f} km along the line of sight and {across:.0f} km across it. Right: the arrival at the true site against the prediction for the assumed
site, on a ruler that reads the same length in kilometres and in microseconds.</figcaption>
</figure>'''
open('navnew_los.svg', 'w').write(svg)
