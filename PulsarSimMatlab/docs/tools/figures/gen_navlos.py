import numpy as np
from plotsvg import Ax
# From a residual to a position (navigation.html, Figure 10.1): the geometry behind navFit's model
#   r = a . dx + c_k,  a = -R_z(theta)' n / c   (navFit.m).
# (a) One TOA measures the site offset along the line of sight: r = -(dx . n) / c; 100 km = 333.6 us, 1 us = 300 m.
# (b) Seen from above the north pole, the pulsar's direction is fixed and the site turns with the Earth, so an offset
#     in the equatorial plane projects differently at each hour angle H. For 100 km and B0329+54 (dec 54.5787 deg):
#       east:   r = +(100 km / c) cos(dec) sin H = +193 us sin H
#       radial: r = -(100 km / c) cos(dec) cos H = -193 us cos H   (radial = away from the Earth's axis)
#       polar:  r = -(100 km / c) sin(dec)       = -272 us, the same at every hour
# (c) The site's three directions in a meridian section at 52 N, and the two routes to the polar component.
#     On the surface: d(rho) = -sin(lat) d(north), so 1 km north at 52 N is 0.79 km closer to the axis.
c0 = 299792.458                      # km/s
dec, lat, Re = np.radians(54.5787), np.radians(52.0), 6371.0
tLos = 100 / c0 * 1e6                # us for 100 km along the line of sight
aEq, aPol = tLos * np.cos(dec), tLos * np.sin(dec)
rho = Re * np.cos(lat)
print(f'100 km along the line of sight: {tLos:.1f} us; equatorial amplitude {aEq:.1f} us; polar constant {aPol:.1f} us; '
      f'rho at 52 N {rho:.0f} km; sin(lat) {np.sin(lat):.3f}')

o = ['<defs>\n    <marker id="ar-nl" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">\n'
     '      <path class="ah" d="M0 0 L10 5 L0 10 z"/>\n    </marker>\n  </defs>']
def arrow(d, cls='line'):
    return f'<path class="{cls}" marker-end="url(#ar-nl)" d="{d}"/>'
def txt(x, y, t, cls='sub', anchor='start'):
    return f'<text class="{cls}" x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}">{t}</text>'

# ---- (a) one TOA: the offset along the line of sight -------------------------------------------------
o.append(txt(10, 16, 'a · one TOA: the offset along the line of sight', 'ttl'))
for x in (60, 130, 200, 270, 340):                                   # pulse fronts (planes, seen edge-on)
    o.append(f'<path class="grid" d="M{x} 44 V250"/>')
o.append(arrow('M340 58 H292')); o.append(txt(346, 62, 'pulse fronts, moving at c'))
o.append(arrow('M290 268 H400')); o.append(txt(286, 272, 'to the pulsar, n', 'sub', 'end'))
xa, ya, xt, yt = 150, 200, 270, 120                                  # assumed and true site
o.append(arrow(f'M{xa} {ya} L{xt - 4} {yt + 3}', 'curve'))
o.append(txt((xa + xt) / 2 - 10, (ya + yt) / 2 - 8, 'offset δx', 'lbl', 'end'))
o.append(f'<path class="s2" d="M{xa} {ya} H{xt}"/>')
o.append(f'<path class="dash" d="M{xt} {ya} V{yt + 6}"/>')
o.append(f'<circle class="frame" cx="{xa}" cy="{ya}" r="5"/>'); o.append(f'<circle class="dot" cx="{xt}" cy="{yt}" r="5"/>')
o.append(txt(xa - 10, ya - 6, 'assumed site', 'sub', 'end')); o.append(txt(xt + 10, yt + 4, 'true site'))
o.append(txt((xa + xt) / 2, ya + 20, f'along n: 100 km = {tLos:.0f} µs earlier', 'sub', 'middle'))
o.append(txt(xt + 8, (ya + yt) / 2 + 12, 'across n: no change'))
o.append(txt(10, 296, 'residual r = −(δx · n) / c.  One microsecond is 300 m along the line of sight.', 'lbl'))

# ---- (b) the Earth turns ---------------------------------------------------------------------------------
o.append(txt(450, 16, 'b · the Earth turns: the same eastward offset at four hours', 'ttl'))
cx, cy, R = 600, 160, 78
o.append(f'<circle class="thin" cx="{cx}" cy="{cy}" r="{R}"/>')
o.append(f'<circle class="dot" cx="{cx}" cy="{cy}" r="2.5"/>'); o.append(txt(cx, cy + 16, 'north pole', 'sub', 'middle'))
o.append(arrow(f'M{cx + 34} {cy - 22} A40 40 0 0 0 {cx - 14} {cy - 37}')); o.append(txt(cx + 2, cy - 44, 'rotation', 'sub', 'middle'))
o.append(arrow(f'M{cx + R + 62} {cy} H{cx + R + 150}')); o.append(txt(cx + R + 106, cy - 8, 'to the pulsar', 'sub', 'middle'))
labs = {0: ('0 µs', 'start', 10, 16), 90: (f'+{aEq:.0f} µs (later)', 'middle', -18, -12), 180: ('0 µs', 'end', -10, -8),
        270: (f'−{aEq:.0f} µs (earlier)', 'middle', 18, 22)}
for H in (0, 90, 180, 270):
    h = np.radians(H)
    px, py = cx + R * np.cos(h), cy - R * np.sin(h)
    ex, ey = -np.sin(h), -np.cos(h)                                  # east = the direction of rotation (screen coordinates)
    o.append(arrow(f'M{px:.1f} {py:.1f} L{px + 36 * ex:.1f} {py + 36 * ey:.1f}', 'curve'))
    o.append(f'<circle class="frame" cx="{px:.1f}" cy="{py:.1f}" r="4"/>')
    t, anc, dx, dy = labs[H]
    o.append(txt(px + dx + (0 if H in (90, 270) else 0), py + dy, t, 'sub', anc))
o.append(txt(450, 282, 'Seen from above the pole. Blue arrow: the offset,', 'lbl'))
o.append(txt(450, 298, '100 km east of the assumed site (circle).', 'lbl'))

# ---- the residual over one sidereal day ------------------------------------------------------------------
o.append(txt(10, 338, 'the residual over one sidereal day, for 100 km of offset and B0329+54', 'ttl'))
A = Ax(70, 372, 470, 124, (0, 24), (-330, 330))
o.append(A.frame(xticks=[0, 6, 12, 18, 24], yticks=[-200, 0, 200], xlab='hour angle of the pulsar [h]', ylab='residual [µs]'))
o.append(f'<path class="grid" d="M70 {float(A.Y(0)):.1f} H540"/>')
hh = np.linspace(0, 24, 241); H = hh / 24 * 2 * np.pi
o.append(f'<path class="s1" d="{A.path(hh, aEq * np.sin(H))}"/>')
o.append(f'<path class="s2" d="{A.path(hh, -aEq * np.cos(H))}"/>')
o.append(f'<path class="s3" d="{A.path(hh, -aPol * np.ones_like(hh))}"/>')
for y, cls, t in ((392, 's1', f'east: a sine of {aEq:.0f} µs'), (416, 's2', 'radial: the same sine, 6 h later'),
                  (440, 's3', f'polar: a constant, −{aPol:.0f} µs')):
    o.append(f'<path class="{cls}" d="M566 {y} h22"/>'); o.append(txt(594, y + 4, t))
o.append(txt(566, 472, 'A constant looks like a clock offset.'))

# ---- (c) the third dimension -----------------------------------------------------------------------------
yc = 566
o.append(txt(10, yc, 'c · the third dimension: the component along the axis', 'ttl'))
ex0, ey0, Rr = 60, yc + 256, 220                                     # Earth's centre and radius on the page
o.append(f'<path class="thin" d="M{ex0 + Rr} {ey0} A{Rr} {Rr} 0 0 0 {ex0} {ey0 - Rr}"/>')        # a quarter of the meridian
o.append(f'<path class="axis" d="M{ex0} {ey0 + 6} V{ey0 - Rr - 14}"/>'); o.append(txt(ex0 + 6, ey0 - Rr - 6, 'the Earth’s axis'))
o.append(f'<path class="axis" d="M{ex0 - 6} {ey0} H{ex0 + Rr + 14}"/>'); o.append(txt(ex0 + Rr + 14, ey0 + 16, 'equator', 'sub', 'end'))
sx, sy = ex0 + Rr * np.cos(lat), ey0 - Rr * np.sin(lat)
o.append(f'<path class="dash" d="M{ex0} {sy:.1f} H{sx - 6:.1f}"/>')
o.append(txt((ex0 + sx) / 2, sy + 15, f'ρ ≈ {rho / 10:.0f}0 km', 'sub', 'middle'))
o.append(txt((ex0 + sx) / 2, sy + 29, 'from the axis', 'sub', 'middle'))
o.append(arrow(f'M{sx:.1f} {sy:.1f} h46', 'curve')); o.append(txt(sx + 52, sy + 4, 'radial'))
o.append(arrow(f'M{sx:.1f} {sy:.1f} v-46', 'curve')); o.append(txt(sx + 6, sy - 50, 'polar'))
nx, ny = -np.sin(lat), -np.cos(lat)                                  # north along the surface (screen)
o.append(arrow(f'M{sx:.1f} {sy:.1f} L{sx + 46 * nx:.1f} {sy + 46 * ny:.1f}', 'line')); o.append(txt(sx + 46 * nx - 4, sy + 46 * ny - 12, 'north', 'sub', 'end'))
o.append(f'<circle class="dot" cx="{sx:.1f}" cy="{sy:.1f}" r="5"/>')
o.append(txt(sx + 62, sy - 30, 'the site, 52° N'))
o.append(txt(sx + 62, sy - 16, '(east: out of the page)'))
def box(cls, x, y, wd, h, lines):
    s = [f'<rect class="box {cls}" x="{x}" y="{y}" width="{wd}" height="{h}" rx="7"/>']
    for i, (c, t) in enumerate(lines):
        s.append(f'<text class="{c}" x="{x + wd / 2:.1f}" y="{y + 22 + 16 * i}" text-anchor="middle">{t}</text>')
    return '\n  '.join(s)
o.append(box('proc', 400, yc + 18, 210, 56, [('ttl', 'the daily sine'), ('sub', 'gives east and radial')]))
o.append(box('rx', 640, yc + 18, 210, 56, [('ttl', 'the constant of each pulsar'), ('sub', 'polar offset + clock + pulsar phase')]))
o.append(box('proc', 400, yc + 104, 210, 72, [('ttl', 'a calibrated start'), ('sub', 'position and time known once:'),
                                              ('sub', 'the constant is known')]))
o.append(box('proc', 640, yc + 104, 210, 72, [('ttl', 'a site on the surface'), ('sub', 'ρ fixes the latitude: 1 km north'),
                                              ('sub', f'is {np.sin(lat):.2f} km closer to the axis')]))
o.append(box('val', 520, yc + 206, 210, 40, [('ttl', 'east, north and up')]))
o.append(arrow(f'M745 {yc + 74} V{yc + 102}')); o.append(arrow(f'M700 {yc + 74} L560 {yc + 102}'))
o.append(arrow(f'M505 {yc + 74} V{yc + 102}')); o.append(arrow(f'M560 {yc + 74} L700 {yc + 102}'))
o.append(arrow(f'M505 {yc + 176} L585 {yc + 204}')); o.append(arrow(f'M745 {yc + 176} L665 {yc + 204}'))
o.append(txt(505, yc + 196, 'built', 'sub', 'end')); o.append(txt(752, yc + 196, 'not built'))

Hh = yc + 290
svg = f'''<figure class="scroll">
<svg class="wide" viewBox="0 0 860 {Hh}" role="img" aria-label="From a residual to a position. One TOA measures the site offset along the line of sight to the pulsar. The Earth's rotation turns an eastward offset from later to earlier and back within a day, so the equatorial components give a daily sine and the component along the axis a constant. The constant is separated by a calibrated start or by a site on the Earth's surface">
  ''' + '\n  '.join(o) + f'''
</svg>
<figcaption><b>Figure 10.1.</b> From a residual to a position. (a) The pulse fronts and two sites in a plane: only the part of the offset
along the line of sight changes the arrival time. (b) The site at four hour angles, seen from above the north pole, with the same offset to
the east, and the residual of each of the three components over a day (100 km, B0329+54). (c) The site's directions in a section through
the Earth's axis, and the two ways to separate the component along the axis from the constant.</figcaption>
</figure>'''
open('navlos.svg', 'w').write(svg)
