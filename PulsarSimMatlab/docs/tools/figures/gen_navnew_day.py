import numpy as np
from plotsvg import Ax
# The Earth's rotation turns the offset into a daily sine (navigation_new.html, Figure 10.2): Eq. (10.2),
#   r(H) = (cos(dec) / c) (e sin H - rho cos H) - (sin(dec) / c) z + b,   H = theta + lon - ra   (Eq. 10.3)
# from navFit.m's row a = -R_z(theta)' n / c, with e, rho, z the east, radial and polar components of the offset
# (radial: in the equatorial plane, away from the Earth's axis). For 100 km and B0329+54 (dec 54.5787 deg):
#   east +193.3 us sin H, radial -193.3 us cos H, polar -271.8 us (the numbers of gen_navlos.py).
# (a) The site at hour angle H seen from above the north pole, with its east and radial directions and the pulsar's
#     direction projected on the equator: n . east = -cos(dec) sin H, n . radial = cos(dec) cos H.
# (b) The three residuals against H over one sidereal day, with the two hour angles that the fixed panel's beams
#     sample: H = 0 (the panel's normal on the pulsar's culmination point) and the point 20 deg further along the
#     pulsar's track, H = acos((cos 20 deg - sin^2 dec) / cos^2 dec) = 34.87 deg (given; derived in Section 10.3 of the page).
c0 = 299792.458                      # km/s
dec = np.radians(54.5787)
d = 100.0                            # km
aEq, aPol = d / c0 * np.cos(dec) * 1e6, d / c0 * np.sin(dec) * 1e6
beams = (0.0, float(np.degrees(np.arccos((np.cos(np.radians(20.0)) - np.sin(dec)**2) / np.cos(dec)**2))))   # deg: 0 and 34.87
east = lambda H: aEq * np.sin(np.radians(H))
radial = lambda H: -aEq * np.cos(np.radians(H))
polar = lambda H: -aPol + 0 * np.asarray(H, float)
print(f'equatorial amplitude {aEq:.1f} us, polar constant -{aPol:.1f} us')
for H in beams:
    print(f'H = {H:5.2f} deg: east {east(H):+7.1f} us, radial {radial(H):+7.1f} us, polar {polar(H):+7.1f} us')

o = ['<defs>\n    <marker id="ar-n2" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">\n'
     '      <path class="ah" d="M0 0 L10 5 L0 10 z"/>\n    </marker>\n  </defs>']
def arrow(d_, cls='line'):
    return f'<path class="{cls}" marker-end="url(#ar-n2)" d="{d_}"/>'
def txt(x, y, t, cls='sub', anchor='start'):
    return f'<text class="{cls}" x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}">{t}</text>'

# ---- (a) from above the north pole ------------------------------------------------------------------------
o.append(txt(10, 18, 'a · the site at hour angle H, from above the north pole', 'ttl'))
cx, cy, R, Hs = 150, 190, 92, np.radians(52)                          # the site is drawn at H = 52 deg
o.append(f'<circle class="thin" cx="{cx}" cy="{cy}" r="{R}"/>')
o.append(f'<circle class="ah" cx="{cx}" cy="{cy}" r="2.5"/>'); o.append(txt(cx - 6, cy + 16, 'north pole', 'sub', 'end'))
o.append(f'<path class="dash" d="M{cx} {cy} H{cx + R + 20}"/>')
o.append(arrow(f'M{cx + R + 24} {cy} H{cx + R + 92}')); o.append(txt(cx + R + 26, cy - 10, 'to the pulsar'))
o.append(txt(cx + R + 26, cy + 18, 'H = 0: the pulsar')); o.append(txt(cx + R + 26, cy + 32, 'culminates'))
px, py = cx + R * np.cos(Hs), cy - R * np.sin(Hs)
o.append(f'<path class="thin" d="M{cx} {cy} L{px:.1f} {py:.1f}"/>')
ra_ = 36                                                              # the arc of H, counter-clockwise from the pulsar's direction
o.append(arrow(f'M{cx + ra_} {cy} A{ra_} {ra_} 0 0 0 {cx + ra_ * np.cos(Hs):.1f} {cy - ra_ * np.sin(Hs):.1f}'))
o.append(txt(cx + 48 * np.cos(Hs / 2), cy - 48 * np.sin(Hs / 2) + 4, 'H', 'lbl'))
L = 46
rx, ry = np.cos(Hs), -np.sin(Hs)                                      # radial: away from the axis (screen coordinates)
ex, ey = -np.sin(Hs), -np.cos(Hs)                                     # east: the direction of rotation
o.append(arrow(f'M{px:.1f} {py:.1f} L{px + L * rx:.1f} {py + L * ry:.1f}', 's2'))
o.append(arrow(f'M{px:.1f} {py:.1f} L{px + L * ex:.1f} {py + L * ey:.1f}', 's1'))
o.append(f'<circle class="dot" cx="{px:.1f}" cy="{py:.1f}" r="5"/>')
o.append(txt(px + L * rx + 6, py + L * ry + 2, 'radial'))
o.append(txt(px + L * ex - 6, py + L * ey - 4, 'east', 'sub', 'end'))
o.append(txt(px + 10, py + 14, 'site'))
o.append(arrow(f'M{cx - 62} {cy + 48} A78 78 0 0 0 {cx - 30:.1f} {cy + 72:.1f}')); o.append(txt(cx - 52, cy + 78, 'rotation', 'sub', 'end'))
o.append(txt(10, 316, 'n · east = −cos δ sin H', 'lbl')); o.append(txt(10, 334, 'n · radial = +cos δ cos H', 'lbl'))

# ---- (b) the residual against hour angle -------------------------------------------------------------------
o.append(txt(400, 18, 'b · the residual of a 100 km offset over one sidereal day, B0329+54', 'ttl'))
A = Ax(450, 56, 360, 200, (-180, 180), (-330, 330))
o.append(f'<path class="grid" d="M{A.x0} {float(A.Y(0)):.1f} H{A.x0 + A.w}"/>')
o.append(A.frame(xticks=[-180, -90, 0, 90, 180], yticks=[-300, -200, -100, 0, 100, 200, 300], ylab='residual [µs]', xfmt='{:g}°'))
for H in (-180, -90, 0, 90, 180):
    o.append(txt(float(A.X(H)), A.y0 + A.h + 32, f'{H / 15:+g} h'.replace('-', '−').replace('+0', '0'), 'sub', 'middle'))
o.append(txt(A.x0 + A.w / 2, A.y0 + A.h + 50, 'hour angle H of the pulsar (360° is one sidereal day)', 'sub', 'middle'))
for H, anc, dx in ((beams[0], 'end', -5), (beams[1], 'start', 5)):
    x = float(A.X(H))
    o.append(f'<path class="dash" d="M{x:.1f} {A.y0} V{A.y0 + A.h}"/>')
    o.append(txt(x + dx, A.y0 - 8, f'H = {H:.3g}°', 'sub', anc))
hh = np.linspace(-180, 180, 121)
for cls, f, name in (('s1', east, 'east'), ('s2', radial, 'radial'), ('s3', polar, 'polar')):
    o.append(f'<path class="{cls}" d="{A.path(hh, f(hh))}"><title>100 km {name}</title></path>')
for cls, f, name in (('s1f', east, 'east'), ('s2f', radial, 'radial'), ('s3f', polar, 'polar')):
    for H in beams:
        o.append(f'<circle class="{cls}" cx="{float(A.X(H)):.1f}" cy="{float(A.Y(f(H))):.1f}" r="4.5"><title>100 km {name}, H = {H:.3g}°: '
                 f'{float(f(H)):+.1f} µs</title></circle>')
xe = A.x0 + A.w + 6
o.append(txt(xe, float(A.Y(east(180))) + 4, 'east')); o.append(txt(xe, float(A.Y(radial(180))) + 4, 'radial'))
o.append(txt(xe, float(A.Y(polar(180))) + 4, 'polar'))
ly = 334
for x, cls, t in ((400, 's1', f'east: +{aEq:.0f} µs · sin H'), (560, 's2', f'radial: −{aEq:.0f} µs · cos H'), (724, 's3', f'polar: −{aPol:.0f} µs')):
    o.append(f'<path class="{cls}" d="M{x} {ly} h20"/>'); o.append(txt(x + 26, ly + 4, t))

svg = '''<figure class="scroll">
<svg class="wide" viewBox="0 0 860 348" role="img" aria-label="The site at hour angle H seen from above the north pole, with its east and radial directions and the direction to the pulsar. The residual of a 100 km offset for B0329+54 over one sidereal day: east gives plus 193 microseconds times sine H, radial minus 193 microseconds times cosine H, polar a constant of minus 272 microseconds. Vertical lines mark the hour angles 0 and 34.9 degrees">
  ''' + '\n  '.join(o) + f'''
</svg>
<figcaption><b>Figure 10.2.</b> (a) The site at hour angle <var>H</var>, seen from above the north pole, with its east and radial
directions and the direction to the pulsar projected on the equator. (b) The residual of Eq. (10.2) for an offset of {d:.0f} km to the east, in the
radial direction and along the Earth's axis, for B0329+54 over one sidereal day. The dashed lines mark the two hour angles that the fixed
panel's beams sample, <var>H</var> = {beams[0]:.3g}° and <var>H</var> = {beams[1]:.3g}°.</figcaption>
</figure>'''
open('navnew_day.svg', 'w').write(svg)
