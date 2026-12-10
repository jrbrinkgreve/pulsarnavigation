import numpy as np
# Why north is weak (navigation_new.html, Figure 10.5): Eqs. (10.10) and (10.11).
# (a) A vertical section through the site and the pulsar. A horizontal offset towards the pulsar changes the arrival by
#     sin(zeta) / c per metre and a vertical one by cos(zeta) / c, zeta the pulsar's zenith angle
#     (cos zeta = sin(lat) sin(dec) + cos(lat) cos(dec) cos H, as functions/beamGain.m). For B0329+54 from 52 N the two
#     beams see it at zeta = 2.58 deg (H = 0) and 20.78 deg (H = 34.87 deg).
# (b) A section through the Earth's axis and the site (panel c of gen_navlos.py, redrawn): the fit's radial and polar
#     directions against north and up: d(rho) = -n sin(lat) + u cos(lat), d(z) = n cos(lat) + u sin(lat).
c0 = 299792.458                      # km/s
dec, lat = np.radians(54.5787), np.radians(52.0)
H2 = np.arccos((np.cos(np.radians(20)) - np.sin(dec)**2) / np.cos(dec)**2)
zen = [np.arccos(np.sin(lat) * np.sin(dec) + np.cos(lat) * np.cos(dec) * np.cos(H)) for H in (0.0, H2)]
hor = [np.sin(z) / c0 * 1e6 for z in zen]; ver = [np.cos(z) / c0 * 1e6 for z in zen]
print('zenith angles ' + ', '.join(f'{np.degrees(z):.2f} deg' for z in zen) + '; horizontal ' + ', '.join(f'{v:.2f}' for v in hor) +
      ' us/km; vertical ' + ', '.join(f'{v:.2f}' for v in ver) + f' us/km; along the line of sight {1e6 / c0:.2f} us/km; sin(lat) {np.sin(lat):.3f}')

o = ['<defs>\n    <marker id="ar-n5" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">\n'
     '      <path class="ah" d="M0 0 L10 5 L0 10 z"/>\n    </marker>\n  </defs>']
def arrow(d, cls='line'):
    return f'<path class="{cls}" marker-end="url(#ar-n5)" d="{d}"/>'
def txt(x, y, t, cls='sub', anchor='start'):
    return f'<text class="{cls}" x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}">{t}</text>'

# ---- (a) a vertical section through the site and the pulsar ---------------------------------------------------
o.append(txt(10, 18, 'a · a pulsar overhead senses height', 'ttl'))
sx, sy, L = 110, 262, 190
o.append(f'<path class="axis" d="M30 {sy} H250"/>'); o.append(txt(250, sy + 16, 'the ground', 'sub', 'end'))
o.append(f'<path class="dash" d="M{sx} {sy} V{sy - L - 6}"/>'); o.append(txt(sx - 7, sy - L * 0.55, 'up', 'sub', 'end'))
for z, name, dx in ((zen[0], 'beam 1', -6), (zen[1], 'beam 2', 6)):
    ex, ey = sx + L * np.sin(z), sy - L * np.cos(z)
    o.append(arrow(f'M{sx} {sy} L{ex:.1f} {ey:.1f}', 's1'))
    o.append(txt(ex + dx, ey - 8, f'{name}: ζ = {np.degrees(z):.1f}°', 'sub', 'start' if dx > 0 else 'end'))
z = zen[1]; ra = 70
o.append(f'<path class="thin" d="M{sx} {sy - ra} A{ra} {ra} 0 0 1 {sx + ra * np.sin(z):.1f} {sy - ra * np.cos(z):.1f}"/>')
o.append(txt(sx + ra * np.sin(z / 2) + 2, sy - ra * np.cos(z / 2) - 6, 'ζ', 'lbl', 'middle'))
o.append(arrow(f'M{sx} {sy} H{sx + 96}', 's2')); o.append(txt(sx + 100, sy - 8, '1 km towards the pulsar'))
o.append(f'<circle class="dot" cx="{sx}" cy="{sy}" r="5"/>'); o.append(txt(sx - 10, sy + 18, 'site', 'sub', 'end'))
tx = 262
o.append(txt(tx, 96, 'change of the arrival time', 'lbl'))
o.append(txt(tx, 118, 'for 1 km horizontal, sin ζ / c:'))
o.append(txt(tx, 134, f'beam 1: {hor[0]:.2f} µs      beam 2: {hor[1]:.2f} µs', 'lbl'))
o.append(txt(tx, 160, 'for 1 km up, cos ζ / c:'))
o.append(txt(tx, 176, f'beam 1: {ver[0]:.2f} µs      beam 2: {ver[1]:.2f} µs', 'lbl'))
o.append(txt(tx, 202, f'along the line of sight: {1e6 / c0:.2f} µs'))

# ---- (b) a section through the Earth's axis ------------------------------------------------------------------------
o.append(txt(470, 18, 'b · the site in a section through the Earth’s axis', 'ttl'))
ex0, ey0, Rr = 500, 300, 215
o.append(f'<path class="thin" d="M{ex0 + Rr} {ey0} A{Rr} {Rr} 0 0 0 {ex0} {ey0 - Rr}"/>')
o.append(f'<path class="axis" d="M{ex0} {ey0 + 6} V{ey0 - Rr - 14}"/>'); o.append(f'<text class="sub" transform="translate({ex0 - 8} {ey0 - 70}) rotate(-90)" text-anchor="middle">the Earth’s axis</text>')
o.append(f'<path class="axis" d="M{ex0 - 6} {ey0} H{ex0 + Rr + 14}"/>'); o.append(txt(ex0 + Rr + 14, ey0 + 16, 'equator', 'sub', 'end'))
px, py = ex0 + Rr * np.cos(lat), ey0 - Rr * np.sin(lat)
o.append(f'<path class="dash" d="M{ex0} {py:.1f} H{px - 7:.1f}"/>'); o.append(txt((ex0 + px) / 2, py + 16, 'ρ, from the axis', 'sub', 'middle'))
o.append(f'<path class="thin" d="M{ex0} {ey0} L{px:.1f} {py:.1f}"/>')
o.append(f'<path class="thin" d="M{ex0 + 44} {ey0} A44 44 0 0 0 {ex0 + 44 * np.cos(lat):.1f} {ey0 - 44 * np.sin(lat):.1f}"/>')
o.append(txt(ex0 + 56 * np.cos(lat / 2), ey0 - 56 * np.sin(lat / 2) + 4, 'φ', 'lbl'))
A = 52
o.append(arrow(f'M{px:.1f} {py:.1f} h{A}', 's2')); o.append(txt(px + A + 5, py + 4, 'radial'))
o.append(arrow(f'M{px:.1f} {py:.1f} v-{A}', 's2')); o.append(txt(px, py - A - 6, 'polar', 'sub', 'middle'))
o.append(arrow(f'M{px:.1f} {py:.1f} L{px - A * np.sin(lat):.1f} {py - A * np.cos(lat):.1f}', 's1'))
o.append(txt(px - A * np.sin(lat) - 5, py - A * np.cos(lat) - 2, 'north', 'sub', 'end'))
o.append(arrow(f'M{px:.1f} {py:.1f} L{px + A * np.cos(lat):.1f} {py - A * np.sin(lat):.1f}', 's1'))
o.append(txt(px + A * np.cos(lat) + 5, py - A * np.sin(lat) - 2, 'up'))
o.append(f'<circle class="dot" cx="{px:.1f}" cy="{py:.1f}" r="5"/>')
o.append(txt(px + 50, py + 30, 'the site, 52° N'))
o.append(txt(px + 50, py + 44, '(east: out of the page)'))
o.append(txt(470, 338, 'δρ = −n sin φ + u cos φ        δz = n cos φ + u sin φ', 'lbl'))
o.append(txt(470, 356, f'With the height known, u = 0: 1 km north is {np.sin(lat):.2f} km closer to the axis.'))

svg = '''<figure class="scroll">
<svg class="wide" viewBox="0 0 860 368" role="img" aria-label="Left: a vertical section through the site with the lines of sight of the two beams, 2.6 and 20.8 degrees from the vertical; one kilometre of horizontal offset changes the arrival by 0.15 and 1.18 microseconds, one kilometre of height by 3.33 and 3.12 microseconds. Right: a section through the Earth's axis with the site at 52 degrees north and its radial, polar, north and up directions">
  ''' + '\n  '.join(o) + f'''
</svg>
<figcaption><b>Figure 10.5.</b> (a) A vertical section through the site and the pulsar, with the lines of sight of the two beams for B0329+54 at
52° N, and the change of the arrival time for 1 km of horizontal and of vertical offset, Eq. (10.10). (b) A section through the Earth's
axis and the site: the radial and polar directions of the fit against north and up, Eq. (10.11).</figcaption>
</figure>'''
open('navnew_axis.svg', 'w').write(svg)
