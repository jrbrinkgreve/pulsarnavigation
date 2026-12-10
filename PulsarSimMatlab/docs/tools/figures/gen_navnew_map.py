import numpy as np
# Two hour angles give a line (navigation_new.html, Figure 10.4): the band on the map that two fixed beams leave.
# Numbers typed in from .claude/runs/2026-12-10_beam/expNavPanel.txt (tests/expNavPanel.m: navFit 'Predict' on a scaled
# sensitivity, a perfect clock, B0329+54, 52 N 5 E; Claude's run of 10 Dec 2026; predictions, nothing simulated):
#   two beams, 30 / 100 / 365 d: 72.2 / 39.5 / 20.7 km along [east 0.954, radial 0.300]; the other axis not determined
#   panel turned halfway, 365 d: east 15.8 km, north 87.7 km (axes along east and radial)
# On the map the height is known (u = 0), so the radial offset is rho = -north sin(lat) (Eq. 10.11). The determined
# combination 0.954 east + 0.300 rho is then 0.954 east - 0.236 north: a band whose half-width on the map is the axis error
# over |(0.954, -0.236)| = 0.983, and which runs 13.9 deg east of north.
# The map is schematic: an equirectangular grid about 52 N 5 E (111.19 km per degree of latitude, 68.46 km per degree of
# longitude) with four cities; no coastline.
lat0, lon0 = 52.0, 5.0
kmLat = 111.19; kmLon = kmLat * np.cos(np.radians(lat0))
axis = np.array([0.954, 0.300]); errs = {30: 72.2, 100: 39.5, 365: 20.7}
vmap = np.array([axis[0], -axis[1] * np.sin(np.radians(lat0))]); nv = np.linalg.norm(vmap); vhat = vmap / nv
along = np.array([-vhat[1], vhat[0]])                                # the direction of the band on the map (east, north)
hw = {d: e / nv for d, e in errs.items()}
ellE, ellN = 15.8, 87.7
cities = (('Delft', 52.01, 4.36), ('Amsterdam', 52.37, 4.90), ('Groningen', 53.22, 6.57), ('Maastricht', 50.85, 5.69))
print(f'on the map: normal of the band (east, north) = ({vhat[0]:.3f}, {vhat[1]:.3f}), {np.degrees(np.arctan2(along[0], along[1])):.1f} deg east of north; '
      'half-widths ' + ', '.join(f'{d} d: {h:.1f} km' for d, h in hw.items()))

o = ['<defs>\n    <marker id="ar-n4" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">\n'
     '      <path class="ah" d="M0 0 L10 5 L0 10 z"/>\n    </marker>\n'
     '    <clipPath id="clip-n4"><rect x="70" y="40" width="340" height="420"/></clipPath>\n  </defs>']
def txt(x, y, t, cls='sub', anchor='start'):
    return f'<text class="{cls}" x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}">{t}</text>'
x0, y0, w, h = 70, 40, 340, 420                                      # the map: 1 px per km, +-170 km east, +-210 km north
X = lambda e: x0 + w / 2 + np.asarray(e, float); Y = lambda n: y0 + h / 2 - np.asarray(n, float)
o.append(txt(10, 18, 'The band that two beams leave on the map, and a panel turned halfway', 'ttl'))
for lon in (3, 4, 5, 6, 7):                                          # the graticule
    x = float(X((lon - lon0) * kmLon))
    o.append(f'<path class="grid" d="M{x:.1f} {y0} V{y0 + h}"/>'); o.append(txt(x, y0 + h + 16, f'{lon}° E', 'sub', 'middle'))
for la in (50.5, 51, 51.5, 52, 52.5, 53, 53.5):
    y = float(Y((la - lat0) * kmLat))
    o.append(f'<path class="grid" d="M{x0} {y:.1f} H{x0 + w}"/>')
    if la == int(la): o.append(txt(x0 - 6, y + 4, f'{la:g}° N', 'sub', 'end'))
band = ['<g clip-path="url(#clip-n4)">']
for d in (30, 100, 365):                                             # nested bands: the fills add up towards the centre
    pts = [hw[d] * vhat * sg + 400 * along * sl for sg, sl in ((1, 1), (1, -1), (-1, -1), (-1, 1))]
    band.append('<path class="s1band" d="M' + ' L'.join(f'{float(X(p[0])):.1f} {float(Y(p[1])):.1f}' for p in pts) +
                f' Z"><title>two beams, {d} days: ±{errs[d]:.1f} km along the axis, ±{hw[d]:.1f} km across the band on the map</title></path>')
for d in (30, 100, 365):
    for sg in (1, -1):
        p, q = hw[d] * vhat * sg + 400 * along, hw[d] * vhat * sg - 400 * along
        band.append(f'<path class="s1" style="stroke-width:1" d="M{float(X(p[0])):.1f} {float(Y(p[1])):.1f} L{float(X(q[0])):.1f} {float(Y(q[1])):.1f}"/>')
band.append('</g>')
o.append('\n  '.join(band))
o.append(f'<rect class="frame" x="{x0}" y="{y0}" width="{w}" height="{h}"/>')
for d, north in ((30, 185), (100, 150), (365, 115)):                 # a label left of the western edge of each band
    p = -hw[d] * vhat + along * ((north + hw[d] * vhat[1]) / along[1])
    o.append(txt(float(X(p[0])) - 4, float(Y(p[1])) + 4, f'{d} d', 'sub', 'end'))
o.append(f'<ellipse class="s2" cx="{float(X(0)):.1f}" cy="{float(Y(0)):.1f}" rx="{ellE:.1f}" ry="{ellN:.1f}"><title>panel turned halfway, 365 days: ±{ellE} km east, ±{ellN} km north</title></ellipse>')
for name, la, lon in cities:
    x, y = float(X((lon - lon0) * kmLon)), float(Y((la - lat0) * kmLat))
    o.append(f'<circle class="ah" cx="{x:.1f}" cy="{y:.1f}" r="3"/>')
    o.append(txt(x - 6, y + 4, name, 'sub', 'end') if name != 'Maastricht' else txt(x + 6, y + 4, name))
o.append(f'<circle class="dot" cx="{float(X(0)):.1f}" cy="{float(Y(0)):.1f}" r="4.5"><title>the true site, 52° N 5° E</title></circle>')
o.append(f'<path class="axis" d="M{x0 + 20} {y0 + h - 16} h100 m-100 -4 v8 m100 -8 v8"/>'); o.append(txt(x0 + 70, y0 + h - 22, '100 km', 'sub', 'middle'))

# ---- the key --------------------------------------------------------------------------------------------------
kx, ky = 450, 70
o.append(txt(kx, ky, 'Both beams, one unknown constant', 'ttl'))
for i, d in enumerate((30, 100, 365)):
    y = ky + 26 + 22 * i
    o.append(f'<rect class="s1band" x="{kx}" y="{y - 10}" width="22" height="12" style="opacity:{0.16 * (i + 1):.2f}"/>')
    o.append(txt(kx + 30, y, f'after {d} days: ±{errs[d]:.1f} km along the axis, ±{hw[d]:.1f} km on the map'))
o.append(txt(kx, ky + 100, f'The axis is {axis[0]:.3f} east + {axis[1]:.3f} radial. With the height known,'))
o.append(txt(kx, ky + 116, f'radial = −north · sin 52°, so the band runs {np.degrees(np.arctan2(along[0], along[1])):.0f}° east of north.'))
o.append(txt(kx, ky + 132, 'Along the band nothing is determined.'))
o.append(txt(kx, ky + 176, 'Panel turned 180° halfway: three hour angles', 'ttl'))
o.append(f'<ellipse class="s2" cx="{kx + 11}" cy="{ky + 198}" rx="4" ry="10"/>')
o.append(txt(kx + 30, ky + 202, f'after 365 days: ±{ellE} km east, ±{ellN} km north'))
o.append(f'<circle class="dot" cx="{kx + 11}" cy="{ky + 240}" r="4.5"/>'); o.append(txt(kx + 30, ky + 244, 'the true site, 52° N 5° E'))
o.append(txt(kx, ky + 284, 'All widths are 1σ predictions of the fit’s covariance:'))
o.append(txt(kx, ky + 300, 'a perfect clock, a sensitivity scaled from one simulated pass.'))

svg = '''<figure class="scroll">
<svg class="wide" viewBox="0 0 860 486" role="img" aria-label="A schematic map of 340 by 420 km around 52 degrees north, 5 degrees east, with Delft, Amsterdam, Groningen and Maastricht. Three nested bands running about 14 degrees east of north through the site show what two fixed beams determine after 30, 100 and 365 days; along the band nothing is determined. A narrow ellipse, 15.8 km east by 87.7 km north, shows a panel turned halfway after 365 days">
  ''' + '\n  '.join(o) + f'''
</svg>
<figcaption><b>Figure 10.4.</b> A schematic map around 52° N 5° E, with a grid of latitude and longitude and four cities. The bands are what both
beams determine after 30, 100 and 365 days, drawn for a known height: ±{errs[30]:.1f}, ±{errs[100]:.1f} and ±{errs[365]:.1f} km along the axis of Eq. (10.9).
The ellipse is a panel turned 180° about its normal halfway through 365 days. All are 1σ predictions from <code>expNavPanel</code> (Claude's
run, 10 Dec 2026).</figcaption>
</figure>'''
open('navnew_map.svg', 'w').write(svg)
