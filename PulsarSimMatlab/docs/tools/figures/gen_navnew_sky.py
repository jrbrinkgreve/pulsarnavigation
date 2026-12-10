import numpy as np
from plotsvg import Ax
# What a fixed panel samples (navigation_new.html, Figure 10.3): the pulsar's track over the panel and one pass through a beam.
# The geometry and the gain are those of functions/beamGain.m, the pass and its scaling those of tests/expNavPanel.m:
#   local direction of the pulsar: east = -cos(dec) sin H, north = cos(lat) sin(dec) - sin(lat) cos(dec) cos H,
#   up = cos(zeta) = sin(lat) sin(dec) + cos(lat) cos(dec) cos H                                        (Eq. 10.5)
#   beam 1 on the culmination point (H = 0), beam 2 on the track 20 deg from it: cos H2 = (cos 20 - sin^2 dec) / cos^2 dec
#   g = exp(-4 ln2 (psi / FWHM)^2), psi the angle from the beam's axis, FWHM = 0.886 lambda / D (5 m2, 1.4 GHz)  (Eq. 10.6)
#   SNR_pass = K sqrt(int g^2 dt), K = 11.5 / sqrt(0.5445 h) x (5 / 3): scaled from the simulated pass of 24 Nov 2026 (3 m2:
#   SNR 11.5, 459 us); sigma_TOA = 459 us x 11.5 / SNR_pass                                              (Eq. 10.7)
# B0329+54 (dec 54.5787 deg) from 52 N. The printed numbers must equal .claude/runs/2026-12-10_beam/expNavPanel.txt:
# 33.5 min, 0.420 h, SNR 16.8, 314 us; beam 2 (gain x cos 20 deg): SNR 15.8, 334 us.
c0 = 299792458.0
dec, lat = np.radians(54.5787), np.radians(52.0)
fwhm = 0.886 * (c0 / 1.4e9) / np.sqrt(5.0) * 180 / np.pi           # 4.86 deg
rate = 360 / (86400 / 1.00273781191135448) * 3600                  # 15.04 deg of hour angle per hour
drift = rate * np.cos(dec)                                         # deg on the sky per hour
K = 11.5 / np.sqrt(0.5445) * 5 / 3; sigSnr = 459.0 * 11.5          # per sqrt(h); us x SNR
H2 = np.degrees(np.arccos((np.cos(np.radians(20)) - np.sin(dec)**2) / np.cos(dec)**2))
def local(Hdeg):
    H = np.radians(np.asarray(Hdeg, float))
    e = -np.cos(dec) * np.sin(H); n = np.cos(lat) * np.sin(dec) - np.sin(lat) * np.cos(dec) * np.cos(H)
    u = np.sin(lat) * np.sin(dec) + np.cos(lat) * np.cos(dec) * np.cos(H)
    zen = np.degrees(np.arccos(u)); h = np.hypot(e, n)
    return zen * e / h, zen * n / h, zen                           # the sky around the zenith: degrees east, north
T = fwhm / drift                                                   # hours between the half-power points
tm = np.arange(-3 * T * 60, 3 * T * 60 + 1e-9, 1 / 6)              # minutes, 10 s steps
psi = np.degrees(np.arccos(np.clip(np.sin(dec)**2 + np.cos(dec)**2 * np.cos(np.radians(tm / 60 * rate)), -1, 1)))
g = np.exp(-4 * np.log(2) * (psi / fwhm)**2)
eff = np.sum(g**2) / 6 / 60                                        # integral of g^2 [h]
snr = K * np.sqrt(eff); sig = sigSnr / snr
snr2, sig2 = snr * np.cos(np.radians(20)), sig / np.cos(np.radians(20))
off7 = fwhm * np.sqrt(np.log(snr / 7) / (4 * np.log(2)))
print(f'beam {fwhm:.2f} deg, drift {drift:.3f} deg/h, K {K:.1f}; H2 = {H2:.2f} deg ({H2 / rate:.2f} h), zenith angles {local(0)[2]:.2f} and {local(H2)[2]:.2f} deg; '
      f'pass {T * 60:.1f} min, worth {eff:.3f} h, SNR {snr:.1f}, TOA {sig:.0f} us; beam 2: SNR {snr2:.1f}, TOA {sig2:.0f} us; SNR 7 within {off7:.2f} deg')

o = ['<defs>\n    <marker id="ar-n3" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">\n'
     '      <path class="ah" d="M0 0 L10 5 L0 10 z"/>\n    </marker>\n  </defs>']
def txt(x, y, t, cls='sub', anchor='start'):
    return f'<text class="{cls}" x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}">{t}</text>'

# ---- (a) the sky above the panel ----------------------------------------------------------------------------
o.append(txt(10, 18, 'a · the sky above the panel: the pulsar’s track and the two beams', 'ttl'))
S = Ax(56, 56, 369, 180, (-28, 13), (-5, 15))                        # 9 px per degree both ways
o[0] = o[0].replace('</defs>', f'  <clipPath id="clip-n3"><rect x="{S.x0}" y="{S.y0}" width="{S.w}" height="{S.h}"/></clipPath>\n  </defs>')
X, Y = S.X, S.Y; s9 = S.w / 41
o.append(S.frame(xticks=[-20, -10, 0, 10], yticks=[0, 10], xlab='degrees east of the zenith (west is negative)', ylab='degrees north of the zenith', xfmt='{:g}°', yfmt='{:g}°'))
ring = ['<g clip-path="url(#clip-n3)">']
for zr in (10, 20, 30):
    ring.append(f'<circle class="grid" cx="{float(X(0)):.1f}" cy="{float(Y(0)):.1f}" r="{zr * s9:.1f}"/>')
ring.append('</g>'); o.append('\n  '.join(ring))
for zr in (10, 20):
    o.append(txt(float(X(-np.sqrt(zr**2 - 9.0))) + 5, float(Y(-3)) + 4, f'{zr}°'))
o.append(f'<path class="thin" d="M{float(X(0)) - 6:.1f} {float(Y(0)):.1f} h12 M{float(X(0)):.1f} {float(Y(0)) - 6:.1f} v12"/>'); o.append(txt(float(X(0)) + 9, float(Y(0)) + 14, 'zenith'))
Hh = np.linspace(-22, 48, 141); e, n, z = local(Hh); m = (e > -28) & (e < 13)
o.append('<path class="s1" d="M' + ' L'.join(f'{float(X(p)):.1f} {float(Y(q)):.1f}' for p, q in zip(e[m], n[m])) + '"><title>the daily track of B0329+54</title></path>')
for Hb, name in ((0.0, 'beam 1'), (H2, 'beam 2')):
    eb, nb, zb = local(Hb)
    o.append(f'<circle class="s2band" cx="{float(X(eb)):.1f}" cy="{float(Y(nb)):.1f}" r="{fwhm / 2 * s9:.1f}"/>')
    o.append(f'<circle class="s2" cx="{float(X(eb)):.1f}" cy="{float(Y(nb)):.1f}" r="{fwhm / 2 * s9:.1f}"><title>{name}: half-power contour, {fwhm:.2f}° across, on the track at H = {Hb:.3g}°, zenith angle {float(zb):.1f}°</title></circle>')
    o.append(f'<circle class="s2f" cx="{float(X(eb)):.1f}" cy="{float(Y(nb)):.1f}" r="3.2"/>')
    o.append(txt(float(X(eb)), float(Y(nb)) - fwhm / 2 * s9 - 20, name, 'lbl', 'middle'))
    o.append(txt(float(X(eb)), float(Y(nb)) - fwhm / 2 * s9 - 6, f'H = {Hb:.3g}°', 'sub', 'middle'))
for Hd in (-15, 15):
    ed, nd, zd = local(Hd)
    o.append(f'<circle class="s1f" cx="{float(X(ed)):.1f}" cy="{float(Y(nd)):.1f}" r="3.2"><title>H = {Hd}°: {Hd / rate:+.1f} h from culmination</title></circle>')
    o.append(txt(float(X(ed)), float(Y(nd)) + 18, f'H = {Hd}°'.replace('-', '−'), 'sub', 'middle'))
e1, n1, _ = local(0); e2, n2, _ = local(H2)
o.append(f'<path class="dash" d="M{float(X(e1)):.1f} {float(Y(n1)):.1f} L{float(X(e2)):.1f} {float(Y(n2)):.1f}"/>')
o.append(txt((float(X(e1)) + float(X(e2))) / 2 + 6, (float(Y(n1)) + float(Y(n2))) / 2 - 8, '20° apart', 'sub', 'middle'))
ea, na, _ = local(-21); eb_, nb_, _ = local(-11)
o.append(f'<path class="line" marker-end="url(#ar-n3)" d="M{float(X(ea)):.1f} {float(Y(na)) - 14:.1f} L{float(X(eb_)):.1f} {float(Y(nb_)) - 14:.1f}"/>')
o.append(txt(float(X(ea)) + 4, float(Y(na)) - 24, f'{drift:.2f}°/h', 'sub', 'end'))
o.append(txt(10, 300, 'North up, east to the right. The pulsar moves from east to west.', 'sub'))
o.append(txt(10, 316, 'Circles: the beams at half power. Grey arcs: 10° and 20° from the zenith.', 'sub'))

# ---- (b) one pass through beam 1 -------------------------------------------------------------------------------
o.append(txt(450, 18, 'b · one pass through a beam', 'ttl'))
A = Ax(500, 56, 320, 180, (-40, 40), (0, 1.05))
for v in (0.25, 0.5, 0.75, 1.0):
    o.append(f'<path class="grid" d="M{A.x0} {float(A.Y(v)):.1f} H{A.x0 + A.w}"/>')
o.append(A.frame(xticks=[-40, -20, 0, 20, 40], yticks=[0, 0.25, 0.5, 0.75, 1], xlab='time from the beam’s axis [min]', ylab='gain g, and the share of SNR² collected'))
sel = np.abs(tm) <= 40
cum = np.cumsum(g**2) / np.sum(g**2)
for xh in (-T * 30, T * 30):
    o.append(f'<path class="dash" d="M{float(A.X(xh)):.1f} {float(A.Y(0.5)):.1f} V{A.y0 + A.h}"/>')
o.append(f'<path class="dash" d="M{float(A.X(-T * 30)):.1f} {float(A.Y(0.5)):.1f} H{float(A.X(T * 30)):.1f}"/>')
o.append(txt(float(A.X(9)), float(A.Y(0.5)) + 16, f'{T * 60:.1f} min', 'sub', 'middle'))
o.append(f'<path class="s1" d="{A.path(tm[sel][::6], g[sel][::6])}"><title>the gain g of the beam towards the pulsar</title></path>')
o.append(f'<path class="s2" d="{A.path(tm[sel][::6], cum[sel][::6])}"><title>the share of the pass’s SNR² collected so far: the running integral of g²</title></path>')
o.append(txt(A.x0 + A.w - 4, float(A.Y(1)) + 18, 'share of SNR²', 'sub', 'end')); o.append(txt(float(A.X(-11)), float(A.Y(0.9)), 'gain g', 'sub', 'end'))
yb = A.y0 + A.h + 62
o.append(txt(450, yb, f'∫ g² dt = {eff:.3f} h at the peak gain', 'lbl'))
o.append(txt(450, yb + 18, f'beam 1: SNR {snr:.1f}, TOA error {sig:.0f} µs', 'lbl'))
o.append(txt(450, yb + 36, f'beam 2, gain × cos 20°: SNR {snr2:.1f}, TOA error {sig2:.0f} µs', 'lbl'))

svg = '''<figure class="scroll">
<svg class="wide" viewBox="0 0 860 340" role="img" aria-label="The sky above the panel with the daily track of B0329+54 passing just north of the zenith, and the two beams on the track at hour angles 0 and 34.9 degrees, 20 degrees apart. The gain of a beam through one pass, a Gaussian 33.5 minutes wide at half power, and the share of the pass's squared signal-to-noise ratio collected so far">
  ''' + '\n  '.join(o) + f'''
</svg>
<figcaption><b>Figure 10.3.</b> (a) The sky near the zenith at 52° N, with the daily track of B0329+54 and the half-power contours of the
two beams, {fwhm:.2f}° across. Beam 1 lies on the pulsar's culmination point and beam 2 on the track 20° from it. (b) The gain of Eq. (10.6)
through one pass, {T * 60:.1f} minutes wide at half power, and the running integral of its square as a share of the whole. The numbers under the plot are Eq. (10.7) with
<var>K</var> = {K:.1f} per √h, scaled from one simulated pass: predictions.</figcaption>
</figure>'''
open('navnew_sky.svg', 'w').write(svg)
