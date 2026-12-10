import numpy as np
from plotsvg import Ax
# The outlier mixture of navFit (navigation_new.html, Figure 10.7): Eq. (10.15), as navFit.m lines 178-183,
#   core = (1 - eps) exp(-u^2 / 2),  wide = (eps / k) exp(-u^2 / (2 k^2)),  gamma = core / (core + wide),
#   gamma = 0 where it is not finite,  w = gamma / sigma^2 + (1 - gamma) / (k sigma)^2,
# with the defaults eps = 0.02 (OutlierFraction) and k = 4 (OutlierScale); u is the TOA's distance from the fit in units
# of its error bar.
# (a) gamma and the weight (in units of 1 / sigma^2) against |u|.
# (b) The pull of one TOA on the fit, weight times distance (w sigma^2 |u|), against |u| on logarithmic axes, next to
#     the pull in plain weighted least squares (|u|). Beyond the underflow of the two exponentials in double precision
#     (about 154 sigma for these defaults) gamma is 0/0 and is set to 0: the curve continues.
eps, k = 0.02, 4.0
def gam(u):
    with np.errstate(all='ignore'):
        core = (1 - eps) * np.exp(-u**2 / 2); wide = eps / k * np.exp(-u**2 / (2 * k**2)); g = core / (core + wide)
    return np.where(np.isfinite(g), g, 0.0)
wgt = lambda u: gam(u) + (1 - gam(u)) / k**2
uu = np.linspace(0, 10, 100001); uHalf = uu[np.argmin(np.abs(gam(uu) - 0.5))]
with np.errstate(all='ignore'):
    uf = np.linspace(100, 200, 100001); uGuard = uf[np.argmax(eps / k * np.exp(-uf**2 / (2 * k**2)) == 0)]
ub = np.linspace(0.5, 8, 7501); pb = ub * wgt(ub); iMax = np.argmax(pb[ub < 4]); iMin = iMax + np.argmin(pb[iMax:])
print(f'gamma = 0.5 at |u| = {uHalf:.2f}; plateau 1 / k^2 = {1 / k**2:.4f}; both exponentials zero beyond |u| = {uGuard:.1f} ({uGuard / k:.1f} k); '
      f'pull: largest near the core {pb[iMax]:.2f} at {ub[iMax]:.2f}, smallest {pb[iMin]:.2f} at {ub[iMin]:.2f}, at 500 sigma {500 * wgt(np.array([500.0]))[0]:.1f}')

o = []
def txt(x, y, s_, cls='sub', anchor='start'):
    return f'<text class="{cls}" x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}">{s_}</text>'
# ---- (a) gamma and the weight ---------------------------------------------------------------------------------
A = Ax(60, 56, 330, 210, (0, 8), (0, 1.05))
o.append(txt(10, 18, 'a · the core probability and the weight of one TOA', 'ttl'))
for v in (0.25, 0.5, 0.75, 1.0):
    o.append(f'<path class="grid" d="M{A.x0} {float(A.Y(v)):.1f} H{A.x0 + A.w}"/>')
o.append(A.frame(xticks=[0, 1, 2, 3, 4, 5, 6, 7, 8], yticks=[0, 0.25, 0.5, 0.75, 1], xlab='distance from the fit |u| [σ]', ylab='γ, and the weight in units of 1/σ²'))
u = np.linspace(0, 8, 161)
o.append(f'<path class="s1" d="{A.path(u, gam(u))}"><title>the core probability γ</title></path>')
o.append(f'<path class="s2" d="{A.path(u, wgt(u))}"><title>the weight w σ²</title></path>')
xh = float(A.X(uHalf))
o.append(f'<path class="dash" d="M{xh:.1f} {A.y0} V{A.y0 + A.h}"/>')
o.append(txt(xh + 6, A.y0 + 14, f'γ = ½ at {uHalf:.2f}σ:')); o.append(txt(xh + 6, A.y0 + 28, 'flagged beyond'))
o.append(txt(A.x0 + A.w - 4, float(A.Y(1 / k**2)) - 8, f'weight → 1/k² = 1/{k**2:.0f}', 'sub', 'end'))
# ---- (b) the pull, log-log -------------------------------------------------------------------------------------
lo, hi = np.log10(0.5), np.log10(700)
B = Ax(500, 56, 320, 210, (lo, hi), (0.1, 700), logy=True)
o.append(txt(450, 18, 'b · the pull of one TOA on the fit: weight × distance', 'ttl'))
for v in (1, 10, 100):
    o.append(f'<path class="grid" d="M{B.x0} {float(B.Y(v)):.1f} H{B.x0 + B.w}"/>')
o.append(B.frame(yticks=[0.1, 1, 10, 100], xlab='distance from the fit |u| [σ]', ylab='pull w σ² |u|  (a TOA at 1σ in least squares: 1)'))
for v in (1, 10, 100):
    x = float(B.X(np.log10(v))); o.append(f'<path class="axis" d="M{x:.1f} {B.y0 + B.h} v5"/>')
    o.append(txt(x, B.y0 + B.h + 18, f'{v:g}', 'sub', 'middle'))
ul = np.logspace(lo, hi, 160)
o.append(f'<path class="dash" d="{B.path(np.log10(ul), ul)}"><title>plain weighted least squares: the pull grows as |u|</title></path>')
o.append(f'<path class="s3" d="{B.path(np.log10(ul), ul * wgt(ul))}"><title>the mixture: the pull is |u| / {k**2:.0f} far from the fit</title></path>')
xg = float(B.X(np.log10(uGuard)))
o.append(f'<path class="thin" d="M{xg:.1f} {B.y0 + 30} V{B.y0 + B.h}"/>')
o.append(txt(xg - 5, B.y0 + B.h - 24, f'beyond {uGuard:.0f}σ: γ = 0/0,', 'sub', 'end')); o.append(txt(xg - 5, B.y0 + B.h - 10, 'set to 0', 'sub', 'end'))
o.append(txt(float(B.X(np.log10(22))), float(B.Y(22)) + 4 - 16, 'least squares', 'sub', 'end'))
o.append(txt(float(B.X(np.log10(50))), float(B.Y(50 / k**2)) + 28, f'|u| / {k**2:.0f}'))
for U in (500.0,):
    pv = U * wgt(np.array([U]))[0]
    o.append(f'<circle class="s3f" cx="{float(B.X(np.log10(U))):.1f}" cy="{float(B.Y(pv)):.1f}" r="4.5"><title>a TOA at {U:.0f}σ pulls like one at {pv:.0f}σ in least squares</title></circle>')
    o.append(txt(float(B.X(np.log10(U))) - 2, float(B.Y(pv)) - 10, f'{U:.0f}σ: {pv:.0f}', 'sub', 'middle'))
ly = 328
o.append(f'<path class="s1" d="M60 {ly} h20"/>' + txt(86, ly + 4, 'core probability γ'))
o.append(f'<path class="s2" d="M220 {ly} h20"/>' + txt(246, ly + 4, 'weight w σ²'))
o.append(f'<path class="s3" d="M500 {ly} h20"/>' + txt(526, ly + 4, 'the mixture'))
o.append(f'<path class="dash" d="M640 {ly} h20"/>' + txt(666, ly + 4, 'plain least squares'))
svg = '''<figure class="scroll">
<svg class="wide" viewBox="0 0 860 342" role="img" aria-label="The outlier mixture of navFit. The core probability gamma falls from 1 to 0 between 2 and 5 sigma, and the weight falls from 1 to one sixteenth. The pull of a TOA on the fit follows least squares up to about 3 sigma, drops, and then grows again in proportion to the distance, sixteen times below least squares, without returning to zero">
  ''' + '\n  '.join(o) + f'''
</svg>
<figcaption><b>Figure 10.7.</b> The outlier mixture of Eq. (10.15) for ε<sub>o</sub> = {eps:g} and <var>k</var> = {k:g}. (a) The core probability γ and the
weight of a TOA against its distance from the fit. (b) The pull of one TOA on the fit, its weight times its distance, on logarithmic axes,
against the pull in plain weighted least squares. The vertical line marks {uGuard:.0f}σ, where both exponentials of Eq. (10.15) underflow in double
precision.</figcaption>
</figure>'''
open('navnew_mix.svg', 'w').write(svg)
