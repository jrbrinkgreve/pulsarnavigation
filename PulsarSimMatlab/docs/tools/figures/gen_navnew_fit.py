import numpy as np
import scipy.io as sio
from pathlib import Path
from plotsvg import Ax
# The fit on a simulated run (navigation_new.html, Figure 10.6): navFit's "self" model fitted to B0329+54's simulated TOAs
# of a site 100 km east of the assumed one (runScenario motion run of 23 Nov 2026, Claude's run: the array's design point
# "array3m2", about 3 m2, with the pulsar FOLLOWED through its pass - the what-if of a tracking mount, not the fixed panel -
# and a perfect clock; local only: data/scenario/scenario_B0329_array3m2_clean_100d_motion_perfect.mat, needs scipy).
# The fit is a port of navFit.m without a clock: the rows averaged over each TOA's sub-ints (toa.tSub, Eq. 10.14 with
# equal weights), the unknowns dX, dY and one constant (Eq. 10.12), and the outlier mixture with eps = 0.02, k = 4
# iterated to 1e-9 of the error (Eqs. 10.13, 10.15). navFit itself gave 91.2 +- 5.1 km east and +5.0 +- 6.5 km radial
# after 100 days (expNavFit, 23 Nov 2026): the port prints the same numbers.
# Left: the residuals minus the fitted constant, averaged in bins of hour angle, with the fitted and the true signal.
# Right: the east component fitted to the first N days (the content of gen_navfit.py, now with the mixture).
root = Path(__file__).resolve().parents[3]
R = sio.loadmat(root / 'data/scenario/scenario_B0329_array3m2_clean_100d_motion_perfect.mat', squeeze_me=True, struct_as_record=False)['R']
G = [g for g in np.atleast_1d(R.groups) if g.good]
t = np.array([g.tAbs for g in G]); r = np.array([g.resid for g in G]); s = np.array([g.sigma for g in G])
c = 299792458.0; lon = np.radians(5)
ra, dec = np.radians(R.motionTruth.psr.raDeg), np.radians(R.motionTruth.psr.decDeg)
n = np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
era = lambda tt: 2 * np.pi * np.mod(0.7790572732640 + 1.00273781191135448 * (np.asarray(tt, float) - 69.184) / 86400, 1)
cT = np.array([np.mean(np.cos(era(np.atleast_1d(g.tSub)))) for g in G])     # the rotation, averaged over the sub-ints
sT = np.array([np.mean(np.sin(era(np.atleast_1d(g.tSub)))) for g in G])
tm = np.array([np.mean(np.atleast_1d(g.tSub)) for g in G])
A = np.column_stack([-(cT * n[0] + sT * n[1]) / c, -(-sT * n[0] + cT * n[1]) / c, np.ones_like(t)])
Q = np.array([[-np.sin(lon), np.cos(lon)], [np.cos(lon), np.sin(lon)]])      # rows: east, radial in terms of dX, dY

def navfit(A, r, s, eps=0.02, k=4.0, maxIter=50):
    """navFit.m's robust fit (no clock): returns p, cov, gamma, w."""
    sc = 1 / np.sqrt(np.sum(A**2, axis=0)); As = A * sc
    def wls(w):
        C = np.linalg.inv(As.T @ (As * w[:, None]))
        return C @ (As.T @ (w * r)), C
    w = 1 / s**2; p, C = wls(w); gamma = np.ones_like(r)
    for _ in range(maxIter):
        u = (r - As @ p) / s
        with np.errstate(all='ignore'):
            core = (1 - eps) * np.exp(-u**2 / 2); wide = eps / k * np.exp(-u**2 / (2 * k**2)); gamma = core / (core + wide)
        gamma[~np.isfinite(gamma)] = 0
        w = gamma / s**2 + (1 - gamma) / (k * s)**2
        pNew, C = wls(w)
        step = np.max(np.abs(pNew - p) / np.sqrt(np.diag(C))); p = pNew
        if step < 1e-9: break
    return sc * p, np.outer(sc, sc) * C, gamma, w

day = (t - t[0]) / 86400
days = np.arange(1, 101); est = []; err = []
for N in days:
    m = day < N
    p, C, _, _ = navfit(A[m], r[m], s[m])
    est.append((Q @ p[:2])[0] / 1e3); err.append(np.sqrt((Q @ C[:2, :2] @ Q.T)[0, 0]) / 1e3)
est, err = np.array(est), np.array(err)
p, C, gamma, w = navfit(A, r, s)
eq = Q @ p[:2] / 1e3; eqErr = np.sqrt(np.diag(Q @ C[:2, :2] @ Q.T)) / 1e3
print(f'{len(t)} good TOAs, median sigma {np.median(s) * 1e6:.0f} us; 100 days: east {eq[0]:.1f} +- {eqErr[0]:.1f} km, radial {eq[1]:+.1f} +- '
      f'{eqErr[1]:.1f} km, constant {p[2] * 1e6:.0f} us; {np.sum(gamma < 0.5)} TOAs flagged ({100 * np.mean(gamma < 0.5):.2f} %); '
      f'30 days: east {est[29]:.1f} +- {err[29]:.1f} km')

o = []
def txt(x, y, s_, cls='sub', anchor='start'):
    return f'<text class="{cls}" x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}">{s_}</text>'
# ---- left: the residuals by hour angle, the fitted and the true signal -------------------------------------
H = np.degrees(np.mod(era(tm) + lon - ra + np.pi, 2 * np.pi) - np.pi)
aEq = np.cos(dec) / c * 1e9                                          # us per km
sig = lambda Hd, e, rho: aEq * (e * np.sin(np.radians(Hd)) - rho * np.cos(np.radians(Hd)))     # Eq. (10.2), e and rho in km
L = Ax(70, 56, 340, 220, (-180, 180), (-260, 260))
o.append(txt(10, 18, f'All {len(t)} TOAs of 100 days, by hour angle', 'ttl'))
o.append(f'<path class="grid" d="M{L.x0} {float(L.Y(0)):.1f} H{L.x0 + L.w}"/>')
o.append(L.frame(xticks=[-180, -90, 0, 90, 180], yticks=[-200, -100, 0, 100, 200], xlab='hour angle H of the pulsar', ylab='mean residual − constant [µs]', xfmt='{:g}°'))
Hc = np.linspace(-180, 180, 121)
o.append(f'<path class="s2" d="{L.path(Hc, sig(Hc, 100, 0))}" style="stroke-dasharray:6 4"><title>the true offset, 100 km east</title></path>')
o.append(f'<path class="s1" d="{L.path(Hc, sig(Hc, eq[0], eq[1]))}"><title>the fitted offset: {eq[0]:.1f} km east, {eq[1]:+.1f} km radial</title></path>')
rc = (r - p[2]) * 1e6
for b0 in range(-180, 180, 30):
    m = (H >= b0) & (H < b0 + 30)
    if m.sum() < 3: continue
    mu = np.sum(w[m] * rc[m]) / np.sum(w[m]); e_ = 1e6 / np.sqrt(np.sum(w[m])); X = float(L.X(b0 + 15))
    o.append(f'<path class="err" d="M{X:.1f} {float(L.Y(mu - e_)):.1f} V{float(L.Y(mu + e_)):.1f}"/>')
    o.append(f'<circle class="s1f" cx="{X:.1f}" cy="{float(L.Y(mu)):.1f}" r="4.5"><title>{m.sum()} TOAs, H from {b0}° to {b0 + 30}°: {mu:+.0f} ± {e_:.0f} µs</title></circle>')
# ---- right: the east component against the number of days ---------------------------------------------------
P = Ax(510, 56, 310, 220, (0, 100), (0, 225))
o.append(txt(450, 18, 'The east component fitted to the first N days', 'ttl'))
for v in (50, 100, 150, 200):
    o.append(f'<path class="grid" d="M{P.x0} {float(P.Y(v)):.1f} H{P.x0 + P.w}"/>')
o.append(P.frame(xticks=[0, 20, 40, 60, 80, 100], yticks=[0, 50, 100, 150, 200], xlab='days of TOAs, N', ylab='east component [km]'))
band = np.concatenate([est + err, (est - err)[::-1]]); dd = np.concatenate([days, days[::-1]])
band = np.clip(band, 0, 225)
o.append('<path class="s1band" d="M' + ' L'.join(f'{float(P.X(a)):.1f} {float(P.Y(b)):.1f}' for a, b in zip(dd, band)) + ' Z"/>')
o.append(f'<path class="s2" d="M{P.x0} {float(P.Y(100)):.1f} H{P.x0 + P.w}" style="stroke-dasharray:6 4"><title>the true offset, 100 km east</title></path>')
o.append(f'<path class="s1" d="{P.path(days, est)}"><title>the fit to the first N days</title></path>')
for N in (30, 100):
    x, y = float(P.X(N)), float(P.Y(est[N - 1]))
    o.append(f'<circle class="s1f" cx="{x:.1f}" cy="{y:.1f}" r="4.5"><title>{N} days: {est[N - 1]:.1f} ± {err[N - 1]:.1f} km</title></circle>')
    o.append(txt(x - (0 if N < 100 else 6), float(P.Y(est[N - 1] - err[N - 1])) + 26, f'{N} days: {est[N - 1]:.1f} ± {err[N - 1]:.1f} km', 'sub', 'middle' if N < 100 else 'end'))
ly = 336
o.append(f'<circle class="s1f" cx="80" cy="{ly}" r="4.5"/>' + txt(90, ly + 4, 'TOAs in 30° bins, ±1σ'))
o.append(f'<path class="s1" d="M250 {ly} h20"/>' + txt(276, ly + 4, 'the fit, with ±1σ on the right'))
o.append(f'<path class="s2" d="M480 {ly} h20" style="stroke-dasharray:6 4"/>' + txt(506, ly + 4, 'the truth: 100 km east'))
svg = '''<figure class="scroll">
<svg class="wide" viewBox="0 0 860 350" role="img" aria-label="Simulated TOA residuals of B0329+54 averaged by hour angle, with the fitted daily sine and the true one of a site 100 km east; and the east component of the fit against the number of days, converging on 100 km">
  ''' + '\n  '.join(o) + f'''
</svg>
<figcaption><b>Figure 10.6.</b> The fit of Eqs. (10.12) to (10.15) on a simulated run: B0329+54, the true site 100 km east of the assumed one, a
perfect clock, the pulsar followed through its pass by a receiver of about 3 m² (not the fixed panel). Left: the {len(t)} TOAs of 100 days
minus the fitted constant, averaged in 30° bins of hour angle, with the fitted signal ({eq[0]:.1f} ± {eqErr[0]:.1f} km east,
{eq[1]:+.1f} ± {eqErr[1]:.1f} km radial) and the true one. Right: the east component fitted to the first <var>N</var> days, with its error.
Data: <code>runScenario</code>'s 100-day motion run (Claude's run, 23 Nov 2026).</figcaption>
</figure>'''
open('navnew_fit.svg', 'w').write(svg)
