import numpy as np
from pathlib import Path
from plotsvg import Ax
# The fit on a simulated run of the fixed panel (navigation.html, Figure 10.6): a year of both beams on B0329+54 at
# 5 m2, the true site 100 km east of the assumed one, a perfect clock (runScenario with beam.on, design point "array5m2",
# 365 days; Claude's run of 10 Dec 2026). The numbers are read from data/scenario/navpanel_fit_365d.txt (local only), which
# .claude/runs/2026-12-10_beam/fit365.m wrote: per day the difference of the two beams' residuals with its error and its
# true value, and navFit's estimate along the determined axis after the first N days with its stated error.
# Left: the day's difference, beam 2 minus beam 1 (Eq. 10.8), averaged in blocks of 15 days, against its true value.
# Right: the estimate along the axis against the number of days, with the fit's stated error, the truth, and the
# predicted error of expNavPanel around the truth (72.2 km at 30 days, falling as 1 / sqrt(N)).
root = Path(__file__).resolve().parents[3]
fit, dif = [], []
for line in open(root / 'data/scenario/navpanel_fit_365d.txt'):
    p = line.split()
    if p and p[0] == 'FIT': fit.append([float(v) for v in p[1:]])
    if p and p[0] == 'DIFF': dif.append([float(v) for v in p[1:]])
fit, dif = np.array(fit), np.array(dif)
N, est, err, tru = fit[:, 0], fit[:, 1], fit[:, 2], fit[:, 3]
day, d, de, dt = dif[:, 0], dif[:, 1], dif[:, 2], dif[:, 3]
print(f'{len(day)} days with both TOAs; difference: mean {d.mean():.1f} us, scatter {d.std(ddof=1):.1f} us, stated {np.sqrt(np.mean(de**2)):.1f} us, '
      f'true {dt.mean():.1f} us; fit after {N[-1]:.0f} d: {est[-1]:.1f} +- {err[-1]:.1f} km for {tru[-1]:.1f} km; axis [{fit[-1, 4]:.3f}, {fit[-1, 5]:.3f}]')

o = []
def txt(x, y, s_, cls='sub', anchor='start'):
    return f'<text class="{cls}" x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}">{s_}</text>'
# ---- left: the daily difference of the two beams' residuals --------------------------------------------------
L = Ax(70, 56, 340, 220, (0, 365), (-300, 500))
o.append(txt(10, 18, 'The day\'s difference: beam 2 minus beam 1', 'ttl'))
for v in (-200, 0, 200, 400):
    o.append(f'<path class="grid" d="M{L.x0} {float(L.Y(v)):.1f} H{L.x0 + L.w}"/>')
o.append(L.frame(xticks=[0, 60, 120, 180, 240, 300, 365], yticks=[-200, 0, 200, 400], xlab='day', ylab='difference of the two residuals [µs]'))
o.append(f'<path class="s2" d="M{L.x0} {float(L.Y(dt.mean())):.1f} H{L.x0 + L.w}" style="stroke-dasharray:6 4"><title>the true difference: {dt.mean():.0f} µs</title></path>')
nb = 15
for b0 in range(0, 365, nb):
    m = (day > b0) & (day <= b0 + nb)
    if m.sum() < 3: continue
    w = 1 / de[m]**2; mu = np.sum(w * d[m]) / np.sum(w); e_ = 1 / np.sqrt(np.sum(w)); X = float(L.X(b0 + nb / 2))
    o.append(f'<path class="err" d="M{X:.1f} {float(L.Y(mu - e_)):.1f} V{float(L.Y(mu + e_)):.1f}"/>')
    o.append(f'<circle class="s1f" cx="{X:.1f}" cy="{float(L.Y(mu)):.1f}" r="4"><title>days {b0 + 1} to {b0 + nb}: {mu:+.0f} ± {e_:.0f} µs</title></circle>')
wAll = 1 / de**2; muAll = np.sum(wAll * d) / np.sum(wAll); eAll = 1 / np.sqrt(np.sum(wAll))
o.append(f'<path class="s1" d="M{L.x0} {float(L.Y(muAll)):.1f} H{L.x0 + L.w}"><title>the mean of all days: {muAll:.0f} ± {eAll:.0f} µs</title></path>')
o.append(txt(L.x0 + 8, L.y0 + L.h - 26, f'mean of all days: {muAll:.0f} ± {eAll:.0f} µs', 'sub'))
o.append(txt(L.x0 + 8, L.y0 + L.h - 10, f'true difference: {dt.mean():.0f} µs', 'sub'))
# ---- right: the estimate along the axis against the number of days ------------------------------------------
P = Ax(510, 56, 310, 220, (0, 365), (-100, 300))
o.append(txt(450, 18, 'The offset along the axis, fitted to the first N days', 'ttl'))
for v in (0, 100, 200):
    o.append(f'<path class="grid" d="M{P.x0} {float(P.Y(v)):.1f} H{P.x0 + P.w}"/>')
o.append(P.frame(xticks=[0, 60, 120, 180, 240, 300, 365], yticks=[-100, 0, 100, 200, 300], xlab='days of passes, N', ylab='offset along the axis [km]'))
band = np.clip(np.concatenate([est + err, (est - err)[::-1]]), -100, 300); dd = np.concatenate([N, N[::-1]])
o.append('<path class="s1band" d="M' + ' L'.join(f'{float(P.X(a)):.1f} {float(P.Y(b)):.1f}' for a, b in zip(dd, band)) + ' Z"/>')
Nc = np.linspace(5, 365, 120); pred = 72.2 * np.sqrt(30 / Nc)
for sgn in (1, -1):
    o.append(f'<path class="thin" stroke-dasharray="2 3" d="{P.path(Nc, tru[-1] + sgn * pred)}"><title>the truth ± the predicted error, 72.2 km · √(30 / N)</title></path>')
o.append(f'<path class="s2" d="M{P.x0} {float(P.Y(tru[-1])):.1f} H{P.x0 + P.w}" style="stroke-dasharray:6 4"><title>the truth along the axis: {tru[-1]:.1f} km</title></path>')
o.append(f'<path class="s1" d="{P.path(N, est)}"><title>the fit to the first N days</title></path>')
for a, b, c_ in zip(N, est, err):
    o.append(f'<circle class="s1f" cx="{float(P.X(a)):.1f}" cy="{float(P.Y(b)):.1f}" r="3.5"><title>{a:.0f} days: {b:.1f} ± {c_:.1f} km</title></circle>')
i30 = int(np.argmin(abs(N - 30)))
o.append(txt(float(P.X(N[-1])) - 4, float(P.Y(est[-1] - err[-1])) + 18, f'{N[-1]:.0f} days: {est[-1]:.0f} ± {err[-1]:.0f} km', 'sub', 'end'))
o.append(txt(float(P.X(N[i30])) + 8, float(P.Y(est[i30] + err[i30])) - 8, f'{N[i30]:.0f} days: {est[i30]:.0f} ± {err[i30]:.0f} km', 'sub', 'start'))
ly = 336
o.append(f'<circle class="s1f" cx="80" cy="{ly}" r="4"/>' + txt(90, ly + 4, 'blocks of 15 days, ±1σ'))
o.append(f'<path class="s1" d="M250 {ly} h20"/>' + txt(276, ly + 4, 'the mean, and the fit with ±1σ'))
o.append(f'<path class="s2" d="M480 {ly} h20" style="stroke-dasharray:6 4"/>' + txt(506, ly + 4, 'the truth'))
o.append(f'<path class="thin" stroke-dasharray="2 3" d="M600 {ly} h20"/>' + txt(626, ly + 4, 'truth ± the predicted error'))
svg = '''<figure class="scroll">
<svg class="wide" viewBox="0 0 860 350" role="img" aria-label="A simulated year of the fixed panel: the daily difference of the two beams' residuals against its true value, and the offset along the determined axis fitted to the first N days, converging on the truth within its stated error">
  ''' + '\n  '.join(o) + f'''
</svg>
<figcaption><b>Figure 10.6.</b> The fit of Eqs. (10.12) to (10.15) on a simulated year of the fixed panel: both beams on B0329+54 at 5 m²,
the true site 100 km east of the assumed one, a perfect clock. Left: the difference of the day's two residuals, Eq. (10.8), in blocks of
15 days, with its mean ({muAll:.0f} ± {eAll:.0f} µs) and its true value ({dt.mean():.0f} µs). Right: the offset along the axis of Eq. (10.9)
fitted to the first <var>N</var> days, with the fit's stated error; after {N[-1]:.0f} days it is {est[-1]:.0f} ± {err[-1]:.0f} km for a
truth of {tru[-1]:.0f} km. The dotted lines are the truth plus and minus the predicted error. Data: <code>runScenario</code> with fixed
beams (Claude's run, 10 Dec 2026).</figcaption>
</figure>'''
open('navnew_fit.svg', 'w').write(svg)
