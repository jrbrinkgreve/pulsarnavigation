import numpy as np
from plotsvg import Ax
# Where the weight of a profile bin comes from, and what the weights do (toa.html, Figure 8.5).
# (a) A flow diagram of the code path: the channel filter -> powerCovariance (Bnoise, V, X) and the RFI mask ->
#     blankingWeights (W, V, X per time bin) -> foldProfile (weight, weight2, weightX); the level from the data (the
#     fitted model power m = a_c + b s_c T); estimateTOA: var(prof) = m^2/(Bnoise*binDt) * weight2/weight^2, w = 1/var.
# (b) A computed toy example of that formula: three channels with the same pulse (amplitude b = 1 in units of the clean
#     level, Gaussian of FWHM 0.08 turns), noise drawn with the variance of the formula. A: clean (level 1). B: level 3
#     (leftover RFI) -> variance x 9. C: level 1, valid fraction W = 0.3 in phase 0.40-0.62 -> variance x 1/W there (a
#     phase bin of n time bins has weight = n W and weight2 ~ (2/3) n W, so weight2/weight^2 ~ 1/W). sigma0 = 0.2 is
#     the rms of a clean bin (a toy value, far brighter than the design point, so that the pulse is visible). The
#     fourth row is the weighted mean of the three, baselines removed. Not a pipeline run.
# (c) A second computed example for the step from many channels to one fit: 32 equal clean channels, each with the
#     pulse at the true shift 0.12 turns and a matched-filter SNR of 1.3. Per channel the weighted correlation with the
#     template, C_c(tau) = sum_j w (p_cj - mean) T(phi_j - tau), in units of its own noise rms; and N(tau)/sqrt(Dn) of
#     all 32 (equal weights, so it is their sum over sqrt(32)). Expected peak 1.3 sqrt(32) = 7.4. Not a pipeline run.
rng = np.random.default_rng(5)
N = 128
ph = (np.arange(N) + 0.5) / N
sg = 0.08 / 2.3548
T = np.exp(-0.5 * ((ph - 0.5) / sg) ** 2)
b, s0 = 1.0, 0.2
lev = np.array([1.0, 3.0, 1.0])
W = np.ones((3, N)); blank = (ph > 0.40) & (ph < 0.62); W[2, blank] = 0.3
var = (lev[:, None] ** 2) / W                        # relative to a clean bin
w = 1 / var
prof = b * T[None, :] + s0 * np.sqrt(var) * rng.standard_normal((3, N))   # baseline removed
comb = (w * prof).sum(0) / w.sum(0)
# SNR of the amplitude: weighted fit of all three, the equal-weight sum, one clean channel
def info(wc):
    Tb = (wc * T).sum() / wc.sum()
    return (wc * (T - Tb) ** 2).sum()
snrOpt = b * np.sqrt(sum(info(w[c]) for c in range(3))) / s0
snrOne = b * np.sqrt(info(w[0])) / s0
cT = T - T.mean()
snrEq = 3 * b * (cT ** 2).sum() / np.sqrt((cT ** 2 * var.sum(0)).sum()) / s0
print(f'SNR of the amplitude: weighted {snrOpt:.1f}, equal sum {snrEq:.1f}, one clean channel {snrOne:.1f}; '
      f'weighted / equal {snrOpt / snrEq:.2f}, weighted / one clean {snrOpt / snrOne:.2f}')
print('rms of the combined profile off pulse / clean bin:', 1 / np.sqrt(w[:, 0].sum()))

o = ['<defs>\n    <marker id="ar-wf" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">\n'
     '      <path class="ah" d="M0 0 L10 5 L0 10 z"/>\n    </marker>\n  </defs>']
def box(cls, x, y, wd, h, lines):
    """lines: (class, text) centred, first at y + 22, then 16 px apart"""
    s = [f'<rect class="box {cls}" x="{x}" y="{y}" width="{wd}" height="{h}" rx="7"/>']
    for i, (c, t) in enumerate(lines):
        s.append(f'<text class="{c}" x="{x + wd / 2:.1f}" y="{y + 22 + 16 * i}" text-anchor="middle">{t}</text>')
    return '\n  '.join(s)
def arrow(d, cls='line'):
    return f'<path class="{cls}" marker-end="url(#ar-wf)" d="{d}"/>'

# ---- (a) the flow -------------------------------------------------------------------------------
o.append('<text class="ttl" x="10" y="16">a · where each number in the weight comes from</text>')
o.append(box('proc', 10, 30, 260, 52, [('ttl', 'the channel filter'), ('sub', 'known: band-edge taper, time bin')]))
o.append(box('proc', 290, 30, 260, 52, [('ttl', 'the RFI mask'), ('sub', 'this observation: the blanked samples')]))
o.append(box('rx', 590, 30, 260, 52, [('ttl', 'the receiver and the sky'), ('sub', 'noise power × gain, leftover RFI')]))
o.append(box('proc', 10, 112, 260, 66, [('fn', 'powerCovariance'), ('sub', 'noise bandwidth B ≈ 3 MHz;'),
                                        ('sub', 'V = 0.888, X(1) = 0.046 (relative)')]))
o.append(box('proc', 290, 112, 260, 66, [('fn', 'blankingWeights'), ('sub', 'per time bin: the valid fraction W,'),
                                         ('sub', 'and V, X(L) as changed by a blank')]))
o.append(box('rx', 590, 112, 260, 66, [('ttl', 'the level of the profile'), ('sub', 'm = a + b·s·T: the channel’s baseline a,'),
                                       ('sub', 'plus the pulse; read from the data')]))
o.append(box('proc', 150, 208, 400, 66, [('fn', 'foldProfile'), ('sub', 'per phase bin: weight W (the data it holds), weight2 W2'),
                                         ('sub', '(how its noise adds up), weightX (noise shared with neighbours)')]))
o.append(arrow('M140 82 V110')); o.append(arrow('M420 82 V110')); o.append(arrow('M720 82 V110'))
o.append(arrow('M80 178 V322'))                                  # Bnoise, binDt -> radiometer factor
o.append('<text class="sub" x="88" y="250">B, Δt</text>')
o.append(arrow('M210 178 V206')); o.append('<text class="sub" x="218" y="197">V, X(L)</text>')
o.append(arrow('M420 178 V206'))
o.append(arrow('M350 274 V322'))                                 # fold -> fold factor
o.append(arrow('M720 178 V322'))                                 # level -> level factor
o.append('<rect class="box val" x="10" y="296" width="790" height="100" rx="7"/>')
o.append('<text class="lbl" x="24" y="314">variance of one profile bin (channel c, phase bin j) = the product of three factors</text>')
for x, wd, f, l1, l2 in [(20, 150, '1 / (B · Δt)', 'the radiometer factor:', 'from the channel filter'),
                         (240, 220, 'W2 / W²', 'the fold factor: from the', 'mask and the assignment'),
                         (620, 170, 'm²', 'the level, squared:', 'from the data')]:
    o.append(f'<rect class="box" x="{x}" y="324" width="{wd}" height="28" rx="5"/>')
    o.append(f'<text class="fn" x="{x + wd / 2:.1f}" y="343" text-anchor="middle">{f}</text>')
    o.append(f'<text class="sub" x="{x + wd / 2:.1f}" y="368" text-anchor="middle">{l1}</text>')
    o.append(f'<text class="sub" x="{x + wd / 2:.1f}" y="383" text-anchor="middle">{l2}</text>')
o.append('<text class="fn" x="205" y="343" text-anchor="middle">×</text>')
o.append('<text class="fn" x="540" y="343" text-anchor="middle">×</text>')
o.append(box('proc', 10, 426, 200, 52, [('ttl', 'weight w = 1 / variance'), ('sub', 'one per channel and phase bin')]))
o.append(box('proc', 240, 426, 380, 52, [('fn', "estimateTOA 'optimal'"),
                                         ('sub', 'min Σ w · [prof − a − b·s·T(φ − τ)]² over all channels and bins')]))
o.append(box('val', 650, 426, 200, 52, [('ttl', 'τ (the TOA), b, a'), ('sub', 'one shift, one amplitude')]))
o.append(arrow('M110 396 V424')); o.append(arrow('M210 452 H238')); o.append(arrow('M620 452 H648'))
o.append(arrow('M830 426 V180', 'dash'))
o.append('<text class="sub" x="846" y="302" text-anchor="middle" transform="rotate(-90 846 302)">iterate: new level, new weights</text>')

# ---- (b) three channels in one fit --------------------------------------------------------------------
yb = 520
o.append(f'<text class="ttl" x="10" y="{yb}">b · what the weights do: three channels with the same pulse (computed example)</text>')
rows = [('channel A · clean', prof[0], w[0], 'level 1 → variance 1 → weight 1'),
        ('channel B · leftover RFI raises the level to 3', prof[1], w[1], 'level 3 → variance 9 → weight 1/9'),
        ('channel C · 70 % of the data blanked around the pulse', prof[2], w[2], 'valid fraction 0.3 → variance 3.3 → weight 0.3 there'),
        ('all three, weighted: Σ w · prof / Σ w', comb, w.sum(0) / w.sum(0).max(), 'weights add: 2.1 clean bins off the pulse, 1.4 on it')]
for i, (lab, y, wt, note) in enumerate(rows):
    top = yb + 14 + 112 * i
    A = Ax(70, top + 18, 420, 64, (0, 1), (-1.7, 2.0))
    o.append(f'<text class="lbl" x="70" y="{top + 10}">{lab}</text>')
    if i == 2:
        x0, x1 = float(A.X(0.40)), float(A.X(0.62))
        o.append(f'<rect class="fillfg" x="{x0:.1f}" y="{A.y0}" width="{x1 - x0:.1f}" height="{A.h}"/>')
    o.append(A.frame(xticks=[0, 0.5, 1] if i == 3 else [], yticks=[0, 1], xlab='pulse phase [turns]' if i == 3 else ''))
    o.append(f'<path class="thin" d="{A.path(ph, y)}"/>')
    o.append(f'<path class="s1" d="{A.path(ph, b * T)}"/>')
    # weight strip: darker = more weight (runs of equal weight merged)
    ys = top + 86 if i < 3 else top + 120
    j0 = 0
    for j in range(1, N + 1):
        if j == N or abs(wt[j] - wt[j0]) > 1e-9:
            xa, xb = float(A.X(j0 / N)), float(A.X(j / N))
            o.append(f'<rect class="heat" x="{xa:.1f}" y="{ys}" width="{xb - xa:.1f}" height="9" opacity="{max(wt[j0], 0.04):.2f}"/>')
            j0 = j
    o.append(f'<rect class="frame" x="70" y="{ys}" width="420" height="9"/>')
    o.append(f'<text class="sub" x="62" y="{ys + 9}" text-anchor="end">weight</text>')
    o.append(f'<text class="sub" x="506" y="{top + 52}">{note}</text>')
o.append(f'<path class="thin" d="M506 {yb + 474} h24"/><text class="sub" x="536" y="{yb + 478}">the profile, baseline removed</text>')
o.append(f'<path class="s1" d="M506 {yb + 492} h24"/><text class="sub" x="536" y="{yb + 496}">the pulse b·T it holds</text>')

# ---- (c) from many channels to one fit: the weighted correlations add -----------------------------------
rng2 = np.random.default_rng(11)
K, snr1, tau0 = 32, 1.3, 0.12
G = lambda x: np.exp(-0.5 * (((x + 0.5) % 1 - 0.5) / sg) ** 2)
sh = (np.arange(256) / 256) - 0.5                      # trial shifts [turns]
Gs = np.array([G(ph - t) for t in sh]); Gs = Gs - Gs.mean(1, keepdims=True)   # [shift x bin], baseline removed
nrm = np.sqrt((Gs ** 2).sum(1))
bc = snr1 / np.sqrt(((G(ph) - G(ph).mean()) ** 2).sum())   # amplitude for SNR 1.3 per channel at unit noise
pc = bc * G(ph - tau0)[None, :] + rng2.standard_normal((K, N))
Cc = (Gs @ (pc - pc.mean(1, keepdims=True)).T).T / nrm[None, :]   # [channel x shift], unit noise variance
F = Cc.sum(0) / np.sqrt(K)
iPk = int(np.argmax(F))
nOwn = int(np.sum(np.abs(((sh[np.argmax(Cc, 1)] - tau0 + 0.5) % 1) - 0.5) < 0.02))
print(f'(c) sum of {K} channels: peak {F.max():.1f} at shift {sh[iPk]:+.3f} (true {tau0}); expected {snr1 * np.sqrt(K):.1f}; '
      f'channels whose own highest point lies within 0.02 turns of the truth: {nOwn} of {K}')
yc = yb + 14 + 112 * 3 + 186
o.append(f'<text class="ttl" x="10" y="{yc}">c · from many channels to one fit: the weighted correlations add (a second example, 32 channels)</text>')
xT = lambda A: float(A.X(tau0))
for i in range(4):
    top = yc + 18 + 54 * i
    A = Ax(70, top, 330, 44, (-0.5, 0.5), (-3.6, 3.6))
    o.append(f'<path class="grid" d="M70 {float(A.Y(0)):.1f} H400"/>')
    o.append(f'<path class="thin" d="{A.path(sh, Cc[i])}"/>')
    o.append(f'<text class="sub" x="62" y="{top + 26}" text-anchor="end">channel {i + 1}</text>')
    if i == 3:
        o.append(A.frame(xticks=[-0.5, 0, 0.5], xlab='trial shift τ [turns]', left=False))
o.append(f'<path class="dash" d="M{xT(A):.1f} {yc + 18} V{yc + 18 + 54 * 3 + 44}"/>')
o.append(f'<text class="sub" x="235" y="{yc + 18 + 54 * 4 + 40}" text-anchor="middle">… and 28 more: each curve is its channel’s C(τ), in units of its noise</text>')
o.append(arrow(f'M408 {yc + 124} H488'))
o.append(f'<text class="sub" x="448" y="{yc + 116}" text-anchor="middle">add all 32</text>')
B = Ax(500, yc + 38, 330, 176, (-0.5, 0.5), (-3.5, 9))
o.append(B.frame(xticks=[-0.5, 0, 0.5], yticks=[0, 5], xlab='trial shift τ [turns]', ylab='N(τ) / √D of all 32 channels, in units of its noise'))
o.append(f'<path class="grid" d="M500 {float(B.Y(0)):.1f} H830"/>')
o.append(f'<path class="dash" d="M{float(B.X(tau0)):.1f} {B.y0} V{B.y0 + B.h}"/>')
o.append(f'<path class="s1" d="{B.path(sh, F)}"/>')
o.append(f'<text class="sub" x="{float(B.X(tau0)) + 8:.1f}" y="{B.y0 + B.h - 8}">the true shift</text>')
o.append(f'<text class="sub" x="{float(B.X(tau0)) + 8:.1f}" y="{float(B.Y(F.max())) + 4:.1f}">peak {F.max():.1f}, at the pulse</text>')

H = yc + 18 + 54 * 4 + 56
svg = f'''<figure class="scroll">
<svg class="wide" viewBox="0 0 860 {H}" role="img" aria-label="Where the weight of a profile bin comes from: the channel filter gives the noise bandwidth and the noise coefficients, the RFI mask gives the data weights, the fold carries both to the phase bins, and the data give the level; their product is the variance, and the weight is its inverse. Below, three channels with the same pulse and their weights, and the weighted combination. Last, the correlations of four single channels with the template, which show no clear peak, and the sum over 32 channels, which peaks at the true shift">
  ''' + '\n  '.join(o) + f'''
</svg>
<figcaption><b>Figure 8.5.</b> (a) The three sources of a bin's variance and the code that carries them. Green: computed by the
processing from what the observer knows or measures. Purple: set by the receiver and the sky, and read from the profile. The dashed arrow is
the iteration of the fit. (b) A computed example with three channels and one pulse (a toy brightness, so that the pulse shows). Grey line:
the profile with noise drawn at the variance of panel a. Blue: the pulse. Strip: the weight of each bin, darker for more. The weighted fit
reaches an SNR of {snrOpt:.1f}, against {snrEq:.1f} for the equal-weight sum and {snrOne:.1f} for the clean channel alone. (c) A second
computed example: 32 equal channels, each holding the pulse at an SNR of {snr1:g}. Left: the weighted correlation of four of them with the
template, against the trial shift. Right: all 32 added. Dashed: the true shift. In {nOwn} of the 32 channels the highest point of the
channel's own curve lies at the pulse; the sum peaks there at {F.max():.1f}.</figcaption>
</figure>'''
open('weightflow.svg', 'w').write(svg)
