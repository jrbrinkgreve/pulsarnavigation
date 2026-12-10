function testWeightSubints()
%TESTWEIGHTSUBINTS  Unit tests for weightSubints (a weight per sub-int, for a pass through a beam).
%{
Run from the PulsarSimMatlab folder: run('tests/testWeightSubints.m'), or
runAllTests("testWeightSubints"). ~20 s; no files. Folds from simulateFold: the 10 ms pulsar
(f0 = 100 Hz, FWHM 5 %), one channel, sub-ints of 1 s.

  1. Weights of 1 change nothing: sum, weight, weight2, weightX and prof bit for bit, profTotal to
     1e-12 relative.
  2. Algebra: with random weights, the merged fold has prof = sum(w sum) / sum(w weight),
     weight2 = sum(w^2 weight2) and weightX = sum(w^2 weightX) (1e-12 relative); each sub-int's
     own prof is unchanged; a weight of 0 gives the same merged fold as leaving that sub-int out
     of the formula; a common factor on all weights changes the merged prof by less than 1e-12.
  3. A pass through a Gaussian beam: 41 sub-ints over twice the half-power width, the pulsar's
     flux following the gain g (simulateFold 'FluxScale'), -30 dB at the peak (SNR about 15 per
     pass). 300 passes, each merged with w = g and with w = 1, then foldToTOA:
       - the stated error is honest with the weights: the spread of (TOA - truth) / sigma is
         within 0.85 ... 1.20 (1 +- 3 sigma of a spread from 300 values, plus the known few
         per cent at this SNR), and so is the equal sum's;
       - the weighted SNR over the equal one is sqrt(sum g^2) sqrt(N) / sum g (1.17 here)
         within 5 %, and the measured errors' ratio agrees within 15 %;
       - the weighted TOA has no bias: the mean of z within 3 / sqrt(n).
  4. A wrong length, a negative weight and a NaN are refused.
Errors at the end if any check fails. (10 Dec 2026, risk-register action R1.)
%}

root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(fullfile(root, 'functions'));
fails = {};
f0 = 100; fwhm = 0.05; Bn = 391.6e6; nPer = 100;

% 1. Unit weights
[i1, f1] = simulateFold(f0, -20, 12 * nPer, 'SubintPeriods', nPer, 'Seed', 1, 'Verbose', false);
[fa, ia] = weightSubints(f1, i1, ones(i1.nSub, 1));
e1 = max(abs(fa.profTotal(:) - f1.profTotal(:))) / max(abs(f1.profTotal(:)));
ok1 = isequal(fa.sum, f1.sum) && isequal(fa.weight, f1.weight) && isequal(fa.weight2, f1.weight2) && ...
    isequal(fa.weightX, f1.weightX) && isequal(fa.prof, f1.prof) && e1 < 1e-12 && isequal(ia.subintWeight, ones(i1.nSub, 1));
fprintf('1. weights of 1: sums and weights bit-identical %d, profTotal %.1e relative: %s\n', ...
    isequal(fa.sum, f1.sum) && isequal(fa.weight2, f1.weight2), e1, passStr(ok1));
if ~ok1, fails{end+1} = 'unit weights'; end

% 2. Algebra of the weighted merge
rs = RandStream('mt19937ar', 'Seed', 2);
w = 0.2 + rand(rs, i1.nSub, 1); w(5) = 0;
[fw, iw] = weightSubints(f1, i1, w);
[fm, ~] = mergeSubints(fw, iw, ones(i1.nSub, 1));
wr = reshape(w, 1, []);
S = sum(f1.sum .* wr, 2); W = sum(f1.weight .* wr, 2); W2 = sum(f1.weight2 .* wr.^2, 2); WX = sum(f1.weightX .* wr.^2, 2);
rel = @(a, b) max(abs(a(:) - b(:))) / max(abs(b(:)));
keep = w > 0;
e2 = [rel(fm.prof, S ./ W), rel(fm.weight2, W2), rel(fm.weightX, WX), ...
      rel(fw.prof(:, keep), f1.prof(:, keep))];
S0 = sum(f1.sum(:, keep) .* wr(keep), 2); W0 = sum(f1.weight(:, keep) .* wr(keep), 2);
e2z = rel(fm.prof, S0 ./ W0);
[f3x, i3x] = weightSubints(f1, i1, 7.5 * w); fmx = mergeSubints(f3x, i3x, ones(i1.nSub, 1));
e2c = rel(fmx.prof, fm.prof);
ok2 = all(e2 < 1e-12) && e2z < 1e-12 && e2c < 1e-12 && all(isnan(fw.prof(:, 5)));
fprintf(['2. merged prof, weight2, weightX against the sums: %.1e %.1e %.1e; sub-int profiles unchanged %.1e; a zero ' ...
         'weight = left out %.1e; a common factor %.1e: %s\n'], e2(1), e2(2), e2(3), e2(4), e2z, e2c, passStr(ok2));
if ~ok2, fails{end+1} = 'algebra'; end

% 3. A pass through a Gaussian beam
nSub = 41; x = linspace(-1, 1, nSub).';                % in units of the half-power width
g = exp(-4 * log(2) * x.^2);
nP = 300; dphi = 0.013;
zW = NaN(nP, 1); zE = zW; sW = zW; sE = zW; qW = zW; qE = zW;
for k = 1:nP
    [ik, fk] = simulateFold(f0, -30, nSub * nPer, 'SubintPeriods', nPer, 'FluxScale', g, ...
        'PhaseOffset', dphi, 'Seed', 1000 + k, 'Verbose', false);
    [fg, ig] = weightSubints(fk, ik, g);
    [fMw, iMw] = mergeSubints(fg, ig, ones(nSub, 1));
    [fMe, iMe] = mergeSubints(fk, ik, ones(nSub, 1));
    tw = foldToTOA(fMw, iMw, fwhm, Bn, 'Verbose', false);
    te = foldToTOA(fMe, iMe, fwhm, Bn, 'Verbose', false);
    truth = fMw.subint.tRef + dphi / f0;
    if tw.valid, zW(k) = (tw.toa - truth) / tw.toaErr; sW(k) = tw.toaErr; qW(k) = tw.snr; end
    if te.valid, zE(k) = (te.toa - truth) / te.toaErr; sE(k) = te.toaErr; qE(k) = te.snr; end
end
vW = isfinite(zW); vE = isfinite(zE);
R = sqrt(sum(g.^2)) * sqrt(nSub) / sum(g);            % predicted SNR ratio, weighted over equal
snrR = mean(qW(vW)) / mean(qE(vE));
errR = std(zE(vE) .* sE(vE)) / std(zW(vW) .* sW(vW));  % measured errors: equal over weighted
ok3 = mean(vW) > 0.99 && std(zW(vW)) > 0.85 && std(zW(vW)) < 1.20 && std(zE(vE)) > 0.85 && std(zE(vE)) < 1.20 && ...
    abs(snrR / R - 1) < 0.05 && abs(errR / R - 1) < 0.15 && abs(mean(zW(vW))) < 3 / sqrt(nnz(vW));
fprintf(['3. %d passes, SNR %.1f weighted, %.1f equal: spread of (TOA - truth)/sigma %.3f weighted, %.3f equal; ' ...
         'SNR ratio %.3f and error ratio %.3f against sqrt(sum g^2) sqrt(N) / sum g = %.3f; mean z %+.3f: %s\n'], ...
    nP, mean(qW(vW)), mean(qE(vE)), std(zW(vW)), std(zE(vE)), snrR, errR, R, mean(zW(vW)), passStr(ok3));
if ~ok3, fails{end+1} = 'pass through a beam'; end

% 4. Refused inputs
ids = {errId(@() weightSubints(f1, i1, ones(3, 1))), errId(@() weightSubints(f1, i1, -ones(i1.nSub, 1))), ...
       errId(@() weightSubints(f1, i1, NaN(i1.nSub, 1)))};
ok4 = strcmp(ids{1}, 'weightSubints:weights') && ~isempty(ids{2}) && ~isempty(ids{3});
fprintf('4. refused: %s: %s\n', strjoin(ids, ', '), passStr(ok4));
if ~ok4, fails{end+1} = 'inputs'; end

if isempty(fails)
    fprintf('testWeightSubints: ALL PASSED\n');
else
    error('testWeightSubints:failed', 'FAILED: %s', strjoin(fails, ', '));
end
end

function id = errId(f)
id = '';
try
    f();
catch err
    id = err.identifier;
end
end

function s = passStr(p)
if p, s = 'PASS'; else, s = 'FAIL'; end
end
