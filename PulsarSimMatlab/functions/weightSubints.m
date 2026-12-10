function [foldW, infoW] = weightSubints(fold, info_fold, w)
%WEIGHTSUBINTS  Give each sub-integration of a fold a weight, exactly (observer side).
%{
When the pulsar's strength changes from one sub-int to the next in a way the observer can
predict - a fixed beam that the pulsar drifts through (beamGain) - adding the sub-ints equally is
not the best sum: the weak ones add their full noise and little signal. The best linear sum
weights each sub-int by its expected signal over its noise variance. The noise is the same in every
sub-int, so the weight is the expected gain itself, w_j = g_j.

A fold stores sums, so a weight is a scaling of the stored sums. For sub-int j:
  sum     -> w_j   sum        (the summed power)
  weight  -> w_j   weight     (the summed data weights: prof = sum ./ weight is unchanged)
  weight2 -> w_j^2 weight2    (the sum of squared weights: the variance of sum goes as w_j^2)
  weightX -> w_j^2 weightX    (the same for the covariance between neighbouring phase bins)
A sub-int's own profile and its error bar do not change. After mergeSubints the merged profile is
  prof = sum_j w_j sum_j / sum_j w_j weight_j,
and its noise model var(prof) = m^2 / (Bnoise BinDt) x weight2 / weight^2 holds with the merged
weight2 = sum_j w_j^2 weight2_j: the stated error bar stays exact. (m is the mean power level, the
same in every sub-int for a weak pulsar; the pulsar's own noise, which follows the gain, is left
at the merged level, as everywhere at these signal levels.)

  [foldW, infoW] = weightSubints(fold, info_fold, w)
  [foldM, infoM] = mergeSubints(foldW, infoW, group)      % then merge as usual

What it buys. With gains g_j and equal noise, the merged SNR is proportional to
sum(w g) / sqrt(sum(w^2)): sqrt(sum(g^2)) for w = g, against sum(g) / sqrt(N) for equal weights.
For a Gaussian beam the weighted sum over the whole pass is 7 % above the equal sum between the
half-power points, and 17 % above the equal sum over twice that window, because equal weights then
take in sub-ints that hold almost no signal.

The time a merged TOA refers to. mergeSubints puts the reference time at the middle turn of the
group. The fitted arrival time is an average of the sub-ints' offsets with weights w_j g_j (w_j
times the signal they hold), so with w = g it belongs to the time sum(g^2 t) / sum(g^2). For a
constant offset the two agree; for an offset that changes through the pass the caller uses the
weighted time (runScenario does, for the residual's truth and the fit's row).

Inputs:
  fold, info_fold  from foldProfile or simulateFold (one or more channels)
  w                [nSub x 1] weight of each sub-int, >= 0 and finite (0 removes the sub-int
                   from any sum; a common factor changes nothing after merging)

Outputs:
  foldW  the fold with sum, weight, weight2 and weightX scaled as above; prof unchanged (NaN
         where the weight is 0); profTotal recomputed as the weighted total; subint unchanged
  infoW  info_fold with subintWeight = w

(10 Dec 2026, risk-register action R1: the pass through a fixed beam.)
%}

arguments
    fold      struct
    info_fold struct
    w         double {mustBeVector, mustBeNonnegative, mustBeFinite}
end

nSub = size(fold.weight, 2);
w = w(:);
if numel(w) ~= nSub
    error('weightSubints:weights', 'w must have one value per sub-int (%d).', nSub);
end
wr = reshape(w, 1, nSub);                              % along dimension 2 of every field

foldW = fold;
foldW.sum     = fold.sum     .* wr;
foldW.weight  = fold.weight  .* wr;
foldW.weight2 = fold.weight2 .* wr.^2;
foldW.weightX = fold.weightX .* wr.^2;
nChan = size(fold.sum, 3);
wFull = repmat(foldW.weight, 1, 1, nChan / size(foldW.weight, 3));
foldW.prof = fold.prof;
foldW.prof(wFull == 0) = NaN;
N = size(fold.sum, 1);
wTot = reshape(sum(foldW.weight, 2), N, []);
foldW.profTotal = reshape(sum(foldW.sum, 2), N, nChan) ./ wTot;
foldW.profTotal(repmat(wTot == 0, 1, nChan / size(wTot, 2))) = NaN;

infoW = info_fold;
infoW.subintWeight = w;
end
