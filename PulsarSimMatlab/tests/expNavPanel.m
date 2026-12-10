%{
EXPNAVPANEL - What position can a fixed panel give? A planning study with navFit 'Predict' and beamGain

Experiment, not a unit test; no simulation and no noise draws. For the panel of 10 Dec 2026 (5 m^2,
70 K, about 150 MHz, two fixed beams 20 deg apart) at 52 N 5 E it builds the TOA schedule of
B0329+54 that each configuration would give - one TOA per pass through a beam - and asks navFit
for the errors of the fit ('Predict': the covariance, Gaussian errors, a perfect clock).

The pass. beamGain gives the gain g(t) of a beam towards the pulsar. A sub-int's SNR goes as g, and
the SNR of sub-ints weighted by g adds in squares, so
  SNR_pass = K sqrt( integral g^2 dt ),   t_TOA = integral g^2 t dt / integral g^2 dt,
with K the SNR per sqrt(hour) at the beam's peak. K and the TOA error are scaled from the one pass
that was simulated (24 Nov, 3 m^2: SNR 11.5 and 459 us for a window worth 0.5445 h at the peak):
K = 11.5 / sqrt(0.5445) x (A / 3 m^2), sigma_TOA = 459 us x 11.5 / SNR_pass. So every number below
is a prediction on a scaled sensitivity, not a simulated result.

Configurations (the panel's normal is tilted onto the pulsar's culmination point; the second beam
lies on the pulsar's track, 20 deg further along it):
  one     beam 1 only
  two     both beams (hour angles 0 and +34.9 deg), 30, 100 and 365 days
  turned  both beams, the panel turned 180 deg about its normal halfway (the second beam then
          sees the pulsar 34.9 deg before culmination): three hour angles
  steps   a what-if: one beam on a mount that is set to five hour angles a day (-60 ... +60 deg),
          a drift pass at each
  track   a what-if: the pulsar followed whenever it is above 20 deg elevation, one TOA per SNR 7
Printed per configuration: the TOAs, and from the fit with "self" (one unknown constant per
pulsar) the two principal axes of the east / radial covariance; where both are determined also
east, radial and north = radial / sin(lat) (the known height). Then three sensitivities of the
two-beam case, noise-free: a delay between the two beams' paths, a daily line in the clock, and
the fit with the constant known ("calibrated") and the height known.

One or two hour angles leave the fit rank-deficient, and a singular matrix has no usable inverse.
So every schedule gets four extra TOAs with an error of 1 s, at hour angles -90, 45, 90 and 180
deg: a prior of about 5e5 km that only keeps the matrix invertible. An axis whose error comes out
above 1e4 km is reported as not determined; the determined axis is unchanged by it (its weight is
1e-7 of a real TOA's).

Run from the PulsarSimMatlab folder: run('tests/expNavPanel.m'). ~10 s. (10 Dec 2026; the
geometry study for the new navigation page, logs/2026-12-10_navigation-outline.md.)
%}

scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, '..', 'functions'));
warnState = warning('off', 'MATLAB:nearlySingularMatrix'); warning('off', 'MATLAB:singularMatrix');
cleanup = onCleanup(@() warning(warnState));

% ---- the panel and the pulsar -----------------------------------------------------------------
lat = 52; lon = 5;
site = makeTrajectory('fixed', 'Lat', lat, 'Lon', lon);
psr  = struct('raDeg', 53.2474, 'decDeg', 54.5787);    % B0329+54
Aeff = 5;                                              % [m^2] (Jasper, 10 Dec 2026)
fwhm = 0.886 * (299792458 / 1.4e9) / sqrt(Aeff) * 180 / pi;   % a uniformly lit square aperture: 4.86 deg
Ksnr = 11.5 / sqrt(0.5445) * (Aeff / 3);               % SNR per sqrt(hour) at the beam's peak (scaled)
sigSnr = 459e-6 * 11.5;                                % sigma_TOA x SNR [s] (from the simulated pass)
tSid = 86400 / 1.00273781191135448; rate = 360 / tSid * 3600;   % [s], [deg/h]
t0 = 9555.5 * 86400;                                   % 2026-03-01 00:00 TT [s since J2000]

[~, i0] = beamGain(t0, site, psr, struct('fwhmDeg', fwhm, 'azDeg', 0, 'zenDeg', 0));
tC = t0 + mod(-i0.hourAngleDeg, 360) / rate * 3600;    % the first culmination after t0
H2 = acosd((cosd(20) - sind(psr.decDeg)^2) / cosd(psr.decDeg)^2);   % 20 deg along the track: 34.87 deg
beamAt = @(H) pointAt(tC + H / rate * 3600, site, psr, fwhm);       % a beam on the track at hour angle H
fprintf('expNavPanel: %g m^2, beam %.2f deg, K = %.1f per sqrt(h); second beam at H = %.2f deg (%.2f h after culmination)\n', ...
    Aeff, fwhm, Ksnr, H2, H2 / rate);

% ---- one pass through a beam --------------------------------------------------------------------
P1 = onePass(tC, beamAt(0), site, psr, Ksnr, sigSnr, rate);
P2 = onePass(tC + H2 / rate * 3600, beamAt(H2), site, psr, Ksnr, sigSnr, rate);
fprintf(['PANEL pass, beam 1: %.1f min between half-power points, worth %.3f h at the peak, SNR %.1f, TOA %.0f us; ' ...
         'beam 2 (gain x cos 20 deg): SNR %.1f, TOA %.0f us\n'], 60 * P1.passHours, P1.effHours, P1.snr, 1e6 * P1.sigma, ...
    P2.snr * cosd(20), 1e6 * P2.sigma / cosd(20));
s1 = P1.sigma; s2 = P2.sigma / cosd(20);               % the second beam: 20 deg off the panel's normal

% ---- the configurations --------------------------------------------------------------------------
cfg = struct('name', {}, 'H', {}, 'sig', {}, 'days', {});
cfg(end+1) = struct('name', "one beam, 30 d", 'H', {{0}}, 'sig', {{s1}}, 'days', {{1:30}});
for nd = [30 100 365]
    cfg(end+1) = struct('name', sprintf("two beams, %d d", nd), 'H', {{0, H2}}, 'sig', {{s1, s2}}, 'days', {{1:nd, 1:nd}}); %#ok<SAGROW>
end
for nd = [60 200 365]
    h = floor(nd / 2);
    cfg(end+1) = struct('name', sprintf("panel turned halfway, %d d", nd), 'H', {{0, H2, -H2}}, 'sig', {{s1, s2, s2}}, ...
        'days', {{1:nd, 1:h, h + 1:nd}}); %#ok<SAGROW>
end
Hs = -60:30:60;
cfg(end+1) = struct('name', "five hour angles a day (a mount), 30 d", 'H', {num2cell(Hs)}, 'sig', {repmat({s1}, 1, 5)}, ...
    'days', {repmat({1:30}, 1, 5)});

fprintf('\n%-40s %5s | %-44s | %s\n', 'configuration', 'TOAs', 'best axis [east, radial]: error', 'both axes: east / radial / north (height known)');
res = struct('name', {}, 'axis', {}, 'err', {}, 'east', {}, 'radial', {}, 'north', {});
for c = cfg
    [t, s] = schedule(c, tC, tSid, rate);
    res(end+1) = report(c.name, t, s, psr, site, lat); %#ok<SAGROW>
end

% the pulsar followed (a what-if): one TOA per SNR 7 while it is above 20 deg elevation
tTOA = (7 / Ksnr)^2 * 3600;                            % [s] of data per TOA at the peak gain
cH = (sind(20) - sind(lat) * sind(psr.decDeg)) / (cosd(lat) * cosd(psr.decDeg));
Hmax = 180; if cH > -1, Hmax = acosd(cH); end          % hour angle at 20 deg elevation
nPer = floor(2 * Hmax / rate * 3600 / tTOA);
tDay = ((1:nPer) - (nPer + 1) / 2) * tTOA;
t = reshape(tC + (0:29).' * tSid + tDay, 1, []);
res(end+1) = report(sprintf("followed above 20 deg (%.1f h a day), 30 d", 2 * Hmax / rate), [t, tC + [-90 45 90 180] / rate * 3600], ...
    [repmat(sigSnr / 7, size(t)), ones(1, 4)], psr, site, lat);

% ---- sensitivities of the two-beam case (noise-free fits) -----------------------------------------
fprintf('\n');
for nd = [30 100 365]
    c = cfg(find([cfg.name] == sprintf("two beams, %d d", nd), 1));
    [t, s, kb] = schedule(c, tC, tSid, rate);
    toa = struct('t', t, 'sigma', s, 'r', zeros(size(t)));
    f0 = navFit(toa, psr, site, 'Robust', false);
    [v, e0] = bestAxis(f0);
    % a delay d12 between the two beams' paths: 1 us added to every TOA of beam 2
    f1 = navFit(setfield(toa, 'r', 1e-6 * (kb == 2)), psr, site, 'Robust', false); %#ok<SFLD>
    d12 = v.' * [f1.east; f1.radial] / 1e3;
    % a daily (solar-day) line of 1 us in the clock, at four phases
    bl = zeros(1, 4);
    for j = 1:4
        fl = navFit(setfield(toa, 'r', 1e-6 * sin(2 * pi * (t - min(t)) / 86400 + (j - 1) * pi / 2)), psr, site, 'Robust', false); %#ok<SFLD>
        bl(j) = v.' * [fl.east; fl.radial] / 1e3;
    end
    fprintf(['PANEL two beams, %3d d: axis error %.1f km; a path delay between the beams moves the estimate by %+.2f km per us; ' ...
             'a daily clock line by up to %.2f km per us (phases 0/90/180/270 deg: %s)\n'], nd, e0 / 1e3, d12, max(abs(bl)), mat2str(round(bl, 2)));
end

% the constant known ("calibrated": the pulsar's phase and the clock's offset known), height known
for nm = ["one beam, 30 d", "two beams, 30 d", "two beams, 365 d"]
    c = cfg(find([cfg.name] == nm, 1));
    [t, s] = schedule(c, tC, tSid, rate);
    fc = navFit(struct('t', t, 'sigma', s), psr, site, 'Start', "calibrated", 'Predict', true);
    C = fc.covENU;                                     % east, north, up
    Ch = C(1:2, 1:2) - C(1:2, 3) * C(3, 1:2) / C(3, 3);     % the same with up = 0 known
    [V, D] = eig((Ch + Ch.') / 2); [dd, ii] = sort(diag(D)); vb = V(:, ii(1)); if vb(1) < 0, vb = -vb; end
    oth = sprintf('%.0f km', sqrt(max(dd(2), 0)) / 1e3); if sqrt(max(dd(2), 0)) > 1e7, oth = 'not determined'; end
    fprintf('PANEL constant known, height known, %-18s: best axis [east %.2f, north %.2f] %.1f km, the other %s\n', ...
        nm, vb(1), vb(2), sqrt(dd(1)) / 1e3, oth);
end
fprintf('\nexpNavPanel: done\n');

% ======================================================================
%  Local functions
% ======================================================================
function b = pointAt(t, site, psr, fwhm)
% A beam whose axis is where the pulsar is at time t.
[~, i] = beamGain(t, site, psr, struct('fwhmDeg', fwhm, 'azDeg', 0, 'zenDeg', 0));
b = struct('fwhmDeg', fwhm, 'azDeg', i.azDeg, 'zenDeg', i.zenithDeg);
end

function P = onePass(tMid, beam, site, psr, Ksnr, sigSnr, rate) %#ok<INUSD>
% The pass through a beam around tMid: 10 s steps over +-3 half-power widths.
[~, i] = beamGain(tMid, site, psr, beam);
T = i.passHours * 3600;
tt = tMid + (-3 * T:10:3 * T);
g = beamGain(tt, site, psr, beam);
eff = sum(g.^2) * 10 / 3600;                           % integral of g^2 [h]
P = struct('passHours', i.passHours, 'effHours', eff, 'snr', Ksnr * sqrt(eff), ...
    'sigma', sigSnr / (Ksnr * sqrt(eff)), 'tTOA', sum(g.^2 .* tt) / sum(g.^2));
end

function [t, s, kb] = schedule(c, tC, tSid, rate)
% One TOA per pass: beam j at hour angle c.H{j} on the days c.days{j}; kb the beam's number.
t = []; s = []; kb = [];
for j = 1:numel(c.H)
    tj = tC + (c.days{j} - 1) * tSid + c.H{j} / rate * 3600;
    t = [t, tj]; s = [s, repmat(c.sig{j}, size(tj))]; kb = [kb, repmat(j, size(tj))]; %#ok<AGROW>
end
tr = tC + [-90 45 90 180] / rate * 3600;                 % the weak prior (header): four hour angles, 1 s
t = [t, tr]; s = [s, ones(1, 4)]; kb = [kb, zeros(1, 4)];
[t, o] = sort(t); s = s(o); kb = kb(o);
end

function [v, e] = bestAxis(fit)
% The better-determined principal axis of the east / radial covariance, and its error [m].
[V, D] = eig((fit.covEq + fit.covEq.') / 2);
[dd, ii] = sort(diag(D)); v = V(:, ii(1)); if v(1) < 0, v = -v; end
e = sqrt(dd(1));
end

function R = report(name, t, s, psr, site, lat)
% navFit 'Predict' with "self": the two axes, and east / radial / north where both are determined.
R = struct('name', name, 'axis', [NaN; NaN], 'err', NaN, 'east', NaN, 'radial', NaN, 'north', NaN);
f = navFit(struct('t', t, 'sigma', s), psr, site, 'Predict', true);
C = (f.covEq + f.covEq.') / 2;
nT = numel(t) - 4;                                       % without the four TOAs of the weak prior
[V, D] = eig(C); [dd, ii] = sort(diag(D)); v = V(:, ii(1)); if v(1) < 0, v = -v; end
R.axis = v; R.err = sqrt(dd(1));
if sqrt(dd(1)) > 1e7                                    % above 1e4 km: neither axis is determined
    fprintf('%-40s %5d | %-44s | %s\n', name, nT, 'no position: no axis is determined', '-');
    R.err = NaN; return
elseif sqrt(dd(2)) > 1e7                               % the second axis is not determined
    fprintf('%-40s %5d | [%+.3f, %+.3f]: %6.1f km %17s | %s\n', name, nT, v(1), v(2), R.err / 1e3, '', 'the other axis is not determined');
    return
end
R.east = f.eastErr; R.radial = f.radialErr; R.north = f.radialErr / sind(lat);
fprintf('%-40s %5d | [%+.3f, %+.3f]: %6.1f km %17s | %.1f / %.1f / %.1f km\n', name, nT, v(1), v(2), R.err / 1e3, '', ...
    R.east / 1e3, R.radial / 1e3, R.north / 1e3);
end
