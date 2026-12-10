function testBeamGain()
%TESTBEAMGAIN  Unit tests for beamGain (the gain of a fixed beam towards a pulsar as the Earth turns).
%{
Run from the PulsarSimMatlab folder: run('tests/testBeamGain.m'), or runAllTests("testBeamGain").
< 1 s; no files. The truths are spherical trigonometry, written out here independently of the
function's vectors. Site 52 N 5 E, B0329+54 (declination 54.5787 deg), a beam of 4.86 deg.

  1. Culmination: a beam aimed at the point where the pulsar culminates (zenith angle dec - lat,
     due north) has gain 1 at the time the hour angle is 0 (psi < 1e-6 deg), and the pulsar's
     zenith angle and azimuth there are dec - lat and 0.
  2. The zenith angle at 1000 random times against cos(zeta) = sin(lat) sin(dec) + cos(lat) cos(dec)
     cos(H) (1e-9 deg), with H rebuilt from the Earth rotation angle, the longitude and the right
     ascension.
  3. The angle from the beam's axis against the spherical law of cosines between the pulsar at hour
     angle H and at hour angle 0 on its declination circle, cos(psi) = sin^2(dec) + cos^2(dec)
     cos(H) (1e-9 deg); the gain against exp(-4 ln2 (psi / FWHM)^2) (1e-12).
  4. The pass: the gain is 1/2 where psi = FWHM / 2, and the time between the two half-power
     points equals info.passHours = FWHM / (15.041 cos(dec)) within 0.1 % (the small-angle rule;
     the exact value from 3. is used as the truth and both are printed).
  5. A second beam 20 deg from the first, on the pulsar's track: the hour angle at which the pulsar is
     20 deg from its culmination point is acos((cos 20 - sin^2 dec) / cos^2 dec) = 34.87 deg; a beam
     along the pulsar's direction at that hour angle has gain 1 there, and the two passes are
     34.87 / 15.041 h apart.
  6. One sidereal day later (86164.0989 s) the gain repeats (1e-9); after a solar day it does not.
  7. The two ways to give the pointing agree (azDeg and zenDeg against enu, 1e-15); the output has
     the size of t; a site that is not 'fixed', a missing pointing and a FWHM <= 0 are refused with
     their ids.
Errors at the end if any check fails. (10 Dec 2026, risk-register action R1.)
%}

root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(fullfile(root, 'functions'));
fails = {};
lat = 52; lon = 5; fwhm = 4.86;
site = makeTrajectory('fixed', 'Lat', lat, 'Lon', lon);
psr = struct('raDeg', 53.2474, 'decDeg', 54.5787);
dec = psr.decDeg;
tSid = 86400 / 1.00273781191135448;                    % one turn of the Earth rotation angle [s]
rate = 360 / tSid * 3600;                              % hour angle [deg/h]: 15.041
eraDeg = @(t) 360 * mod(0.7790572732640 + 1.00273781191135448 * (t - 69.184) / 86400, 1);
Hof = @(t) mod(eraDeg(t) + lon - psr.raDeg + 180, 360) - 180;
t1 = 9555.5 * 86400;                                   % 2026-03-01 00:00 TT [s since J2000]
tC = t1 + mod(-Hof(t1), 360) / rate * 3600;           % the first culmination after t1
tC = tC - Hof(tC) / rate * 3600;                       % one Newton step: H(tC) = 0 to rounding

% 1. Culmination
b1 = struct('fwhmDeg', fwhm, 'azDeg', 0, 'zenDeg', dec - lat);
[g1, i1] = beamGain(tC, site, psr, b1);
ok1 = abs(i1.hourAngleDeg) < 1e-6 && i1.psiDeg < 1e-6 && abs(g1 - 1) < 1e-12 && ...
    abs(i1.zenithDeg - (dec - lat)) < 1e-6 && min(i1.azDeg, 360 - i1.azDeg) < 1e-4;
fprintf(['1. culmination: hour angle %.1e deg, off the beam''s axis %.1e deg, gain 1 - %.1e, zenith angle ' ...
         '%.4f deg (dec - lat = %.4f): %s\n'], i1.hourAngleDeg, i1.psiDeg, 1 - g1, i1.zenithDeg, dec - lat, passStr(ok1));
if ~ok1, fails{end+1} = 'culmination'; end

% 2. Zenith angle against the textbook formula
rs = RandStream('mt19937ar', 'Seed', 5);
tq = t1 + 30 * 86400 * rand(rs, 1, 1000);
[gq, iq] = beamGain(tq, site, psr, b1);
H = Hof(tq);
zT = acosd(sind(lat) * sind(dec) + cosd(lat) * cosd(dec) * cosd(H));
e2 = max(abs(iq.zenithDeg - zT)); e2h = max(abs(mod(iq.hourAngleDeg - H + 180, 360) - 180));
ok2 = e2 < 1e-9 && e2h < 1e-9;
fprintf('2. zenith angle against sin(lat) sin(dec) + cos(lat) cos(dec) cos(H), 1000 times: %.1e deg; hour angle %.1e deg: %s\n', ...
    e2, e2h, passStr(ok2));
if ~ok2, fails{end+1} = 'zenith angle'; end

% 3. Angle from the axis and the gain
psiT = acosd(min(1, sind(dec)^2 + cosd(dec)^2 * cosd(H)));
e3 = max(abs(iq.psiDeg - psiT)); e3g = max(abs(gq - exp(-4 * log(2) * (psiT / fwhm).^2)));
ok3 = e3 < 1e-9 && e3g < 1e-12;
fprintf('3. angle from the axis against the law of cosines: %.1e deg; gain against the Gaussian: %.1e: %s\n', e3, e3g, passStr(ok3));
if ~ok3, fails{end+1} = 'angle and gain'; end

% 4. The pass between the half-power points
Hh = acosd((cosd(fwhm / 2) - sind(dec)^2) / cosd(dec)^2);      % hour angle where psi = FWHM / 2
[gh, ih] = beamGain(tC + [-1 1] * Hh / rate * 3600, site, psr, b1);
passExact = 2 * Hh / rate;
ok4 = all(abs(gh - 0.5) < 1e-9) && all(abs(ih.psiDeg - fwhm / 2) < 1e-9) && ...
    abs(i1.passHours / passExact - 1) < 1e-3 && abs(i1.driftDegPerHour - rate * cosd(dec)) < 1e-12;
fprintf(['4. half power: gain %.9f and %.9f at psi = FWHM / 2; pass %.4f h exact, %.4f h by FWHM / (%.3f deg/h) ' ...
         '(%.2e apart): %s\n'], gh(1), gh(2), passExact, i1.passHours, i1.driftDegPerHour, i1.passHours / passExact - 1, passStr(ok4));
if ~ok4, fails{end+1} = 'pass length'; end

% 5. A second beam 20 deg along the pulsar's track
H2 = acosd((cosd(20) - sind(dec)^2) / cosd(dec)^2);
t2 = tC + H2 / rate * 3600;
[~, ip] = beamGain(t2, site, psr, b1);                         % where the pulsar is then
b2 = struct('fwhmDeg', fwhm, 'azDeg', ip.azDeg, 'zenDeg', ip.zenithDeg);
[g2, i2] = beamGain([tC t2], site, psr, b2);
sep = acosd([sind(b1.zenDeg) * sind(b1.azDeg), sind(b1.zenDeg) * cosd(b1.azDeg), cosd(b1.zenDeg)] * i2.beamENU);
ok5 = abs(H2 - 34.87) < 0.01 && abs(ip.psiDeg - 20) < 1e-9 && abs(g2(2) - 1) < 1e-12 && ...
    abs(sep - 20) < 1e-9 && abs(i2.psiDeg(1) - 20) < 1e-9 && g2(1) < 1e-15;
fprintf(['5. second beam: the pulsar is 20 deg from its culmination point at H = %.3f deg (%.3f h later); the two ' ...
         'beams are %.6f deg apart; gain 1 - %.1e there, %.1e at culmination: %s\n'], H2, H2 / rate, sep, 1 - g2(2), g2(1), passStr(ok5));
if ~ok5, fails{end+1} = 'second beam'; end

% 6. Sidereal and solar day
tt = tC + linspace(-1800, 1800, 61);
gA = beamGain(tt, site, psr, b1); gB = beamGain(tt + tSid, site, psr, b1); gS = beamGain(tt + 86400, site, psr, b1);
e6 = max(abs(gA - gB)); d6 = max(abs(gA - gS));
ok6 = e6 < 1e-9 && d6 > 0.1;
fprintf('6. one sidereal day later the gain repeats to %.1e; one solar day later it differs by up to %.2f: %s\n', e6, d6, passStr(ok6));
if ~ok6, fails{end+1} = 'sidereal period'; end

% 7. Pointing forms, sizes, refused inputs
bv = struct('fwhmDeg', fwhm, 'enu', 3 * [sind(b2.zenDeg) * sind(b2.azDeg); sind(b2.zenDeg) * cosd(b2.azDeg); cosd(b2.zenDeg)]);
tm = reshape(tq(1:12), 3, 4);
gv = beamGain(tm, site, psr, bv); ga = beamGain(tm, site, psr, b2);
cust = struct('type', 'custom');                           % no local frame: not a fixed site
ids = {errId(@() beamGain(tC, cust, psr, b1)), errId(@() beamGain(tC, site, psr, struct('fwhmDeg', fwhm))), ...
       errId(@() beamGain(tC, site, psr, struct('fwhmDeg', 0, 'azDeg', 0, 'zenDeg', 0)))};
ok7 = isequal(size(gv), [3 4]) && max(abs(gv(:) - ga(:))) < 1e-15 && ...
    isequal(ids, {'beamGain:site', 'beamGain:beam', 'beamGain:beam'});
fprintf('7. pointing as az / zen and as a vector agree to %.1e; size kept %d; refused: %s: %s\n', ...
    max(abs(gv(:) - ga(:))), isequal(size(gv), [3 4]), strjoin(ids, ', '), passStr(ok7));
if ~ok7, fails{end+1} = 'inputs'; end

if isempty(fails)
    fprintf('testBeamGain: ALL PASSED\n');
else
    error('testBeamGain:failed', 'FAILED: %s', strjoin(fails, ', '));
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
