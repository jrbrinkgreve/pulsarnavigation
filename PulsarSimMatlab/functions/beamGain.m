function [g, info] = beamGain(t, site, psr, beam, opts)
%BEAMGAIN  Power gain of a fixed beam towards a pulsar as the Earth turns (truth and observer side).
%{
A panel that does not move has beams that are fixed to the ground. The sky turns over them, so a
pulsar drifts through a beam once per sidereal day: the gain towards it rises, peaks and falls
within minutes to an hour. This function gives that gain at any time, for one beam.

  g = beamGain(t, site, psr, beam)
  [g, info] = beamGain(t, site, psr, beam, 'DeltaT', 69.184)

The geometry. The pulsar's direction in the Earth-fixed frame turns with the Earth rotation angle
theta(t) (as delayModel and navFit: UT1 = TT - DeltaT):
  n_E = R_z(theta)' n,   n = [cos(dec) cos(ra); cos(dec) sin(ra); sin(dec)].
In the site's local frame (east, north, up: site.enu) it is n_L = E' n_E. The beam points along a
fixed unit vector b in that frame; the angle between them is psi = acos(b . n_L). The gain is a
Gaussian main lobe of half-power width FWHM:
  g = exp(-4 ln2 (psi / FWHM)^2),
1 on the beam's axis and 1/2 at psi = FWHM / 2. Sidelobes are left out: a uniformly lit square
aperture has its first ones 13 dB down, where a pulsar gives nothing.

The pulsar's local hour angle is H = theta + lon - ra (0 at culmination, growing by 15.04 deg per
hour), and its zenith angle zeta follows cos(zeta) = sin(lat) sin(dec) + cos(lat) cos(dec) cos(H),
with lat the geodetic latitude (the direction of 'up'). Near the beam's axis the pulsar moves by
15.04 deg cos(dec) per hour on the sky, so a pass lasts FWHM / (15.04 cos(dec)) hours between the
half-power points.

Who uses it. The simulator's truth: the pulsar's flux in each sub-int is its flux times g at the
TRUE site with the beam as it really points. The observer: the expected g at the ASSUMED site with
the nominal pointing, to weight the sub-ints of a pass. Both follow from the ephemeris and the
receiver's settings; no ground truth passes to the observer.

Left out: precession and nutation (the pulsar's direction is taken in the J2000 frame, as in
navFit's rows: 0.37 deg in 2026, small against a beam of several degrees but not against a pointing
survey); refraction; the beam's change with frequency (FWHM goes as 1/f: one value for the band).

Inputs:
  t     times [s since J2000, TT], any size
  site  makeTrajectory('fixed', ...) struct: the site (field enu: its own east, north, up; a
        site built with 'OffsetENU' carries the frame of the moved point, and the hour angle
        below is taken at its own longitude)
  psr   struct with raDeg, decDeg [deg]
  beam  struct: fwhmDeg (half-power width [deg]), and the pointing as either
          azDeg, zenDeg  azimuth from north through east and zenith angle [deg], or
          enu            a 3-vector in the local east-north-up frame (normalized here)

Name-value options:
  'DeltaT'  TT - UT1 [s] (default 69.184, as delayModel)

Outputs:
  g     power gain towards the pulsar, 0 ... 1, the size of t
  info  struct: psiDeg (angle between the beam's axis and the pulsar), hourAngleDeg (local hour
        angle, -180 ... 180), zenithDeg (the pulsar's zenith angle), azDeg (its azimuth), each the
        size of t; beamENU (the unit vector used), fwhmDeg, driftDegPerHour (15.04 cos(dec)),
        passHours (FWHM / drift: between the half-power points for a pass through the axis).

(10 Dec 2026, risk-register action R1: the first step of the fixed-beam pass.)
%}

arguments
    t double
    site struct
    psr struct
    beam struct
    opts.DeltaT (1,1) double = 69.184
end

if ~isfield(site, 'enu') || ~isfield(site, 'type') || ~strcmp(site.type, 'fixed')
    error('beamGain:site', 'site must be a makeTrajectory(''fixed'', ...) struct.');
end
if ~isfield(beam, 'fwhmDeg') || ~isscalar(beam.fwhmDeg) || ~(beam.fwhmDeg > 0)
    error('beamGain:beam', 'beam.fwhmDeg must be a positive number [deg].');
end
if isfield(beam, 'enu') && ~isempty(beam.enu)
    b = beam.enu(:);
    if numel(b) ~= 3 || ~(norm(b) > 0), error('beamGain:beam', 'beam.enu must be a non-zero 3-vector.'); end
    b = b / norm(b);
elseif isfield(beam, 'azDeg') && isfield(beam, 'zenDeg')
    b = [sind(beam.zenDeg) * sind(beam.azDeg); sind(beam.zenDeg) * cosd(beam.azDeg); cosd(beam.zenDeg)];
else
    error('beamGain:beam', 'Give the pointing as beam.azDeg and beam.zenDeg, or as beam.enu.');
end

% the pulsar in the Earth-fixed frame, then in the site's east-north-up frame
sz = size(t); t = t(:).';
th = 2*pi * mod(0.7790572732640 + 1.00273781191135448 * (t - opts.DeltaT) / 86400, 1);   % as delayModel
n = [cosd(psr.decDeg) * cosd(psr.raDeg); cosd(psr.decDeg) * sind(psr.raDeg); sind(psr.decDeg)];
nE = [ cos(th) * n(1) + sin(th) * n(2);                 % R_z(theta)' n, [3 x N]
      -sin(th) * n(1) + cos(th) * n(2);
       repmat(n(3), 1, numel(t))];
nL = site.enu.' * nE;                                   % east, north, up components

cpsi = max(-1, min(1, b.' * nL));
% the angle from the cross product as well: acos alone loses digits near the beam's axis
spsi = vecnorm(cross(repmat(b, 1, numel(t)), nL, 1), 2, 1);
psi = atan2d(spsi, cpsi);
g = exp(-4 * log(2) * (psi / beam.fwhmDeg).^2);
g = reshape(g, sz);

if nargout > 1
    drift = 360 * 1.00273781191135448 / 24 * cosd(psr.decDeg);      % [deg/h] on the sky
    lonDeg = atan2d(-site.enu(1, 1), site.enu(2, 1));               % the site's own longitude, from its east vector
    H = mod(rad2deg(th) + lonDeg - psr.raDeg + 180, 360) - 180;
    info = struct('psiDeg', reshape(psi, sz), 'hourAngleDeg', reshape(H, sz), ...
        'zenithDeg', reshape(acosd(max(-1, min(1, nL(3, :)))), sz), ...
        'azDeg', reshape(mod(atan2d(nL(1, :), nL(2, :)), 360), sz), ...
        'beamENU', b, 'fwhmDeg', beam.fwhmDeg, 'driftDegPerHour', drift, ...
        'passHours', beam.fwhmDeg / drift);
end
end
