% Filename: tv_satellite_fix.m
% Author: ohmdsp
%
% Position from the elevation angles of two geostationary TV satellites,
% using Newton's method. Assumes a spherical Earth. The angles are simulated
% for the Washington Monument and rounded to 0.1 degree.
% Works in MATLAB and GNU Octave.
%==============================================================
clear all; close all

R   = 6371;                             % Mean radius of the Earth (km)
rs  = 42164;                            % Radius of the satellite orbit (km)
sat = [-119; -61.5];                    % Satellite longitudes (deg)
El  = [27.7; 42.2];                     % Elevation angles (deg)
tru = [38.8895 -77.0353];               % Used only to check the answer

% Distance around the Earth to the point below each satellite (deg)
gam = 90 - El - asind(R/rs*cosd(El));
fprintf('Degrees from the point below each satellite: %.2f %.2f\n', gam);
H = 90 - gam;                           % Same as the angle to a star there

guess = [41 -75; -20 -80];              % Two different starting guesses
for g = 1:2
  lat = guess(g,1);  lon = guess(g,2);
  fprintf('Starting at lat %.0f, lon %.0f\n', lat, lon);
  for n = 1:4
    d  = sat - lon;
    Hc = asind(cosd(lat)*cosd(d));              % Angles at the guess
    Z  = atan2(sind(d), -sind(lat)*cosd(d));    % Direction to each satellite
    step = [cos(Z) sin(Z)]\(H - Hc);            % Degrees north and east
    lon = lon + step(2)/cosd(lat);
    lat = lat + step(1);
    c = sind(lat)*sind(tru(1)) + cosd(lat)*cosd(tru(1))*cosd(lon - tru(2));
    fprintf('  %d  lat %9.4f  lon %9.4f  off by %8.1f km\n', ...
      n, lat, lon, R*acos(min(1,c)));
  end
end
