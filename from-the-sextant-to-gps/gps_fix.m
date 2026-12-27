% Filename: gps_fix.m
% Author: ohmdsp
%
% GPS position and clock error from four satellites, using Newton's method.
% The satellites and measurements are simulated. The receiver is at the
% Washington Monument and its clock is one millisecond fast.
% Works in MATLAB and GNU Octave.
%==============================================================
function gps_fix
c   = 299792.458;                       % Speed of light (km/s)
tru = ecef(38.8895, -77.0353);          % True position (km)

% Direction and height of each satellite in the sky (deg)
az = [ 45 135 225 315];
el = [ 70  30  40  25];
S  = zeros(4,3);
for k = 1:4
  S(k,:) = sat_pos(tru, 38.8895, -77.0353, az(k), el(k));
end

% Measured ranges: distance, plus the clock error, plus a few meters
rho = zeros(4,1);
err = [2; -3; 1; -2]/1000;              % km
for k = 1:4
  rho(k) = norm(S(k,:) - tru) + c*1e-3 + err(k);
end
fprintf('Satellite  distance %9.1f km, measured %9.1f km\n', ...
  [(rho - c*1e-3 - err).'; rho.']);

fprintf('Four unknowns, starting at the center of the Earth\n');
x = zeros(4,1);                         % x, y, z, clock error times c (km)
for n = 1:7
  d = S - repmat(x(1:3).', 4, 1);       % Vectors to the satellites
  r = sqrt(sum(d.^2, 2));
  J = [-d./repmat(r,1,3) ones(4,1)];    % Directions, and one for the clock
  x = x + J\(rho - r - x(4));
  fprintf('  %d  off by %12.4f km   clock error %10.3f us\n', ...
    n, norm(x(1:3).' - tru), x(4)/c*1e6);
end
[lat, lon, h] = geodetic(x(1:3));
fprintf('  lat %.5f  lon %.5f  height %.1f m\n', lat, lon, h*1000);
G = inv(J.'*J);
fprintf('  Error multiplier (PDOP) %.2f\n', sqrt(trace(G(1:3,1:3))));

fprintf('Three satellites, trusting the clock\n');
y = tru.';
for n = 1:10
  d = S(1:3,:) - repmat(y.', 3, 1);
  r = sqrt(sum(d.^2, 2));
  y = y + (-d./repmat(r,1,3))\(rho(1:3) - r);
end
fprintf('  off by %.1f km\n', norm(y.' - tru));
end

function p = ecef(lat, lon)
% Position on the WGS84 Earth at zero height (km)
a = 6378.137;  e2 = 0.00669437999;
N = a/sqrt(1 - e2*sind(lat)^2);
p = [N*cosd(lat)*cosd(lon), N*cosd(lat)*sind(lon), N*(1 - e2)*sind(lat)];
end

function s = sat_pos(p, lat, lon, az, el)
% Point on the GPS orbit radius in a given direction from the receiver
rs = 26560;                             % Radius of the GPS orbits (km)
u = [cosd(lat)*cosd(lon), cosd(lat)*sind(lon), sind(lat)];
e = [-sind(lon), cosd(lon), 0];
n = cross(u, e);
v = cosd(el)*(sind(az)*e + cosd(az)*n) + sind(el)*u;
b = dot(p, v);
s = p + v*(-b + sqrt(b^2 - dot(p,p) + rs^2));
end

function [lat, lon, h] = geodetic(p)
% Latitude, longitude (deg) and height (km) on the WGS84 Earth
a = 6378.137;  e2 = 0.00669437999;
lon = atan2(p(2), p(1))*180/pi;
q = hypot(p(1), p(2));
lat = atan2(p(3), q*(1 - e2))*180/pi;
for k = 1:6
  N = a/sqrt(1 - e2*sind(lat)^2);
  h = q/cosd(lat) - N;
  lat = atan2(p(3), q*(1 - e2*N/(N + h)))*180/pi;
end
end
