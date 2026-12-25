function [Az, El, rho] = gps_azel(theta_e, phi_e, t, alm)
% GPS_AZEL  Look angles from an observer to a GPS satellite.
%
%   [Az, El, rho] = gps_azel(theta_e, phi_e, t, alm)
%
% Inputs:
%   theta_e -   Observer latitude in degrees, north positive  (eg. 39.0)
%   phi_e   -   Observer longitude in degrees, EAST positive  (eg. -77.0)
%   t       -   GPS time of week in seconds, in the same week as the almanac
%   alm     -   Almanac structure (optional, see example below)
%
% Outputs:
%   Az  -   Satellite azimuth in degrees, clockwise from true north (0-360)
%   El  -   Satellite elevation in degrees (negative = below the horizon)
%   rho -   Range from observer to satellite in meters
%
% Called with no inputs, it runs the example below. Works in MATLAB and Octave.
%
% Assumes a spherical Earth and a two-body orbit with the almanac nodal rate.
% This is suitable for antenna pointing, not for precise positioning.
%
% Look angle equations follow Satellite Communication Systems, 2nd ed.,
% M. Richharia.
%
% Author: drohm - kickview
%-------------------------------------------------------------------------

%-Example observer and time
if nargin < 1, theta_e = 39.0;   end    % latitude (deg, north positive)
if nargin < 2, phi_e   = -77.0;  end    % longitude (deg, east positive)
if nargin < 3, t       = 547200; end    % GPS time of week (s)

%-Example orbital parameters: week 801 almanac for PRN-01
if nargin < 4
    alm.e         = 0.3765106201e-2;    % eccentricity
    alm.toa       = 503808;             % time of applicability (s)
    alm.i         = 0.9617064849;       % orbital inclination (rad)
    alm.Omega_dot = -0.7817468486e-8;   % rate of right ascension (rad/s)
    alm.sqrta     = 5153.614258;        % square root of semi-major axis (m^1/2)
    alm.Omega0    = 0.7017688714;       % right ascension at week start (rad)
    alm.omega     = 0.434909394;        % argument of perigee (rad)
    alm.M0        = 0.4480223834;       % mean anomaly at toa (rad)
end

%-Constants
R       = 6378137;              % equatorial radius of the Earth (m) - WGS84
mu      = 3.986005e14;          % gravitational parameter (m^3/s^2) - GPS value
omega_E = 7.2921151467e-5;      % rotation rate of the Earth (rad/s)

%-Step 1: Position in the orbital plane
a  = alm.sqrta^2;               % semi-major axis (m)
e  = alm.e;
n  = sqrt(mu/a^3);              % mean motion (rad/s)
dt = t - alm.toa;               % time since almanac reference time (s)
M  = alm.M0 + n*dt;             % mean anomaly (rad)

% Solve Kepler's equation M = E - e*sin(E) with Newton's method
E = M;
for k = 1:20
    dE = (E - e*sin(E) - M)/(1 - e*cos(E));
    E  = E - dE;
    if abs(dE) < 1e-12, break; end
end

x0 = a*(cos(E) - e);
y0 = a*sqrt(1 - e^2)*sin(E);
r  = sqrt(x0^2 + y0^2);

%-Step 2: Transform to the geocentric equatorial coordinate system
w   = alm.omega;                        % argument of perigee
Om  = alm.Omega0 + alm.Omega_dot*dt;    % right ascension of ascending node
inc = alm.i;                            % inclination

Px = cos(w)*cos(Om) - sin(w)*sin(Om)*cos(inc);
Py = cos(w)*sin(Om) + sin(w)*cos(Om)*cos(inc);
Pz = sin(w)*sin(inc);
Qx = -sin(w)*cos(Om) - cos(w)*sin(Om)*cos(inc);
Qy = -sin(w)*sin(Om) + cos(w)*cos(Om)*cos(inc);
Qz = cos(w)*sin(inc);

x = Px*x0 + Qx*y0;
y = Py*x0 + Qy*y0;
z = Pz*x0 + Qz*y0;

%-Satellite right ascension, declination and longitude (all in degrees)
alpha = atan2(y, x)*180/pi;
delta = atan2(z, sqrt(x^2 + y^2))*180/pi;

% Almanac right ascension is measured from Greenwich at the start of the GPS
% week, so subtract the rotation of the Earth since then to get longitude.
phi_s  = alpha - omega_E*t*180/pi;
phi_se = phi_s - phi_e;

%-Elevation and azimuth
eta_s = asind( sind(delta)*sind(theta_e) ...
    + cosd(delta)*cosd(theta_e)*cosd(phi_se) );
El = atan2(sind(eta_s) - R/r, cosd(eta_s))*180/pi;

% atan2 selects the correct quadrant in both hemispheres
Az = atan2( sind(phi_se)*cosd(delta), ...
    cosd(theta_e)*sind(delta) - sind(theta_e)*cosd(delta)*cosd(phi_se) );
Az = mod(Az*180/pi, 360);

%-Range from observer to satellite
rho = sqrt(r^2 - R^2*cosd(El)^2) - R*sind(El);

if nargout == 0
    fprintf('Azimuth:   %8.2f deg\n', Az);
    fprintf('Elevation: %8.2f deg\n', El);
    fprintf('Range:     %8.0f km\n', rho/1e3);
    clear Az El rho
end
end
