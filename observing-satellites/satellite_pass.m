% Filename: satellite_pass.m
% Author: ohmdsp
%
% Predicts when you can see a satellite: where it is in the sky, whether
% it is in sunlight, whether your sky is dark, and about how bright it is.
% Works in MATLAB and GNU Octave.
%
% The orbit is an ellipse that slowly turns because the Earth is not round.
% This is good to about a degree for a few days after the orbit data was
% measured. Get new data from https://celestrak.org before you go outside.
%==============================================================
clear all; close all

%%%%% Orbit data (two line elements) and a standard magnitude %%%%%
name  = 'ISS';
line1 = '1 25544U 98067A   25289.52506873  .00011658  00000+0  21824-3 0  9992';
line2 = '2 25544  51.6331  65.7261 0004216 297.7924  62.2637 15.49156388533985';
mstd  = -1.8;               % Magnitude at 1000 km when half lit

%%%%% Observer: Chamberlin Observatory, Denver, Colorado %%%%%
lat = 39.676;  lon = -104.953;  h = 1.64;   % Degrees, degrees east, km
zone  = -6;                 % Local time minus UTC (hours)
start = [2025 10 17];       % First day to search (UTC)
days  = 5;
step  = 5;                  % Seconds

%%%%% Constants %%%%%
mu = 398600.4418;           % Earth's gravity (km^3/s^2)
Re = 6378.137;              % Earth's radius at the equator (km)
J2 = 1.08263e-3;            % How much the Earth bulges

%%%%% Read the orbit data %%%%%
yr   = 2000 + str2double(line1(19:20));
jd0  = 367*yr - floor(7*yr/4) + 30 + 1721013.5 + str2double(line1(21:32));  % Epoch
drag = str2double(line1(34:43));            % Orbits per day^2
inc  = str2double(line2(9:16));             % Inclination
Om0  = str2double(line2(18:25));            % Where it crosses the equator
e    = str2double(['0.' line2(27:33)]);     % Eccentricity
w0   = str2double(line2(35:42));            % Direction of the low point
M0   = str2double(line2(44:51));            % Where it is on the orbit
n    = str2double(line2(53:63));            % Orbits per day

%%%%% Size of the orbit, and how fast it turns (degrees per day) %%%%%
a   = (mu/(2*pi*n/86400)^2)^(1/3);
k   = 1.5*J2*(Re/(a*(1 - e^2)))^2*n*360;
dOm = -k*cosd(inc);
dw  = k*(2 - 2.5*sind(inc)^2);

%%%%% Times %%%%%
yy = start(1);  mm = start(2);  dd = start(3);
jd = 367*yy - floor(7*(yy + floor((mm + 9)/12))/4) + floor(275*mm/9) ...
     + dd + 1721013.5 + (0:step:days*86400)/86400;
t  = jd - jd0;              % Days since the orbit data

%%%%% Position on the ellipse (Kepler's equation, Newton's method) %%%%%
M = (M0 + 360*(n*t + drag*t.^2))*pi/180;
E = M;
for i = 1:10
  E = E - (E - e*sin(E) - M)./(1 - e*cos(E));
end
x0 = a*(cos(E) - e);  y0 = a*sqrt(1 - e^2)*sin(E);

%%%%% Turn the ellipse into place around the Earth %%%%%
w = w0 + dw*t;  Om = Om0 + dOm*t;
u = x0.*cosd(w) - y0.*sind(w);
v = x0.*sind(w) + y0.*cosd(w);
r = [u.*cosd(Om) - v.*cosd(inc).*sind(Om)
     u.*sind(Om) + v.*cosd(inc).*cosd(Om)
     v.*sind(inc)];

%%%%% The observer turns with the Earth %%%%%
gha = 280.46061837 + 360.98564736629*(jd - 2451545);    % GHA of Aries
lst = gha + lon;
f = 1/298.257;  c = 1/sqrt(cosd(lat)^2 + (1 - f)^2*sind(lat)^2);
o = [(Re*c + h)*cosd(lat)*cosd(lst)
     (Re*c + h)*cosd(lat)*sind(lst)
     (Re*c*(1 - f)^2 + h)*sind(lat)*ones(size(t))];
east  = [-sind(lst); cosd(lst); zeros(size(t))];
north = [-sind(lat)*cosd(lst); -sind(lat)*sind(lst); cosd(lat)*ones(size(t))];
up    = [ cosd(lat)*cosd(lst);  cosd(lat)*sind(lst); sind(lat)*ones(size(t))];

%%%%% Azimuth, elevation, and distance %%%%%
d    = r - o;
dist = sqrt(sum(d.^2, 1));
el   = asind(sum(d.*up, 1)./dist);
az   = mod(atan2(sum(d.*east, 1), sum(d.*north, 1))*180/pi, 360);

%%%%% The Sun %%%%%
D   = jd - 2451545;
g   = 357.529 + 0.98560028*D;
lam = 280.459 + 0.98564736*D + 1.915*sind(g) + 0.020*sind(2*g);
s   = [cosd(lam); cosd(23.437)*sind(lam); sind(23.437)*sind(lam)];
sunel = asind(sum(s.*up, 1));

%%%%% Is the satellite in the Earth's shadow? %%%%%
along  = sum(r.*s, 1);
across = sqrt(sum(r.^2, 1) - along.^2);
lit    = along > 0 | across > Re;

%%%%% How bright? %%%%%
B   = acos(-sum(d.*s, 1)./dist);          % Angle from the Sun to you
mag = mstd + 5*log10(dist/1000) - 2.5*log10(sin(B) + (pi - B).*cos(B));

%%%%% List the passes above 20 degrees %%%%%
see = el > 10 & lit & sunel < -6;
i1  = find(diff([0 see]) == 1);  i2 = find(diff([see 0]) == -1);
fprintf('%s: orbit is %.0f km high and turns %.1f degrees west per day\n\n', name, a - Re, -dOm);
fprintf('    Date          Start           Highest           End        Mag\n');
clock = @(j) mod(floor((jd(j) + 0.5 + zone/24)*86400 + 0.5), 86400);
hms   = @(j) sprintf('%02d:%02d:%02d', floor(clock(j)/3600), floor(mod(clock(j), 3600)/60), mod(clock(j), 60));
dirs  = {'N','NE','E','SE','S','SW','W','NW'};
way   = @(j) dirs{mod(round(az(j)/45), 8) + 1};
for q = 1:length(i1)
  j = i1(q):i2(q);
  [top, m] = max(el(j));  m = j(m);
  if top < 20 || length(j)*step < 30, continue; end
  day = datestr(floor(jd(m) + 0.5 + zone/24) - 1721059 + 0, 'mmm dd');
  note = '';
  if el(i1(q)) > 11 && ~lit(max(i1(q) - 1, 1)), note = '  comes out of the shadow'; end
  if el(i2(q)) > 11 && ~lit(min(i2(q) + 1, end)), note = '  fades into the shadow'; end
  fprintf('  %s  %s %2.0f %-2s   %s %2.0f %-2s   %s %2.0f %-2s   %4.1f%s\n', day, ...
    hms(i1(q)), el(i1(q)), way(i1(q)), hms(m), top, way(m), ...
    hms(i2(q)), el(i2(q)), way(i2(q)), min(mag(j)), note);
end
