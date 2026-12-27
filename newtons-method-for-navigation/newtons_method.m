% Filename: newtons_method.m
% Author: ohmdsp
%
% Newton's method in three steps: one equation, two circles on a flat map,
% and two circles of position on the Earth (from great_small_circles.m).
% Works in MATLAB and GNU Octave.
%==============================================================
clear all; close all

%%%%% One equation: x^2 = 2 %%%%%
x = 3;
fprintf('Square root of 2\n');
for n = 1:5
  x = x - (x^2 - 2)/(2*x);
  fprintf('  %d  x = %.12f   error %.1e\n', n, x, abs(x - sqrt(2)));
end

%%%%% Two equations: where two circles cross on a flat map %%%%%
c = [1 4; 3 2];                         % Circle centers, one per row
r = [4; 4];                             % Measured distances
p = [7.2; 10.1];                        % Starting guess
fprintf('Two circles\n');
for n = 1:6
  d = [p.' - c(1,:); p.' - c(2,:)];     % Vectors from centers to the guess
  f = sum(d.^2,2) - r.^2;               % Zero when both circles are satisfied
  J = 2*d;                              % Jacobian
  p = p - J\f;
  fprintf('  %d  x = %.6f  y = %.6f\n', n, p);
end

%%%%% Two circles of position on the Earth %%%%%
R   = 6371;                             % Mean radius of the Earth (km)
vec = @(lat,lon) [cosd(lat)*cosd(lon); cosd(lat)*sind(lon); sind(lat)];
s   = [vec(20,-110) vec(10,-45)];       % Points directly below the two stars
tru = vec(38.8895,-77.0353);            % Washington Monument
H   = asind(s.'*tru);                   % Measured star angles (deg)

guess = [30 -90; -20 -60];              % Two different starting guesses
for g = 1:2
  lat = guess(g,1);  lon = guess(g,2);
  fprintf('Two stars, starting at lat %.0f, lon %.0f\n', lat, lon);
  for n = 1:6
    p     = vec(lat,lon);
    north = [-sind(lat)*cosd(lon); -sind(lat)*sind(lon); cosd(lat)];
    east  = [-sind(lon); cosd(lon); 0];
    Hc = asind(s.'*p);                      % Star angles at the guess
    Z  = atan2(s.'*east, s.'*north);        % Direction to each star (rad)
    J  = [cos(Z) sin(Z)];                   % Change in H per degree moved
    step = J\(H - Hc);                      % Degrees north and east to move
    lat = lat + step(1);
    lon = lon + step(2)/cosd(lat - step(1));
    q = vec(lat,lon);
    err = R*atan2(norm(cross(q,tru)), dot(q,tru));
    fprintf('  %d  lat %9.4f  lon %9.4f  distance from monument %10.4f km\n', ...
      n, lat, lon, err);
  end
end
