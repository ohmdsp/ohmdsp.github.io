% Filename: great_small_circles.m
% Author: ohmdsp
%
% Great circle distance and heading, small circles, and a position fix
% from two circles of position. Assumes a spherical Earth.
% Works in MATLAB and GNU Octave.
%==============================================================
clear all; close all

R = 6371;                               % Mean radius of the Earth (km)

% Latitude and longitude (degrees, north and east positive) to unit vector
vec = @(lat,lon) [cosd(lat)*cosd(lon); cosd(lat)*sind(lon); sind(lat)];
lat = @(p) atan2(p(3), hypot(p(1),p(2)))*180/pi;
lon = @(p) atan2(p(2), p(1))*180/pi;

A = [45.5189 -122.6793];                % Pioneer Courthouse Square, Portland
B = [38.8895  -77.0353];                % Washington Monument

%%%%% Great circle distance %%%%%
a = vec(A(1),A(2));
b = vec(B(1),B(2));
theta = atan2(norm(cross(a,b)), dot(a,b));    % Angle between them (rad)
fprintf('Angle %.4f deg, great circle distance %.1f km\n', theta*180/pi, R*theta);

%%%%% Heading at the start, clockwise from north %%%%%
north = [-sind(A(1))*cosd(A(2)); -sind(A(1))*sind(A(2)); cosd(A(1))];
east  = [-sind(A(2)); cosd(A(2)); 0];
heading = mod(atan2(dot(b,east), dot(b,north))*180/pi, 360);
fprintf('Starting heading %.1f deg\n', heading);

%%%%% Points along the path %%%%%
f = 0:0.25:1;                           % Fraction of the way
for k = 1:length(f)
  p = (sin((1-f(k))*theta)*a + sin(f(k)*theta)*b)/sin(theta);
  fprintf('  %3.0f%%  lat %6.2f  lon %8.2f\n', 100*f(k), lat(p), lon(p));
end

%%%%% Along a small circle of constant latitude %%%%%
dlon = B(2) - A(2);
c = vec(A(1),B(2));                     % Same latitude as Portland
fprintf('Along the parallel %.1f km, great circle %.1f km\n', ...
  R*cosd(A(1))*dlon*pi/180, R*atan2(norm(cross(a,c)), dot(a,c)));

%%%%% Fix from two circles of position %%%%%
s1 = vec(20,-110);                      % Point directly below star 1
s2 = vec(10,-45);                       % Point directly below star 2
H1 = asin(dot(b,s1));                   % Angles an observer at the
H2 = asin(dot(b,s2));                   % Washington Monument would measure
fprintf('Star angles above the horizon: %.4f and %.4f deg\n', [H1 H2]*180/pi);

g  = dot(s1,s2);                        % Solve p.s1 = sin(H1), p.s2 = sin(H2)
c1 = (sin(H1) - g*sin(H2))/(1 - g^2);
c2 = (sin(H2) - g*sin(H1))/(1 - g^2);
n  = cross(s1,s2);
q  = c1*s1 + c2*s2;
c3 = sqrt((1 - dot(q,q))/dot(n,n));
for sgn = [1 -1]
  p = q + sgn*c3*n;
  fprintf('Possible position: lat %8.4f  lon %9.4f\n', lat(p), lon(p));
end
