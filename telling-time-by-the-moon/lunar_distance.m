% Filename: lunar_distance.m
% Author: ohmdsp
%
% Greenwich time and longitude from the angle between the Moon and a star
% (the method of lunar distances). The angles are simulated for the Gateway
% Arch in St. Louis on the evening of September 19, 2026.
% Assumes a spherical Earth. Works in MATLAB and GNU Octave.
%==============================================================
function lunar_distance
%%%%% Measured angles (deg), center of the Moon %%%%%
d = 76 + 13.0/60;                       % Moon to Markab
h = 20 + 38.9/60;                       % Moon above the horizon
H = 45 + 30.4/60;                       % Markab above the horizon

%%%%% Known values %%%%%
lat  = 38.6247;                         % Latitude, from another star
SHA  = 13 + 28.2/60;                    % Markab, sidereal hour angle
dec  = 15 + 21.1/60;                    % Markab, declination
HP   = 54.3/60;                         % Moon's parallax at the horizon
hour = 0:5;                             % September 20, 2026 (UT)
dist = [76.7458 76.2745 75.8032 75.3318 74.8604 74.3890];  % From the
                                        % center of the Earth (deg)

find_lon(d, h, H, 'With the measured angles');
find_lon(d + 1/60, h, H, 'Moon to star angle too large by 1 minute of arc');
find_lon(d, h + 1/60, H, 'Moon height too large by 1 minute of arc');

  function find_lon(d, h, H, txt)
    % Difference in direction between the Moon and the star
    cosZ = (cosd(d) - sind(h)*sind(H))/(cosd(h)*cosd(H));

    % Correct the two heights
    Ht = H - refraction(H);
    ht = h - refraction(h);
    ht = ht + asind(sind(HP)*cosd(ht));

    % Angle as seen from the center of the Earth
    D = acosd(sind(ht)*sind(Ht) + cosd(ht)*cosd(Ht)*cosZ);

    % Read the time from the table
    ut = interp1(dist, hour, D);

    % Longitude from the height of the star (star is in the east)
    LHA = -acosd((sind(Ht) - sind(dec)*sind(lat))/(cosd(dec)*cosd(lat)));
    lon = mod(LHA - gha_aries(2026,9,20,ut) - SHA + 180, 360) - 180;

    fprintf('%s\n', txt);
    fprintf('  Corrected angle %.4f deg\n', D);
    m = floor(ut*60);
    fprintf('  Time %02d:%02d:%02.0f UT\n', floor(m/60), mod(m,60), floor(ut*3600 - m*60));
    fprintf('  Longitude %.3f deg, off by %.1f nmi\n', ...
      lon, 60*abs(lon + 90.1848)*cosd(lat));
  end
end

function r = refraction(a)
% Bending of light by the atmosphere (deg), for a measured height (deg)
r = 1./tand(a + 7.31./(a + 4.4))/60;
end

function g = gha_aries(y, m, d, h)
% Greenwich hour angle of Aries (deg) for a date and time (UT, hours)
JD = 367*y - floor(7*(y + floor((m+9)/12))/4) ...
  - floor(3*(floor((y + (m-9)/7)/100) + 1)/4) + floor(275*m/9) ...
  + d + 1721028.5 + h/24;
T  = (JD - 2451545)/36525;
g  = mod(280.46061837 + 360.98564736629*(JD - 2451545) + 0.000387933*T^2 ...
  - T^3/38710000, 360);
end
