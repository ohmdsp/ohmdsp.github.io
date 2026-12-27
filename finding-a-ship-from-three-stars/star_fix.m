% Filename: star_fix.m
% Author: ohmdsp
%
% Position of a moving ship from three star sights, using Newton's method
% with least squares. Assumes a spherical Earth. The sights are simulated,
% with small errors added. Works in MATLAB and GNU Octave.
%==============================================================
function star_fix
%%%%% Sights on September 5, 2026 (UT) %%%%%
star = {'Arcturus', 'Altair', 'Kochab'};
hour = [23 + 36/60 + 10/3600, 23 + 47/60 + 35/3600, 23 + 57/60 + 20/3600];
SHA  = [145 + 46.9/60, 61 + 58.4/60, 137 + 20.4/60];   % Sidereal hour angle (deg)
dec  = [19 + 02.7/60, 8 + 56.5/60, 74 + 02.9/60];   % Declination (deg)
Ho   = [41 + 01.8/60, 52 + 25.0/60, 45 + 29.8/60];   % Measured angle above the horizon

%%%%% Ship and starting guess %%%%%
speed = 18;  heading = 288;             % Knots, degrees from north
t0    = 23 + 59/60;                     % Time that we want the position for
guess = [35.5 -73.5];                   % Latitude, longitude (deg)
tru   = [36.25 -72.5];                  % Used only to check the answer

%%%%% Point directly below each star %%%%%
for k = 1:3
  fprintf('%-9s is over lat %7.3f, lon %8.3f\n', star{k}, dec(k), ...
    mod(180 - gha_aries(2026,9,5,hour(k)) - SHA(k), 360) - 180);
end

fprintf('Fix with the ship moving\n');
find_fix(guess, speed);
fprintf('Ignoring the motion of the ship\n');
find_fix(guess, 0);
fprintf('Clock one minute slow\n');
hour = hour - 1/60;  t0 = t0 - 1/60;
find_fix(guess, speed);

  function p = find_fix(p, v)
    for n = 1:5
      % Where the ship was at each sight, if the guess is right
      d   = v*(hour - t0)/60;                       % Degrees traveled
      lat = p(1) + d*cosd(heading);
      lon = p(2) + d*sind(heading)/cosd(p(1));

      % Angle and direction to each star from there
      LHA = zeros(1,3);
      for k = 1:3
        LHA(k) = gha_aries(2026,9,5,hour(k)) + SHA(k) + lon(k);
      end
      Hc = asind(sind(dec).*sind(lat) + cosd(dec).*cosd(lat).*cosd(LHA));
      Z  = atan2(-cosd(dec).*sind(LHA), ...
        sind(dec).*cosd(lat) - cosd(dec).*sind(lat).*cosd(LHA));

      % Least squares step, three equations and two unknowns
      J    = [cos(Z.') sin(Z.')];
      step = J\(Ho - Hc).';                         % Degrees north and east
      p    = p + [step(1) step(2)/cosd(p(1))];
      fprintf('  %d  lat %8.4f  lon %9.4f  off by %7.2f nmi\n', ...
        n, p, 60*hypot(p(1)-tru(1), (p(2)-tru(2))*cosd(tru(1))));
    end
    fprintf('  Left over (arc minutes): %5.2f %5.2f %5.2f\n', ...
      60*((Ho - Hc).' - J*step));
  end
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
