% Filename: doppler_shift.m
% Author: ohmdsp
%
% Doppler shift of a monostatic radar, checked two ways: by following each
% wavefront to a moving target and back, and by correlating a wideband echo.
% Works in MATLAB and GNU Octave.
%==============================================================
clear all; close all
c = 299792458;                          % Speed of light (m/s)

%%%%% Follow the wavefronts (no Doppler formula used) %%%%%
R0 = 10e3;                              % Range at t = 0 (m)
fprintf('  v/c        measured Fr/Ft    (1+b)/(1-b)       1+2b\n');
for b = [1e-6 1e-3 0.1 0.5]
  v  = b*c;
  ts = [0 1e-6];                        % Two wavefronts, 1 us apart
  tr = zeros(1,2);
  for k = 1:2
    lo = ts(k);  hi = ts(k) + R0/c;     % Search for the time of reflection
    for n = 1:200
      mid = (lo + hi)/2;
      if c*(mid - ts(k)) < R0 - v*mid, lo = mid; else, hi = mid; end
    end
    tr(k) = mid + (R0 - v*mid)/c;       % Time that it arrives back
  end
  fprintf('  %.0e   %.10f   %.10f   %.10f\n', ...
    b, diff(ts)/diff(tr), (1+b)/(1-b), 1+2*b);
end

%%%%% Doppler shift at 10 GHz %%%%%
Ft = 10e9;
fprintf('\n  v (m/s)   exact fd (Hz)     2vFt/c (Hz)    difference (Hz)\n');
for v = [30 300 7500]
  b = v/c;
  fprintf('  %6.0f  %14.4f  %14.4f  %12.6f\n', v, ...
    2*b/(1-b)*Ft, 2*b*Ft, 2*b/(1-b)*Ft - 2*b*Ft);
end

%%%%% Correlation loss when the stretch is ignored %%%%%
B = 100e6;  T = 50e-6;                  % Bandwidth (Hz), length (s)
N = round(B*T);                         % Number of tones across the band
rand('seed', 1);
f  = ((0:N-1) - (N-1)/2)/T;             % Noise-like signal: tones with
ph = 2*pi*rand(1,N);                    % random phases
t  = ((0:4*N-1)/(4*N) - 0.5)*T;
fprintf('\n  2vBT/c   simulated loss (dB)   formula (dB)\n');
for q = [0.25 0.5 1 1.5 2 3]
  b = q/(2*B*T);
  a = (1+b)/(1-b);
  x = zeros(size(t));  y = x;
  for k = 1:N
    x = x + exp(1j*(2*pi*f(k)*t + ph(k)));
    y = y + exp(1j*(2*pi*f(k)*a*t + ph(k)));   % Carrier Doppler removed
  end
  L = abs(sum(y.*conj(x)))/sqrt(sum(abs(x).^2)*sum(abs(y).^2));
  u = linspace(-q/2, q/2, 20001);  u(u == 0) = eps;
  G = mean(sin(pi*u)./(pi*u));
  fprintf('  %5.2f    %8.2f             %8.2f\n', q, 20*log10(L), 20*log10(G));
end
