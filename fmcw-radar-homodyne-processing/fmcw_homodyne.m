% Filename: fmcw_homodyne.m
% Author: ohmdsp
%
% Simulates the mixer output of an FMCW homodyne radar, then measures
% range and velocity with a two-dimensional FFT.
% Works in MATLAB and GNU Octave.
%==============================================================
clear all; close all

c   = 299792458;            % Speed of light (m/s)
fc  = 77e9;                 % Center frequency (Hz)
B   = 1e9;                  % Chirp bandwidth (Hz)
T   = 50e-6;                % Chirp duration and interval (s)
M   = 128;                  % Number of chirps
Fs  = 20e6;                 % Sample rate (Hz)
SNR = -10;                  % SNR per sample, each target (dB)

R0 = [20 35 35];            % Target range at t = 0 (m)
v  = [-10 0 5];             % Range rate (m/s), positive moving away

k      = B/T;               % Chirp rate (Hz/s)
f0     = fc - B/2;          % Starting frequency (Hz)
lambda = c/fc;              % Wavelength (m)
N      = round(T*Fs);       % Samples per chirp
t      = (0:N-1).'/Fs;      % Time within a chirp

%%%%% Mixer output after the low-pass filter %%%%%
y = zeros(N,M);
for m = 1:M
  for p = 1:length(R0)
    tau = 2*(R0(p) + v(p)*((m-1)*T + t))/c;
    y(:,m) = y(:,m) + cos(2*pi*(f0*tau + k*tau.*t - k*tau.^2/2));
  end
end
sigma = sqrt(0.5/10^(SNR/10));
y = y + sigma*randn(N,M);

%%%%% Range FFT down the columns, Doppler FFT across the rows %%%%%
wr = 0.5 - 0.5*cos(2*pi*(0:N-1).'/N);     % Hann windows
wd = 0.5 - 0.5*cos(2*pi*(0:M-1)/M);
Nr = 4*N;  Nd = 4*M;                      % Zero pad for a finer grid
Y = fft(y.*(wr*wd), Nr, 1);
Y = Y(1:Nr/2,:);                          % Real signal, keep half
Y = fftshift(fft(Y, Nd, 2), 2);
P = 20*log10(abs(Y)/max(abs(Y(:))));

fb  = (0:Nr/2-1)*Fs/Nr;                   % Beat frequency (Hz)
fs  = (-Nd/2:Nd/2-1)/(Nd*T);              % Slow-time frequency (Hz)
R   = c*fb/(2*k);                         % Range axis (m)
vel = lambda*fs/2;                        % Velocity axis (m/s)

%%%%% Find the largest peaks %%%%%
fprintf('Range resolution     %.3f m\n', c/(2*B));
fprintf('Velocity resolution  %.3f m/s\n', lambda/(2*M*T));
fprintf('Maximum velocity     %.1f m/s\n', lambda/(4*T));
Q = P;
for p = 1:length(R0)
  [~, i] = max(Q(:));  [a, b] = ind2sub(size(Q), i);
  Rc = c*(fb(a) - fs(b))/(2*k);           % Remove the Doppler shift
  fprintf('Target: range %6.2f m, velocity %6.2f m/s\n', Rc, vel(b));
  Q(max(1,a-12):min(end,a+12), max(1,b-12):min(end,b+12)) = -inf;
end

%%%%% Plotting %%%%%
figure(1)
imagesc(vel, R, P, [-35 0]); axis xy; ylim([0 60]); colorbar
xlabel('Velocity (m/s)'); ylabel('Range (m)')
