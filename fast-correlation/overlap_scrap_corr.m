% Filename: overlap_scrap_corr.m
% Author: ohmdsp
%
% Implements overlap-scrap (OVS), or "overlap-save", correlation.
% Works in MATLAB and GNU Octave.
%
% x1 = input sequence
% h1 = kernel sequence
% y  = output sequence, where y(1) is zero lag
% N  = segment length and FFT length
%==============================================================
clear all; close all

h1 = [1 0 1 1];                       % Kernel
M  = length(h1);
x1 = zeros(1,19);                     % Input data
x1(10:10+M-1) = h1;                   % Embed kernel at a delay of 9 samples
Lenx = length(x1);

N = 8;                                % Segment length and FFT length
L = N-(M-1);                          % New samples in each segment
Leny = Lenx+M-1;                      % Length of full correlation output

x = [zeros(1,M-1) x1 zeros(1,N-1)];   % Zero pad both ends of the input
K = floor((Leny-1)/L);                % Last segment number (starts at 0)
Y = zeros(K+1,N);                     % One row for each segment

%%%%% Correlator %%%%%
H = conj(fft(h1,N));                  % Zero pads kernel to N, saved for reuse
for k = 0:K
  xk = x(k*L+1:k*L+N);                % Input segment
  Y(k+1,:) = ifft(fft(xk,N).*H,N);    % FFT correlation
end
Y = Y(:,1:L).';                       % Discard last M-1 samples (.' does not conjugate)
y = Y(:).';                           % Assemble the output
y = y(M:Leny);                        % Discard the M-1 negative lags

%%%%% Check with the time-domain formula %%%%%
xz = [x1 zeros(1,M-1)]; yt = zeros(1,Lenx);
for k = 0:Lenx-1
  yt(k+1) = sum(xz(k+1:k+M).*conj(h1));
end
fprintf('Largest difference from time domain: %.1e\n', max(abs(y-yt)));

%%%%% Plotting %%%%%
figure(1)
subplot(3,1,1); stem(0:Lenx-1,x1); title('Input'); ylim([0 2])
subplot(3,1,2); stem(0:M-1,h1); title('Kernel'); ylim([0 2])
subplot(3,1,3); stem(0:Lenx-1,real(y)); title('Output (OVS)'); ylim([0 4])
xlabel('Lag (samples)')
