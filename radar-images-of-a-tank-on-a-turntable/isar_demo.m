% Filename: isar_demo.m
% Author: ohmdsp
%
% Inverse synthetic aperture radar (ISAR) images of five simulated points on
% a turntable, formed with the FFT, minimum variance, and a 2-D
% autoregressive model. Works in MATLAB and GNU Octave.
%==============================================================
clear all; close all
c = 299792458;                          % Speed of light (m/s)

%%%%% Points on the turntable, seen from the radar %%%%%
xp  = [ 3.6  2.4 -2.4 -2.4 -3.6];       % Cross range (m)
yp  = [ 3.6  2.4  2.4  1.8 -3.6];       % Range (m), away from the radar
amp = [ 1.0  1.0  1.0  0.25 0.5];       % Amplitude

%%%%% The square that fits inside the measured wedge %%%%%
n  = 16;                                % Samples on each side
df = 12.36e6;                           % Spacing of the samples (Hz)
f1 = 9.5e9;                             % Lowest frequency (Hz)
b  = (n-1)*df;                          % Side of the square (Hz)
f2 = sqrt((f1 + b)^2 + (b/2)^2);        % Highest frequency needed
aperture = 2*atan(b/(2*f1));            % Turn that is needed (radians)
fprintf('Band %.0f MHz, turn %.2f deg, resolution %.2f m\n', ...
  (f2 - f1)/1e6, aperture*180/pi, c/(2*n*df));

%%%%% What the radar measures: frequency steps at each angle %%%%%
f  = f1-10e6 : 3e6 : f2+10e6;
th = (-0.7*aperture : 0.02*pi/180 : 0.7*aperture);
S  = zeros(length(f), length(th));
for k = 1:length(xp)
  r = xp(k)*sin(th) + yp(k)*cos(th);    % Range as the table turns
  S = S + amp(k)*exp(-1j*4*pi/c*(f.'*r));
end

%%%%% Polar samples to a square grid %%%%%
fx = ((0:n-1) - (n-1)/2)*df;
fy = f1 + (0:n-1)*df;
[FX, FY] = meshgrid(fx, fy);
X = interp2(th, f, S, atan2(FX, FY), sqrt(FX.^2 + FY.^2), 'cubic');
exact = zeros(n);
for k = 1:length(xp)
  exact = exact + amp(k)*exp(-1j*4*pi/c*(FX*xp(k) + FY*yp(k)));
end
fprintf('Interpolation error: %.1f dB\n', ...
  20*log10(norm(X(:) - exact(:))/norm(exact(:))));
randn('seed', 4);
X = X + 0.1*(randn(n) + 1j*randn(n));

%%%%% Image 1 and 2: FFT %%%%%
N   = 256;                              % Pixels on each side
img = @(w) abs(fftshift(ifft2(X.*(w*w.'), N, N))*N^2/sum(w)^2).^2;
P{1} = img(ones(n,1));
P{2} = img(0.54 - 0.46*cos(2*pi*(0:n-1)'/(n-1)));

%%%%% One covariance matrix from small overlapping blocks %%%%%
p = 7;                                  % Block size
V = zeros(p^2, 2*(n-p+1)^2);  m = 0;
for i = 1:n-p+1
  for j = 1:n-p+1
    v = X(i:i+p-1, j:j+p-1);  v = v(:);
    V(:,m+1) = v;                       % Forward
    V(:,m+2) = conj(flipud(v));         % Backward
    m = m + 2;
  end
end
R = V*V'/m;
Q = inv(R + 1e-3*trace(R)/p^2*eye(p^2));

%%%%% Image 3: minimum variance.  Image 4: autoregressive %%%%%
P{3} = zeros(N);  D1 = zeros(N);  D4 = zeros(N);
e  = exp(-1j*2*pi*(0:p-1)'*((0:N-1) - N/2)/N);
[I, J] = meshgrid(1:N, 1:N);
E  = e(:,J(:));  F = e(:,I(:));         % Range and cross range parts
A  = zeros(p^2, N^2);
for k = 1:p
  A((k-1)*p + (1:p), :) = E.*repmat(F(k,:), p, 1);
end
P{3}(:) = 1./real(sum(conj(A).*(Q*A), 1));
q1 = Q(:,1)/sqrt(real(Q(1,1)));         % Predict from one corner
k4 = p*(p-1) + 1;
q4 = Q(:,k4)/sqrt(real(Q(k4,k4)));      % and from the next one
P{4} = zeros(N);
P{4}(:) = 1./(abs(q1'*A).^2 + abs(q4'*A).^2);

%%%%% Plot %%%%%
name = {'FFT', 'FFT with Hamming window', 'Minimum variance', 'Autoregressive'};
u = ((0:N-1) - N/2)/N*c/(2*df);
for k = 1:4
  subplot(2,2,k)
  imagesc(u, u, 10*log10(P{k}/max(P{k}(:))), [-35 0]);
  axis xy; axis image; hold on; plot(xp, yp, 'wo');
  title(name{k}); xlabel('Cross range (m)'); ylabel('Range (m)');
end
