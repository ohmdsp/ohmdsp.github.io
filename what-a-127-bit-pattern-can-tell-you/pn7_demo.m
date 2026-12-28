% Filename: pn7_demo.m
% Author: ohmdsp
%
% Makes a PN7 sequence and uses it to measure a system: first a
% simulated system with a small echo, then the drive circuit of a 10 Gb/s
% laser, and then the light. Works in MATLAB and GNU Octave.
%==============================================================
clear all; close all

%%%%% PN7 from a 7-stage shift register %%%%%
r = ones(1,7);                          % Any start except all zeros
s = zeros(1,127);
for k = 1:127
  s(k) = r(7);                          % Output is the last stage
  r = [xor(r(6), r(7)), r(1:6)];        % Feed back stage 6 XOR stage 7
end
x = 2*s - 1;                            % The same bits as -1 and +1
fprintf('Ones: %d, zeros: %d\n', sum(s), sum(1-s));

%%%%% Correlation of the 0/1 pattern with the -1/+1 pattern %%%%%
c = zeros(1,127);
for k = 0:126
  c(k+1) = sum(s.*circshift(x, [0 k]));
end
fprintf('Lined up: %d, every other shift: %d to %d\n', ...
  c(1), min(c(2:end)), max(c(2:end)));

%%%%% Waveform at 10 Gb/s with 30 ps edges %%%%%
sp = 64;  M = 127*sp;                   % Samples per bit and in total
T  = 100e-12;  dt = T/sp;               % Bit time and sample time (s)
f  = [0:M/2-1, -M/2:-1]/(M*dt);         % Frequency (Hz)
z  = pi*f*30e-12;  g = ones(1,M);
g(z~=0) = sin(z(z~=0))./z(z~=0);        % 30 ps linear edges
u  = real(ifft(fft(kron(s, ones(1,sp))).*g));
ref = zeros(1,M);  ref(1:sp:end) = x;   % One sample per bit
pulse = @(y) real(ifft(fft(y).*conj(fft(ref))))/64;

%%%%% Example 1: an echo of 1 percent, 23 bits late %%%%%
randn('seed', 2);
y1 = u + 0.01*circshift(u, [0 23*sp]) + 0.02*randn(1,M);
p1 = pulse(y1);
fprintf('Echo level: %.2f percent\n', 100*mean(p1(23*sp + (17:48))));

%%%%% Example 2: laser drive circuit, one frequency at a time %%%%%
w  = 2*pi*f(1:M/2+1);  w(1) = 2*pi*1e3; % Avoid dividing by zero
H  = zeros(2, M);
for sn = 1:2                            % 1: no snubber, 2: snubber
  for k = 1:length(w)
    jw = 1j*w(k);
    ser  = @(Z) [1 Z; 0 1];             % Part in series
    shu  = @(Y) [1 0; Y 1];             % Part to ground
    line = @(Z,t) [cos(w(k)*t) 1j*Z*sin(w(k)*t); 1j*sin(w(k)*t)/Z cos(w(k)*t)];
    ys = (sn==2)/(150 + jw*0.1e-9 + 1/(jw*0.2e-12));
    % Bias branch: bond wire, then inductor with 50 ohms and its own C
    zb = 1/(1/50 + 1/(jw*22e-9) + jw*0.018e-12) + 1/(jw*0.125e-12);
    yb = jw*0.125e-12 + 1/(jw*3.5e-9 + 1/(jw*0.125e-12 + 1/zb));
    A = shu(jw*0.1e-12)*ser(jw*0.3e-9)*line(23,1.3e-12)*shu(ys) ...
        *line(23,1.3e-12)*shu(ys)*line(19,5e-12)*line(23,15e-12) ...
        *ser(12)*shu(yb)*ser(jw*0.05e-9)*shu(jw*2.5e-12);
    H(sn,k) = 1/(A(2,1)*4 + A(2,2));    % Laser current / driver current
  end
  H(sn,M/2+1) = real(H(sn,M/2+1));
  H(sn,M/2+2:M) = conj(H(sn,M/2:-1:2));
end
Idrv = 50e-3;                           % Driver current (A)
i1 = Idrv*real(ifft(fft(u).*H(1,:)));
i2 = Idrv*real(ifft(fft(u).*H(2,:)));
one = zeros(1,M);  one(1:sp) = 1;       % A real single bit, to compare
d1  = Idrv*real(ifft(fft(one).*g.*H(1,:)));
fprintf('Largest error in the pulse from PN7: %.1e mA\n', ...
  1e3*max(abs(pulse(i1) - d1)));

%%%%% The laser: rate equations with 30 mA of bias %%%%%
Va = 1e-11;  A0 = 1.5e-6;  tc = 1e-9;  tp = 2.5e-12;  N0 = 4.73e18;
q  = 1.6e-19;  sub = 4;  h = dt/sub;
rate = @(v,I) [I/(q*Va) - v(1)/tc - A0*(v(1)-N0)*v(2); ...
               A0*(v(1)-N0)*v(2) - v(2)/tp];
Ith = q*Va*(N0 + 1/(A0*tp))/tc;
v = [N0 + 1/(A0*tp); tp*(55e-3 - Ith)/(q*Va)];
light = zeros(1,M);  I = 30e-3 + i1;
for pass = 1:2                          % First pass lets it settle
  for k = 1:M
    light(k) = v(2);  I0 = I(k);  dI = I(mod(k,M)+1) - I0;
    for m = 0:sub-1
      Ia = I0 + dI*m/sub;  Ib = Ia + dI/sub;  Im = (Ia + Ib)/2;
      k1 = rate(v,Ia);  k2 = rate(v+h/2*k1,Im);
      k3 = rate(v+h/2*k2,Im);  k4 = rate(v+h*k3,Ib);
      v = v + h/6*(k1 + 2*k2 + 2*k3 + k4);
    end
  end
end
light = light*q*Va/tp;                  % As mA above threshold (in A)
% Receiver: fourth-order Bessel filter, 7.5 GHz at -3 dB
zz = 1j*f/7.5e9*2.1139;
B  = 105./(zz.^4 + 10*zz.^3 + 45*zz.^2 + 105*zz + 105);
rx = real(ifft(fft(light).*B));

%%%%% Plots %%%%%
t = (0:M-1)/sp;
figure(1)
subplot(2,1,1); plot(t, y1); xlabel('Bits'); title('Measured, with an echo');
subplot(2,1,2); plot(t, p1); axis([0 40 -0.01 0.03]); grid on
xlabel('Bits'); title('Pulse response from PN7');
figure(2)
plot(t, 1e3*pulse(i1), t, 1e3*pulse(i2)); xlim([0 8]); grid on
xlabel('Bits'); ylabel('Laser current (mA)'); legend('No snubber','Snubber');
figure(3)
name = {'Current into the laser (mA)', 'Received light (arbitrary)'};
wave = {1e3*i1 + 30, rx/mean(rx)};
for k = 1:2
  e = [wave{k} wave{k}];  subplot(1,2,k); hold on
  for m = 0:126, plot((0:2*sp-1)/sp, e(m*sp + (1:2*sp)), 'b'); end
  xlabel('Bits'); title(name{k});
end
