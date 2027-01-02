# Filename: ebno.py
# Author: ohmdsp
#
# Eb/No, SNR, and sensitivity, with a check by simulation.
# Goes with the Eb/No Explained post. Uses only NumPy.
#
# Run it with:  python ebno.py
#==============================================================
import numpy as np
from math import erfc, sqrt, log2, log10


def db(x):
    return 10*np.log10(x)


def undb(x):
    return 10**(x/10)


def q(x):
    return 0.5*erfc(x/sqrt(2))


#%%%%% Bit error rate from Eb/No (a plain ratio, not dB) %%%%%
def ber_psk2(e):
    """BPSK. QPSK is the same."""
    return q(sqrt(2*e))


def ber_psk8(e):
    """8-PSK with Gray coding, a good approximation."""
    return 2/3*q(sqrt(6*e)*np.sin(np.pi/8))


def ber_qam(e, M):
    """Square QAM with Gray coding, a good approximation."""
    k = log2(M)
    return 4/k*(1 - 1/sqrt(M))*q(sqrt(3*k*e/(M - 1)))


def needed(ber, target):
    """Eb/No in dB for a target bit error rate."""
    lo, hi = -2.0, 40.0
    for _ in range(60):
        mid = (lo + hi)/2
        lo, hi = (mid, hi) if ber(undb(mid)) > target else (lo, mid)
    return hi


KINDS = (('BPSK', 1, ber_psk2), ('QPSK', 2, ber_psk2), ('8-PSK', 3, ber_psk8),
         ('16-QAM', 4, lambda e: ber_qam(e, 16)), ('64-QAM', 6, lambda e: ber_qam(e, 64)))


def shannon(eff):
    """Lowest possible Eb/No in dB, for eff bits per second in each hertz."""
    return db((2**eff - 1)/eff)


#%%%%% Simulation with several samples in each symbol %%%%%
def simulate(ebno_db, k, sps, n, rng):
    """BPSK (k = 1) or QPSK (k = 2). Returns the error rate and the SNR of the samples, in dB."""
    bits = rng.integers(0, 2, (n, k))
    a = 1 - 2*bits
    symbols = a[:, 0] + 0j if k == 1 else (a[:, 0] + 1j*a[:, 1])/sqrt(2)
    s = np.repeat(symbols, sps)                         # Power of 1
    noise_power = sps/(k*undb(ebno_db))                 # Noise power in each sample
    w = np.sqrt(noise_power/2)*(rng.normal(size=s.size) + 1j*rng.normal(size=s.size))
    y = (s + w).reshape(n, sps).sum(1)                  # Matched filter for a square pulse
    found = np.column_stack([y.real < 0, y.imag < 0])[:, :k]
    return np.mean(found != bits), db(np.mean(abs(s)**2)/np.mean(abs(w)**2))


#%%%%% Run all of the examples %%%%%
if __name__ == '__main__':
    print('Needed for 1 error in 100,000 bits (dB)')
    print('           Eb/No   Es/No   Shannon limit')
    for name, k, ber in KINDS:
        e = needed(ber, 1e-5)
        print('%-8s  %5.1f   %5.1f   %5.1f' % (name, e, e + db(k), shannon(k)))
    print('Shannon limit with unlimited bandwidth: %.2f dB' % db(np.log(2)))

    print('\nOne link: 1 Mb/s, noise figure 6 dB')
    R, NF = 1e6, 6
    e = needed(ber_psk2, 1e-5)
    for name, k in (('BPSK', 1), ('QPSK', 2)):
        B = R/k
        N = -174 + db(B) + NF
        snr = e + db(R/B)
        print('%s: bandwidth %.1f MHz, noise %.1f dBm, SNR needed %.1f dB, sensitivity %.1f dBm' % (name, B/1e6, N, snr, N + snr))
    sens = -174 + NF + db(R) + e
    print('directly: %.1f dBm' % sens)
    for rate in (1e4, 1e5, 1e6, 1e7):
        print('   %8.0f b/s: %.1f dBm' % (rate, -174 + NF + db(rate) + e))

    loss = 20 + 2 + 2 - sens - 10                       # 100 mW, two 2 dBi antennas, 10 dB of margin
    wave = 3e8/2.4e9
    print('path loss allowed %.1f dB, distance %.2f km' % (loss, wave*10**((loss - 22)/20)/1000))

    print('\nGPS: -128.5 dBm, 50 b/s, noise figure 2 dB')
    N = -174 + 2 + db(2e6)
    print('noise in 2 MHz %.1f dBm, SNR %.1f dB, C/No %.1f dB-Hz, Eb/No %.1f dB'
          % (N, -128.5 - N, -128.5 + 172, -128.5 + 172 - db(50)))

    rng = np.random.default_rng(1)
    print('\nSimulation, 8 samples in each symbol, 1,000,000 symbols')
    for k, name in ((1, 'BPSK'), (2, 'QPSK')):
        for x in (0, 2, 4, 6, 8):
            r = [simulate(x, k, 8, 250000, rng) for _ in range(4)]
            print('%s Eb/No %d dB: errors %.2e, theory %.2e, SNR of the samples %.1f dB'
                  % (name, x, np.mean([a for a, _ in r]), ber_psk2(undb(x)), r[0][1]))
