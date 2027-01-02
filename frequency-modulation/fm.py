# Filename: fm.py
# Author: ohmdsp
#
# Frequency modulation: make it, look at its spectrum, decode it,
# and add noise. Goes with the Frequency Modulation post.
# Uses only NumPy.
#
# Run it with:  python fm.py
#==============================================================
import wave
import numpy as np


def modulate(m, dev, fs):
    """Message (-1 to 1) to complex FM samples. dev is the peak deviation in Hz."""
    phase = 2*np.pi*dev/fs*np.cumsum(m)
    return np.exp(1j*phase)


def demodulate(x, dev, fs):
    """Complex FM samples to the message. The first sample is lost."""
    step = np.angle(x[1:]*np.conj(x[:-1]))      # Phase change per sample
    return step*fs/(2*np.pi*dev)


def bessel(k, beta):
    """J_k(beta): the average of cos(k u - beta sin u) over one turn."""
    u = 2*np.pi*np.arange(4096)/4096
    return np.mean(np.cos(k*u - beta*np.sin(u)))


def keep(x, fs, width):
    """Keeps the frequencies from -width to width."""
    X = np.fft.fft(x)
    X[abs(np.fft.fftfreq(len(x), 1/fs)) > width] = 0
    return np.fft.ifft(X)


def preemphasis(m, fs, tau=75e-6):
    """Boosts the treble (at the station). Exact inverse of deemphasis."""
    a = 1 - np.exp(-1/(fs*tau))
    return (m - (1 - a)*np.r_[0, m[:-1]])/a


def deemphasis(x, fs, tau=75e-6):
    """Cuts the treble (in the radio). A one-pole low-pass filter."""
    a = 1 - np.exp(-1/(fs*tau))
    y, last = np.zeros(len(x)), 0.0
    for n in range(len(x)):
        last += a*(x[n] - last)
        y[n] = last
    return y


def output_snr(cn, ratio, rng, W=15e3, fs=480e3, n=480000):
    """Simulated SNR after the decoder, in dB. cn is the SNR before it, in dB."""
    dev, band = ratio*W, (ratio + 1)*W          # Carson bandwidth is 2*band
    t = np.arange(n)/fs
    x = modulate(np.sin(2*np.pi*1000*t), dev, fs)
    z = keep(rng.normal(size=n) + 1j*rng.normal(size=n), fs, band)
    z *= np.sqrt(10**(-cn/10)/np.mean(abs(z)**2))
    y = keep(demodulate(x + z, dev, fs), fs, W).real
    c = np.exp(-2j*np.pi*1000*t[1:])
    tone = 2*np.real(np.mean(y*c)*np.conj(c))   # The 1 kHz tone that came out
    rest = y - tone - np.mean(y)
    return 10*np.log10(np.mean(tone**2)/np.mean(rest**2))


def sound(fc, fm, index, seconds, fade, fs=44100):
    """FM sound: the loudness and the index fade together."""
    t = np.arange(int(seconds*fs))/fs
    e = np.exp(-t/fade)
    return e*np.sin(2*np.pi*fc*t + index*e*np.sin(2*np.pi*fm*t))


#%%%%% Run all of the examples %%%%%
if __name__ == '__main__':
    print('By hand: message 0 1 1 -1, 0.1 turns per sample')
    m = np.array([0, 1, 1, -1.])
    x = modulate(m, 0.1, 1)
    print('  phase (turns)', np.cumsum(m)*0.1, ' decoded', demodulate(x, 0.1, 1).round(6))

    print('\nSideband sizes J_k for k = 0 to 7')
    for b in (0.5, 1, 2.405, 5):
        print('  index %-5g' % b, np.array([bessel(k, b) for k in range(8)]).round(3))

    fs, fm = 2**20, 2**10                       # Check against an FFT
    t = np.arange(fs)/fs
    X = abs(np.fft.fft(np.exp(1j*5*np.sin(2*np.pi*fm*t))))/fs
    err = max(abs(X[k*fm] - abs(bessel(k, 5))) for k in range(12))
    print('  largest difference from an FFT: %.1e' % err)

    print('\nPower inside the Carson bandwidth')
    for b in (0.5, 1, 2, 5, 10):
        p = [bessel(k, b)**2 for k in range(60)]
        k = int(b + 1)
        print('  index %-4g sidebands %2d  %.2f%%' % (b, k, 100*(p[0] + 2*sum(p[1:k + 1]))))

    fs = 480e3
    t = np.arange(48000)/fs
    m = 0.6*np.sin(2*np.pi*1000*t) + 0.4*np.sin(2*np.pi*2700*t)
    print('\nDecoding without noise, largest error: %.1e' % max(abs(demodulate(modulate(m, 75e3, fs), 75e3, fs) - m[1:])))

    print('\nSNR before and after the decoder (dB)')
    rng = np.random.default_rng(1)
    for ratio in (1, 5):
        gain = 10*np.log10(3*ratio**2*(ratio + 1))
        print('  deviation ratio %d, theory adds %.1f dB' % (ratio, gain))
        for cn in (4, 6, 8, 10, 12, 15, 20, 30):
            print('    in %2d  out %.1f  theory %.1f' % (cn, output_snr(cn, ratio, rng), cn + gain))

    r = 15e3*2*np.pi*75e-6                      # De-emphasis, 75 microseconds
    print('\nDe-emphasis lowers the noise by %.1f dB (formula)' % (10*np.log10(r**3/(3*(r - np.arctan(r))))))
    z = keep(rng.normal(size=480000) + 1j*rng.normal(size=480000), fs, 90e3)
    z *= np.sqrt(10**(-20/10)/np.mean(abs(z)**2))
    y = keep(demodulate(1 + z, 75e3, fs), fs, 15e3).real        # A carrier with no message
    print('  simulation: %.1f dB' % (10*np.log10(np.mean(y**2)/np.mean(deemphasis(y, fs)**2))))
    print('  pre-emphasis, then de-emphasis, largest error: %.1e' % max(abs(deemphasis(preemphasis(m, fs), fs) - m)))
    for tau in (75e-6, 50e-6):
        f1 = 1/(2*np.pi*tau)
        print('  %d us: corner %.0f Hz, boost at 1, 5, 10, 15 kHz:' % (tau*1e6, f1),
              [round(float(10*np.log10(1 + (f/f1)**2)), 1) for f in (1e3, 5e3, 10e3, 15e3)], 'dB, a at 48 kHz %.3f' % (1 - np.exp(-1/(48e3*tau))))

    for name, s in (('bell.wav', sound(200, 280, 8, 5, 1.3)), ('brass.wav', None)):
        if s is None:                           # Same pitch for both, index goes up and down
            t = np.arange(int(1.2*44100))/44100
            e = np.interp(t, [0, 0.12, 0.25, 0.95, 1.2], [0, 1, 0.75, 0.65, 0])
            s = e*np.sin(2*np.pi*330*t + 5*e*np.sin(2*np.pi*330*t))
        with wave.open(name, 'wb') as f:
            f.setnchannels(1); f.setsampwidth(2); f.setframerate(44100)
            f.writeframes((s*0.7*32767).astype('<i2').tobytes())
    print('\nWrote bell.wav and brass.wav')
