# Filename: detection.py
# Author: ohmdsp
#
# Detection basics: thresholds, the likelihood ratio, and ROC curves.
# Goes with the Detection Basics post. Uses only NumPy.
#
# Run it with:  python detection.py
#==============================================================
import numpy as np
from math import erfc, sqrt, log10


def q(x):
    """Probability that Gaussian noise (variance 1) is larger than x."""
    return 0.5*erfc(x/sqrt(2))


def solve(f, target, lo, hi):
    """Finds x where f(x) = target, for a function that only goes down."""
    for _ in range(80):
        mid = (lo + hi)/2
        lo, hi = (mid, hi) if f(mid) > target else (lo, mid)
    return (lo + hi)/2


def threshold(pfa):
    return solve(q, pfa, -10, 40)


#%%%%% Three detectors for N complex samples %%%%%
# The noise has variance 1 in I and 1 in Q. The signal energy is E = d^2.

def known(d, pfa):
    """Everything about the signal is known: matched filter, real part."""
    return q(threshold(pfa) - d)


def phase_unknown(d, pfa):
    """Matched filter, then the magnitude."""
    g = sqrt(-2*np.log(pfa))                            # Rayleigh noise
    r = np.linspace(g, g + d + 12, 20001)
    u = r*d
    # I0(u)*exp(-u), without overflow
    small = np.i0(np.minimum(u, 50))*np.exp(-np.minimum(u, 50))
    big = (1 + 1/(8*np.maximum(u, 1)) + 9/(128*np.maximum(u, 1)**2))/np.sqrt(2*np.pi*np.maximum(u, 1))
    p = r*np.exp(-(r - d)**2/2)*np.where(u < 50, small, big)
    return float(np.sum((p[1:] + p[:-1])/2)*(r[1] - r[0]))


def energy(d, pfa, N):
    """Nothing is known about the signal: add up the power of N samples."""
    def tail(x, m):                                     # Chi-square with 2m degrees of freedom
        k = np.arange(m)
        logs = k*np.log(x/2) - x/2 - np.r_[0, np.cumsum(np.log(np.arange(1, m)))]
        return np.exp(logs).sum()
    g = solve(lambda x: tail(x, N), pfa, 1e-6, 40*N + 200)
    k = np.arange(int(d*d/2 + 12*d + 40))
    w = np.exp(k*np.log(max(d*d/2, 1e-300)) - d*d/2 - np.r_[0, np.cumsum(np.log(np.arange(1, len(k))))])
    return float(sum(wk*tail(g, N + int(kk)) for wk, kk in zip(w, k) if wk > 1e-12))


def needed(f, pd):
    """Smallest d that gives the detection probability pd, in dB."""
    return 20*log10(solve(lambda d: -f(d), -pd, 0.01, 60))


#%%%%% Simulation %%%%%
def simulate(d, N, trials, rng):
    """Returns the three statistics for noise only, and for signal and noise."""
    s = np.exp(1j*np.pi*0.3*np.arange(N)**2/N)/sqrt(N)  # A chirp with an energy of 1
    out = []
    for a in (0, d):
        x = rng.normal(size=(trials, N)) + 1j*rng.normal(size=(trials, N)) + a*s
        u = x @ s.conj()                                # (trials, N)(N,) = (trials,)
        out.append((u.real, abs(u), (abs(x)**2).sum(1)))
    return out


#%%%%% Run all of the examples %%%%%
if __name__ == '__main__':
    print('One sample, signal level 2, noise variance 1')
    for g in (0, 1, 2, 3):
        print('  threshold %d: detected %.1f%%, false alarms %.2f%%, missed %.1f%%' % (g, 100*q(g - 2), 100*q(g), 100*(1 - q(g - 2))))
    print('likelihood ratio at x = 1.5: %.2f' % np.exp(2*1.5 - 2))

    print('\nThreshold for each false alarm rate, and Pd for d = 2, 4, 5')
    for p in (1e-1, 1e-2, 1e-3, 1e-4, 1e-6):
        print('  %.0e  %.2f  ' % (p, threshold(p)), ['%.4f' % known(d, p) for d in (2, 4, 5)])

    s, x = np.array([1., 2., -1., 1.]), np.array([1.5, 1.0, -0.5, 2.0])
    print('\nMatched filter by hand: s.x = %g, energy %g, d = %.3f, statistic %.3f' % (s @ x, s @ s, sqrt(s @ s), s @ x/sqrt(s @ s)))

    print('cosine squared %.3f, and with x three times larger %.3f' % tuple((s @ v)**2/((s @ s)*(v @ v)) for v in (x, 3*x)))

    N, pfa = 32, 1e-3
    print('\nNeeded for Pd = 0.9, in dB (d^2)')
    for p in (1e-2, 1e-3, 1e-4, 1e-6):
        a, b = needed(lambda d: known(d, p), 0.9), needed(lambda d: phase_unknown(d, p), 0.9)
        c = [needed(lambda d: energy(d, p, n), 0.9) for n in (8, 32, 128, 512)]
        print('  Pfa %.0e: known %.2f, phase unknown %.2f (loss %.2f), energy, loss for N = 8, 32, 128, 512:' % (p, a, b, b - a), (np.array(c) - a).round(1))

    rng = np.random.default_rng(1)
    d, trials = 4.0, 200000
    off, on = simulate(d, N, trials, rng)
    g = (threshold(pfa), sqrt(-2*np.log(pfa)), None)
    print('\nSimulation with d = 4, N = 32, threshold set for Pfa = 0.001, %d trials' % trials)
    for name, h0, h1, f in (('known', off[0], on[0], known(d, pfa)), ('phase unknown', off[1], on[1], phase_unknown(d, pfa)),
                            ('energy', off[2], on[2], energy(d, pfa, N))):
        t = np.sort(h0)[-int(trials*pfa)]
        print('  %-14s Pd simulated %.3f, theory %.3f' % (name, np.mean(h1 > t), f))
    print('  false alarms with the formula threshold: known %.5f, phase unknown %.5f' % (np.mean(off[0] > g[0]), np.mean(off[1] > g[1])))

    print('\nFixed threshold for Pfa = 1e-4, but the noise power goes up')
    for up in (0, 1, 3):
        print('  %d dB: Pfa %.1e' % (up, q(threshold(1e-4)/10**(up/20))))

    print('\nRare targets: 100,000 pixels, 50 are targets, Pd 0.9')
    for p in (1e-2, 1e-3, 1e-4):
        print('  Pfa %.0e: %d false alarms, %d found, %.0f%% of the alarms are real' % (p, round(99950*p), 45, 100*45/(45 + 99950*p)))
