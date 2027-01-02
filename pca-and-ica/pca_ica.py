# Filename: pca_ica.py
# Author: ohmdsp
#
# Principal component analysis (PCA) and independent component
# analysis (ICA), written out with NumPy only.
# Goes with the PCA and ICA post.
#
# Each row is one sample in time. Each column is one sensor.
#
# Run it with:  python pca_ica.py
#==============================================================
import numpy as np


#%%%%% PCA %%%%%
def pca(X):
    """Returns the variances (D,) and the directions V (D, D), largest first."""
    X = X - X.mean(0)
    C = X.T @ X/len(X)                      # (D, N)(N, D) = (D, D)
    variance, V = np.linalg.eigh(C)
    return variance[::-1], V[:, ::-1]


def whiten(X):
    """Returns Z (N, D) with covariance I, and the matrix used (D, D)."""
    variance, V = pca(X)
    M = V/np.sqrt(variance)                 # Divide each column of V
    return (X - X.mean(0)) @ M, M


#%%%%% ICA with the infomax learning rule (natural gradient) %%%%%
def kurtosis(Y):
    Y = (Y - Y.mean(0))/Y.std(0)
    return np.mean(Y**4, 0) - 3


def infomax(X, rate=0.2, steps=1500, tol=1e-5):
    """Returns the unmixed signals Y (N, D) and W (D, D), so Y = X W."""
    Z, M = whiten(X)
    N, D = Z.shape
    W = np.eye(D)
    for _ in range(steps):
        Y = Z @ W                           # (N, D)(D, D) = (N, D)
        k = np.sign(kurtosis(Y))            # +1 for super-Gaussian, -1 for sub-Gaussian
        phi = Y + k*np.tanh(Y)              # (N, D)
        step = rate*W @ (np.eye(D) - Y.T @ phi/N)       # (D, D)
        W = W + step
        if abs(step).max() < tol:
            break
    return Z @ W, M @ W


#%%%%% ICA with FastICA. It is faster and has no learning rate %%%%%
def fastica(X, steps=200, tol=1e-6):
    """Returns the unmixed signals Y (N, D) and W (D, D), so Y = X W."""
    Z, M = whiten(X)
    N, D = Z.shape
    W = np.eye(D)
    for _ in range(steps):
        T = np.tanh(Z @ W)                              # (N, D)
        new = Z.T @ T/N - W*np.mean(1 - T**2, 0)        # (D, D)
        U, _, Vt = np.linalg.svd(new)
        new = U @ Vt                                    # Nearest rotation
        change = abs(abs(np.sum(new*W, 0)) - 1).max()
        W = new
        if change < tol:
            break
    return Z @ W, M @ W


#%%%%% How well did it work? %%%%%
def match(Y, S):
    """For each true source: which output fits best, and the correlation."""
    D = S.shape[1]
    c = np.corrcoef(Y.T, S.T)[:D, D:]       # (D outputs, D sources)
    best = abs(c).argmax(0)
    return best, abs(c[best, np.arange(D)])


def leak_db(r):
    """Signal to everything else, in dB, from a correlation."""
    return 10*np.log10(r**2/np.maximum(1 - r**2, 1e-15))


#%%%%% Test signals %%%%%
def three_signals(N, rng):
    """A sine wave, random bits, and noise with spikes. Each has variance 1."""
    t = np.arange(N)
    sine = np.sqrt(2)*np.sin(2*np.pi*t/87.3)
    bits = np.repeat(rng.choice([-1.0, 1.0], N//10 + 1), 10)[:N]
    spikes = rng.laplace(size=N)/np.sqrt(2)
    return np.column_stack([sine, bits, spikes])


MIX = np.array([[1.0, 0.6, 0.4],            # How source 1 gets to sensors 1, 2, 3
                [0.5, 1.0, 0.7],            # Source 2
                [0.6, 0.3, 1.0]])           # Source 3


#%%%%% Run all of the examples %%%%%
if __name__ == '__main__':
    rng = np.random.default_rng(1)

    X = np.array([[3., 3.], [1., -1.], [-1., 1.], [-3., -3.]])
    v, V = pca(X)
    print('Small example: covariance', (X.T @ X/4).tolist(), 'variances', v, 'share', v/v.sum())
    print('directions (columns)\n', V.round(3))

    # Two uniform sources, turned by 45 degrees
    S = rng.uniform(-np.sqrt(3), np.sqrt(3), (100000, 2))
    R = np.array([[1, 1], [-1, 1]])/np.sqrt(2)
    X = S @ R
    print('\nTurned by 45 degrees: correlation %.3f, correlation of the squares %.3f'
          % (np.corrcoef(X.T)[0, 1], np.corrcoef((X**2).T)[0, 1]))
    print('The sources:          correlation %.3f, correlation of the squares %.3f'
          % (np.corrcoef(S.T)[0, 1], np.corrcoef((S**2).T)[0, 1]))

    S = three_signals(10000, rng)
    print('\nKurtosis of the sources:', kurtosis(S).round(2), ' of the sensors:', kurtosis(S @ MIX).round(2))
    X = S @ MIX
    Yp = (X - X.mean(0)) @ pca(X)[1]
    Yi, W = fastica(X)
    print('Variance of the PCA outputs, share:', (pca(X)[0]/pca(X)[0].sum()).round(3))
    for name, Y in (('sensors', X), ('PCA', Yp), ('ICA', Yi)):
        b, r = match(Y, S)
        print('%-8s best output for each source %s, correlation %s, %s dB' % (name, b + 1, r.round(4), leak_db(r).round(1)))
        c = np.corrcoef(Y.T)
        print('         largest correlation between two outputs %.4f' % abs(c - np.eye(3)).max())
    print('mixing times unmixing, A W:\n', (MIX @ W).round(2))

    def average(f, runs=20):
        return np.mean([f() for _ in range(runs)], 0)

    print('\nRuns of 20 where every source is over 20 dB')
    good = np.zeros(4, int)
    for _ in range(20):
        S = three_signals(10000, rng)
        X = S @ MIX
        for i, f in enumerate((lambda X: infomax(X, 0.2), lambda X: infomax(X, 0.4), lambda X: infomax(X, 0.5), fastica)):
            good[i] += leak_db(match(f(X)[0], S)[1]).min() > 20
    print('infomax with rate 0.2, 0.4, 0.5:', good[:3], ' FastICA:', good[3])

    print('\nNumber of samples: ICA, average worst source, dB')
    for N in (300, 1000, 3000, 10000, 30000):
        def run():
            S = three_signals(N, rng)
            return leak_db(match(fastica(S @ MIX)[0], S)[1]).min()
        print('%6d  %.1f' % (N, average(run)))

    print('\nHow many of the sources are Gaussian (of 3): ICA, correlation of each, average of 20 runs')
    for g in range(4):
        def run():
            S = np.column_stack([rng.normal(size=10000) if i < g else rng.laplace(size=10000) for i in range(3)])
            return match(fastica(S @ MIX)[0], S)[1]
        print(g, average(run).round(3))

    print('\nSensor noise: correlation of the worst source, average of 20 runs')
    for snr in (40, 30, 20, 10, 0):
        def run():
            S = three_signals(10000, rng)
            clean = S @ MIX
            X = clean + np.sqrt(clean.var()*10**(-snr/10))*rng.normal(size=clean.shape)
            best = [np.corrcoef(X @ np.linalg.lstsq(X, S[:, i], rcond=None)[0], S[:, i])[0, 1] for i in range(3)]
            return match((X - X.mean(0)) @ pca(X)[1], S)[1].min(), match(fastica(X)[0], S)[1].min(), min(best)
        print('%3d dB   PCA %.3f   ICA %.3f   best possible %.3f' % (snr, *average(run)))

    print('\nOne sine wave on 20 sensors, 0 dB on each one')
    N, D = 2000, 20
    s = np.sqrt(2)*np.sin(2*np.pi*np.arange(N)/87.3)
    def run():
        X = np.outer(s, rng.choice([-1, 1], D)) + rng.normal(size=(N, D))
        v, V = pca(X)
        y = (X - X.mean(0)) @ V[:, 0]
        return (leak_db(abs(np.corrcoef(X[:, 0], s)[0, 1])), leak_db(abs(np.corrcoef(y, s)[0, 1])), v[0], v[1],
                leak_db(match(fastica(X)[0], np.column_stack([s]*D))[1][0]))
    print('one sensor %.1f dB, first PCA output %.1f dB (variance %.1f, next %.2f), best ICA output %.1f dB' % tuple(average(run, 5)),
          ' best possible %.1f' % (10*np.log10(D)))
