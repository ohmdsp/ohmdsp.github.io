# Filename: svm_demo.py
# Author: ohmdsp
#
# Support vector machines written out with NumPy only.
# Goes with the Support Vector Machines post.
#
# Run it with:  python svm_demo.py
#==============================================================
import numpy as np
from math import erfc, sqrt


#%%%%% Simulated I/Q samples %%%%%
def two_phases(n, sigma, rng, phase=np.pi/6):
    """Signal sent as +1 or -1, turned by a fixed phase, in noise."""
    s = rng.choice([-1, 1], n)
    u = np.array([np.cos(phase), np.sin(phase)])
    return s[:, None]*u + sigma*rng.normal(size=(n, 2)), s


def four_phases(n, sigma, rng):
    k = rng.integers(0, 4, n)
    a = np.pi/4 + k*np.pi/2
    return np.column_stack([np.cos(a), np.sin(a)]) + sigma*rng.normal(size=(n, 2)), k


def noise_or_signal(n, amplitude, rng):
    """-1 is noise. +1 is a signal with an unknown phase, in noise."""
    s = rng.choice([-1, 1], n)
    a = rng.uniform(0, 2*np.pi, n)
    return amplitude*(s > 0)[:, None]*np.column_stack([np.cos(a), np.sin(a)]) + rng.normal(size=(n, 2)), s


#%%%%% Linear SVM with gradient descent %%%%%
def hinge_cost(w, X, s, lam):
    return np.mean(np.maximum(0, 1 - s*(X @ w))) + lam/2*np.sum(w[1:]**2)


def hinge_gradient(w, X, s, lam):
    inside = s*(X @ w) < 1                          # Samples on the wrong side of their margin
    g = -X[inside].T @ s[inside]/len(s)
    g[1:] += lam*w[1:]                              # Don't shrink the bias
    return g


def soft_cost(w, b, X, s, C):
    return 0.5*w @ w + C*np.sum(np.maximum(0, 1 - s*(X @ w + b)))


def soft_gradient(w, b, X, s, C):
    inside = s*(X @ w + b) < 1
    return w - C*X[inside].T @ s[inside], -C*np.sum(s[inside])


def fit_linear(x, s, lam=0.01, steps=5000):
    X, w = np.column_stack([np.ones(len(x)), x]), np.zeros(x.shape[1] + 1)
    for i in range(steps):
        w -= hinge_gradient(w, X, s, lam)/(1 + lam*i)   # Steps get smaller
    return w


#%%%%% SVM for K classes %%%%%
def class_cost(W, X, k, lam, delta=1.0):
    f, n = X @ W, np.arange(len(k))
    m = np.maximum(0, f - f[n, k][:, None] + delta)
    m[n, k] = 0
    return m.sum()/len(k) + lam/2*np.sum(W[1:]**2)


def class_gradient(W, X, k, lam, delta=1.0):
    f, n = X @ W, np.arange(len(k))
    m = f - f[n, k][:, None] + delta
    G = (m > 0).astype(float)                       # 1 for each class over the margin
    G[n, k] = 0
    G[n, k] = -G.sum(1)                             # Minus the count, for the true class
    g = X.T @ G/len(k)
    g[1:] += lam*W[1:]
    return g


def fit_classes(x, k, K, lam=0.01, steps=5000):
    X, W = np.column_stack([np.ones(len(x)), x]), np.zeros((x.shape[1] + 1, K))
    for i in range(steps):
        W -= class_gradient(W, X, k, lam)/(1 + lam*i)
    return W


#%%%%% SVM with a kernel %%%%%
def linear(a, b):
    return a @ b.T


def square(a, b):
    return (a @ b.T + 1)**2


def gaussian(a, b, width=2.0):
    d = np.sum(a**2, 1)[:, None] + np.sum(b**2, 1) - 2*a @ b.T
    return np.exp(-d/(2*width**2))


def fit_kernel(x, s, kernel, C=1.0, passes=2000, tol=1e-6):
    """Solves for one alpha at a time. Adding 1 to the kernel gives a bias."""
    K = kernel(x, x) + 1
    alpha, f = np.zeros(len(s)), np.zeros(len(s))
    for _ in range(passes):
        biggest = 0
        for i in range(len(s)):
            new = min(max(alpha[i] + (1 - s[i]*f[i])/K[i, i], 0), C)
            step = new - alpha[i]
            if step != 0:
                f += step*s[i]*K[i]
                alpha[i] = new
                biggest = max(biggest, abs(step))
        if biggest < tol*C:
            break
    return alpha


def score(z, x, s, alpha, kernel):
    use = alpha > 0                                 # Only the support vectors matter
    return (kernel(z, x[use]) + 1) @ (alpha[use]*s[use])


def numeric(cost, w, h=1e-6):
    """Gradient from changing one weight at a time."""
    g = np.zeros_like(w)
    for j in np.ndindex(w.shape):
        e = np.zeros_like(w)
        e[j] = h
        g[j] = (cost(w + e) - cost(w - e))/(2*h)
    return g


#%%%%% Run all of the examples %%%%%
if __name__ == '__main__':
    right = lambda guess, truth: 100*np.mean(guess == truth)
    Q = lambda a: 0.5*erfc(a/sqrt(2))
    ones = lambda x: np.column_stack([np.ones(len(x)), x])

    rng = np.random.default_rng(1)
    x, s = two_phases(60, 0.25, rng)
    a = fit_kernel(x, s, linear, C=1000, passes=20000)
    w = (a*s) @ x
    print('Clean: %d support vectors of %d, margin %.2f on each side, line' % ((a > 0).sum(), len(s), 1/np.hypot(*w)),
          np.round(np.r_[(a*s).sum(), w], 3))
    u = a > 0
    b = fit_kernel(x[u], s[u], linear, C=1000, passes=20000)
    print('Trained again with only those samples:', np.round(np.r_[(b*s[u]).sum(), (b*s[u]) @ x[u]], 3))

    rng = np.random.default_rng(1)
    x, s = two_phases(500, 0.6, rng)
    xt, st = two_phases(200000, 0.6, rng)
    print('\nTwo phases: best possible %.1f%%' % (100*(1 - Q(1/0.6))))
    w = fit_linear(x, s)
    print('gradient descent %.1f%%' % right(np.sign(ones(xt) @ w), st), np.round(w, 2))
    for C in (0.001, 0.01, 0.1, 1, 10):
        a = fit_kernel(x, s, linear, C)
        w = (a*s) @ x
        print('C = %-6g %.1f%%, %d support vectors, margin %.2f'
              % (C, right(np.sign(score(xt, x, s, a, linear)), st), (a > 1e-9).sum(), 1/np.hypot(*w)))

    w, b, p = np.array([3., 4.]), -5., np.array([3., 4.])
    far = (w @ p + b)/np.hypot(*w)
    near = p - far*w/np.hypot(*w)
    print('\nDistance: score %g, distance %g, nearest point %s, its score %.1e, with w and b doubled %g'
          % (w @ p + b, far, near, w @ near + b, (2*w @ p + 2*b)/np.hypot(*(2*w))))
    w, b, h = np.array([0.7, -0.4]), 0.2, 1e-6
    dw, db = soft_gradient(w, b, x, s, 0.2)
    test = [(soft_cost(w + h*e, b, x, s, 0.2) - soft_cost(w - h*e, b, x, s, 0.2))/(2*h) for e in np.eye(2)]
    test.append((soft_cost(w, b + h, x, s, 0.2) - soft_cost(w, b - h, x, s, 0.2))/(2*h))
    print('two-class gradient error %.1e' % abs(np.r_[dw, db] - test).max())
    w = fit_linear(x, s, lam=0.01, steps=50000)
    a = fit_kernel(x, s, linear, C=0.2)
    v = np.r_[(a*s).sum(), (a*s) @ x]
    print('lambda 0.01:', w.round(3), ' C = 1/(N lambda) = 0.2:', v.round(3), ' largest difference %.3f' % abs(w - v).max())

    f = np.array([2.0, 2.5, -1.0])                  # Class 0 is the right one
    print('\nScores', f, ': SVM loss %.2f, softmax loss %.2f'
          % (sum(max(0, f[j] - f[0] + 1) for j in (1, 2)), -np.log(np.exp(f[0])/np.exp(f).sum())))
    rng = np.random.default_rng(2)
    x, k = four_phases(500, 0.35, rng)
    xt, kt = four_phases(200000, 0.35, rng)
    W = fit_classes(x, k, 4)
    print('Four phases: best possible %.1f%%, SVM %.1f%%'
          % (100*(1 - Q(1/sqrt(2)/0.35))**2, right((ones(xt) @ W).argmax(1), kt)))
    R = rng.normal(size=W.shape)
    print('largest gradient error %.1e' % abs(numeric(lambda q: class_cost(q, ones(x), k, 0.01), R)
                                              - class_gradient(R, ones(x), k, 0.01)).max())

    rng = np.random.default_rng(1)
    x, s = noise_or_signal(1000, 3.0, rng)
    xv, sv = noise_or_signal(1000, 3.0, rng)
    xt, st = noise_or_signal(100000, 3.0, rng)
    best = np.where(np.exp(-4.5)*np.i0(3*np.hypot(*xt.T)) > 1, 1, -1)
    print('\nNoise or signal: best possible %.1f%%' % right(best, st))
    for name, kernel in (('linear', linear), ('square', square), ('gaussian', gaussian)):
        tries = [(right(np.sign(score(xv, x, s, a, kernel)), sv), -C, a) for C in (0.01, 0.1, 1)
                 for a in [fit_kernel(x, s, kernel, C, passes=300, tol=1e-4)]]
        v, C, a = max(tries, key=lambda q: q[:2])
        print('%-9s C = %-5g %.1f%%, %d support vectors'
              % (name, -C, right(np.sign(score(xt, x, s, a, kernel)), st), (a > 1e-9).sum()))
