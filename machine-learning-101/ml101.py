# Filename: ml101.py
# Author: ohmdsp
#
# Examples for the Machine Learning 101 post. Each part is written out with
# NumPy only, so that you can see how it works.
#
# Run it with:  python ml101.py
#==============================================================
import numpy as np
from math import erfc, sqrt


def sigmoid(a):
    return 1 / (1 + np.exp(-a))


def softmax(a):
    e = np.exp(a - a.max(axis=1, keepdims=True))    # Subtracting the max avoids overflow
    return e / e.sum(axis=1, keepdims=True)


def add_ones(x):
    return np.column_stack([np.ones(len(x)), x])    # Column of ones for the bias


#%%%%% Linear regression %%%%%
def fit_line(x, y):
    a = np.sum((x - x.mean())*(y - y.mean())) / np.sum((x - x.mean())**2)
    return a, y.mean() - a*x.mean()


def fit_polynomial(x, y, degree, lam=0.0):
    X = np.vander(x, degree + 1, increasing=True)   # Columns 1, x, x^2, ...
    if lam == 0:
        return np.linalg.lstsq(X, y, rcond=None)[0]
    return np.linalg.solve(X.T @ X + lam*np.eye(degree + 1), X.T @ y)


def predict_polynomial(w, x):
    return np.vander(x, len(w), increasing=True) @ w


#%%%%% Gradient descent on E(w) = (w - 3)^2 %%%%%
def descend(w, rate, steps):
    path = [w]
    for _ in range(steps):
        w = w - rate*2*(w - 3)
        path.append(w)
    return np.array(path)


#%%%%% Simulated I/Q samples %%%%%
def two_phases(n, sigma, rng, phase=np.pi/6):
    """Signal sent as +1 or -1, turned by a fixed phase, in noise."""
    t = rng.integers(0, 2, n)
    u = np.array([np.cos(phase), np.sin(phase)])
    return (2*t - 1)[:, None]*u + sigma*rng.normal(size=(n, 2)), t


def four_phases(n, sigma, rng):
    k = rng.integers(0, 4, n)
    a = np.pi/4 + k*np.pi/2
    return np.column_stack([np.cos(a), np.sin(a)]) + sigma*rng.normal(size=(n, 2)), k


def noise_or_signal(n, amplitude, rng):
    """Class 0 is noise. Class 1 is a signal with an unknown phase, in noise."""
    t = rng.integers(0, 2, n)
    a = rng.uniform(0, 2*np.pi, n)
    return amplitude*t[:, None]*np.column_stack([np.cos(a), np.sin(a)]) + rng.normal(size=(n, 2)), t


#%%%%% Bayes classifier for two Gaussian classes with the same covariance %%%%%
def fit_gaussians(x, t):
    m0, m1 = x[t == 0].mean(0), x[t == 1].mean(0)
    d = np.where(t[:, None] == 1, x - m1, x - m0)
    C = d.T @ d / (len(x) - 2)
    w = np.linalg.solve(C, m1 - m0)
    b = -0.5*(m1 + m0) @ w + np.log(t.mean()/(1 - t.mean()))
    return np.r_[b, w]


#%%%%% Logistic regression %%%%%
def fit_logistic(x, t, rate=0.5, steps=2000, lam=0.0):
    X, w, cost = add_ones(x), np.zeros(x.shape[1] + 1), []
    for _ in range(steps):
        y = sigmoid(X @ w)
        cost.append(-np.mean(t*np.log(y) + (1 - t)*np.log(1 - y)))
        w -= rate*(X.T @ (y - t)/len(t) + lam*w)
    return w, cost


#%%%%% The same thing for K classes %%%%%
def fit_softmax(x, k, K, rate=0.5, steps=2000):
    X, T = add_ones(x), np.eye(K)[k]                # One-hot targets
    W = np.zeros((X.shape[1], K))
    for _ in range(steps):
        W -= rate*X.T @ (softmax(X @ W) - T)/len(k)
    return W


#%%%%% K-means: find groups without labels %%%%%
def kmeans(x, K, rng, steps=50):
    c = x[rng.choice(len(x), 1)]
    while len(c) < K:                               # Start with points far apart
        d = np.min(((x[:, None] - c)**2).sum(2), axis=1)
        c = np.vstack([c, x[np.argmax(d)]])
    for _ in range(steps):
        g = np.argmin(((x[:, None] - c)**2).sum(2), axis=1)
        c = np.array([x[g == j].mean(0) for j in range(K)])
    return c, g


#%%%%% Neural network with one hidden layer %%%%%
def network(x, p):
    W, b, v, c = p
    z = np.tanh(x @ W + b)                          # Hidden layer
    return sigmoid(z @ v + c), z                    # Output


def gradients(x, t, p):
    W, b, v, c = p
    y, z = network(x, p)
    d = (y - t)/len(t)                              # Error at the output
    h = np.outer(d, v)*(1 - z**2)                   # Error sent back to the hidden layer
    return [x.T @ h, h.sum(0), z.T @ d, d.sum()]


def cross_entropy(x, t, p):
    y = network(x, p)[0]
    return -np.mean(t*np.log(y) + (1 - t)*np.log(1 - y))


def fit_network(x, t, hidden, rng, rate=0.5, steps=5000):
    p = [rng.normal(size=(x.shape[1], hidden)), rng.normal(size=hidden),
         rng.normal(size=hidden), 0.0]
    cost = []
    for _ in range(steps):
        cost.append(cross_entropy(x, t, p))
        p = [q - rate*g for q, g in zip(p, gradients(x, t, p))]
    return p, cost


def check_gradients(x, t, p, h=1e-5):
    """Largest difference from changing one weight at a time."""
    worst, exact = 0, gradients(x, t, p)
    for i in range(4):
        for j in np.ndindex(np.shape(p[i])):
            e = []
            for s in (h, -h):
                q = [np.array(r, dtype=float) for r in p]
                q[i][j] += s
                e.append(cross_entropy(x, t, q))
            worst = max(worst, abs((e[0] - e[1])/(2*h) - np.asarray(exact[i])[j]))
    return worst


#%%%%% Run all of the examples %%%%%
if __name__ == '__main__':
    accuracy = lambda guess, truth: 100*np.mean(guess == truth)
    Q = lambda a: 0.5*erfc(a/sqrt(2))               # Tail of the Gaussian

    print('Line through (1,2) (2,3) (3,5) (4,6): slope %.2f, intercept %.2f'
          % fit_line(np.array([1., 2, 3, 4]), np.array([2., 3, 5, 6])))

    rng = np.random.default_rng(3)
    f = lambda x: np.sin(np.pi*x)
    x, xt = np.linspace(-1, 1, 12), rng.uniform(-1, 1, 1000)
    y, yt = f(x) + 0.2*rng.normal(size=12), f(xt) + 0.2*rng.normal(size=1000)
    print('\nPolynomial   training error   test error   (mean squared)')
    for degree, lam in [(1, 0), (3, 0), (5, 0), (9, 0), (11, 0), (11, 0.01)]:
        w = fit_polynomial(x, y, degree, lam)
        e = [np.mean((predict_polynomial(w, a) - b)**2) for a, b in ((x, y), (xt, yt))]
        print('degree %-3d %-10s %.3f %14.3f   largest weight %.1f'
              % (degree, 'lam=%g' % lam if lam else '', *e, abs(w).max()))

    print('\nGradient descent from w = 10 to the minimum at w = 3')
    for rate in (0.1, 0.4, 0.9, 1.05):
        print('rate %.2f:' % rate, np.round(descend(10., rate, 6), 2))

    rng, sigma = np.random.default_rng(1), 0.6
    x, t = two_phases(500, sigma, rng)
    xt, tt = two_phases(200000, sigma, rng)
    print('\nTwo phases: best possible %.1f%%' % (100*(1 - Q(1/sigma))))
    for name, w in (('Bayes', fit_gaussians(x, t)), ('logistic', fit_logistic(x, t)[0])):
        print('%-9s %.1f%%  weights' % (name, accuracy(add_ones(xt) @ w > 0, tt)), np.round(w, 2))
    print('exact weights', np.round(np.r_[0, 2*np.cos(np.pi/6), 2*np.sin(np.pi/6)]/sigma**2, 2))

    rng, sigma = np.random.default_rng(2), 0.35
    x, k = four_phases(500, sigma, rng)
    xt, kt = four_phases(200000, sigma, rng)
    W = fit_softmax(x, k, 4)
    print('\nFour phases: best possible %.1f%%, softmax %.1f%%'
          % (100*(1 - Q(1/sqrt(2)/sigma))**2, accuracy((add_ones(xt) @ W).argmax(1), kt)))
    print('k-means centers (no labels), distance from the origin and angle:')
    c, _ = kmeans(x, 4, rng)
    print(np.round(np.hypot(*c.T), 2), np.round(np.sort(np.degrees(np.arctan2(c[:, 1], c[:, 0])) % 360), 0))

    rng, A = np.random.default_rng(1), 3.0
    x, t = noise_or_signal(1000, A, rng)
    xt, tt = noise_or_signal(200000, A, rng)
    best = np.exp(-A*A/2)*np.i0(A*np.hypot(*xt.T)) > 1
    w, _ = fit_logistic(x, t)
    print('\nNoise or signal: best possible %.1f%%, logistic %.1f%%'
          % (accuracy(best, tt), accuracy(add_ones(xt) @ w > 0, tt)))
    for hidden in (1, 2, 3, 4, 8):
        p, cost = fit_network(x, t, hidden, rng)
        print('network with %d hidden: training %.1f%%, new samples %.1f%%, cost %.3f'
              % (hidden, accuracy(network(x, p)[0] > 0.5, t), accuracy(network(xt, p)[0] > 0.5, tt), cost[-1]))
    print('largest gradient error %.1e' % check_gradients(x, t, p))
