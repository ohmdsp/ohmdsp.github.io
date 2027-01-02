# Filename: complex_demo.py
# Author: ohmdsp
#
# Complex-valued neural networks, written out with NumPy only.
# Goes with the Complex-Valued Neural Networks post.
#
# Run it with:  python complex_demo.py
#==============================================================
import numpy as np


#%%%%% Activation functions for complex numbers %%%%%
def split_relu(z):
    return np.maximum(z.real, 0) + 1j*np.maximum(z.imag, 0)


def mod_relu(z, b=-0.5):
    r = np.abs(z)
    return np.maximum(r + b, 0)*z/np.maximum(r, 1e-12)


def cardioid(z):
    return 0.5*(1 + np.cos(np.angle(z)))*z


#%%%%% Simulated data: is the chirp there? %%%%%
def chirp(N=32):
    n = np.arange(N) - (N - 1)/2
    return np.exp(1j*np.pi*0.5*n**2/N)/np.sqrt(N)   # Energy of 1


def recordings(n, rng, amplitude=3.0, phase=np.pi):
    """Half have the chirp, with a random phase between -phase and +phase."""
    s, t = chirp(), rng.integers(0, 2, n)
    noise = rng.normal(size=(n, len(s))) + 1j*rng.normal(size=(n, len(s)))
    turn = np.exp(1j*rng.uniform(-phase, phase, n))
    return amplitude*(t*turn)[:, None]*s + noise, t


#%%%%% Three models. Each one gives its output and its gradients %%%%%
def sigmoid(a):
    return 1/(1 + np.exp(-np.clip(a, -50, 50)))


def parts(x):
    return np.column_stack([x.real, x.imag])


class ComplexNeuron:
    """y = sigmoid(|sum of w*x|^2 + b), with complex weights."""
    def __init__(self, N, rng):
        self.p = [0.1*(rng.normal(size=N) + 1j*rng.normal(size=N)), np.array(-1.0)]

    def output(self, x):
        self.u = x @ self.p[0]
        return sigmoid(np.abs(self.u)**2 + self.p[1])

    def gradients(self, x, t):
        d = (self.output(x) - t)/len(t)
        return [2*x.conj().T @ (d*self.u), d.sum()]


class RealPair:
    """The same formula with two free real neurons: twice as many weights."""
    def __init__(self, N, rng):
        self.p = [0.1*rng.normal(size=(2*N, 2)), np.array(-1.0)]

    def output(self, x):
        self.u = parts(x) @ self.p[0]
        return sigmoid((self.u**2).sum(1) + self.p[1])

    def gradients(self, x, t):
        d = (self.output(x) - t)/len(t)
        return [2*parts(x).T @ (d[:, None]*self.u), d.sum()]


class RealNetwork:
    """One hidden layer of 16 tanh units. I and Q are separate inputs."""
    def __init__(self, N, rng, hidden=16):
        self.p = [rng.normal(size=(2*N, hidden))/np.sqrt(2*N), np.zeros(hidden),
                  rng.normal(size=hidden)/np.sqrt(hidden), np.array(0.0)]

    def output(self, x):
        self.z = np.tanh(parts(x) @ self.p[0] + self.p[1])
        return sigmoid(self.z @ self.p[2] + self.p[3])

    def gradients(self, x, t):
        d = (self.output(x) - t)/len(t)
        h = np.outer(d, self.p[2])*(1 - self.z**2)
        return [parts(x).T @ h, h.sum(0), self.z.T @ d, d.sum()]


def cost(model, x, t):
    y = np.clip(model.output(x), 1e-12, 1 - 1e-12)
    return -np.mean(t*np.log(y) + (1 - t)*np.log(1 - y))


def train(model, x, t, xv, tv, rng, rate=0.01, steps=1500, batch=100):
    """Adam, keeping the weights that do best on the validation samples."""
    m, v = [0*q for q in model.p], [0*np.abs(q) for q in model.p]
    best, keep = np.inf, None
    for i in range(1, steps + 1):
        j = rng.integers(0, len(t), batch)
        for k, g in enumerate(model.gradients(x[j], t[j])):
            m[k] = 0.9*m[k] + 0.1*g
            v[k] = 0.999*v[k] + 0.001*np.abs(g)**2
            model.p[k] = model.p[k] - rate*(m[k]/(1 - 0.9**i))/(np.sqrt(v[k]/(1 - 0.999**i)) + 1e-8)
        if i % 25 == 0:
            c = cost(model, xv, tv)
            if c < best:
                best, keep = c, [q.copy() for q in model.p]
    model.p = keep
    return model


def size(model):
    return sum(q.size*(2 if np.iscomplexobj(q) else 1) for q in model.p)


def gradient_error(model, x, t, h=1e-6):
    """Largest difference from changing one real number at a time."""
    exact, worst = model.gradients(x, t), 0
    for k, q in enumerate(model.p):
        for j in np.ndindex(q.shape):
            for unit in ((1, 1j) if np.iscomplexobj(q) else (1,)):
                e = []
                for s in (h, -h):
                    model.p[k] = q.copy()
                    model.p[k][j] += s*unit
                    e.append(cost(model, x, t))
                model.p[k] = q
                g = exact[k][j] if np.ndim(exact[k]) else exact[k]
                worst = max(worst, abs((e[0] - e[1])/(2*h) - (np.conj(unit)*g).real))
    return worst


MODELS = (('complex neuron', ComplexNeuron), ('two real neurons', RealPair), ('real network', RealNetwork))


#%%%%% Run all of the examples %%%%%
if __name__ == '__main__':
    w, z = 0.8 + 0.6j, 2 + 1j
    M = np.array([[w.real, -w.imag], [w.imag, w.real]])
    print('w*z =', w*z, ' matrix:', M @ [z.real, z.imag], ' |w| = %.1f, angle %.1f degrees' % (abs(w), np.degrees(np.angle(w))))

    rng = np.random.default_rng(1)
    z = rng.normal(size=1000) + 1j*rng.normal(size=1000)
    turn = np.exp(0.7j)
    for f in (split_relu, mod_relu, cardioid):
        print('%-11s turn first or last, largest difference %.2f' % (f.__name__, abs(f(turn*z) - turn*f(z)).max()))

    right = lambda y, t: 100*np.mean((y > 0.5) == t)
    N, s = 32, chirp()
    xt, tt = recordings(50000, rng)
    c = np.abs(xt @ s.conj())
    best = right(np.exp(-4.5)*np.i0(3*c) > 1, tt)
    e = (np.abs(xt)**2).sum(1)
    energy = max(right(e > q, tt) for q in np.linspace(50, 100, 201))
    print('\nMatched filter %.1f%%, energy only %.1f%%' % (best, energy))

    for name, model in MODELS:
        m = model(N, rng)
        x, t = recordings(50, rng)
        print('%-17s %4d numbers, gradient error %.0e' % (name, size(m), gradient_error(m, x, t)))

    print('\nRight on new recordings, average of 5 runs')
    print('training   ' + ''.join('%-18s' % n for n, _ in MODELS))
    for n in (100, 300, 1000, 3000, 10000):
        r = np.zeros((5, 3))
        for run in range(5):
            x, t = recordings(n, rng)
            xv, tv = recordings(max(n//4, 50), rng)
            for k, (name, model) in enumerate(MODELS):
                r[run, k] = right(train(model(N, rng), x, t, xv, tv, rng).output(xt), tt)
        print('%-10d ' % n + ''.join('%-18s' % ('%.1f%%' % q) for q in r.mean(0)))

    print('\nTrained only with phases from -45 to 45 degrees (3000 recordings)')
    x, t = recordings(3000, rng, phase=np.pi/4)
    xv, tv = recordings(750, rng, phase=np.pi/4)
    xs, ts = recordings(50000, rng, phase=np.pi/4)
    for name, model in MODELS:
        m = train(model(N, rng), x, t, xv, tv, rng)
        print('%-17s same phases %.1f%%, all phases %.1f%%' % (name, right(m.output(xs), ts), right(m.output(xt), tt)))
        if model is ComplexNeuron:
            w = m.p[0]
            print('   match between its weights and the matched filter: %.3f' % (abs(w @ s)/np.linalg.norm(w)))
