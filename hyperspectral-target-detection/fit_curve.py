# Filename: fit_curve.py
# Author: ohmdsp
#
# Finds a and b in the curve p = (1 - exp(-a z))^b in two ways: by
# maximum likelihood, and by trying values with the neighbor rule.
# Goes with the Hyperspectral Target Detection post.
#
# Needs NumPy, SciPy, and two files from the MUUFL Gulfport data set:
#   muufl_gulfport_campus_w_lidar_1.mat and tgt_img_spectra.mat
#   https://github.com/GatorSense/MUUFLGulfport
#
# Run it with:  python fit_curve.py folder_with_the_files
#==============================================================
import os
import sys
import numpy as np
from scipy.io import loadmat
from scipy.optimize import minimize

folder = sys.argv[1] if len(sys.argv) > 1 else '.'
load = lambda name: loadmat(os.path.join(folder, name), squeeze_me=True, struct_as_record=False)
hsi = load('muufl_gulfport_campus_w_lidar_1.mat')['hsi']
t = load('tgt_img_spectra.mat')['tgt_img_spectra'].spectra[:, 3].astype(float)     # Pea green cloth
X = hsi.Data.astype(float)                              # (rows, columns, bands)
nr, nc, nb = X.shape
valid = hsi.valid_mask > 0

# Leave out the real panels that have the same color
ok = valid.copy()
truth = hsi.groundTruth
for k, kind in enumerate(truth.Targets_Type):
    if kind == 'pea green':
        r, c = int(truth.Targets_rowIndices[k]) - 1, int(truth.Targets_colIndices[k]) - 1
        ok[max(r - 3, 0):r + 4, max(c - 3, 0):c + 4] = False


def scene(seed, share=0.15):
    """Mixes 15 weak targets into the scene, 3 x 3 pixels each. Returns the ACE scores."""
    rng = np.random.default_rng(seed)
    target, count = np.zeros((nr, nc), bool), 0
    while count < 15:
        r, c = rng.integers(5, nr - 8), rng.integers(5, nc - 8)
        if ok[r-2:r+5, c-2:c+5].all() and not target[r-4:r+7, c-4:c+7].any():
            target[r:r+3, c:c+3] = True
            count += 1
    Y, k = X.reshape(-1, nb).copy(), target.ravel()     # (pixels, bands)
    Y[k] = (1 - share)*Y[k] + share*t
    mu = Y[ok.ravel()].mean(0)
    W = np.linalg.inv(np.linalg.cholesky(np.cov(Y[ok.ravel()].T)))      # (bands, bands)
    Z, s = (Y - mu) @ W.T, W @ (t - mu)                 # (pixels, bands) and (bands,)
    co = Z @ s/(np.linalg.norm(Z, axis=1)*np.linalg.norm(s) + 1e-30)
    A = np.clip(np.sign(co)*co**2, 0, 0.9999).reshape(nr, nc)
    A[~valid] = 0
    return A/(1 - A), target                            # z, and where the targets are


def curve(z, a, b):
    return (1 - np.exp(-a*z))**b


def neighbors(p):
    """Probability of a target with 3 or more neighbors in a row."""
    P = np.pad(p, 1)
    ring = [(-1, -1), (-1, 0), (-1, 1), (0, 1), (1, 1), (1, 0), (1, -1), (0, -1)]
    q = [P[1+i:nr+1+i, 1+j:nc+1+j] for i, j in ring]
    total = np.prod(q, 0)                               # All 8
    for n in range(3, 8):                               # A run of exactly n
        for start in range(8):
            v = 1.0
            for k in range(8):
                side = q[(start + k) % 8]
                v = v*(side if k < n else 1 - side)
            total = total + v
    return p*total


def found(score, target, alarms=10):
    """Share of the target pixels found with this many false alarms."""
    limit = np.sort(score[ok & ~target])[-(alarms + 1)]
    return np.mean(score[target] > limit)


#%%%%% Way 1: maximum likelihood, one pixel at a time %%%%%
train = [scene(seed) for seed in range(100, 112)]
zt = np.concatenate([z[target] for z, target in train])
zb = np.concatenate([z[ok & ~target] for z, target in train])


def cost(v):
    a, b = np.exp(v)                                    # Keeps both of them positive
    limit = lambda p: np.clip(p, 1e-9, 1 - 1e-9)
    return -(np.log(limit(curve(zt, a, b))).mean() + np.log(1 - limit(curve(zb, a, b))).mean())


fits = [minimize(cost, np.log(start), method='Nelder-Mead') for start in ((10, 2), (5, 1))]
a, b = np.exp(min(fits, key=lambda fit: fit.fun).x)
print('Maximum likelihood: a = %.1f, b = %.1f' % (a, b))

#%%%%% Way 2: try values, and count the targets found with the neighbors %%%%%
print('Target pixels found with 10 false alarms, for b = 1, 2, 3')
for a2 in (3, 5, 10, 20, 40):
    r = [100*np.mean([found(neighbors(curve(z, a2, b2)), target) for z, target in train]) for b2 in (1, 2, 3)]
    print('  a = %2d:  %.0f%%  %.0f%%  %.0f%%' % (a2, *r))

#%%%%% Test on new places %%%%%
r = []
for seed in range(200, 215):
    z, target = scene(seed)
    r.append([found(m, target) for m in (z, neighbors(curve(z, a, b)), neighbors(curve(z, 10, 2)))])
print('New places: ACE %.0f%%, maximum likelihood %.0f%%, a = 10 and b = 2 %.0f%%' % tuple(100*np.mean(r, 0)))
