"""Reconstruct PTB points and check the sideband fits via NumPy SVD."""
import os
for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[name] = '1'

import csv
import numpy as np


def rows(path):
    with open(path, encoding='utf-8') as f:
        return list(csv.DictReader(f))


def axis(unit, field):
    ticks = [r for r in rows('data/optical_ticks.csv') if r['axis'] == unit]
    slope, start = np.polyfit([float(r['value']) for r in ticks],
                              [float(r['coordinate_pt']) for r in ticks], 1)
    coords = [float(r[field]) for r in rows('data/optical_bins.csv')]
    return (np.array(coords) - start) / slope


t, y = axis('h', 'x_pt'), axis('mHz', 'y_pt')
day = 86164.0905 / 3600
u, v, d = np.deg2rad([108.5, 74.2, 71.1])
gain = (np.sqrt(8/9) * np.sinc(1.5 / day)
        * abs(np.sin(u)**3 * np.cos(u) * np.exp(3j*d) - np.sin(v)**3 * np.cos(v)))
group = np.floor(t / 24)
blocks = np.unique(group)
results = rows('results/seasonal.csv')
assert [int(r['k']) for r in results] == [0, 1, 2]


def harmonics(freqs):
    a = 2 * np.pi * t[:, None] * np.array(freqs)
    return np.column_stack((np.cos(a), np.sin(a)))


target = harmonics([3/day, 4/day])
for k in range(5):
    freqs = [1/day, 2/day]
    for j in range(-k, k+1):
        for m in range(1, 5):
            f = m/24 + j*(1/day - 1/24)
            if min(abs(f - a) for a in freqs) > 1e-12:
                freqs.append(f)
    z = np.column_stack((np.ones_like(t), t/5000, harmonics(freqs)))
    x = np.column_stack((target, z))
    n, p = x.shape
    # Loss of two independent quadratures for each exact overlap.
    assert np.linalg.matrix_rank(x) - np.linalg.matrix_rank(z) == min(4, 2*(4-k))
    if k >= 3:
        continue
    beta = np.linalg.lstsq(x, y, rcond=None)[0]
    residual = y - x @ beta
    projector = np.linalg.pinv(x)[:4]
    scores = np.array([projector[:, group == b] @ residual[group == b] for b in blocks])
    g = len(blocks)
    cov = g/(g-1) * (n-1)/(n-p) * scores.T @ scores
    norm = np.linalg.norm(beta[:4])
    radius = np.sqrt(9.487729036781154 * np.linalg.eigvalsh(cov)[-1])
    bound = (norm + radius) / gain
    expected = [k, len(freqs)+2, p, n, g, np.hypot(beta[0], beta[2]),
                np.hypot(beta[1], beta[3]), norm, radius, norm+radius,
                gain, bound, bound/.642121]
    np.testing.assert_allclose(list(map(float, results[k].values())), expected,
                               rtol=1e-8, atol=1e-8)
    print(f'k={k}  p={p}  |g| upper={bound:.6f} mHz  cond(X)={np.linalg.cond(x):.2f}')
print('Seasonal fits, clustered covariances and ranks for k=0..4 verified.')
