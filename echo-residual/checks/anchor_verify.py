"""Offline check of phase anchoring. Run from echo-residual with NumPy."""
import csv
import numpy as np


def rows(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f))


def load(name):
    groups = [r for r in rows('data/groups.csv') if r['file'] == name]
    with open('data/' + name + '.bin', 'rb') as fp:
        assert fp.read(4) == b'R25A'
        def matrix(n, scale):
            assert int.from_bytes(fp.read(4), 'big') == n
            ij = np.triu_indices(66)
            m = np.empty((66, 66))
            m[ij] = np.fromfile(fp, dtype='>i4', count=len(ij[0])) * (scale / 1e5)
            m[ij[::-1]] = m[ij]
            return m[:65, :65]
        axes = []
        for axis in 'XYZ':
            odd = []
            length = 0
            for r in groups:
                if r['axis'] != axis:
                    continue
                n = int(r['n_test'])
                m = matrix(n, 1)
                if r['sample'] == 'main':
                    length += int(r['n_train'])
                else:
                    odd.append((int(r['t_ns']), n, m))
            axes.append((matrix(length, 64), odd))
        assert not fp.read(1)
    return axes


def design(rabi, freq, offset, start_time):
    # t is measured from the end of the trial. Add its actual duration
    # for a tone referenced to the start, leaving the Rabi phase untouched.
    t = (np.arange(32) * 40 + offset - 1440) / 1000
    p = t * (2 * np.pi * rabi)
    z = np.column_stack((np.ones(32), np.sin(p), np.cos(p)))
    z = np.c_[z, t[:, None] * z]
    if freq:
        a = 2 * np.pi * freq * (t + start_time / 1000)
        z = np.c_[z, np.sin(a), np.cos(a)]
    return np.kron(np.eye(2), z)


def score(axes, rabi, freq, offset):
    loss = np.zeros((15, 3))
    counts = np.zeros(15)
    for m, odd in axes:
        assert len(odd) == 15
        # All training durations are multiples of 200 ns. Use 2 us
        # as the representative duration for start-referenced training.
        for k, (f, start) in enumerate(((0, False), (freq, False), (freq, True))):
            x = design(rabi, f, 0, 2000 if start else 0)
            c = np.linalg.solve(x.T @ m[:-1, :-1] @ x, x.T @ m[:-1, -1])
            for j, (t, n, a) in enumerate(odd):
                assert t == 2100 + j * 200
                if k == 0:
                    counts[j] += n
                e = np.r_[design(rabi, f, offset, t if start else 0) @ c, -1.]
                loss[j, k] += e @ a @ e
    delta = loss[:, :1] - loss[:, 1:]
    gain = delta.sum(0) / counts.sum()
    se = np.sqrt(15 / 14) * np.linalg.norm(delta - counts[:, None] * gain, axis=0) / counts.sum()
    return np.r_[counts.sum(), loss.sum(0) / counts.sum(), gain, se]


if not __debug__:
    raise SystemExit('Run without -O')
rabi = {r['file']: float(r['f_mhz']) for r in rows('results/rabi.csv')}
keys = ['n', 'base_mse', 'end_mse', 'start_mse', 'end_gain', 'start_gain', 'end_se', 'start_se']
ref = {(r['file'], int(r['f_mhz']), int(r['offset_ns'])): r for r in rows('results/anchor.csv')}
assert len(ref) == 6
for name, offsets in [('0.0103', (0, 20)), ('0.0171', (0,))]:
    axes = load(name)
    for offset in offsets:
        for f in (5, 10):
            expected = [float(ref[name, f, offset][k]) for k in keys]
            np.testing.assert_allclose(score(axes, rabi[name], f, offset), expected, atol=1e-11, rtol=0)
print('Anchor: 6 rows verified using absolute-time phases and lag phases')
