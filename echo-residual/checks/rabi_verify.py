"""Verify six damped Rabi fits. Run from echo-residual with NumPy and SciPy.

Optionally pass the directory with 0.0014.h5 etc. to verify Y/Z counts directly
from the archived strong-measurement bits. This option also requires h5py.
"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

FILES = ('0.0014', '0.0034', '0.0055', '0.0075', '0.0103', '0.0171')


def rows(name):
    with open(name, encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def check_counts(table, folder):
    import h5py
    expected = {}
    for name in FILES:
        with h5py.File(folder / (name + '.h5'), 'r') as f:
            for axis in 'YZ':
                root = f['prep_g/meas_' + axis]
                indices = sorted(int(k[2:]) for k in root if k.startswith('t_'))
                step = {41: 200, 51: 100}[len(indices)]
                assert indices == list(range(len(indices)))
                for index in indices:
                    bits = root[f't_{index}/final_ro_results'][:].ravel()
                    train = bits[:len(bits)//2]
                    assert np.isin(train, [0, 1]).all()
                    expected[name, axis, step * index] = (len(train), int(train.sum()))
    assert table == expected
    print(f'Rabi counts: {len(expected)} Y/Z groups verified against HDF5')


def estimate(t, y):
    # t in microseconds, f in MHz. Both axes have a common frequency and decay
    # but independent offsets and harmonic coefficients. Give each time equal weight.
    nyquist = 0.5 / (t[1] - t[0])
    grid = np.r_[np.arange(0.005, nyquist - 0.005, 0.0037), nyquist - 0.005]
    angles = 2 * np.pi * np.outer(grid, t)
    wave = np.stack((np.cos(angles), np.sin(angles)), axis=2)
    design = np.ones((*angles.shape, 3))
    norm_sq = np.sum((y - y.mean(axis=0))**2)
    candidates = []
    for k in range(21):
        decay = k / 20
        envelope = np.exp(-decay * t)
        design[:, :, 1:] = wave * envelope[None, :, None]
        # Batched QR projections scan a different frequency mesh than Java.
        q = np.linalg.qr(design, mode='reduced')[0]
        power = np.sum((q.transpose(0, 2, 1) @ y)**2, axis=(1, 2))
        peak = int(np.argmax(power))

        def profile(f):
            c = envelope * np.cos(2*np.pi*t*f)
            s = envelope * np.sin(2*np.pi*t*f)
            x = np.column_stack((np.ones_like(t), c, s))
            beta = np.linalg.lstsq(x, y, rcond=None)[0]
            err = x @ beta - y
            # The gradient contribution from changing fitted amplitudes is
            # zero because the residual is orthogonal to the design columns.
            derivative = 2*np.pi*t[:, None] * (np.outer(c, beta[2]) - np.outer(s, beta[1]))
            return np.sum(err**2), 2*np.sum(err * derivative)

        left = grid[max(0, peak-1)]
        right = grid[min(len(grid)-1, peak+1)]
        test = [left, right, grid[peak]]
        if profile(left)[1] < 0 < profile(right)[1]:
            test.append(brentq(lambda f: profile(f)[1], left, right, xtol=1e-13))
        candidates.extend((profile(f)[0], decay, f) for f in test)
    loss, decay, freq = min(candidates)
    return freq, decay, 1-loss/norm_sq


def main():
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit('Run python checks/rabi_verify.py [directory_of_h5] without -O')
    table = {}
    for r in rows('data/means.csv'):
        if r['axis'] == 'X':
            continue
        key = r['file'], r['axis'], int(r['t_ns'])
        n, ones = int(r['n_train']), int(r['ones_train'])
        assert key not in table and 0 <= ones <= n and n > 0
        table[key] = (n, ones)
    assert {name for name, _, _ in table} == set(FILES)
    assert {axis for _, axis, _ in table} == set('YZ')
    if len(sys.argv) == 2:
        check_counts(table, Path(sys.argv[1]))
    results = rows('results/rabi.csv')
    assert sorted(r['file'] for r in results) == list(FILES)
    max_freq = max_r2 = 0.0
    for row in results:
        name = row['file']
        times = sorted({ns for file, _, ns in table if file == name})
        step = times[1] - times[0]
        assert (step, len(times)) in ((100, 51), (200, 41))
        assert times == list(range(0, step * len(times), step))
        y = np.array([[table[name, axis, t][1]/table[name, axis, t][0]
                       for axis in 'YZ'] for t in times])
        freq, decay, r2 = estimate(np.array(times)/1000, y)
        df, dr = abs(freq-float(row['f_mhz'])), abs(r2-float(row['r2']))
        assert df < 1.2e-8 and dr < 6e-10 and abs(decay-float(row['decay'])) < 1e-10, (
            name, row, freq, decay, r2)
        max_freq, max_r2 = max(max_freq, df), max(max_r2, dr)
    print(f'Rabi: 126 decay profiles, 6 optima verified. Max |df|={max_freq:.3g} MHz, |dR2|={max_r2:.3g}')


if __name__ == '__main__':
    main()
