"""Verify the residual-frequency search directly on individual HDF5 records.

Run from echo-residual as
    OPENBLAS_NUM_THREADS=1 python checks/raw_verify.py /path/to/h5
Each source is named by amplitude, e.g. 0.0014.h5. Requires h5py, NumPy, SciPy.
No stored covariance matrices or model coefficients are used.
"""
import csv
import sys
from pathlib import Path

import h5py
import numpy as np
from scipy.optimize import minimize_scalar

DISCOVERY = ('0.0014', '0.0103', '0.0171')
REPLICATION = ('0.0034', '0.0055', '0.0075')
GRID = np.sort(np.r_[np.arange(60, 231) / 20, 3.125])


def check(value, message):
    if not value:
        raise ValueError(message)


def table(name):
    with open(Path('results') / (name + '.csv'), newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


def rabi(fractions, step):
    """Unweighted two-channel damped sinusoid, solved by QR on a finer mesh."""
    t = np.arange(len(fractions)) * (step * 0.001)
    frequencies = np.arange(2, int(round(500 / step * 400)) - 1) / 400
    phase = 2 * np.pi * np.outer(frequencies, t)
    waves = np.stack((np.sin(phase), np.cos(phase)), axis=-1)
    design = np.ones((len(frequencies), len(t), 3))
    fits = []
    for decay in np.arange(21) / 20:
        envelope = np.exp(-decay * t)
        design[:, :, 1:] = waves * envelope[None, :, None]
        q, _ = np.linalg.qr(design)
        scores = np.sum((q.transpose(0, 2, 1) @ fractions)**2, axis=(1, 2))
        k = scores.argmax()

        def objective(f):
            x = np.column_stack((np.ones_like(t), envelope * np.sin(2 * np.pi * f * t),
                                 envelope * np.cos(2 * np.pi * f * t)))
            return np.linalg.norm(fractions - x @ np.linalg.lstsq(x, fractions, rcond=None)[0])**2

        freq = frequencies[k]
        if 0 < k < len(frequencies) - 1:
            opt = minimize_scalar(objective, bracket=(frequencies[k-1], freq, frequencies[k+1]),
                                  method='brent', options={'xtol': 1e-11})
            check(opt.success, 'Rabi fit did not converge')
            freq = opt.x
        fits.append((objective(freq), freq))
    return min(fits)[1]


def records(h5, mode):
    """Split before centering. The actual bin timestamps determine window membership."""
    duration_step = 100 if mode in DISCOVERY[1:] else 200
    n_times = 51 if duration_step == 100 else 41
    fractions = np.empty((n_times, 2))
    sets = []
    for axis in 'XYZ':
        train, valid = [], {}
        source = h5['prep_g/meas_' + axis]
        check(len(source) == n_times, mode + ' duration count')
        for index in range(n_times):
            duration = index * duration_step
            g = source['t_' + str(index)]
            y = g['final_ro_results'][()].ravel()
            n = len(y) // 2
            check(n > 0 and np.isin(y, [0, 1]).all(), mode + ' binary labels')
            if axis != 'X':
                fractions[index, 'YZ'.index(axis)] = y[:n].mean()
            if duration < 2000:
                continue
            times = np.rint(g['time_axis_binned'][()] * 1e9).astype(int)
            ix = np.flatnonzero((times >= duration - 1440) & (times < duration - 160))
            stride = 2 if mode == '0.0171' else 1
            shift = 20 if mode == '0.0103' and duration % 200 else 0
            expected = duration - 1440 + shift + np.arange(32 * stride) * (40 // stride)
            np.testing.assert_array_equal(times[ix], expected)
            x = np.empty((len(y), 65))
            for offset, channel in ((0, 'I'), (32, 'Q')):
                bins = g[channel + '_binned'][:, ix[0]:ix[-1]+1]
                x[:, offset:offset+32] = bins.reshape(len(y), 32, stride).mean(2)
            x[:, -1] = y
            x -= x[:n].mean(0)
            if duration % 200 == 0:
                train.append(x[:n])
            valid[duration] = x[n:]
        # QR compresses [voltages, labels] without forming or inverting X'X.
        a = np.vstack(train)
        sets.append((len(a), np.linalg.qr(a, mode='r'), valid))
    return rabi(fractions, duration_step), sets


def basis(f, extra=None):
    # Recenter the time coordinate and orthonormalize to stabilize low-frequency fits.
    u = (np.arange(32) - 15.5) * 0.04
    c, s = np.cos(2 * np.pi * u * f), np.sin(2 * np.pi * u * f)
    b = np.column_stack((np.ones_like(u), c, s, u, u*c, u*s))
    if extra is not None:
        b = np.column_stack((b, np.cos(2*np.pi*u*extra), np.sin(2*np.pi*u*extra)))
    return np.kron(np.eye(2), np.linalg.qr(b)[0])


def fit(r, b):
    w = b @ np.linalg.lstsq(r[:, :-1] @ b, r[:, -1], rcond=None)[0]
    return np.r_[w, -1.0]


def scan(sets, f):
    losses = []
    for extra in [None, *GRID]:
        b = basis(f, extra)
        losses.append(sum(np.linalg.norm(r @ fit(r, b))**2 for _, r, _ in sets))
    return (losses[0] - np.array(losses[1:])) / sum(n for n, _, _ in sets)


def flips(k):
    # java.util.Random(250172).nextBoolean() consumed in ascending duration order.
    multiplier = 25214903917
    state = 250172 ^ multiplier
    def stream():
        nonlocal state
        for _ in range(k * 19999):
            state = (state * multiplier + 11) % (2**48)
            yield 1 if state >= 2**47 else -1
    return np.fromiter(stream(), np.int8).reshape(19999, k)


def test(sets, f, extra, sample):
    durations = sorted(t for t in sets[0][-1] if bool(t % 200) == (sample == 'odd'))
    sse = np.zeros((len(durations), 2))
    counts = np.zeros(len(durations), int)
    for _, r, valid in sets:
        both = np.column_stack((fit(r, basis(f)), fit(r, basis(f, extra))))
        for j, t in enumerate(durations):
            errors = valid[t] @ both
            sse[j] += (errors**2).sum(0)
            counts[j] += len(errors)
    d = sse[:, 0] - sse[:, 1]
    n = counts.sum()
    gain = d.sum() / n
    se = np.linalg.norm(d - counts * gain) * np.sqrt(len(d)/(len(d)-1)) / n
    hits = int((flips(len(d)) @ d >= d.sum() - 1e-10).sum())
    return dict(n=n, base_mse=sse[:, 0].sum()/n, full_mse=sse[:, 1].sum()/n,
                gain=gain, se=se, hits=hits, p=(hits+1)/20000)


def calculate(folder, published):
    gains = {}
    scores = {}
    old = {}
    for mode in DISCOVERY + REPLICATION:
        with h5py.File(folder / (mode + '.h5')) as h5:
            f, sets = records(h5, mode)
        print(mode, 'independent Rabi MHz', round(f, 8), flush=True)
        if published:
            # After checking the fitted frequency, match the reported rounding.
            np.testing.assert_allclose(f, published[mode], rtol=0, atol=1e-6)
            f = published[mode]
        if mode in DISCOVERY:
            gains[mode] = scan(sets, f)
            old[mode] = (sets, f)
            if len(old) < len(DISCOVERY):
                continue
            best = GRID[np.min(np.vstack(list(gains.values())), axis=0).argmax()]
            print('Training-only maximin frequency MHz', best, flush=True)
            for file, (raw, freq) in old.items():
                scores[file, 'main'] = test(raw, freq, best, 'main')
                if file in DISCOVERY[1:]:
                    scores[file, 'odd'] = test(raw, freq, best, 'odd')
            old.clear()
        else:
            scores[mode, 'main'] = test(sets, f, best, 'main')
    return gains, best, scores


def verify(folder):
    published = {r['file']: float(r['f_mhz']) for r in table('rabi')}
    check(set(published) == set(DISCOVERY + REPLICATION), 'Rabi files')
    gains, best, scores = calculate(folder, published)
    expected = {(r['file'], float(r['f_mhz'])): float(r['train_gain'])
                for r in table('scan') if r['file'] in DISCOVERY}
    check(len(expected) == 3 * len(GRID), 'Search grid size')
    err = max(abs(expected[file, f] - gain) for file, row in gains.items()
              for f, gain in zip(GRID, row))
    check(err < 1e-8, 'Train gain error ' + str(err))
    print('516 training gains, maximum absolute difference', err)
    rows = {(r['file'], r['sample']): r for r in table('test')}
    check(set(rows) == set(scores), 'Unexpected validation sets')
    error = 0.0
    for k, pred in scores.items():
        row = rows[k]
        check(best == float(row['f_mhz']), 'Frequency changed')
        for field in ['n', 'hits', 'p']:
            check(pred[field] == float(row[field]), (k, field, pred[field], row[field]))
        for field in ['base_mse', 'full_mse', 'gain', 'se']:
            error = max(error, abs(pred[field] - float(row[field])))
    check(error < 1e-8, 'Validation error ' + str(error))
    print('Six main and two odd-duration checks, maximum absolute difference', error)


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('python checks/raw_verify.py path/to/h5')
    verify(Path(sys.argv[1]))
