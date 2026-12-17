"""Offline independent check of all continuous-response injections.

From echo-residual run OPENBLAS_NUM_THREADS=1 python checks/injection_verify.py.
For each axis replace the training data by a square pseudo-design D with
D.T @ D = training moments. Fit all 144 perturbed responses simultaneously
by QR projection for selection, then SVD least squares for testing. No Java
fit, scan, selected frequency or sign count is used as input to the analysis.
"""
import csv
from itertools import product
from pathlib import Path

import numpy as np

TIME = np.arange(32)/25  # microseconds
CASES = list(product((3.125, 6.25, 9.25), (.0025, .005, .01, .015, .02, .03), range(0, 360, 45)))
FREQ = np.sort(np.r_[np.arange(60, 231)/20., 3.125])
SEARCH = ('0.0014', '0.0103', '0.0171')


def rows(path):
    with open(path, encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def data(name, groups):
    """Return each axis's design factor and the test moments sorted by duration."""
    raw = Path('data', name + '.bin').read_bytes()
    assert raw[:4] == b'R25A'
    # 31 test matrices followed by one pooled training matrix, per axis.
    tri = np.triu_indices(66)
    rec = np.frombuffer(raw, '>i4', offset=4).reshape(3, 32, 1+len(tri[0]))
    matrices = np.empty((3, 32, 66, 66))
    matrices[:, :, tri[0], tri[1]] = rec[:, :, 1:]/1e5
    matrices[:, :, tri[1], tri[0]] = rec[:, :, 1:]/1e5
    result = []
    for i, label in enumerate('XYZ'):
        meta = [r for r in groups if r['file'] == name and r['axis'] == label]
        times = np.array([int(r['t_ns']) for r in meta])
        assert len(times) == 31 and (np.diff(times) > 0).all()
        counts = np.array([int(r['n_test']) for r in meta])
        assert np.array_equal(counts, rec[i, :31, 0])
        keep = times % 200 == 0
        train_n = sum(int(r['n_train']) for r, k in zip(meta, keep) if k)
        assert train_n == rec[i, 31, 0]
        design = np.linalg.cholesky(matrices[i, 31] * 64).T
        if i:
            assert np.array_equal(times[keep], main_times)
        main_times = times[keep]
        result.append((design, train_n, matrices[i, :31][keep], int(counts[keep].sum())))
    return result


def targets(design, n):
    # One column per case. The real response is column 64. Only I is perturbed.
    f, rms, deg = np.array(CASES).T
    u = np.zeros((66, len(CASES)))
    u[:32] = np.cos(2*np.pi*np.outer(TIME, f) + np.deg2rad(deg))
    u *= rms * np.sqrt(n) / np.linalg.norm(design @ u, axis=0)
    u[64] = 1.
    return u


def basis(rabi, probe=None):
    t = TIME - TIME.mean()
    ph = 2*np.pi*t*rabi
    z = np.column_stack([np.ones(32), t, np.sin(ph), np.cos(ph), t*np.sin(ph), t*np.cos(ph)])
    if probe is not None:
        h = 2*np.pi*t*probe
        z = np.column_stack([z, np.sin(h), np.cos(h)])
    # Use a centered time origin, span-equivalent for both sine/cosine pairs.
    return np.pad(np.kron(np.eye(2), np.linalg.qr(z)[0]), ((0, 2), (0, 0)))


def scan(axes, rabi):
    # The extra training gain equals squared projection onto the new directions
    # after removing the space already spanned by the base model.
    gain = np.zeros((len(FREQ), len(CASES)))
    total = 0
    for design, n, _, _ in axes:
        total += n
        y = design @ targets(design, n)
        q = np.linalg.qr(design @ basis(rabi))[0]
        nullspace = np.eye(66) - q @ q.T
        for j, f in enumerate(FREQ):
            phase = 2*np.pi*f*TIME
            waves = np.kron(np.eye(2), np.column_stack([np.cos(phase), np.sin(phase)]))
            new = np.linalg.qr(nullspace @ design[:, :64] @ waves)[0]
            gain[j] += np.sum((new.T @ y)**2, axis=0)
    return gain / total


def flips(k):
    # java.util.Random(seed).nextBoolean uses bit 47 of the updated state.
    mult = 25214903917
    state = mult ^ 250172
    signs = np.empty(19999*k)
    for i in range(len(signs)):
        state = (mult*state + 11) % (1 << 48)
        signs[i] = 1 if state >= (1 << 47) else -1
    return signs.reshape(19999, k)


def evaluate(axes, rabi, selected):
    diff = np.zeros((len(axes[0][2]), len(CASES)))
    total = 0
    for design, n, held, n_test in axes:
        total += n_test
        y = targets(design, n)

        def errors(z, targets):
            coef = np.linalg.lstsq(design @ z, design @ targets, rcond=None)[0]
            residual = targets - z @ coef
            return np.sum(residual * (held @ residual), axis=1)

        diff += errors(basis(rabi), y)
        for f in np.unique(selected):
            mask = selected == f
            diff[:, mask] -= errors(basis(rabi, f), y[:, mask])
    observed = diff.sum(axis=0)
    simulated = flips(len(diff)) @ diff
    hits = np.sum(simulated >= observed - 1e-10, axis=0)
    return observed/total, (1+hits)/20000


def main():
    if not __debug__:
        raise SystemExit('Run without -O')
    groups = rows('data/groups.csv')
    rabies = {r['file']: float(r['f_mhz']) for r in rows('results/rabi.csv')}
    assert len(rabies) == 6 and len(FREQ) == 172 and len(CASES) == 144
    train = np.stack([scan(data(file, groups), rabies[file]) for file in SEARCH])
    selected = FREQ[train.min(axis=0).argmax(axis=0)]
    tests = [evaluate(data(file, groups), rabi, selected) for file, rabi in rabies.items()]
    gains, p = np.array(tests).transpose(1, 0, 2)
    low, high = gains.min(axis=0), p.max(axis=0)
    positives = (gains > 0).sum(axis=0)
    passed = (low > 0) & (high < .05)
    actual = rows('results/injection.csv')
    assert len(actual) == len(CASES)
    for i, r in enumerate(actual):
        assert (float(r['injected_mhz']), float(r['rms']), int(r['phase_deg'])) == CASES[i]
        assert float(r['selected_mhz']) == selected[i], (i, selected[i], r)
        assert float(r['max_p']) == high[i], (i, high[i], r)
        assert int(r['positive_modes']) == positives[i], (i, positives[i], r)
        assert int(r['pass_all']) == int(passed[i]), (i, passed[i], r)
    delta = np.max(np.abs(low - np.array([float(r['min_gain']) for r in actual])))
    assert delta < 1e-12, delta
    print(f'Injections: 144 searches, max p, sign counts and {passed.sum()} passes checked. '
          f'Max abs error in minimum gain {delta:.3g}')


if __name__ == '__main__':
    main()
