"""Independent exact controls for L=18. Run from the module with Python 3."""
import argparse
import csv
from functools import lru_cache
import math
import os
from pathlib import Path

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.stats import binom
from scipy.optimize import least_squares

L = 18
CHARGES = (9, 10)
AXES = {"total": 2500, "per_charge_80pct": 4000}
BUDGETS = sorted(base*2**step for base in AXES.values() for step in range(8))
I = np.eye(2)
CX = np.eye(4)[[0, 1, 3, 2]]
XC = np.eye(4)[[0, 3, 2, 1]]
ROOT = Path(__file__).resolve().parents[1]


def rz(theta):
    return np.diag(np.exp(np.array([-0.5j, 0.5j]) * theta))


def ry(theta):
    c, s = np.cos(theta / 2), np.sin(theta / 2)
    return np.array([[c, -s], [s, c]])


def gate(theta):
    """Explicit elementary gates in the convention |left,right>."""
    a, b, c, d, e, f = theta
    return (np.kron(rz(e - np.pi / 2), rz(f)) @ XC @
            np.kron(I, ry(2*d - np.pi / 2)) @ CX @
            np.kron(rz(2*c - np.pi / 2), ry(np.pi / 2 - 2*d)) @ XC @
            np.kron(rz(a), rz(b + np.pi / 2)))


def circuit(p, seed):
    rng = np.random.RandomState(seed)
    mask = rng.binomial(1, p, L*(L-1)).reshape(L-1, L)
    layers = [[(j, gate(4*np.pi*rng.rand(6))) for j in range(t % 2, L-1, 2)]
              for t in range(L)]
    for layer in layers:
        for _, g in layer:
            assert np.max(np.abs(g.conj().T @ g - np.eye(4))) < 1.e-13
            assert np.max(np.abs(g[[0, 3]][:, [1, 2]])) < 1.e-13
    return np.argwhere(mask), layers


@lru_cache(None)
def sector(q):
    w = np.arange(1 << L, dtype=np.int32)
    basis = w[np.bitwise_count(w) == q]
    # Bit j of the basis index represents qubit j.
    pairs = []
    for j in range(L-1):
        pair = (basis >> j) & 3
        ids = [np.flatnonzero(pair == k) for k in (0, 2, 1, 3)]
        assert np.all((basis[ids[1]] ^ (3 << j)) == basis[ids[2]])
        pairs.append(ids)
    return basis, pairs


def enumerate_born(layers, locs, q):
    basis, pairs = sector(q)
    amps = np.full(len(basis), 1/math.sqrt(len(basis)), dtype=np.complex128)
    out = np.zeros(1 << len(locs))

    def dfs(a, t, k, code):
        if k == len(locs):
            out[code] = np.vdot(a, a).real
            return
        next_t, j = locs[k]
        while t <= next_t:
            for left, u in layers[t]:
                zz, zo, oz, oo = pairs[left]
                a[zz] *= u[0, 0]
                a[oo] *= u[3, 3]
                x, y = a[zo], a[oz]
                a[zo] = u[1, 1]*x + u[1, 2]*y
                a[oz] = u[2, 1]*x + u[2, 2]*y
            t += 1
        # Outcomes packed from earliest to latest, starting at bit 0.
        b = (basis >> j) & 1
        dfs(a * (1-b), t, k+1, code)
        dfs(a * b, t, k+1, code | (1 << k))

    dfs(amps, 0, 0, 0)
    assert abs(out.sum() - 1) < 2.e-12 and np.min(out) >= 0
    return out / out.sum()


def first_row(layers, q):
    """All qubits measured after layer 0. Dicke amplitudes factor by U(1)."""
    basis = sector(q)[0]
    prob = np.full(len(basis), 1/len(basis))
    for j, u in layers[0]:
        i = 2*((basis >> j)&1) + ((basis >> (j+1))&1)
        prob *= np.abs(u.sum(axis=1)[i])**2
    assert abs(prob.sum()-1) < 2.e-12
    return prob / prob.sum()


def choose_first(n, p, q):
    """P(X>Y)+P(X=Y)/2 for independent Bin(n,p), Bin(n,q)."""
    if p == q:
        return 0.5
    # Omitted probability mass at most 2e-14 per expectation.
    lo, hi = binom.ppf([1.e-14, 1-1.e-14], n, p)
    x = np.arange(int(lo), int(hi)+1)
    mass = binom.pmf(x, n, p)
    assert abs(mass.sum()-1) < 2.e-10
    return mass @ ((binom.cdf(x-1, n, q)+binom.cdf(x, n, q))/2)


def histogram(a, b, n):
    # Balanced training labels. Dependence between histogram bins does not
    # enter the mean test accuracy, by linearity of expectation.
    win = np.array([choose_first(n, x, y) for x, y in zip(a, b)])
    rev = np.array([choose_first(n, y, x) for x, y in zip(a, b)])
    assert np.max(np.abs(win+rev-1)) < 4.e-10
    return 0.5*(win @ a + (1-win) @ b)


def fits(y):
    """Fit MSE in probability units on first five points only."""
    y = y[:5]
    x = np.arange(5) * math.log(2)
    slope, intercept = np.polyfit(x, np.log(y), deg=1)
    yield "log", math.exp(intercept), -slope, 0.0
    # Normalization is common to all five MSEs and does not alter the minimum.
    z = y / y[0]
    for floor in (False, True):
        def residual(v):
            return v[0] * np.exp(-v[1]*x) + (v[2] if floor else 0.0) - z

        best = min((least_squares(residual,
                    [1., b] + ([0.001] if floor else []),
                    bounds=([0., .001] + ([0.] if floor else []),
                            [np.inf, 8.] + ([np.inf] if floor else [])),
                    ftol=1.e-14, xtol=1.e-14, gtol=1.e-14)
                    for b in (0.2, 1., 2., 4.)), key=lambda r: r.cost)
        assert best.success
        if not floor:
            raw = best.x * np.array([y[0], 1.])
            yield "raw", *raw, 0.
        elif best.x[2] <= 1.e-12:
            yield "floor", *raw, 0.
        else:
            yield "floor", best.x[0]*y[0], best.x[1], best.x[2]*y[0]


def exact_target(distributions):
    """Least even total budget for p=1 at <=1pp RMS, with fixed class counts."""
    def rms(n):
        gaps = [0.25 * sum(z @ ((1-z)**n) for z in ab) for ab in distributions]
        return np.sqrt(np.mean(np.square(gaps)))

    low, high = 0, 1_000_000
    assert rms(low) > 0.01 >= rms(high)
    while high-low > 1:
        m = (low+high)//2
        if rms(m) <= 0.01:
            high = m
        else:
            low = m
    return 2*high, 100*rms(low), 100*rms(high)


def axis(total):
    for name, base in AXES.items():
        if total in [base*2**step for step in range(8)]:
            return name, 2500*total//base
    raise ValueError(total)


def save(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        for row in rows:
            w.writerow([f"{x:.15g}" if isinstance(x, (float, np.floating)) else x
                        for x in row])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--exact-dir", type=Path, help="directory with q9.bin and q10.bin")
    args = parser.parse_args()
    branches = []
    scores, forecasts, targets, dense = [], [], [], []
    for p, seeds, limit in [(0.01, range(1, 11), None), (0.1, [10], 8), (1., range(1, 11), L)]:
        summary = {s: [] for s in BUDGETS}
        for seed in seeds:
            locs, layers = circuit(p, seed)
            loc = locs[:limit]
            if p == 1.:
                a, b = (first_row(layers, q) for q in CHARGES)
                dense.append((a, b))
                ideal = 1.
            else:
                a, b = (enumerate_born(layers, loc, q) for q in CHARGES)
                ideal = np.maximum(a, b).sum()/2
                locations = " ".join(f"{t}.{j}" for t, j in loc)
                for code, (x, y) in enumerate(zip(a, b)):
                    branches.append((p, seed, len(locs), len(loc), locations, code, x, y))
                if p == 0.1 and args.exact_dir:
                    assert len(locs) == 20
                    for q, expected in zip(CHARGES, (a, b)):
                        data = np.fromfile(args.exact_dir/f"q{q}.bin", dtype="<f8")
                        assert len(data) == 1 << len(locs)
                        err = np.abs(data.reshape(-1, 256).sum(axis=0) - expected)
                        print(f"Q={q} 8-bit marginals max abs {err.max():.6g}, L1 {err.sum():.6g}")
                        assert err.max() < 1.e-11
            for total in BUDGETS:
                n = total // 2
                if p == 1.:
                    # Supports do not intersect. A test row is wrong with
                    # probability 1/2 only if unseen within its own class.
                    hist = 1 - 0.25*sum(z @ ((1-z)**n) for z in (a, b))
                else:
                    hist = histogram(a, b, n)
                assert 0.5-1.e-10 <= hist <= ideal+1.e-10
                scores.append((p, seed, len(loc), total, 100*ideal, 100*hist, 100*(ideal-hist),
                               100*(ideal-hist), *axis(total)))
                summary[total].append((ideal, hist))
        mse = {}
        for total in BUDGETS:
            mean = np.mean(summary[total], axis=0)
            d = 100*(mean[0]-mean[1])
            mse[total] = np.mean([ (x-y)**2 for x, y in summary[total] ])
            scores.append((p, "mean", "", total, 100*mean[0], 100*mean[1], d,
                           100*np.sqrt(mse[total]), *axis(total)))
            print(f"p={p} train={total} Bayes={100*mean[0]:.7f}% lookup={100*mean[1]:.7f}% gap={d:.7f} pp")
        if p == 1.:
            target, before, after = exact_target(dense)
        for name, base in AXES.items():
            y = np.array([mse[base * 2**step] for step in range(8)])
            assert np.all(np.diff(y) <= 0.)
            for model, amplitude, power, c in fits(y):
                for step in (5, 6, 7):
                    forecast = 100*np.sqrt(c + amplitude*(2.**(-power*step)))
                    forecasts.append((p, name, model, 2500*2**step, base*2**step,
                                      amplitude, power, c, forecast, 100*np.sqrt(y[step])))
                if p == 1.:
                    required = base*(amplitude/(0.0001-c))**(1/power) if c < 0.0001 else np.inf
                    targets.append((name, model, required, target, before, after))
    assert len(branches) == 291 and len(scores) == 384
    assert len(forecasts) == 54 and len(targets) == 6
    save(ROOT/"data/control.csv", "p seed total_bits used_bits layer_site code prob_Q9 prob_Q10", branches)
    save(ROOT/"data/control_scores.csv", "p seed used_bits train_total bayes_pct histogram_pct gap_pp rms_gap_pp axis S", scores)
    save(ROOT/"data/control_forecast.csv",
         "p axis model S train_total A power c predicted_rms_pp exact_rms_pp", forecasts)
    save(ROOT/"data/control_target.csv",
         "axis model predicted_train exact_train rms_at_exact_minus_two_pp rms_at_exact_pp", targets)


if __name__ == "__main__":
    main()
