"""Independent checks of the ideal-pulse analysis. Run from echo-scan/ with Python 3, NumPy and SciPy."""
import csv
from itertools import product

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq, least_squares


def read(path, keys):
    with open(path, newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    keyed = {tuple(r[k] for k in keys.split()): r for r in rows}
    assert len(rows) == len(keyed), f"duplicate entry in {path}"
    return keyed


def verify(row, keys, numbers, atol=2e-7):
    np.testing.assert_allclose([float(row[key]) for key in keys.split()], numbers,
                               atol=atol, rtol=2e-7, err_msg=str(row))


# Derive state populations and both operators in the entire J = 7/2 manifold.
j = 3.5
m = np.arange(-j, j + 1)
u = j * (j + 1)
raising = np.diag(np.sqrt(u - m[:-1] * (m[:-1] + 1)), -1)
rot = expm(-1j * np.pi * (raising + raising.T) / 4)
weights = abs(rot[:, 4]) ** 2
np.testing.assert_allclose(weights[4:] + weights[3::-1], np.array([9, 15, 5, 35]) / 64)
q = m ** 2
d = 35 * q ** 2 - (30 * u - 25) * q + 3 * u ** 2 - 6 * u
d /= np.ptp(d)

f, point, t, p, bar = np.loadtxt("data/yeh.csv", delimiter=",", skiprows=1).T
assert (np.sum(f == 237), np.sum(f == 202)) == (5, 7)
law = (f / 237) ** 2
fits = read("results/yb_fit.csv", "weighting series model")
transfers = read("results/yb_transfer.csv", "weighting train test model")
envelopes = read("results/yb_envelope.csv", "series point channel")
signals = read("data/signals.csv", "order channel")


def probability(k, c, lam=0.0):
    phase = np.outer(t * k, q) + np.outer(t * lam, d)
    return c * abs(np.exp(-1j * phase) @ weights) ** 2


def scores(prediction, subset, errors):
    delta = (prediction - p)[subset]
    return [np.sum((delta / errors[subset]) ** 2), np.sqrt(np.mean(delta ** 2))]


def fit(subset, errors, ratio, extra):
    # Simultaneous least squares in all coordinates, with several starting points.
    def residual(x):
        return ((probability(x[0] * ratio, *x[1:]) - p) / errors)[subset]

    candidates = []
    for k0, l0 in product((.055, .09, .125, .17), (-.45, 0, .45) if extra else (0,)):
        n = 3 if extra else 2
        r = least_squares(residual, [k0, .75, l0][:n],
                          bounds=([.04, 0, -.6][:n], [.20, 1, .6][:n]),
                          gtol=1e-13, ftol=1e-13, xtol=1e-13)
        assert r.success
        candidates.append((r.cost, *r.x))
    return min(candidates)[1:]


predictions = read("results/yb_predictions.csv", "weighting train test model t_s")
joint = None
for weighting, errors in (("bars", bar), ("equal", np.ones_like(bar))):
    for train, test in ((202, 237), (237, 202)):
        mask = f == train
        k, c = fit(mask, errors, 1, False)
        row = fits.pop((weighting, str(train), "independent"))
        assert not row[f"k{test}"]
        verify(row, f"k{train} scale lambda sse rmse",
               [k, c, 0, *scores(probability(k, c), mask, errors)])
        for model, power in (("constant", 0), ("square", 2)):
            kt = k * (test / train) ** power
            row = transfers.pop((weighting, str(train), str(test), model))
            verify(row, "k_test scale sse rmse",
                   [kt, c, *scores(probability(kt, c), ~mask, errors)], 2e-6)
            pred = probability(kt, c)
            for i in np.nonzero(~mask)[0]:
                row = predictions.pop((weighting, str(train), str(test), model, f"{t[i]:.1f}"))
                verify(row, "p prediction residual", [p[i], pred[i], p[i] - pred[i]])
    for model in ("constant", "square", "static"):
        ratio = np.ones_like(f) if model == "constant" else law
        mask = f > 0
        k, c, *extra = fit(mask, errors, ratio, model == "static")
        lam = extra[0] if extra else 0
        if (weighting, model) == ("bars", "square"):
            joint = (k * ratio, c)
        row = fits.pop((weighting, "both", model))
        verify(row, "k237 k202 scale lambda sse rmse",
               [k, k * ratio[f == 202][0], c, lam,
                *scores(probability(k * ratio, c, lam), mask, errors)])
assert not fits and not transfers and not predictions


# Omit each plotted marker exactly once. Refit each series separately and keep its
# optical gain when transferring to the other series. Never score an omitted marker.
deletions = read("results/yb_leave_one.csv", "weighting omit_series omit_point")
gains = []
for weighting, errors in (("bars", bar), ("equal", np.ones_like(bar))):
    for skip in range(-1, len(t)):
        keep = np.arange(len(t)) != skip
        omitted = ("0", "0") if skip < 0 else (str(int(f[skip])), str(int(point[skip])))
        row = deletions.pop((weighting, *omitted))
        kfit = {}
        for train, test in ((202, 237), (237, 202)):
            k, c = fit(keep & (f == train), errors, 1, False)
            kfit[train] = k
            if skip >= 0:
                target = keep & (f == test)
                const = scores(probability(k, c), target, errors)[1]
                square = scores(probability(k * (test / train) ** 2, c), target, errors)[1]
                gains.append((const / square, weighting, train, *omitted))
        exponent = np.log(kfit[202] / kfit[237]) / np.log(202 / 237)
        verify(row, "k237 k202 exponent", [kfit[237], kfit[202], exponent], 1e-6)
assert not deletions and len(gains) == 48
minimum, weight, train, omitted_series, omitted_id = min(gains)
assert minimum > 1
np.testing.assert_allclose(minimum, 2.432183, rtol=1e-6)
print(f"Yb: 48 LOO transfers, min RMSE(constant)/RMSE(square) = {minimum:.6f}"
      f" ({weight}, train {train}, omit {omitted_series}/{omitted_id})")

# Check reuse of the five points from the earlier presentation.
slide = read("data/slide_points.csv", "id k_model")
comparison = read("results/yb_slide.csv", "point")
for i in np.nonzero(f == 237)[0]:
    idx = str(int(point[i]))
    old = slide[idx, "free"]
    ot, op = float(old["time_s"]), float(old["retrieval"])
    verify(comparison.pop((idx,)), "t_s p slide_t slide_p diff_t diff_p",
           [t[i], p[i], ot, op, t[i] - ot, p[i] - op], 1e-9)
assert not comparison


def limits(time, k, scale, operator, size):
    """Check endpoints AND stationary points, allowing arbitrary modulation phase."""
    def value(x):
        a = weights * np.exp(-1j * time * (k * q + x * operator))
        return scale * abs(a.sum()) ** 2

    def gradient(x):
        a = weights * np.exp(-1j * time * (k * q + x * operator))
        return (a.sum().conjugate() * a.dot(operator)).imag

    grid = np.linspace(-size, size, 65)
    candidates = [value(x) for x in grid]
    for left, right in zip(grid[:-1], grid[1:]):
        if gradient(left) * gradient(right) < 0:
            candidates.append(value(brentq(gradient, left, right)))
    return value(0), min(candidates), max(candidates)


for channel, operator in (("lambda", d), ("kappa", q)):
    size = abs(float(signals["4", channel]["matched_rad_s"]))
    ratios = []
    for freq, idx, sec, err, k in zip(f, point, t, bar, joint[0]):
        base, lo, hi = limits(sec, k, joint[1], operator, size)
        ratios.append(max(hi - base, base - lo) / err)
        row = envelopes.pop((str(int(freq)), str(int(idx)), channel))
        verify(row, "base lo hi ratio", [base, lo, hi, ratios[-1]])
    print(f"Yb {channel}: max shift / bar = {max(ratios):.6f}, norm = {np.linalg.norm(ratios):.6f}")
assert not envelopes
print("Yb: 10 ideal-pulse fits, 8 transfers and 24 modulation intervals OK")
