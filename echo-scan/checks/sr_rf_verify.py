"""Recalculate Fig. 3 calibrations. The fitted lines are not observations."""
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares


def load(stem, n):
    with Path("data", stem + ".csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 2*n
    for scan in ("time_us", "freq_MHz"):
        a = [(float(r["x"]), float(r["p"])) for r in rows if r["scan"] == scan]
        assert len(a) == n and np.all(np.diff(np.asarray(a)[:, 0]) > 0)
        yield np.asarray(a).T


def p(q):
    return q**3 * (5*q-4)**2


def time_model(t, tpi):
    return p(np.cos(np.pi*t/(2*tpi))**2)


def freq_model(nu, nu0, tpi, duration):
    # Frequencies in MHz, pulse times in microseconds.
    r = np.hypot(1, 2*tpi*(nu-nu0))
    return p(1-(np.sin(.5*np.pi*r*duration/tpi)/r)**2)


def solve(y, model, initial):
    fit = least_squares(lambda x: model(*x)-y, initial, ftol=1e-12, xtol=1e-12, gtol=1e-12)
    assert fit.success
    return np.r_[fit.x, np.sqrt(np.mean(fit.fun**2))]


def compare(v, expected):
    np.testing.assert_allclose(v, expected, atol=2e-5, rtol=0)


# Check the polynomial on a detuned rotation in the six-dimensional representation.
m = np.arange(-2.5, 3)
up = np.diag(np.sqrt(2.5*3.5 - m[:-1]*m[1:]), -1)
X = (up+up.T)/2
Z = np.diag(m)
for dt in (0.1, 3., 8.99, 10.5, 42.):
    for offset in (0., .012, -.17):
        U = expm(-1j*dt*(np.pi/8.99*X + 2*np.pi*offset*Z))
        assert abs(abs(U[1, 1])**2-freq_model(offset, 0., 8.99, dt)) < 2e-13

for src, n in (("sr_rf", 30), ("sr_curves", 1000)):
    (t, p_t), (nu, p_nu) = load(src, n)
    time = solve(p_t, lambda tpi: time_model(t, tpi), [9.])
    equal = solve(p_nu, lambda f, tpi, c: c*freq_model(nu, f, tpi, tpi), [4.66, 10.5, .95])
    free = solve(p_nu, lambda f, tpi, d: freq_model(nu, f, tpi, d), [4.66, 9., 10.6])
    print(src, "tpi, RMSE", time, "f, tpi=D, c, RMSE", equal, "f, tpi, D, RMSE", free)
    if src == "sr_rf":
        compare(time, [8.9798475, .0229473])
        compare(equal, [4.6596097, 10.9044911, .9364426, .0862964])
        compare(free, [4.6597311, 9.2577006, 10.6112337, .0353702])
    else:
        compare(time, [9.0027036, .0000945])
        compare(equal, [4.6597985, 10.50019, .9482932, .000079])
        compare(free, [4.6598406, 10.2513230, 10.4411135, .0234981])
