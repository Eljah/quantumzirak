"""Check cone_gain.csv by direct sampling of the cubic law. Run from echo-turn."""
import csv
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import eval_legendre, roots_legendre

N = 16
AZ = 2 * np.pi * np.arange(N) / N
MAGIC = np.arccos(1 / np.sqrt(3))
OPT = np.arctan(np.sqrt(2048 / 81))
BIN_OPT = np.arctan(np.tan(OPT) * np.sinc(3 / N) / np.sinc(4 / N))
# The first three axes always correspond to [100], [110] and [111].
rng = np.random.default_rng(170406)
Z = np.vstack(([1., 0., 0.], [1., 1., 0.], [1., 1., 1.],
               rng.normal(size=(4096, 3))))
Z /= np.linalg.norm(Z, axis=1, keepdims=True)
E = np.cross(Z, rng.normal(size=Z.shape))
E /= np.linalg.norm(E, axis=1, keepdims=True)
H = np.cross(Z, E)
U = (E[:, None, :] * np.cos(AZ)[None, :, None] +
     H[:, None, :] * np.sin(AZ)[None, :, None])
# Explicit Gauss-Legendre integration over 16 sectors at 131 orientations.
nodes, weights = roots_legendre(8)
az = AZ[:, None] + nodes[None, :] * np.pi / N
BINS = (E[:131, None, None, :] * np.cos(az)[None, :, :, None] +
        H[:131, None, None, :] * np.sin(az)[None, :, :, None])
ZZ = Z[:, :, None] * Z[:, None, :]
UNITY = np.eye(3) / 3
X, Y, W = (Z*Z).T
S, P = X*Y + Y*W + W*X, X*Y*W


def compare(left, right, tol=5e-13):
    np.testing.assert_allclose(left, right, rtol=0, atol=tol)


def cubic(v):
    return np.square(np.square(v)).sum(axis=-1) - 3/5


def amps(samples):
    # Real sinusoidal amplitudes at angular orders 3 and 4.
    return 2/N * np.abs(np.fft.rfft(samples, axis=-1)[..., 3:5])


def minimum(t, integrated):
    gain = np.array([np.sqrt(8/9)*np.cos(t)*np.sin(t)**3,
                     3*np.sin(t)**4/16])
    if integrated:
        gain *= np.sinc(np.array([3, 4])/N)
    return np.min(gain)


def check_angle(t):
    c, s = np.cos(t), np.sin(t)
    p2, p4 = eval_legendre(2, c), eval_legendre(4, c)
    n = c * Z[:, None, :] + s * U
    samples = cubic(n)
    compare(samples.mean(axis=1), p4 * cubic(Z))
    # Equality of all symmetric second moments checks any traceless quadratic.
    moment = np.einsum('bji,bjk->bik', n, n) / N
    compare(moment - UNITY, p2 * (ZZ - UNITY))
    a = amps(samples)
    compare(a[:, 0]**2, s**6*c**2 * (S-4*S*S+27*P))
    compare(a[:, 1]**2, s**8/64 * (4-8*S+4*S*S-48*P))
    gain = np.linalg.norm(a, axis=1)
    compare(gain.min(), minimum(t, False))
    compare(gain.min(), gain[1:3].min())
    # Integrate the actual polynomial on each arc, independently of the sinc law.
    nbin = c * Z[:len(BINS), None, None, :] + s * BINS
    averages = np.sum(cubic(nbin) * weights, axis=-1) / 2
    compare(averages.mean(axis=1), p4 * cubic(Z[:len(BINS)]))
    abox = a * np.sinc(np.array([3, 4]) / N)
    compare(amps(averages), abox[:len(BINS)])
    gbox = np.linalg.norm(abox, axis=1)
    compare(gbox.min(), minimum(t, True))
    compare(gbox.min(), np.linalg.norm(amps(averages), axis=1).min())
    return [np.degrees(t), p2, p4, *gain[:3], gain.min(), gbox.min()]


def verify():
    with Path("results/cone_gain.csv").open(encoding="utf8") as fh:
        rows = list(csv.DictReader(fh))
    fields = "theta_deg p2 p4 g100 g110 g111 gmin gmin_box16".split()
    assert len(rows) == 93
    labels = {"magic": MAGIC, "optimum": OPT}
    pending = set(range(91))
    for r in rows:
        if r["case"] == "integer":
            k = round(float(r["theta_deg"]))
            pending.remove(k)
            t = math.radians(k)
        else:
            t = labels.pop(r["case"])
        compare([float(r[k]) for k in fields], check_angle(t), 1e-9)
    assert not pending and not labels
    for integrated, target in [(False, OPT), (True, BIN_OPT)]:
        fit = minimize_scalar(lambda x: -minimum(x, integrated), method="bounded",
                              bounds=(0, np.pi/2), options={"xatol": 1e-12})
        assert fit.success
        compare(fit.x, target, 1e-7)
    check_angle(BIN_OPT)
    print(f"Cone: {len(rows)} rows checked by DFT for {len(Z)} axes, "
          f"sector quadrature for {len(BINS)}. Optima {np.degrees(OPT):.6f} "
          f"and {np.degrees(BIN_OPT):.6f} degrees.")


if __name__ == "__main__":
    verify()
