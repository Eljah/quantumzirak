"""Verify the pooled predictions directly from the experiment's HDF5 files.

Run from echo-update with:
OPENBLAS_NUM_THREADS=1 python checks/qnl_raw_verify.py path/to/h5_directory

Fit on individual training rows using SVD and an explicit intercept for each
duration. No rounded covariance matrices or Java coefficients are read.
"""
import csv
import hashlib
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.fft import dct


SHA = {
    "slow": "12ed593dc613826883c019739b63be020efac6dcfcf5d8b5cc808fe5ac905a51",
    "middle": "02269249f88bf8f0bb7e27cc697b542f1067bfe2c9e2ef86cf042bd0beff4573",
    "fast": "b1cf537ff11a7223642d8b4cf9c4ec66164f4a831daeec8f757cd55a1ba5cb92",
}
MODELS = [("mean", 0)] + [("dct"+str(n),0) for n in (4,5,8,10,12,16)]
MODELS += [("block"+str(w), i) for w in (40,80,160,320,640) for i in range(0,w,40)]
MODELS += [("start", i) for i in range(0, 320, 40)]


def dataset(f, name, axis, rng):
    native_ns = 20 if name == "fast" else 40
    duration_step = 200 if name == "slow" else 100
    end = 8000 if name == "slow" else 5000
    full_x, full_y, labels = [], [], []
    for t in range(2000, end + 1, 200):
        group = f[f"prep_g/meas_{axis}/t_{t // duration_step}"]
        dt = group["dt_binned"][()] * 1e9
        assert abs(dt - native_ns) < 1e-9
        times = group["time_axis_binned"][:] * 1e9
        np.testing.assert_allclose(times, np.arange(0, t+40, native_ns),
                                   rtol=0, atol=1e-7)
        lag = t - np.rint(times).astype(int)
        index = (lag > 160) & (lag <= 1440)
        steps = 40 // native_ns
        assert index.sum() == 32 * steps
        np.testing.assert_array_equal(lag[index][::steps], np.arange(1440,160,-40))
        y = group["final_ro_results"][:].reshape(-1)
        assert np.isin(y, [0, 1]).all()
        trace = np.stack([group[key][:, index] for key in ("I_binned", "Q_binned")],
                         axis=1)
        # Average 20 ns pairs only for fast. All 40 ns times are aligned
        # to the record start because all T are multiples of 200 ns.
        x = trace.reshape(len(y),2,32,steps).mean(axis=-1)
        assert np.isfinite(x).all()
        full_x.append(x)
        cut = len(y) // 2
        shifted = np.r_[np.roll(y[:cut],cut//2), np.roll(y[cut:],(len(y)-cut)//2)]
        # The synthetic bit uses the same artificial square response as the import.
        sq = np.repeat([1,-1,1,-1],8)
        synthetic = rng.random(len(y)) < .5 + .35*np.tanh(.09*(x[:,0,:] @ sq)/100)
        full_y.append(np.column_stack((y,shifted,synthetic)))
        labels.append(t)
    x, y = np.concatenate(full_x), np.concatenate(full_y)
    counts = np.array([len(a) for a in full_y])
    i = np.repeat(np.arange(len(counts)), counts)
    within = np.arange(len(y)) - (np.cumsum(counts) - counts)[i]
    train = within < counts[i] // 2
    return x, y, np.array(labels), i, train


def transform(x, model, offset_ns, times, index):
    if model == "mean":
        return np.empty((len(x), 0))
    if model == "start":
        # Here boundaries are fixed in absolute time from drive onset.
        # Replace each of the 32 samples by its own block's mean.
        projected = np.empty_like(x)
        for i,t in enumerate(times):
            take = index == i
            labels = (t-1440 + 40*np.arange(32) - offset_ns) // 320
            same = (labels[:,None] == labels[None,:]).astype(float)
            projected[take] = x[take] @ (same / same.sum(0))
        return dct(projected, axis=2, type=2, norm="ortho")[:,:,:10].reshape(len(x),20)
    if model.startswith("dct"):
        k = int(model[3:])
        return dct(x, axis=2, type=2, norm="ortho")[:, :, :k].reshape(len(x), 2*k)
    assert model.startswith("block")
    # np.split retains edge pieces, no cyclic wrapping.
    w = int(model[5:])
    edges = [j for j in range(1, 32) if (40*j-offset_ns) % w == 0]
    blocks = np.split(x, edges, axis=2)
    return np.column_stack([v.sum(axis=2) for v in blocks])


def replay(root):
    results = {}
    rng = np.random.Generator(np.random.PCG64(240172))
    for name, digest in SHA.items():
        path = root / (name + ".h5")
        h = hashlib.sha256()
        with path.open("rb") as fd:
            for buf in iter(lambda: fd.read(1 << 20), b""):
                h.update(buf)
        assert h.hexdigest() == digest
        with h5py.File(path) as f:
            for axis in "XYZ":
                x, y, times, index, train = dataset(f, name, axis, rng)
                # Each intercept fits the mean of training labels minus
                # the response at the mean of the training covariates.
                fixed = np.eye(len(times))[index]
                for model, shift in MODELS:
                    features = transform(x, model, shift, times, index)
                    design = np.column_stack((fixed, features))
                    beta, _, rank, _ = np.linalg.lstsq(design[train], y[train],
                                                       rcond=None)
                    assert rank == design.shape[1]
                    pred = design[~train] @ beta
                    for g, t in enumerate(times):
                        mask = index[~train] == g
                        obs = y[~train][mask]
                        z = pred[mask]
                        errors = np.mean((z-obs)**2, axis=0)
                        results[name, axis, int(t), model, shift] = (
                            len(obs), errors[0], np.mean((z[:,0]-obs[:,1])**2),
                            errors[1], errors[2])
    return results


def verify(results):
    assert len(results) == 189 * len(MODELS)
    delta = 0.
    columns = ["mse", "shift_mse", "refit_shift_mse", "injection_mse"]
    for file in ["qnl_groups", "qnl_start"]:
        n = 0
        with open("results/" + file + ".csv", newline="") as f:
            for r in csv.DictReader(f):
                model = "start" if file == "qnl_start" else r["model"]
                key = (r["file"], r["axis"], int(r["t_ns"]), model, int(r["offset_ns"]))
                count, *scores = results.pop(key)
                assert count == int(r["n"]), key
                n += 1
                err = max(abs(x-float(r[k])) for x,k in zip(scores,columns)
                          if k == "mse" or file == "qnl_groups")
                assert err < 1e-7, (key, err)
                delta = max(delta, err)
        print(f"QNL: {n} raw-row fits rescored against {file}, max |difference| {delta:.3g}")
    assert not results


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit(__doc__)
    verify(replay(Path(sys.argv[1])))
