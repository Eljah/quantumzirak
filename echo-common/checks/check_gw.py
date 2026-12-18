#!/usr/bin/env python3
"""Recompute the two unmodified O3a tests directly from the source HDF5 files.

Run in echo-common.  The optional second argument checks the observed Java
statistics. This script does not use the levels exported by the importer.
"""
import argparse
import csv
import hashlib
from pathlib import Path

import h5py
import numpy as np
from scipy.signal import periodogram
from scipy.signal.windows import hann

BANDS = (1024, 256)
SITES = ('H1', 'L1', 'V1')
PAIRS = ((0, 1), (0, 2), (1, 2))
REPS = 19999


def load(path, row):
    with path.open('rb') as stream:
        assert hashlib.file_digest(stream, 'sha256').hexdigest() == row['sha256'], path
    with h5py.File(path) as f:
        h = f['strain/Strain']
        assert h.attrs['Xstart'] == int(row['gps']) and h.attrs['Xspacing'] == 1 / 4096
        assert f['meta/Detector'][()].decode() == row['site']
        x = h[:].reshape(4096, 4096)
        good = np.isfinite(x).all(axis=1)
        dq = f['quality/simple']
        inj = f['quality/injections']
        for group, prefix, names in (
            (dq, 'DQ', 'DATA CBC_CAT1 CBC_CAT2 BURST_CAT1 BURST_CAT2'),
            (inj, 'Inj', 'NO_CBC_HW_INJ NO_BURST_HW_INJ NO_DETCHAR_HW_INJ NO_STOCH_HW_INJ'),
        ):
            labels = group[prefix + 'Shortnames'].asstr()[:].tolist()
            mask = group[prefix + 'mask'][:]
            for key in names.split():
                good &= ((mask >> labels.index(key)) & 1) == 1
        assert good.sum() == int(row['seconds_ok'])
        valid = good.reshape(-1, 32).all(axis=1)
        valid[0] = valid[-1] = False
        assert valid.sum() == int(row['blocks_ok'])
        return valid, x.reshape(128, 256, 512)


def calculate(rows, folder):
    both = {b: [] for b in BANDS}
    for gps in sorted({r['gps'] for r in rows}):
        group = [r for r in rows if r['gps'] == gps]
        assert len(group) == 3 and {r['site'] for r in group} == set(SITES)
        temp = {}
        for r in group:
            keep, x = load(folder / Path(r['url']).name, r)
            temp[r['site']] = {}
            for idx in np.where(keep)[0]:
                freq, spectra = periodogram(x[idx], fs=4096, detrend=False, window=hann(512, sym=False))
                values = {}
                for band in BANDS:
                    d = np.log(spectra[:, (freq >= band) & (freq < band + 384)]).mean(axis=1)
                    med = np.median(d)
                    cut = 4 * 1.4826 * np.median(np.abs(d - med))
                    z = np.clip(d, med - cut, med + cut).reshape(32, 8)
                    z -= z.mean(axis=0)
                    values[band] = z / np.linalg.norm(z)
                temp[r['site']][idx] = values
            del x
        common = sorted(set.intersection(*(set(dic) for dic in temp.values())))
        assert all(len(common) == int(r['common_blocks']) for r in group)
        for b in BANDS:
            matrix = np.array([[temp[s][idx][b] for s in SITES] for idx in common])
            observed = np.array([(matrix[:, i] * matrix[:, j]).sum(axis=(1, 2)) for i, j in PAIRS])
            print(gps, b, len(common), *observed.mean(axis=1), observed.mean(), flush=True)
            both[b].append(matrix)
    return {b: np.concatenate(items) for b, items in both.items()}


def test(series, seed):
    # Circular cross-correlations in 32 s, summing over the eight time positions.
    n = series.shape[0]
    F = np.fft.rfft(series, axis=2)
    corr = np.array([np.fft.irfft((F[:, i].conj() * F[:, j]).sum(axis=-1), axis=1)
                     for i, j in PAIRS])
    means = corr[:, :, 0].mean(axis=1)
    # The three shift indices U, V and V-U are pairwise independent given each block.
    sd = np.sqrt(corr.var(axis=2).sum()) / (3*n)
    rng = np.random.default_rng(seed)
    sums = np.zeros(REPS)
    for k in range(n):
        u, v = rng.integers(0, 32, size=(2, REPS))
        sums += corr[0, k, u] + corr[1, k, v] + corr[2, k, (v-u) % 32]
    p = (1 + np.count_nonzero(sums >= corr[:, :, 0].sum())) / (REPS + 1)
    return dict(blocks=n, hl=means[0], hv=means[1], lv=means[2], mean=means.mean(), sd=sd, p=p)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('comparison', type=Path, nargs='?')
    args = parser.parse_args()
    with open('data/files.csv') as f:
        data = calculate(list(csv.DictReader(f)), args.directory)
    targets = {}
    if args.comparison:
        with args.comparison.open() as f:
            targets = {int(r['band']): r for r in csv.DictReader(f)
                       if r['inject'] == '0' and r['scope'] == 'all' and r['band'].isdigit()}
    for b, matrix in data.items():
        result = test(matrix, 270418 + b)
        print('all', b, ' '.join(f'{k}={v:.12g}' for k, v in result.items()))
        if args.comparison:
            for key in ('blocks', 'hl', 'hv', 'lv', 'mean', 'sd'):
                np.testing.assert_allclose(float(targets[b][key]), result[key], rtol=0, atol=1e-7)
            # p uses a different random stream. It is not checked for byte identity.
            print('Observed values verified', b)


if __name__ == '__main__':
    main()
