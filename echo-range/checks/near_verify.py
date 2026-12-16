"""Recount the Willow lag-one test from original parquet tables using Gram matrices.

Run python checks/near_verify.py PATH_TO_RAW with numpy, scipy, pyarrow and stim.
Pass --raw-only to print the independent calculation before comparison with Java.
"""
import argparse
import csv
import os
from pathlib import Path

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
import pyarrow.parquet as pq
import stim
from scipy import stats

BANDS = ('near','mid1','mid2','mid3','far')


def gram(x):
    """Cross-products over all times and shots for this small batch."""
    a = np.ascontiguousarray(x.reshape(-1, 48), dtype=np.float32)
    # +/-2 at most, 500 * 249 terms at most. Sums are exact integers in float32.
    assert a.shape[0] * 4 < 2**24
    return (a.T @ a).astype(np.int64)


def same(x):
    # Twice for interior times, once for first and last.
    return 2*gram(x) - gram(x[:, 0]) - gram(x[:, -1])


def groups(circuit, rounds):
    coords = circuit.get_detector_coordinates()
    coords = np.array([coords[i][:3] for i in range(circuit.num_detectors)])
    assert coords.shape == (48 * rounds, 3)
    assert np.all(coords[:24, 2] == 0) and np.all(coords[-24:, 2] == rounds)
    interior = coords[24:-24].reshape(rounds - 1, 48, 3)
    assert np.all(interior[:, :, 2] == np.arange(1, rounds)[:, None])
    xy = interior[0, :, :2]
    assert np.all(interior[:, :, :2] == xy)
    assert len(np.unique(xy, axis=0)) == 48
    assert set(map(tuple, xy)).issubset(set(map(tuple, circuit.get_final_qubit_coordinates().values())))
    ii, jj = np.triu_indices(48, 1)
    d2 = np.sum((xy[ii] - xy[jj])**2, axis=1)
    assert np.all((d2 == 2) | (d2 >= 4))
    ids = np.searchsorted([4,16,36,64], d2, side='right')
    result = {key: (ii[ids == j], jj[ids == j]) for j, key in enumerate(BANDS)}
    endpoints = [np.flatnonzero(np.all(xy == point, axis=1)) for point in [(4,12), (10,6)]]
    assert all(len(x)==1 for x in endpoints)
    result['selected'] = tuple(endpoints)
    return result


def recount(folder, basis, rounds):
    stem = folder / f'd7_at_q6_7__{basis}__r{rounds:03d}'
    pairs = groups(stim.Circuit.from_file(stem.with_suffix('.stim')), rounds)
    tab = pq.ParquetFile(stem.with_suffix('.parquet'))
    current = 0
    counts = np.zeros((4,48,48), dtype=np.int64)
    for tb in tab.iter_batches(batch_size=500, use_threads=False):
        assert tb.num_rows % 2 == 0
        assert np.array_equal(tb.column('shot').to_numpy(), np.arange(current,current+tb.num_rows))
        current += tb.num_rows
        for name, val in [('basis',basis),('distance',7),('orientation','q6_7'),('rounds',rounds)]:
            assert np.all(tb.column(name).to_numpy(zero_copy_only=False) == val)
        a = tb.column('detectors')
        assert a.null_count == 0 and np.all(np.diff(a.offsets.to_numpy()) == rounds*48)
        bits = a.flatten()
        assert bits.null_count == 0
        data = bits.to_numpy(zero_copy_only=False).reshape(tb.num_rows, rounds*48)
        x = np.array(data[:,24:-24], dtype=np.float32, order='C').reshape(tb.num_rows,rounds-1,48)
        paired = x[::2] - x[1::2]
        sim = same(x)
        lag = sim - gram(np.diff(x, axis=1))
        between = sim - same(paired)
        corrected = gram(np.diff(paired, axis=1))
        counts += np.array([sim, lag, between, corrected - sim + lag + between])
    assert current == 50000
    result = {}
    for key, (i,j) in pairs.items():
        values = counts[:,i,j].sum(axis=1)
        denom = 2 * current * (rounds - 2) * len(i)
        corrected = values @ [1,-1,-1,1]
        result[key] = (len(i),denom,*values,1e6*corrected/denom)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('folder', type=Path)
    parser.add_argument('--raw-only', action='store_true')
    args = parser.parse_args()
    observed = {}
    for b in 'XZ':
        for r in range(250,29,-20):
            groups = recount(args.folder,b,r)
            print(b, r, 'near / far ppm', *(round(groups[k][-1],6) for k in ('near','far')), flush=True)
            for k,t in groups.items():
                observed[b,r,k] = t
    for k in (*BANDS,'selected'):
        a = np.array([t for (b,r,g),t in observed.items() if g==k and r>=150 and (b,r)!=('X',250)])
        assert len(a) == 11
        ppm = a[:,-1]
        interval = stats.t.interval(0.95,len(a)-1,loc=np.mean(ppm),scale=stats.sem(ppm))
        raw = 1e6 * np.mean(a[:,2:6] / a[:,1,None], axis=0)
        print(k,'mean and 95% CI', np.mean(ppm), *interval, 'rates ppm', *raw, flush=True)
    for k in ('far','selected','far_without_selected'):
        vals = []
        for b in 'XZ':
            for r in range(30,131,20):
                if k == 'far_without_selected':
                    far = observed[b,r,'far']
                    sel = observed[b,r,'selected']
                    vals.append((far[0]*far[-1]-sel[-1])/(far[0]-1))
                else:
                    vals.append(observed[b,r,k][-1])
        assert len(vals)==12
        level = 0.975 if k != 'far_without_selected' else 0.95
        interval = stats.t.interval(level,len(vals)-1,loc=np.mean(vals),scale=stats.sem(vals))
        print('Follow-up', k, 'mean, coverage, limits', np.mean(vals),level,*interval,flush=True)
    if args.raw_only:
        return
    for f in ('near_series','near_special'):
        with open('results/'+f+'.csv', encoding='utf8') as handle:
            for row in csv.DictReader(handle):
                if int(row['lag']) != 1:
                    continue
                key = row['basis'],int(row['rounds']),row['band']
                expected = observed.pop(key)
                for i,field in enumerate(('pairs','denom','same','shifted','crossSame','crossShifted')):
                    assert int(row[field]) == expected[i], (key,field,row[field],expected[i])
                assert abs(float(row['ppm']) - expected[-1]) < 1e-7
    assert not observed
    print('Verified all four integer counts and corrected rates in 144 cells at lag one.')


if __name__ == '__main__':
    main()
