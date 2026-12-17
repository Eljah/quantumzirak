"""Verify the phase-insensitive search using per-record Fourier amplitudes.

Run inside echo-power with OPENBLAS_NUM_THREADS=1 python checks/raw_power_verify.py DIR.
The HDF5 files in DIR are named by amplitude, for example 0.0014.h5.
"""
import csv
import sys
from pathlib import Path
from functools import lru_cache

import h5py
import numpy as np

SEARCH = ('0.0014', '0.0103', '0.0171')
MAIN = SEARCH + ('0.0034', '0.0055', '0.0075')
CONTROL = ('0.0000', '0.0029')
BINS = np.arange(8,30)


@lru_cache(None)
def signs(k):
    # One nextBoolean() per duration, in ascending order.
    state = 260172 ^ 0x5DEECE66D
    a = np.empty(19999*k, float)
    for i in range(a.size):
        state = (0x5DEECE66D * state + 11) % (1 << 48)
        a[i] = 1 if state >= 1 << 47 else -1
    return a.reshape(-1, k)


def process(group, t):
    ns = np.rint(group['time_axis_binned'][:] * 1e9).astype(int)
    ix = np.flatnonzero((ns >= t-2880) & (ns < t-320))
    assert len(ix) in (64,128)
    assert np.array_equal(ns[ix], np.arange(t-2880,t-320,2560//len(ix)))
    n = len(group['final_ro_results'])
    boundaries = [0,n//3,2*n//3]
    power = np.zeros((2,33))
    for name in ('I_binned','Q_binned'):
        x = group[name][:boundaries[-1],ix[0]:ix[-1]+1]
        x = x.reshape(boundaries[-1],64,-1).mean(axis=2)
        z = np.fft.rfft(x,axis=1)
        for j,(left,right) in enumerate(zip(boundaries,boundaries[1:])):
            # Complex variance subtracts the coherent Fourier mean of the subset.
            power[j] += np.var(z[left:right],axis=0,ddof=1)
    c = 2*power[:,BINS] / (power[:,BINS-1]+power[:,BINS+1]) - 1
    return np.diff(boundaries),c,n


def calculate(folder,mode,metadata):
    step, end = (100, 5000) if mode in SEARCH[1:] else (200, 8000)
    durations = range(3200,end+1,200)
    with h5py.File(folder/(mode+'.h5')) as data:
        for prep in (['g'] if mode in MAIN else ['+Y','-Y']):
            counts = np.zeros((len(durations),2), dtype=int)
            sums = np.zeros((len(durations),2,len(BINS)))
            for i,t in enumerate(durations):
                for axis in 'XYZ':
                    g = data[f'prep_{prep}/meas_{axis}/t_{t//step}']
                    n,c,total = process(g,t)
                    for ix,split in enumerate(('pick','test')):
                        metadata[mode,prep,axis,t,split] = (n[ix],total)
                    counts[i] += n
                    sums[i] += n[:,None]*c
            yield prep,counts,sums


def stats(counts, sums):
    k = len(counts)
    n = counts.sum(axis=0)
    d = sums.sum(axis=0)
    point = d/n[:,None]
    se = np.linalg.norm(sums-counts[:,:,None]*point,axis=0)*np.sqrt(k/(k-1))/n[:,None]
    H = signs(k) @ sums.reshape(k,-1)
    hits = (H.reshape(-1,*d.shape) >= d-1e-10).sum(axis=0)
    return n,point,se,hits,(hits+1)/20000


def read(label):
    with open(Path('results')/(label+'.csv'), encoding='utf-8') as f:
        return list(csv.DictReader(f))


def verify(folder):
    # Derive all spectra without using the packaged lag summaries or Java's candidate.
    metadata = {}
    blocks = {(mode, prep): (n, sums)
              for mode in MAIN + CONTROL
              for prep, n, sums in calculate(folder, mode, metadata)}
    raw = {key:stats(*entry) for key,entry in blocks.items()}
    with open('data/records.csv', encoding='utf-8') as f:
        records = list(csv.DictReader(f))
    observed = {(r['file'],r['prep'],r['axis'],int(r['t_ns']),r['split']):
                (int(r['n']),int(r['n_group'])) for r in records}
    assert len(observed)==len(records) and metadata==observed
    j = np.min([raw[mode, 'g'][1][0] for mode in SEARCH], axis=0).argmax()
    chosen = int(BINS[j])
    print('FFT candidate', chosen, chosen / 2.56, 'MHz')
    measured = read('power')
    candidate = read('candidate')
    rows = {(r['file'],r['prep'],r['split'],int(r['k'])):r for r in measured}
    tests = {(r['file'],r['prep']):r for r in candidate}
    assert len(rows) == len(measured) == 2*len(BINS)*len(raw)
    assert len(tests) == len(candidate) == len(raw)
    errors = []
    observed = read('blocks')
    by_time = {(r['file'],r['prep'],int(r['t_ns'])):r for r in observed}
    assert len(by_time) == len(observed) == sum(len(m[0]) for m in blocks.values())
    cluster_errors = []
    for (mode,prep), (n,sums) in blocks.items():
        for i in range(len(n)):
            row = by_time[mode,prep,3200+i*200]
            assert int(row['n']) == n[i,1]
            cluster_errors.append(abs(float(row['contrast']) - sums[i,1,j] / n[i,1]))
    assert np.all(np.isfinite(cluster_errors)) and max(cluster_errors) < 5e-8
    print(len(by_time), 'duration clusters, max contrast error', max(cluster_errors))
    for (mode,prep), (n,point,se,hits,p) in raw.items():
        for part,split in enumerate(('pick','test')):
            for i,k in enumerate(BINS):
                r = rows[mode,prep,split,k]
                assert abs(float(r['f_mhz'])-k/2.56) < 1e-8
                assert int(r['n']) == n[part]
                errors += [abs(float(r['contrast'])-point[part,i]),
                           abs(float(r['se'])-se[part,i])]
        t = tests[mode,prep]
        assert int(t['k']) == chosen and int(t['n']) == n[1]
        assert int(t['hits']) == hits[1,j] and float(t['p']) == p[1,j]
        errors += [abs(float(t['contrast'])-point[1,j]), abs(float(t['se'])-se[1,j])]
    assert np.all(np.isfinite(errors)) and max(errors) < 1e-8
    print('Direct per-shot FFT:', len(rows), 'profile rows,', len(tests),
          'decisions including counts and p. Max contrast or SE error', max(errors))
    for files in (MAIN,CONTROL):
        totals = sum(x[0] for key,x in raw.items() if key[0] in files)
        count = sum(x[1] for key,x in metadata.items() if key[0] in files and key[-1]=='pick')
        print('g' if files == MAIN else '+Y and -Y', 'full / pick / test', count,*totals)


if __name__ == '__main__':
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit('python checks/raw_power_verify.py <HDF5 folder>')
    verify(Path(sys.argv[1]))
