"""Independent direct complex sums on the final third of each QNL group.

From echo-power run OPENBLAS_NUM_THREADS=1 python checks/raw_late_verify.py DIR,
where DIR contains the 8 HDF5 files named by amplitude. Requires NumPy and h5py.
"""
from pathlib import Path
import csv
import sys

import h5py
import numpy as np

MAIN = ('0.0014', '0.0034', '0.0055', '0.0075', '0.0103', '0.0171')
CONTROL = ('0.0000', '0.0029')
TEST = (10.15625, 10.9375)
F = np.array([3.125, 5., 5.078125, 9.25, *TEST])
D = 1 / 2.56
# Reuse the full record's time origin even for each short segment.
t = np.arange(64) * .04
Z = np.exp(-2j * np.pi * t[:, None] * np.r_[F-D,F,F+D])
PART = np.exp(-2j * np.pi * t[:, None] * F)


def metrics(g, duration):
    time = np.rint(g['time_axis_binned'][:] * 1e9).astype(int)
    idx = np.flatnonzero((time >= duration-2880) & (time < duration-320))
    assert len(idx) in (64, 128)
    assert np.array_equal(time[idx], np.arange(duration-2880, duration-320, 2560//len(idx)))
    n = len(g['final_ro_results'])
    first = 2*n//3
    channels = []
    for key in ('I_binned','Q_binned'):
        raw = g[key][first:, idx[0]:idx[-1]+1]
        channels.append(raw.reshape(n-first,64,-1).mean(axis=-1))
    iq = np.stack(channels)
    iq -= iq.mean(axis=1, keepdims=True)
    x = iq.reshape(-1,64)
    left, center, right = np.split(np.sum(abs(x @ Z)**2, axis=0), 3)
    contrast = 2*center/(left+right)-1
    a,b = x[:,:24] @ PART[:24], x[:,40:] @ PART[40:]
    # 2 Re(a conj(b)) = |a|² + |b|² - |a-b|²
    phase = 1 - np.sum(abs(a-b)**2,axis=0)/np.sum(abs(a)**2+abs(b)**2,axis=0)
    return n-first, np.stack([contrast,phase])


def clusters(folder, modes, metadata, separate):
    size = []
    values = []
    for file in sorted(modes):
        step, end = (100,5000) if file in ('0.0103','0.0171') else (200,8000)
        with h5py.File(folder / (file+'.h5')) as source:
            preps = ['g'] if file in MAIN else ['+Y','-Y']
            for t_ns in range(3200,end+1,200):
                weight = 0
                total = np.zeros((2,len(F)))
                for prep in preps:
                    w0, partial = weight, total.copy()
                    for axis in 'XYZ':
                        key = f'prep_{prep}/meas_{axis}/t_{t_ns//step}'
                        n, v = metrics(source[key],t_ns)
                        metadata[file,prep,t_ns,axis] = n
                        weight += n
                        total += n*v
                    separate.setdefault((file,prep),[]).append((weight-w0,total-partial))
                size.append(weight)
                values.append(total)
    assert len(size) == (120 if modes==MAIN else 50)
    return np.array(size), np.array(values)


def stats(n, s, simulate=True):
    k = len(n)
    total = s.sum(axis=0)
    v = total/n.sum()
    se = np.sqrt(k/(k-1))*np.linalg.norm(s - v*n[:,None,None],axis=0)/n.sum()
    if not simulate:
        return n.sum(),v,se
    # Same Random.nextBoolean draws for each frequency and observable.
    state = 260172 ^ 0x5DEECE66D
    signs = np.empty(19999*k, float)
    for i in range(signs.size):
        state = (0x5DEECE66D*state + 11) % (1<<48)
        signs[i] = 1 if (state >> 47) else -1
    trials = signs.reshape(-1,k) @ s.reshape(k,-1)
    hits = np.sum(trials.reshape(-1,2,len(F)) >= total-1e-10,axis=0)
    return n.sum(),v,se,hits,(hits+1)/20000


def verify(folder):
    with open('results/late.csv',encoding='utf-8') as f:
        rows = list(csv.DictReader(f))
    by_key = {(r['scope'], float(r['f_mhz'])):r for r in rows}
    assert len(rows) == len(by_key) == 2*len(F)
    errors = []
    metadata, separate = {}, {}
    for scope,modes in [('main',MAIN),('control',CONTROL)]:
        count,point,se,hits,p = stats(*clusters(folder,modes,metadata,separate))
        for i,f in enumerate(F):
            row = by_key[scope,f]
            assert int(row['n']) == count
            for j,name in enumerate(['contrast','phase']):
                errors += [abs(float(row[name])-point[j,i]),abs(float(row[name+'_se'])-se[j,i])]
                assert int(row[name+'_hits']) == hits[j,i],(scope,f,name,hits[j,i])
                assert float(row[name+'_p']) == p[j,i]
            if f in TEST and scope=='main':
                assert float(row['p_joint']) == min(1.,2*p[:,i].max())
            else:
                assert not row['p_joint']
        print('Late FFT and segment phase:',scope,'n =',count)
    with open('data/late_groups.csv',encoding='utf-8') as f:
        records = list(csv.DictReader(f))
    assert len(records) == len(metadata) == 660
    assert metadata == {(r['file'],r['prep'],int(r['t_ns']),r['axis']):int(r['n']) for r in records}
    with open('results/late_modes.csv',encoding='utf-8') as f:
        details = list(csv.DictReader(f))
    by_mode = {(r['file'],r['prep'],float(r['f_mhz'])):r for r in details}
    assert len(details) == len(by_mode) == 60
    for (file,prep),groups in separate.items():
        size,sums = zip(*groups)
        count,point,se = stats(np.array(size),np.array(sums),False)
        for i,f in enumerate(F):
            row = by_mode[file,prep,f]
            assert int(row['n']) == count
            for j,name in enumerate(['contrast','phase']):
                errors += [abs(float(row[name])-point[j,i]),abs(float(row[name+'_se'])-se[j,i])]
    print('All 60 individual rows and 660 metadata groups checked')
    assert np.all(np.isfinite(errors)) and max(errors)<1e-8
    print(len(rows),'frequency and scope pairs, counts and p verified. Max error',max(errors))


if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:
        raise SystemExit('python checks/raw_late_verify.py <HDF5 folder>')
    verify(Path(sys.argv[1]))
