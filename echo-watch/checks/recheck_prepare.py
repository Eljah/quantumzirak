"""python checks/recheck_prepare.py target/slices target/qnl_follow.h5

Read only pinned byte spans using fixed binary markers and NumPy float32.
Never import a pickle reader or deserialize Python objects.
"""
import csv
import hashlib
import mmap
from pathlib import Path
import re
import struct
import sys

import h5py
import numpy as np


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while block := stream.read(1 << 20):
            digest.update(block)
    return digest.hexdigest()


def read_group(x, group, start, end, t):
    y = np.stack([group[k][:] for k in ("I_binned", "Q_binned")], axis=-1)
    labels = group["final_ro_results"][:].reshape(-1)
    n, m, channels = y.shape
    length = 40 + 100*t
    assert m == length // 40 and channels == 2 and len(labels) == n
    pattern = re.compile(rb'X[\x05-\x08]\x00\x00\x00rep_(\d{1,4})r')
    starts = list(pattern.finditer(x, start, end))
    assert len(starts) == n, (t, len(starts), n)
    twenty = np.empty((n, 2, length // 20), dtype=np.float64)
    for i, match in enumerate(starts):
        assert int(match.group(1)) == i
        pos = match.start()
        data = x.find(b'B'+struct.pack('<I', length * 8), pos, pos+240)+5
        assert pos < data and data + length*8 <= end
        assert b'G'+struct.pack('>d', 1e-9) in x[pos:data]
        assert b'K\x01K\x02M'+struct.pack('<H', length) in x[pos:data]
        tag = x.find(b'j3\x01\x00\x00K', pos, pos+125)
        assert tag > pos and x[tag+6] == labels[i]
        raw = np.frombuffer(x, '<f4', 2*length, data)
        twenty[i] = raw.reshape(2,-1,20).mean(-1, dtype=np.float64)
        del raw
    assert np.isfinite(twenty).all()
    # Drop a possible last orphan 20 ns bin only in this 40 ns comparison.
    pairs = twenty[:, :, :2*m].reshape(n, 2, m, 2).mean(-1).transpose(0,2,1)
    # One rigid IQ rotation per group. Fit on rows 0:200 and test on rows 200:n.
    a,b = [u[:200].reshape(-1,2) for u in (pairs,y)]
    dot = np.sum(a*b)
    cross = np.sum(a[:,0]*b[:,1] - a[:,1]*b[:,0])
    rot = np.array([[dot, cross],[-cross,dot]]) / np.hypot(dot,cross)
    err = pairs[200:]@rot - y[200:]
    rms = np.sqrt(np.mean(err**2))
    maxerr = np.max(np.abs(err))
    assert maxerr < .0001, (t, rms, maxerr)
    # Trace of the covariance is invariant under rotation, so use original I,Q.
    moments = np.diff(twenty[:,:,40:201],axis=-1).var(axis=0).sum(0)
    assert len(moments)==160
    return moments, [n, m, n-200, *rot[0], rms, maxerr]


if not __debug__ or len(sys.argv)!=3:
    raise SystemExit(__doc__)
root, h5 = map(Path, sys.argv[1:])
assert sha256(h5) == '02269249f88bf8f0bb7e27cc697b542f1067bfe2c9e2ef86cf042bd0beff4573'
with open('data/recheck_sources.csv') as manifest:
    sources = list(csv.DictReader(manifest))
assert [r['axis'] for r in sources]==list('XYZ')
steps, audit, profiles = [], [], []
with h5py.File(h5, 'r') as f:
    for row in sources:
        axis = row['axis']
        p = root / (axis+'.bin')
        assert sha256(p) == row['slice_sha256']
        with p.open('rb') as src, mmap.mmap(src.fileno(),0,access=mmap.ACCESS_READ) as x:
            cuts = [x.find(b'X\x04\x00\x00\x00t_%dr'%t) for t in range(44,51)] + [len(x)]
            assert min(cuts)>0 and cuts==sorted(cuts)
            for t, start, end in zip(range(44,51),cuts,cuts[1:]):
                g = f[f'prep_g/meas_{axis}/t_{t}']
                moments, stats = read_group(x,g,start,end,t)
                print(axis,t,*stats, flush=True)
                audit.append([axis,100*t,*stats])
                steps.append(f'20,{axis},{100*t},binned,20,{stats[0]},'+
                             ','.join(format(v,'#.12g') for v in moments)+'\n')
                profiles.append(moments/moments.mean()-1)
assert len(steps)==21
Path('data/recheck_steps.txt').write_text(''.join(steps), encoding='ascii')
with open('data/recheck_audit.csv','w',newline='') as out:
    table = csv.writer(out,lineterminator='\n')
    table.writerow('axis,T_ns,matched_labels,HDF5_bins,holdout_rows,cos,sin,rms,max_abs'.split(','))
    table.writerows(audit)
spec = np.abs(np.fft.rfft(profiles,axis=1).mean(axis=0))*2/160
k = 4 + np.argmax(spec[4:41])
print('Rows',sum(r[2] for r in audit),'peak k',k,'MHz',k/3.2,'amp',spec[k],'k36',spec[36])
