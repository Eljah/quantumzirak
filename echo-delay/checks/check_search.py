"""Independent reconstruction of the directional search from lag sums.

Run in echo-delay with Python, NumPy and the lalsuite bindings.
Default reads lag rows for the discovery period only. Add --test after
locking the winning directions. The Monte Carlo stream is independent.
"""
import argparse
import csv
from pathlib import Path

import lal
import numpy as np

BETA = np.array([0.5, 1., 2.])
N = 2048
TRAIN = {'2019-04-01', '2019-04-03'}
TEST = {'2019-04-04'}
LAGS = np.arange(-60, 61)
SPEED = lal.C_SI
SITES = {x.frDetector.prefix: np.array(x.location) for x in lal.CachedDetectors}
PAIRS = [('H1','L1'),('H1','V1'),('L1','V1')]
BASES = np.array([SITES[b] - SITES[a] for a,b in PAIRS])


def epochs(directory, dates):
    with (directory/'epochs.csv').open() as f:
        rows = list(csv.DictReader(f))
    assert all(row['date'] in TRAIN | TEST for row in rows)
    assert len(set(row['gps'] for row in rows)) == len(rows)
    part = [i for i,row in enumerate(rows) if row['date'] in dates]
    times = np.array([int(rows[i]['gps'])+128 for i in part])
    counts = np.array([int(rows[i]['blocks']) for i in part])
    assert len(part) and (times % 256 == 128).all()
    assert counts.min() >= 0 and counts.max() <= 8 and counts.sum() > 0
    table = np.memmap(directory/'lag.bin', dtype='>f4', mode='r').reshape(-1,3,30,121)
    assert len(table)==len(rows)
    lag = table[part].astype(np.float64)
    assert np.isfinite(lag).all()
    assert (np.abs(lag) <= counts[:,None,None,None] + 1e-5).all()
    print('epochs', len(times), 'blocks', counts.sum(), flush=True)
    return times, counts.sum(), lag


def predictions(times, frame, candidates):
    """All pair delays, in samples. Shape (epoch, pair, candidate)."""
    idx = candidates % N
    z = 1 - 2*(idx + .5)/N
    xy = np.sqrt(1 - z*z)
    phi = idx * np.pi * (3 - np.sqrt(5.))
    # Rotate the ECEF baselines into equatorial coordinates for a fixed
    # celestial direction of propagation. Earth directions use no rotation.
    gst = np.zeros(len(times))
    if frame == 'sky':
        gst[:] = [lal.GreenwichMeanSiderealTime(lal.LIGOTimeGPS(int(t))) for t in times]
    c = np.cos(gst[:,None])
    s = np.sin(gst[:,None])
    x,y,h = BASES.T
    baselines = np.stack([x*c-y*s, x*s+y*c, np.broadcast_to(h,(len(times),3))], axis=2)
    unit = np.vstack([xy*np.cos(phi), xy*np.sin(phi), z])
    lag = (baselines @ unit) * (1024/(SPEED * BETA[candidates//N]))
    np.testing.assert_allclose(lag[:,0]+lag[:,2],lag[:,1],atol=1e-12,rtol=0)
    assert np.max(np.abs(lag)) < 60.
    return lag


def interpolate(lag, predicted, seconds):
    """Compute coefficients with numpy.interp, including fractional lags."""
    ne, nq, nt = predicted.shape
    out = np.empty((ne,nq,seconds,nt))
    for e in range(ne):
        for q in range(nq):
            for t in range(seconds):
                out[e,q,t] = np.interp(predicted[e,q], LAGS, lag[e,q,t])
    return out


def null_distribution(table, blocks, reps, seed):
    """Simultaneous shifts for all directions and speeds within each epoch."""
    rng = np.random.default_rng(seed)
    ne, _, _, candidates = table.shape
    u, v = rng.integers(0,30,size=(2,ne,reps))
    picks = np.stack((u,v,(v-u)%30), axis=1)
    peaks=np.empty(reps)
    # Bound temporary memory for the blind search, vectorize the transfer.
    chunk = min(reps,max(1, 128*1024//candidates))
    for j in range(0,reps,chunk):
        s = np.zeros((min(chunk,reps-j),candidates))
        for e in range(ne):
            for q in range(3):
                s += table[e,q,picks[e,q,j:j+chunk]]
        peaks[j:j+chunk] = s.max(axis=1) / (3*blocks)
    return peaks


def compare(report, split, frame, k, pairs):
    with report.open() as f:
        rows = [r for r in csv.DictReader(f)
                if r['case']=='real' and r['frame']==frame and r['split']==split]
    assert len(rows)==1, (frame,split,len(rows))
    row = rows[0]
    assert int(row['index'])==k%N and float(row['beta'])==BETA[k//N]
    ref = np.array([float(row[col]) for col in ['hl','hv','lv','score']])
    np.testing.assert_allclose(np.r_[pairs,pairs.mean()],ref,atol=1e-8,rtol=0)
    print('Matched', frame, split, report, flush=True)


def compare_map(path, frame, observed):
    with path.open() as f:
        rows = [r for r in csv.DictReader(f) if r['frame']==frame]
    expected = np.full((len(BETA),N),np.nan)
    for r in rows:
        k = list(BETA).index(float(r['beta']))
        expected[k,int(r['index'])] = float(r['train_score'])
    assert len(rows)==observed.size and np.isfinite(expected).all()
    np.testing.assert_allclose(observed,expected.ravel(),rtol=0,atol=1e-8)
    print(frame,'max map difference',np.max(np.abs(observed-expected.ravel())),flush=True)


def run(args, split, best):
    discovery = split=='train'
    times, blocks, lag = epochs(args.data, TRAIN if discovery else TEST)
    reps = args.train_reps if discovery else args.test_reps
    print(split,'simultaneous',lag[:,:,0,60].sum(axis=0)/blocks, flush=True)
    for frame in ['sky','earth']:
        candidates = np.arange(N*len(BETA)) if discovery else np.array([best[frame]])
        pred = predictions(times, frame, candidates)
        table = interpolate(lag, pred, 30 if frame=='sky' and reps else 1)
        pairwise = table[:,:,0].sum(axis=0)/blocks
        observed = pairwise.mean(axis=0)
        j = int(np.argmax(observed))
        k = int(candidates[j])
        if discovery:
            best[frame]=k
            if args.map:
                compare_map(args.map,frame,observed)
            print(frame, 'per-speed maxima',observed.reshape(3,N).max(axis=1))
        print(split, frame, 'index', k%N, 'beta', BETA[k//N],
              'pairs', pairwise[:,j], 'score', observed[j], flush=True)
        if args.compare:
            compare(args.compare, split, frame, k, pairwise[:,j])
        if reps and frame=='sky':
            peaks = null_distribution(table, blocks, reps, 280410 if discovery else 280411)
            hits = np.count_nonzero(peaks>=observed[j])
            print(split,'sky','reps',reps,'hits',hits,'p',(hits+1)/(reps+1),
                  'q95',np.quantile(peaks,.95),flush=True)
        del table


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',nargs='?',type=Path,default=Path('data'))
    p.add_argument('--test',action='store_true',help='Evaluate frozen directions on April 4')
    p.add_argument('--map',type=Path,help='Optional Java map.csv (discovery)')
    p.add_argument('--compare',type=Path,help='Optional Java scores.csv')
    p.add_argument('--train-reps',type=int,default=1999)
    p.add_argument('--test-reps',type=int,default=19999)
    args=p.parse_args()
    np.set_printoptions(precision=13)
    best={}
    run(args,'train',best)
    if args.test:
        run(args,'test',best)
