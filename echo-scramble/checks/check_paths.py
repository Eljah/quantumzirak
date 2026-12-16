"""Run in echo-scramble: python checks/check_paths.py [H2.zip]. Needs NumPy."""
import csv
import gzip
import hashlib
import json
import sys
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

# Independent matrix construction, ordering I,X,Y,Z. Rows are input Paulis.
P = np.array([np.eye(2), [[0,1],[1,0]], [[0,-1j],[1j,0]], np.diag([1,-1])])
PP = np.array([np.kron(a,b) for a in P for b in P])
ZZ = np.diag(np.exp(-1j*np.pi/4*np.diag(PP[-1])))
perm = abs((ZZ @ PP @ ZZ.conj().T).reshape(16,16) @ PP.reshape(16,16).conj().T)/4
assert np.allclose(perm.max(1), 1) and len(set(perm.argmax(1))) == 16
left = (perm.argmax(1)//4).reshape(4,4)


def probabilities(turns):
    t, f = np.moveaxis(np.pi*turns, -1, 0)[...,None,None]
    u = np.cos(t/2)*P[0] - 1j*np.sin(t/2)*(np.cos(f)*P[1]+np.sin(f)*P[2])
    v = u[...,None,:,:]
    r = (v @ P @ v.conj().swapaxes(-1,-2)).reshape(*turns.shape[:-1],4,4)
    r = abs(r @ P.reshape(4,4).conj().T / 2)**2
    assert np.allclose(r.sum(-1), 1) and np.allclose(r.sum(-2), 1)
    return r


def sample(edges, probs, row, count=32768):
    # Non-stratified independent simulation. Include both end layers explicitly.
    n = edges.shape[1]
    rng = np.random.default_rng(3581+n)
    a = np.zeros((count,n), dtype=np.int8)
    a[np.arange(count),rng.integers(n,size=count)] = rng.integers(1,4,size=count)
    for layer, p in enumerate(probs):
        if layer:
            a = left[a,a[:,edges[layer-1]]]
        if layer==len(edges):
            # Integrate the last layer for the rare no-flip outcome.
            diag = (p[:,:,0]+p[:,:,3])[np.arange(n),a]
            success = diag.prod(1)
        i,j = np.nonzero(a)
        cdf = p.cumsum(-1)[j,a[i,j],1:3]
        a[i,j] = 1 + (rng.random((len(i),1)) > cdf).sum(1)
    weight = np.count_nonzero(a,axis=1)
    flips = ((a==1)|(a==2)).sum(1)
    for k,x in zip(('weight','flips','success'), (weight,flips,success)):
        # Conservative diagnostic: no stratification or analytic final-layer averaging here.
        se = x.std() * np.sqrt(1/count + 1/int(row['paths']))
        assert abs(x.mean()-float(row[k])) < 7*se + (1/count if k=='success' else 0), (k,x.mean(),row[k],se)
        print(n,len(edges)*2,k,format(x.mean(),'.7g'),row[k], 'approx SE',format(se,'.3g'))


def rows(path, width=4):
    with open(path, newline='') as src:
        data = list(csv.DictReader(src))
    keyed = {tuple(list(r.values())[:width]):r for r in data}
    assert len(keyed) == len(data)
    return keyed


def masks(r):
    return Counter(int(m,16) for m in r['xor_masks_hex'].split())


def source(z,key,observed):
    g,q,d,h = key
    n = int(q)
    base = f'{g}/N{q}_d{d}_MB/N{q}_d{d}_r{h}_MB'
    root = 'random-circuit-sampling-' + z.comment.decode()
    stem = f'{root}/results/{base}'
    raw_ideal = z.read(stem+'_ideal_bitstring.json')
    raw_counts = z.read(stem+'_counts.json')
    ideal = json.loads(raw_ideal)
    counts = json.loads(raw_counts)
    out = Counter()
    for bits, c in counts.items():
        b = list(map(int,bits[1:-1].split(',')))
        assert len(b) == len(ideal) == n and set(b+ideal) <= {0,1}
        out[sum((x^y)<<i for i,(x,y) in enumerate(zip(b,ideal)))] += c
    assert out == observed, key
    return z.read(f'{root}/circuits/{base}.qasm'), raw_ideal, raw_counts


def verify_source(raw,polar,edges,turns):
    n = len(polar)
    layers = len(edges)
    lines = iter(x for x in raw.decode().splitlines() if x.startswith(('U1q','RZZ')))
    for half in range(2):
        for k in range(layers+1):
            if k:
                pair = edges[k-1 if half else -k]
                seen = set()
                for _ in range(n//2):
                    line = next(lines)
                    assert line.startswith('RZZ(0.5*pi) q[')
                    i,j = map(int,line[len('RZZ(0.5*pi) q['):-2].split('],q['))
                    assert pair[i]==j and pair[j]==i
                    seen.update((i,j))
                assert len(seen) == n
            for i in range(n):
                line = next(lines)
                assert line.startswith('U1q(') and line.endswith(f' q[{i}];')
                t,f = map(float,line[4:line.index(')')].replace('*pi','').split(','))
                if half:
                    assert (t,f) == tuple(turns[k,i])
                elif k==0:
                    assert t==polar[i]
    assert next(lines,None) is None


def main():
    z = None
    if len(sys.argv) > 1:
        assert hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest() == '885712241154878714b64bd56e6b32b1933394a2a93d26a4a5c421813b3a154f'
        z = zipfile.ZipFile(sys.argv[1])
    data = rows('data/masks.csv')
    first = rows('data/path_first.csv')
    scores = rows('results/path_scores.csv')
    pairs = rows('results/path_pairs.csv',6)
    expected = {k for k in data if k[:2]!=('N_scan_depth12','56')}
    assert expected == set(scores) == set(first) and len(expected)==1000 and len(data)==1050
    groups = {k[:3] for k in expected}
    assert len(groups)==20
    hashes = Counter()
    circuits40 = {}
    assert len(pairs) == 22200
    shots = hits = 0
    for g,q,d in sorted(groups):
        n,l = int(q),int(d)//2
        dtype = [('id','>i4'),('polar','>f8',n),('edges','u1',(l,n)),('turns','>f8',(l,n,2))]
        with gzip.open(f'data/path_{g}_{q}_{d}.bin.gz') as f:
            records = np.frombuffer(f.read(),dtype=dtype)
        assert list(records['id'])==list(range(1,51))
        for idx,polar,edges,rest in records:
            key = (g,q,d,str(idx))
            r = scores[key]
            obs = masks(data[key])
            if n==56 and l==6:
                dup = ('N_scan_depth12',*key[1:])
                assert obs==masks(data[dup])
            assert np.all(edges<n) and np.all(edges!=np.arange(n))
            assert np.all(np.take_along_axis(edges,edges,axis=1)==np.arange(n))
            initial = np.fromstring(first[key]['u1q_angles_pi'],sep=' ').reshape(1,n,2)
            turns = np.concatenate([initial,rest])
            if z:
                raw,ideal,counts = source(z,key,obs)
                hashes[hashlib.sha256(raw).digest()] += 1
                verify_source(raw,polar,edges,turns)
                if n==56 and l==6:
                    assert (raw,ideal,counts)==source(z,dup,obs)
            if n==40 and l==6:
                if g=='N40_verification':
                    circuits40[idx] = (edges, turns)
                else:
                    prev_e, prev_t = circuits40.pop(idx)
                    assert np.array_equal(edges,prev_e) and not np.array_equal(turns,prev_t)
            assert np.allclose(np.sin(np.pi*polar)**2, np.sin(np.pi*turns[-1,:,0])**2, atol=1e-10,rtol=0)
            probs = probabilities(turns)
            mix = -np.log2((probs**2).sum((-2,-1))/4)
            assert abs(mix[0].sum()-float(first[key]['initial_mixing']))<1e-9
            assert abs(mix.mean()-float(r['mixing']))<1e-9, (key,mix.mean(),r['mixing'])
            m = sum(obs.values())
            shots += m
            bad = m-obs[0]
            errors = sum(x.bit_count()*c for x,c in obs.items())
            assert max(obs)<2**n and [m,bad,errors]==[int(r[k]) for k in ('shots','bad','errors')]
            assert abs(bad/m-float(r['bad_rate']))<1e-9
            assert abs(errors/(m*n)-float(r['wrong_rate']))<1e-9
            assert int(r['paths'])==n*3*512
            assert abs((float(r['weight_A'])+float(r['weight_B']))/2-float(r['weight']))<2e-10
            if idx==1 and (n,l) in {(16,6),(40,4),(56,12)}:
                sample(edges,probs,r)
            # Local phases commute with ZZ and preserve concurrence.
            theta = polar*np.pi/2
            psi = np.stack([np.cos(theta),np.sin(theta)],axis=1)
            for i,j in enumerate(edges[-1].tolist()):
                if i>j:
                    continue
                pr = pairs.pop((*key,str(i),str(j)))
                tau = 4*abs(np.linalg.det((ZZ @ np.outer(psi[i],psi[j]).ravel()).reshape(2,2)))**2
                assert abs(tau-float(pr['tangle']))<1e-9
                for a,b in ((i,'sin2_first'),(j,'sin2_second')):
                    assert abs(np.sin(2*theta[a])**2-float(pr[b]))<1e-9
                h = obs[(1<<i)|(1<<j)]
                assert h==int(pr['pair_hits'])
                hits += h
    assert not pairs and not circuits40 and shots==24000 and hits==667
    if z:
        assert len(hashes)==1000
        z.close()
    print('OK',len(scores),'circuits,',shots,'shots,',hits,'pair hits; ZIP checked:',bool(z))


if __name__=='__main__':
    main()
