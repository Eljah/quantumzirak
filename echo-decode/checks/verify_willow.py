"""Independent verification on the complete Willow v1 archive using NumPy.
Run in echo-decode: python checks/verify_willow.py [path/to/hardware_data.zip]
Without the ZIP, verify the tables and policy statistics alone.
"""
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
import csv
import hashlib
import sys
import numpy as np

if not __debug__:
    raise RuntimeError('Run without -O')

SHA = 'ff45035f023910b9966e960f3beec5af3c0aab86adc25f18395bef7b6a564938'
N = 200_000


def rows(file):
    with open(file, newline='', encoding='utf8') as inp:
        return list(csv.DictReader(inp))


def verify_archive(path, table):
    sha = hashlib.sha256()
    with open(path, 'rb') as fp:
        for buf in iter(lambda: fp.read(1<<20), b''):
            sha.update(buf)
    assert sha.hexdigest() == SHA
    expected = {}
    for r in rows(table):
        t, d, rv, ro, cycles, shots = [int(r[k]) for k in ('t', 'd', 'r_v', 'r_o', 'cycles', 'shots')]
        basis = r['memory']
        assert t in (2,3) and d == 2*t and rv == t-1 and ro in range(1,9)
        assert cycles == 1+(rv+1)*(2*ro+1) and shots == N and basis in ('XX','ZZ')
        decoder = {'matching':'std','correlated_matching':'corr'}[r['decoder']]
        key = f't{t}rv{rv}_ro{ro}_{basis}'
        v = np.array([int(r[k]) for k in ('no_error','L0_only','L1_only','both')])
        assert v.sum() == N and (key,decoder) not in expected
        expected[key,decoder] = v
    assert len(expected) == 64
    with ZipFile(path) as archive:
        for key,decoder in expected:
            archive.getinfo(f'hardware_data/raw_shots/shots_{key}.npz')
            archive.getinfo(f'hardware_data/decoded/predictions/{decoder}_pred_{key}.npz')
    return expected


def predictions(archive, expected, key):
    # Preserve shot order. 0 means both logical outputs were correct.
    a = []
    for name in ('std','corr'):
        member = f'hardware_data/decoded/predictions/{name}_pred_{key}.npz'
        with np.load(BytesIO(archive.read(member)), allow_pickle=False) as src:
            x = src['corrected_obs']
        assert x.shape == (N,2) and np.isin(x,[0,1]).all()
        code = x[:,0].astype(np.int8)+2*x[:,1].astype(np.int8)
        np.testing.assert_equal(np.bincount(code,minlength=4),expected[key,name])
        a.append(code)
    return tuple(a)


def detections(archive, key):
    # Read one compressed NPZ into RAM, then stream only the detector array.
    buf = BytesIO()
    with archive.open(f'hardware_data/raw_shots/shots_{key}.npz') as stream:
        for b in iter(lambda: stream.read(1<<20),b''):
            buf.write(b)
    with ZipFile(buf) as src, src.open('det_shots.npy') as inp:
        fmt = np.lib.format
        assert fmt.read_magic(inp) == (1,0)
        (n,w), fort, dtype = fmt.read_array_header_1_0(inp)
        assert n == N and not fort and dtype == np.bool_
        for start in range(0, n, 10000):
            yield np.frombuffer(inp.read(w*10000),dtype=dtype).reshape(10000,w)
        assert inp.read(1) == b''


def feature_groups(archive, key):
    from collections import defaultdict, Counter
    groups = defaultdict(set)
    text = archive.read(f'hardware_data/decoded/dem/dem_{key}.dem').decode('ascii')
    for line in text.splitlines():
        if not line.startswith('error('):
            assert line.startswith(('logical_observable','detector(')) or not line
            continue
        counts = Counter(int(x[1:]) for x in line.split()[1:] if x.startswith('D'))
        support = tuple(sorted(d for d,v in counts.items() if v%2))
        if len(support) >= 3:
            groups[len(support)].add(support)
    return [np.array(sorted(g)) for g in groups.values()]


def features(archive, key):
    # For each detector, pack affected shots into little-endian bitmaps.
    # Intersect the bitmaps for each allowed fault, then decompress nonzero
    # bytes only. Distinct supports both count even if they overlap.
    groups = feature_groups(archive, key)
    lookup = np.unpackbits(np.arange(256,dtype='u1')[:,None], axis=1, bitorder='little')
    D, H = [], []
    for x in detections(archive,key):
        n, width = x.shape
        assert n % 8 == 0
        D.append(x.sum(axis=1,dtype=np.int32))
        packed = np.packbits(np.ascontiguousarray(x.T),axis=1,bitorder='little')
        h = np.zeros(n,dtype=np.int32)
        for g in groups:
            overlap = packed[g[:,0]]
            for dest in g.T[1:]:
                overlap &= packed[dest]
            u = overlap.view("u2")
            words = np.flatnonzero(u)
            nz = np.column_stack((words*2,words*2+1)).ravel()
            col, bit = np.nonzero(lookup[overlap.ravel()[nz]])
            h += np.bincount((nz[col]%(n//8))*8+bit,minlength=n).astype(np.int32)
        H.append(h)
    return sum(map(len,groups)), np.concatenate(D), np.concatenate(H)


def buckets(d,h):
    # searchsorted with side=left sends exact ties to the lower bin.
    def quintile(v):
        m = v.size//2
        j = (np.arange(1,5)*m+4)//5-1
        return np.searchsorted(np.sort(v[:m])[j],v,side='left')
    primary = quintile(d)
    labels = np.zeros(N,dtype='i4')
    for j in range(5):
        selected = np.flatnonzero(primary==j)
        train = selected[selected<N//2]
        if not len(train):
            labels[selected] = j*5+4*(h[selected]>0)
        else:
            cutoffs = np.sort(h[train])[(np.arange(1,5)*train.size+4)//5-1]
            labels[selected] = 5*j+np.searchsorted(cutoffs,h[selected],side='left')
    return primary, labels


def raw_cells(path, expected):
    ans = {}
    with ZipFile(path) as archive:
        for key in sorted({k[0] for k in expected}):
            std,corr = predictions(archive, expected,key)
            std,corr = std==0,corr==0
            hitcount, d, h = features(archive,key)
            labels = buckets(d,h)[1]
            for name,sl in [('train',slice(0,N//2)),('test',slice(N//2,None))]:
                idx = labels[sl]
                a,b = std[sl],corr[sl]
                hist = np.bincount(idx,minlength=25)
                stats = [hist]+[np.bincount(idx[test],minlength=25) for test in (a,b,b&~a,a&~b)]
                for i in np.flatnonzero(hist):
                    ans[key,name,int(i//5),int(i%5)] = tuple(int(v[i]) for v in stats)
            print(key, hitcount, 'supports verified', flush=True)
    return ans


def read_cells():
    data = {}
    for r in rows('data/willow_cells.csv'):
        key = r['key'],r['split'],int(r['d_bin']),int(r['h_bin'])
        assert key not in data
        data[key] = tuple(int(r[x]) for x in ('n','std_success','corr_success','rescued','spoiled'))
    return data


def budget(cells):
    # Exact rational ranking, including all ties, independent of Java arithmetic.
    from fractions import Fraction
    from collections import defaultdict
    budgets = [0,10,25,50,75,100]
    curves, policy = {}, {}
    keys = sorted({k[0] for k in cells})
    assert len(keys)==32
    for key in keys:
        for use_h in (False,True):
            stats = defaultdict(lambda: np.zeros((2,5),dtype='int64'))
            for (k,split,d,h), row in cells.items():
                if k != key: continue
                idx = (d,h) if use_h else d
                stats[idx][{'train':0,'test':1}[split]] += row
            train, test = np.sum(list(stats.values()),axis=0)
            assert train[0] == test[0] == N//2
            mean = Fraction(int(train[2]-train[1]),N//2)
            levels = defaultdict(lambda: np.zeros(5,dtype='int64'))
            scores = {}
            for slot,(prior,final) in stats.items():
                assert final[2]-final[1]==final[3]-final[4]
                score = (int(prior[2]-prior[1])+500*mean)/(int(prior[0])+500)
                levels[score] += final
                scores[slot] = score
            for b in budgets:
                need = b*(N//200)
                rescued = spoiled = Fraction(0)
                for score in sorted(levels, reverse=True):
                    n,_,_,plus,minus = map(int,levels[score])
                    if not n: continue
                    p = Fraction(min(need,n),n)
                    if b==25:
                        for slot,s in scores.items():
                            if s == score:
                                policy[key,use_h,slot] = (float(s),float(p))
                    rescued += p*plus
                    spoiled += p*minus
                    need -= min(need,n)
                assert not need
                base = int(test[1])
                gain = int(test[2]-test[1])
                random = base+Fraction(b,100)*gain
                smart = base+rescued-spoiled
                curves[key,use_h,b] = np.array([base,base+gain,random,smart,rescued,spoiled],dtype=float)
    return keys,curves,policy


def verify_public(cells):
    # Without the 1.28 GB ZIP we can still verify the partition of the
    # published marginal success counts and all derived policy statistics.
    keys = set()
    summaries = rows('data/willow_outcomes.csv')
    assert len(summaries)==64
    for r in summaries:
        key = 't{t}rv{r_v}_ro{r_o}_{memory}'.format(**r)
        name = r['decoder']
        keys.add((key,name))
        idx = {'matching':1,'correlated_matching':2}[name]
        select = [v for k,v in cells.items() if k[0]==key]
        assert sum(v[idx] for v in select)==int(r['no_error'])
        assert sum(v[0] for v in select)==int(r['shots'])==N
    assert len(keys)==64
    for (key,split,d,h),(n,a,b,p,m) in cells.items():
        assert d in range(5) and h in range(5) and split in ('train','test')
        assert n>0 and min(p,m,a-m,n-a-p)>=0 and a+p==b+m


def main():
    cells = read_cells()
    verify_public(cells)
    if len(sys.argv)>1:
        assert len(sys.argv)==2
        path = Path(sys.argv[1])
        raw = raw_cells(path, verify_archive(path,'data/willow_outcomes.csv'))
        assert cells==raw
        print(f'All {len(cells)} cells rebuilt from 6,400,000 archived shots')
    verify_results(cells)


def close(r, fields, values, tol):
    np.testing.assert_allclose([float(r[k]) for k in fields.split()],values,rtol=0,atol=tol)


def verify_results(cells):
    keys,curves,policy = budget(cells)
    models = {'DH':True,'D':False}
    strata = {k:k[:2]+k[-3:] for k in keys}
    cycles = {'t{t}rv{r_v}_ro{r_o}_{memory}'.format(**r):int(r['cycles'])
              for r in rows('data/willow_outcomes.csv')}
    seen = set()
    for r in rows('results/willow_policy.csv'):
        key, use_h = r['key'],models[r['model']]
        d,h = int(r['d_bin']),int(r['h_bin'])
        item = (key,use_h,d,h)
        assert item not in seen
        seen.add(item)
        close(r,'training_score fraction_at_25',policy[key,use_h,(d,h) if use_h else d],5.1e-13)
    assert seen=={(k,t,d,h) for (k,s,d,h) in cells if s=='test' for t in [False,True]}
    seen = set()
    for r in rows('results/willow_series.csv'):
        key,t,q = r['key'],models[r['model']],int(r['budget_pct'])
        assert strata[key]==r['stratum'] and (key,t,q) not in seen
        seen.add((key,t,q))
        b,c,rnd,smart,g,l = curves[key,t,q]
        plus,minus = curves[key,t,100][-2:]
        close(r,'cycles n std_success corr_success all_rescued all_spoiled',
              [cycles[key],N//2,b,c,plus,minus],0)
        close(r,'selected_rescued selected_spoiled smart_success random_success',
              [g,l,smart,rnd],5.1e-9)
        close(r,'benefit_pp',[(smart-rnd)/1000],5.1e-11)
    assert seen==set(curves)
    seen = set()
    for r in rows('results/willow_budget.csv'):
        scope,t,q = r['scope'],models[r['model']],int(r['budget_pct'])
        assert (scope,t,q) not in seen
        seen.add((scope,t,q))
        selection = keys
        if scope!='all':
            assert q==25
            group = scope.removeprefix('omit_')
            assert group in strata.values()
            selection = [k for k in keys if (strata[k]==group) != (scope!=group)]
        m = len(selection)
        z = np.array([curves[k,t,q] for k in selection])
        b,c,rnd,smart,g,l = z.sum(axis=0)
        v = (z[:,3]-z[:,2])/1000
        close(r,'circuits n positive',[m, m*(N//2), sum(v>1e-10)],0)
        close(r,'std_pct corr_pct smart_pct random_pct',np.array([b,c,smart,rnd])/(1000*m),5.1e-9)
        close(r,'benefit_pp se_circuit_pp share_of_gain',
              [v.mean(), v.std(ddof=1)/np.sqrt(m), (smart-b)/(c-b)],5.1e-11)
        close(r,'rescued spoiled extra_correct',[g,l,smart-rnd],5.1e-7)
    assert len(seen)==28
    print('Checked all 32 circuits, allocation fractions, 384 policy results and 28 summaries.')


if __name__ == '__main__':
    main()
