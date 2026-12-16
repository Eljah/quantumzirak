"""Independent check on archived masked outcomes. With --simulate, use NumPy
for a second conditional simulation via hypergeometric occupancy counts.
"""
import csv
import math
import statistics
import sys
from pathlib import Path
from collections import defaultdict, Counter
from itertools import combinations

BASE = Path(__file__).resolve().parents[1]
def read(name):
    with (BASE / (name + '.csv')).open() as f:
        return list(csv.DictReader(f))

def near(actual, target, tol=1e-7):
    assert abs(float(actual) - target) < tol, (actual, target)

def check_counts(row, sums):
    for k in sums:
        near(row[k], sums[k])

simulate = '--simulate' in sys.argv
if simulate:
    import numpy as np
    rng = np.random.default_rng(14761)
    B = 10000

def independent_draw(n, c):
    # Occupancy histogram after adding each random subset of "bad" rows.
    c = sorted((x for x in c if x), reverse=True)
    if len(c) < 2:
        return 0
    freq = np.zeros((len(c)+1, B), dtype=np.int64)
    freq[0], freq[1] = n-c[0], c[0]
    stat = np.zeros(B, dtype=np.int64)
    for j, count in enumerate(c[1:], 1):
        rem = np.full(B, count)
        avail = np.full(B, n)
        for k in range(j, 0, -1):
            x = rng.hypergeometric(freq[k], avail-freq[k], rem)
            avail -= freq[k]
            rem -= x
            freq[k] -= x
            freq[k+1] += x
            stat += k*x
        freq[0] -= rem
        freq[1] += rem
    return stat

source = read('data/raw_masks')
assert len(source) == 129
assert len(set(tuple(r.values())[:5] for r in source)) == 129
assert len(read('results/raw_pairs')) == 8
assert len(read('results/raw_omit')) == 10
assert len(read('results/raw_series')) == 14
series = defaultdict(lambda: defaultdict(list))
for strata in ['setting', 'setting_50']:
    aggregate = defaultdict(Counter)
    omit = defaultdict(Counter)
    if simulate:
        sampled = defaultdict(lambda: np.zeros(B, dtype=np.int64))
    for row in source:
        n = int(row['shots'])
        w = int(row['spectators'])
        m = int(row['rounds'])
        machine = row['machine']
        errors = [set() for i in range(w)]
        seen = set()
        for tag in row['nonzero_shot_mask'].split():
            i, mask = map(int, tag.split(':'))
            assert 0 <= i < n and i not in seen and 0 < mask < 2**w
            seen.add(i)
            for k, bit in enumerate(reversed(bin(mask)[2:])):
                if bit == '1':
                    errors[k].add(i)
        assert [len(col) for col in errors] == list(map(int,row['archive_errors'].split()))
        occupied = Counter(i for col in errors for i in col)
        t = sum(len(a & b) for a,b in combinations(errors,2))
        block = 50 if strata == 'setting_50' else n
        groups = ['positive', 'positive_'+row['protocol']] if m else ['zero']
        expected = var = 0.
        for start in range(0, n, block):
            cells = set(range(start,start+block))
            c = [len(col & cells) for col in errors]
            for a,b in combinations(c, 2):
                p = b/block
                expected += a*p
                var += a*p*(1-p)*(block-a)/(block-1)
            if simulate:
                sim = independent_draw(block, c)
                for group in groups:
                    sampled[group] += sim
        stats = dict(shots=n,bits=n*w,opportunities=n*math.comb(w,2),errors=sum(occupied.values()),
                     pairs=t,multiple=sum(k>1 for k in occupied.values()),expected=expected,var=var)
        for group in groups:
            aggregate[group].update(stats)
        if m:
            omit[machine].update(stats)
        if strata == 'setting':
            rates = [occupied[i]/w for i in range(n)]
            series[machine,row['date'],row['protocol']][m].append(
                (statistics.mean(rates),statistics.variance(rates)/n,stats))
    for r in read('results/raw_pairs'):
        if r['strata'] != strata:
            continue
        s = aggregate[r['group']].copy()
        s['sd'] = math.sqrt(s.pop('var'))
        check_counts(r, s)
        if simulate:
            x = sampled[r['group']]
            p = (1 + np.count_nonzero(x>=s['pairs']))/(B+1)
            tol = 6*math.sqrt(p*(1-p)/B + float(r['mc_se'])**2)
            near(r['p_upper'], p, tol)
            near(x.mean(), s['expected'], 6*s['sd']/math.sqrt(B))
            print(strata,r['group'],'alternative p',round(p,5))
    for r in read('results/raw_omit'):
        if r['strata'] != strata:
            continue
        sub = omit[r['omit_machine']]
        for k in ('shots','pairs','expected'):
            near(r['positive_shots' if k=='shots' else k], aggregate['positive'][k]-sub[k])

for r in read('results/raw_series'):
    s = series[r['machine'],r['date'],r['protocol']]
    near(r['max_rounds'],max(s))
    endpoints = (s[0], s[max(s)])
    y, z = (statistics.mean(v[0] for v in a) for a in endpoints)
    se = math.sqrt(sum(sum(v[1] for v in a)/len(a)**2 for a in endpoints))
    check_counts(r, dict(p0=y,pmax=z,delta_pp=100*(z-y),se_pp=100*se))
    for k,t in [('pairs','positive_pairs'),('expected','expected_pairs'),('shots','positive_shots')]:
        near(r[t],sum(v[2][k] for m,a in s.items() if m for v in a))

r, = read('results/raw_light')
light = {v['light']: v for v in read('data/raw_light') if float(v['cliffords']) == 300}
for k,v in light.items():
    near(r[k],float(v['estimate']))
d = 100*(float(light['continuous']['estimate']) - float(light['pulse']['estimate']))
se = 100*math.sqrt(sum(float(v['yerr'])**2 for v in light.values()))
check_counts(r, dict(delta_pp=d,se_pp=se,lo95_pp=d-1.96*se,hi95_pp=d+1.96*se))
print('raw checks passed')
