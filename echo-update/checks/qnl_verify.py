"""Check paired errors and sign flips offline, using the exported group losses."""
import csv
from collections import defaultdict
from math import sqrt
import numpy as np

def load(name):
    with open('results/qnl_'+name+'.csv') as f:
        return list(csv.DictReader(f))
groups = load('groups')
tab = load('summary')
def key(r):
    return r['file'],int(r['t_ns']),r['axis']
ref = {key(r):r for r in groups if r['model']=='dct10'}
assert len(ref)==189 and len(groups)==189*38
assert sum(int(r['n']) for r in ref.values())==222895
clusters = list(dict.fromkeys((file,t) for file,t,_ in ref))
assert len(clusters)==63
# Reproduce nextBoolean() of java.util.Random starting with seed 240172.
def flips():
    a=0x5deece66d
    state=240172 ^ a
    while True:
        state=(state*a+11) % (1<<48)
        yield (state>>47)*2-1
signs=np.fromiter(flips(),np.int8,9999*63).reshape(9999,63)
def only(phase,model):
    return next(r for r in tab if (r['variant'],r['file'],r['axis'],r['model'],int(r['offset_ns']))==('main','all','all',model,phase))
for off in range(0,320,40):
    alt={key(r):r for r in groups if r['model']=='block320' and int(r['offset_ns'])==off}
    assert set(ref)==set(alt)
    for rows,m in [(alt,only(off,'block320')),(ref,only(0,'dct10'))]:
        for field in ['mse','shift_mse','refit_shift_mse','injection_mse']:
            mean=sum(float(r[field])*int(r['n']) for r in rows.values())/int(m['n'])
            assert abs(mean-float(m[field]))<1.1e-12
    d=defaultdict(float)
    n=defaultdict(int)
    for i,r in alt.items():
        assert int(r['n'])==int(ref[i]['n'])
        d[i[:2]]+=int(r['n'])*(float(r['mse'])-float(ref[i]['mse']))
        n[i[:2]]+=int(r['n'])
    v=np.array([d[c] for c in clusters])
    counts=np.array([n[c] for c in clusters])
    gap=v.sum()/counts.sum()
    se=np.linalg.norm(v-gap*counts)*sqrt(63/62)/counts.sum()
    hits=int((signs@v>=v.sum()-1e-10).sum())
    m=only(off,'block320')
    assert abs(float(m['minus_dct10'])-gap)<1.1e-12 and abs(float(m['se'])-se)<1.1e-12
    assert hits==int(m['hits']) and float(m['p_one'])==(1+hits)/10000
    print(off, 'ns', (v>0).sum(), 'of 63 positive', 'gap',round(gap,9),'hits',hits)
for r in load('alignment'):
    if r['file']=='all':
        assert abs(float(r['block_mse'])-float(only(int(r['offset_ns']),'block320')['mse']))<1e-11
        assert abs(float(r['dct10_mse'])-float(only(0,'dct10')['mse']))<1e-11
print('QNL offline paired test OK')
