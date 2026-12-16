import numpy as np, csv
from pathlib import Path
L=18
T=17
def site(t,i):
    if t <0:return -1
    if t >= T:return -2
    return 10*t+(i+t%2)//2
def mask(p,s):
    return np.random.RandomState(s).binomial(1,p,T*L).reshape(T,L)

def graph(m,restrict=False):
    g=np.zeros((172,172),dtype=np.int32)
    for t in range(-1,T):
        for i in range(L):
            u,v=site(t,i),site(t+1,i)
            c=999999 if t<0 else 1 if m[t,i] else 1000
            for a,b in [(u,v),(v,u)]:
                w=g[a,b]
                g[a,b]=w+(999999 if restrict and a==v else c)
    return g
def score(m,restrict=False):
    return maximum_flow(csr_matrix(graph(m,restrict)),171,170).flow_value
from scipy.sparse.csgraph import maximum_flow
from scipy.sparse import csr_matrix
import argparse
from collections import Counter, defaultdict

def rows(name):
    with open(name,newline='') as f:
        return list(csv.DictReader(f))

def feasible(m,record):
    """Independent lower/upper flow feasibility on the original gate network."""
    g=np.zeros((174,174),dtype=np.int32)
    delta=np.zeros(172,dtype=np.int32)
    bit=0
    for t in range(-1,T):
        for i in range(L):
            u,v=site(t,i)%172,site(t+1,i)%172
            if t<0 or not m[t,i]:
                g[u,v]+=1
            else:
                x=(record>>bit)&1
                delta[v]+=x
                delta[u]-=x
                bit+=1
    assert record>>bit==0
    def possible(q):
        d=delta.copy()
        d[171]+=q
        d[170]-=q
        g[172,:172]=d.clip(min=0)
        g[:172,173]=(-d).clip(min=0)
        f=maximum_flow(csr_matrix(g),172,173)
        return f.flow_value==g[172].sum()
    return possible

def verify():
    arg=argparse.ArgumentParser()
    arg.add_argument('--masks', action='store_true',help='Regenerate masks')
    args=arg.parse_args()
    if args.masks:
        with open('data/cut_masks.csv','w') as f:
            print('p_pct,seed,mask',file=f)
            for p in [1]+list(range(10,101,10)):
                for s in range(1,11):
                    print(p,s,''.join(map(str,mask(p/100,s).ravel())),sep=',',file=f)
        return
    all_masks={}
    for a in rows('data/cut_masks.csv'):
        p,s=int(a['p_pct']),int(a['seed'])
        m=mask(p/100,s)
        assert ''.join(map(str,m.ravel()))==a['mask']
        all_masks[p,s]=m
    assert len(all_masks)==110
    totals=defaultdict(Counter)
    weights=defaultdict(dict)
    for r in rows('results/cut_weights.csv'):
        p,s,t,i,bit,w=map(int,r.values())
        m=all_masks[p,s]
        assert m[t,i] and m.ravel()[:t*L+i].sum()==bit and abs(w)==1
        weights[p,s][bit]=w
    for r in rows('results/cut_fixed.csv'):
        p,s,reads,full,miss,known,pos,neg,fw=map(int,r.values())
        m=all_masks[p,s]
        assert m.sum()==reads and m.all(1).any()==full
        assert score(m)==1000*miss+known and score(m,True)//1000==fw
        assert pos-neg==L and pos+neg==miss+known
        totals[p].update({'n':1,'full':full,'forward':int(fw==0),'signed':int(miss==0)})
        if miss==0:
            # Verify the signed sum for arbitrary conservative routes by tracking residual
            # coefficients on wires. Both legs entering a gate must have equal coefficients.
            v=np.ones(L,dtype=int)
            bit=0
            for t in range(T):
                assert (v[t%2:17:2]==v[1+t%2::2]).all()
                for i in range(L):
                    if m[t,i]:
                        v[i]-=weights[p,s].get(bit,0)
                        bit+=1
            assert not v.any() and len(weights[p,s])==known
    for r in rows('results/cut_counts.csv'):
        p,n,full,fw,signed=map(int,r.values())
        assert totals[p]==Counter(n=n,full=full,forward=fw,signed=signed)
    ex=rows('data/cut_examples.csv')
    for r in ex:
        p,q,record,other,lo,hi=map(int,r.values())
        ok=feasible(all_masks[p,10],record)
        assert ok(lo) and ok(hi) and (lo==0 or not ok(lo-1)) and (hi==L or not ok(hi+1))
        assert lo<=q<=hi and int(lo<=19-q<=hi)==other
        if p==50: assert sum(w*((record>>k)&1)for k,w in weights[p,10].items())==q
    assert len(ex)==1024
    totals=defaultdict(Counter)
    for r in rows('data/cut_intervals.csv'):
        p,q,lo,hi,n=map(int,r.values())
        assert 0<=lo<=q<=hi<=L
        for k in (str(q),'both'):
            totals[p,k].update({'n':n,'all':n*(lo==hi),'cert':n*(not lo<=19-q<=hi),'width':n*(hi-lo)})
    for r in rows('results/cut_adaptive.csv'):
        p,k,n,all_q,cert,frac,width=r.values()
        stat=totals[int(p),k]
        assert [int(n),int(all_q),int(cert)]==[stat[j] for j in ('n','all','cert')]
        assert float(frac)==stat['cert']/stat['n'] and float(width)==stat['width']/stat['n']
    times=Counter()
    for row in rows('data/cut_onset.csv'):
        p,q,t,n=map(int,row.values())
        if t==0:
            assert n==totals[p,str(q)]['n']-totals[p,str(q)]['cert']
        else:
            for k in range(t,T+1):times[p,k]+=n
    for row in rows('results/cut_time.csv'):
        p,t,n,total,f=row.values()
        assert times[int(p),int(t)]==int(n) and int(n)/int(total)==float(f)
        if int(t)==T: assert int(n)==totals[int(p),'both']['cert']
    print('Cut: 110 masks, 220 minimum-flow costs, 54 exact formulas, 1,024 interval tests, 512,000-record summaries OK')

if __name__=='__main__':
    verify()
