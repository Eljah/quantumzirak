"""Independent check of records.Joint and records.Dependence.
Run from the module with Python 3.10+, NumPy and SciPy after the Java run.
Uses original weighted bit strings, not the Java pair table as input.
"""
from pathlib import Path
from itertools import combinations
from math import log, comb, sqrt
from functools import lru_cache
from scipy.special import rel_entr
from scipy.optimize import brentq
import numpy as np
import csv
import gzip

if not __debug__:
    raise RuntimeError('enable Python assertions')
def results(table):
    with open("results/joint_"+table+".csv",newline="") as f:
        return list(csv.DictReader(f))
def compare(actual,expected,tol=6e-10):
    np.testing.assert_allclose(np.asarray(actual,float),np.asarray(expected,float),atol=tol,rtol=0)
def check(row,keys,values,tol=6e-10):
    compare([row[k] for k in keys.split()],values,tol)
with gzip.open("data/cats_strings.txt.gz","rt") as f:
    x,w=zip(*(line.split() for line in f))
N=100
assert len(x)==len(set(x))==24030 and all(len(s)==N for s in x)
v=np.frombuffer("".join(x).encode("ascii"),dtype=np.uint8).reshape(-1,N)-48
w=np.array(w,dtype=np.int64)
M=int(w.sum())
assert M==40000 and np.all(v<=1) and np.all(w>0)
ones=v.T@w
both=(v.T*w)@v
fail=ones[:,None]+ones[None,:]-2*both
k,l=np.triu_indices(N,1)
original=np.loadtxt("data/cats_pairs.csv",delimiter=',',skiprows=1,dtype=int)
assert np.array_equal(original,np.stack([k,l,M-ones[k]-ones[l]+both[k,l],
    ones[l]-both[k,l],ones[k]-both[k,l],both[k,l]],axis=1))

@lru_cache(None)
def ci(n,total,log_budget):
    p=n/total
    def eq(b):
        return total*(rel_entr(p,b)+rel_entr(1-p,1-b))-log_budget
    lo=brentq(eq,0.,p,xtol=1.e-15) if n else 0.
    hi=brentq(eq,p,1.,xtol=1.e-15) if n<total else 1.
    return lo,hi
beta=log(10100/.010)
cbeta=log(2*100*99/.0075)
lb,ub=np.array([ci(int(r),M,beta) for r in ones]).T
el,eu=np.array([ci(int(r),M,beta) for r in fail.ravel()]).T.reshape(2,N,N)
def joint(row,idx):
    matches=(v[:,idx]==v[:,idx[:1]]).all(axis=1)
    m=int(w@matches)
    a,b=ci(m,M,log(2*100*comb(N,len(idx))/.005))
    assert list(map(int,row['indices'].split()))==idx
    check(row,'seed copies unanimous frequency lower upper',[idx[0],len(idx)-1,m,m/M,a,b])
    return m/M,a
cond=results('conditional')
group={}
for s,row in enumerate(results('pairs')):
    j=np.flatnonzero((eu[s]<=.1)&(np.arange(N)!=s))
    idx=[s]+j.tolist()
    unanim,low=joint(row,idx)
    check(row,'balance_lower',[min(lb[s],1-ub[s])])
    if len(j)==0: continue
    group[s]=idx
    n=np.array([M-ones[s],ones[s]])
    errors=np.stack([ones[j]-both[s,j],ones[s]-both[s,j]])
    prod=(1-errors/n[:,None]).prod(axis=1)
    # Upper limits on conditional probabilities of a match.
    upper=[np.prod([ci(int(total-e),int(total),cbeta)[1] for e in er]) for total,er in zip(n,errors)]
    check(cond[len(group)-1],'seed copies ones agreement agreement_lo product0 product1 weighted_product product0_hi product1_hi independent_hi',
          [s,len(j),n[1]/M,unanim,low,*prod,n@prod/M,*upper,max(upper)])
assert len(group)==len(cond)==99
seed=max(group,key=lambda s:len(group[s]))
ix=sorted(group[seed])
assert seed==60 and len(ix)==43
print('Largest tested set (seed and 42 other positions)',seed,ix)

# Independently reconstruct every greedy path with one arbitrary-precision
# Python integer per column. Also re-count winners from weighted rows directly.
bits=np.packbits(np.repeat(v,w,axis=0).T,axis=1)
bits=[int.from_bytes(row.tobytes(),'little') for row in bits]
allones=(1<<M)-1
best=[(-1,[]) for _ in range(N)]
for s in range(N):
    remaining={j:allones^(bits[j]^bits[s]) for j in range(N) if j!=s}
    active=allones;ordered=[s]
    for count in range(1,N):
        m,j=max(((active&mask).bit_count(),-j) for j,mask in remaining.items())
        active&=remaining.pop(-j)
        ordered.append(-j)
        if m>best[count][0]:best[count]=(m,ordered.copy())
groups=results('groups')
assert len(groups)==99
for n,row in enumerate(groups,1):joint(row,best[n][1])
print("All greedy winners, joint agreement, conditional errors and bounds verified")

# Covariance for signs = 4*covariance of 0/1 variables.
cov=4*(both/M-np.outer(ones/M,ones/M))
products=np.stack([np.outer(1-2*x,1-2*y) for x in (lb,ub) for y in (lb,ub)])
low=1-2*eu-products.max(axis=0)
high=1-2*el-products.min(axis=0)
assert np.all(low[k,l]>0)
a,b,c,d=np.asarray(list(combinations(ix,4))).T
def tetrads(m):
    return np.stack([m[a,b]*m[c,d],m[a,c]*m[b,d],m[a,d]*m[b,c]])
t=tetrads(cov);tl=tetrads(low);tu=tetrads(high)
gap=tl.max(axis=0)-tu.min(axis=0)
j=np.argmax(gap)
quartet=[int(u[j]) for u in [a,b,c,d]]
for i,row in enumerate(results('tetrad')):
    check(row,'quartets separated max_gap a b c d estimate lo hi',
          [len(a),sum(gap>0),gap[j],*quartet,t[i,j],tl[i,j],tu[i,j]])
print('Quartets, disjoint, maximum separation, indices',len(a),int(sum(gap>0)),gap[j],quartet)

etc=np.loadtxt('data/cats_plus.csv',skiprows=1,delimiter=',')[:,1:]
radius=sqrt(4*log(4/.025)/(etc.size*10000))
fourier=2*np.fft.fft((etc/5000-1).mean(axis=1))[100]/len(etc)
clo=np.linalg.norm(np.maximum(0,np.abs([fourier.real,fourier.imag])-radius))
p0,p1=[ci(int(w[(v==val).all(axis=1)].sum()),M,log(2/.0025))[1] for val in (0,1)]
cap=2*sqrt(p0*p1)
loss=results('loss')
assert len(loss)==99
for count,row in enumerate(loss,1):
    check(row,'copies coherence_lo p0_hi p1_hi max_initial loss_per_copy_loose loss_per_copy_using_populations',
          [count,clo,p0,p1,cap,-np.expm1(log(clo)/count),-np.expm1(log(clo/cap)/count)],8e-12)
print('Loss rows verified',loss[41])
