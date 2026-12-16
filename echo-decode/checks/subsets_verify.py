"""Independent entropy and optimal deterministic one-bit/one-pair rules for the Nairobi table."""
import csv,itertools,math
from collections import Counter
if not __debug__: raise RuntimeError("run without -O")
def read(file):
    with open(file) as f: return list(csv.DictReader(f))
data=[(int(t['input']),t['outcome'],int(t['count'])) for t in read('data/coherent_ibm.csv') if t['device']=='Nairobi']
N=sum(n for b,w,n in data)
def entropy(c):return sum(-n/N*math.log2(n/N) for n in c.values() if n>0)
def close(a,b):assert abs(float(a)-float(b))<2e-8,(a,b)
tab=read('results/subsets.csv')
assert N==19992 and len(tab)==32
expected=Counter()
for b,w,n in data:expected[b]+=n
def tup(w,cols):return tuple(w[j] for j in cols)
info={};correct={}
for r in tab:
    cols=tuple(j for j,key in enumerate(['q6','q4','q3','q2','q1']) if key in r['bits'])
    assert sum(16>>j for j in cols)==int(r['mask'])
    counts=Counter();words=Counter()
    for b,w,n in data:
        y=tup(w,cols)
        counts[(b,y)]+=n;words[y]+=n
    info[cols]=entropy(words)+entropy(expected)-entropy(counts)
    correct[cols]=sum(max(counts[0,y],counts[1,y]) for y in words)
    if len(cols)<=2:
        best=max(sum(n for b,w,n in data if rule[tup(w,cols)]==b)
                 for rule in (dict(zip(words,v)) for v in itertools.product((0,1),repeat=len(words))))
        assert correct[cols]==best
    close(info[cols],r['mutual_bits']);close(correct[cols],r['correct'])
    close(100*correct[cols]/N,r['best_pct'])
    close(50*sum(max(counts[b,y]/expected[b] for b in (0,1)) for y in words),r['balanced_pct'])
s,=read('results/subset_comparison.csv')
q=sum(n*m/expected[b] for b,x,n in data for c,y,m in data if b==c and (int(x[0])^int(y[2]))==b)
close(100*q/N,s['independent_xor_pct'])
close(info[0,2]-info[0,]-info[2,],s['interaction_excess_bits'])
close(info[0,1,2,3,4]-info[0,2],s['extra_bits_all'])
assert len(info)==32 and max(correct.values())==correct[0,2]==15588
assert max(n for key,n in correct.items() if len(key)==1)==10946
print("Nairobi 32 subsets, information and within-input shuffle verified")
