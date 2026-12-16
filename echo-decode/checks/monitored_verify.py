"""Check S18 arithmetic via independent reconstruction from marker positions. Python standard library."""
import csv, math
from itertools import product
from pathlib import Path
if not __debug__: raise RuntimeError("checks required")
def read(root,s):
    with Path(root,f'monitored_{s}.csv').open(encoding='utf-8') as f: return list(csv.DictReader(f))
def close(u,v,tol=1e-6):
    assert abs(float(u)-float(v))<tol,(u,v)
def key(d):return float(d['rho']),d['chi']
def load(k):return [int(k['radius']),int(k['bits'])]
bits=[0,11,23,35,47,59,69]
p={}
source=read('data','s18')
assert len(source)==168
span=min(float(d['axis_bottom'])-float(d['axis_top']) for d in source)
for d in source:
    rho,c=key(d);r,b=load(d)
    x,y=map(float,[d['x'],d['y']])
    bottom,top=map(float,[d['axis_bottom'],d['axis_top']])
    assert r in range(0,13,2) and b==bits[r//2]
    close((bottom-y)/(bottom-top),d['zeta'],3e-8)
    pct=100*(1+(bottom-y)/(2*(bottom-top)))/2
    p[rho,c,r]=pct
assert set(p)==set(product([.3,.5,.7,1.],['16','32','64','128','256','exact'],range(0,13,2)))
a=read('results','accuracy');s=read('results','summary');t=read('results','contrasts')
assert (len(a),len(s),len(t))==(168,24,120)
for row in a:
    g,c=key(row);r,b=load(row);u=p[g,c,r]
    assert b==bits[r//2]
    close(row['accuracy_percent'],u)
    close(row['gain_over_empty_pp'],u-p[g,c,0])
    close(row['gap_to_exact_pp'],p[g,'exact',r]-u)
    close(row['balanced_fano_bits'],sum(x*math.log2(2*x) for x in (u/100,1-u/100)))
for row in s:
    g,c=key(row)
    u,v=p[g,c,0],p[g,c,12]
    best,r=max((p[g,c,r],r) for r in range(0,13,2))
    assert (r,bits[r//2])==(int(row['best_radius']),int(row['best_bits']))
    for field,value in zip(('empty_percent','full_percent','gain_pp','best_percent','best_minus_full_pp',
                            'exact_gap_full_pp','exact_gap_after_empty_offset_pp'),
                           (u,v,v-u,best,best-v,p[g,'exact',12]-v,(p[g,'exact',12]-p[g,'exact',0])-(v-u))):
        close(row[field],value,2e-6)
for row in t:
    g,c=key(row);r=int(row['from_radius'])
    assert bits[r//2]==int(row['from_bits'])
    x,y=p[g,c,12]-p[g,c,r],p[g,'exact',12]-p[g,'exact',r]
    gap=y-x
    close(row['full_minus_patch_pp'],x)
    close(row['exact_full_minus_patch_pp'],y)
    close(row['interaction_pp'],gap,2e-6)
    close(row['break_even_per_point_pp'],abs(gap)/4)
    corners=[gap+25*.25*sum(signs)/span for signs in product([-1,1],repeat=4)]
    close(row['interaction_low_pp'],min(corners),2e-6)
    close(row['interaction_high_pp'],max(corners),2e-6)
print('S18: 168 accuracies, 24 curves, 120 contrasts and all coordinate perturbation corners OK')
