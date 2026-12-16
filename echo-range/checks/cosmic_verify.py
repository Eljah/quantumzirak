"""Independent check of transformed counts, tails, and cross-panel matches."""
import csv,itertools,math
from scipy.stats import hypergeom,binom
def rows(name,data='results'):
    with open(f'{data}/cosmic_{name}.csv') as f: return list(csv.DictReader(f))
# Nearest-integer reconstruction, including coarser audit.
ex=rows('extent')
hist={}
for r in rows('timing','data'):
    zero,top,dot=(float(r[k]) for k in ('y0','y100','y_dot'))
    hist[int(r['cycles'])]=round(100*(dot-zero)/(top-zero))
assert sum(hist[t] for t in [-1,0,1])==222
assert hist=={int(r['cycle']):int(r['observed']) for r in rows('timing')}
for r in rows('audit'):
    if r['difference']!='NA':
        k=int(r['cycle'])
        assert int(r['fig3'])-sum(hist[i] for i in range(k-1,k+2))==int(r['difference'])==11*(k==0)
for r in rows('windows'):
    a,b=map(int,[r['half_width'],r['first_side']])
    k=sum(z for i,z in hist.items() if abs(i)<=a)
    s=sum(z for i,z in hist.items() if abs(i)>=b)
    for g,rate in [('nearest',14403488/(266.531*3600)),('flat',0)]:
        def m(i):
            if not rate:return 1.
            h=15.3e-6*rate
            if not i:return 1-math.exp(-h)
            return math.exp(-2*h*abs(i))*math.sinh(h)
        ratio=sum(m(i) for i in hist if abs(i)<=a)/sum(m(i) for i in hist if abs(i)>=b)
        assert abs(s*ratio-float(r['expected_'+g]))<1.e-7
        assert abs(binom.sf(k-1,k+s,ratio/(1+ratio))/float(r['tail_'+g])-1)<1.e-7
assert sum(int(r['all']) for r in ex)==5251
assert sum(int(r['tagged']) for r in ex)==118
for v,r in zip(rows('extent','data'),ex):
    z,t,a,b=(float(v[k]) for k in ('y0','y800','y_all','y_tag'))
    assert round((z-a)*800/(z-t))==int(r['all'])
    assert round((z-b)*800*.133/(z-t))==int(r['tagged'])
for r in rows('thresholds'):
    k,m=map(int,[r['min_qubits'],r['retagged']])
    total=sum(int(u['all']) for u in ex[k-1:])
    hit=sum(int(u['tagged']) for u in ex[k-1:])-m
    p=hypergeom.sf(hit-1,5251,total,118-m)
    assert abs(p/float(r['one_tailed'])-1)<1e-8
    assert abs((hit/(118-m))/((total-hit)/(5133+m))-float(r['risk_ratio']))<1.e-8
for d,r in zip(rows('shield','data'),rows('shield')):
    T=3600*float(d['hours'])
    pairs=T*T*.000001*float(d['rate_i'])*float(d['rate_j'])
    assert abs((1-(1-44/T)**2)*pairs/T*1000-float(r['independent_mHz']))<1.e-7
# Direct recursive enumeration with early intersection pruning.
for r in rows('compatibility'):
    margin=float(r['margin_e'])
    spots={k:[] for k in ('13','23','14','24','34','12')}
    for pt in rows('spots','data'):
        i,j=map(int,pt['pair'])
        x=[.1+.4*(float(pt[k])-[0,455,1656,2858][i])/(904 if i==1 else 905) for k in ('left','right')]
        y=[.1+.4*([0,0,1200,2380,3559][j]-float(pt[k]))/937 for k in ('bottom','top')]
        spots[pt['pair']].append({i:x,j:y})
    def matches(keys,earlier):
        if not keys: return 1
        count=0
        for marker in spots[keys[0]]:
            nxt=earlier.copy()
            for site,(lo,hi) in marker.items():
                a,b=nxt.get(site,(-1,1))
                nxt[site]=max(a,lo-margin),min(b,hi+margin)
            if all(a<=b for a,b in nxt.values()):
                count+=matches(keys[1:],nxt)
        return count
    assert matches(list(spots),{})==int(r['tuples'])
print("Cosmic: verified timing windows, 54 Fisher tests, six charge-pair controls per mode and all seven tolerances.")
