"""Run in echo-records after Java. Independent KL inversion using SciPy."""
import csv,json,math,numpy as np
from scipy.special import rel_entr
from scipy.optimize import brentq

def bound(p,n,high=False):
    def delta(v):return rel_entr(p,v)+rel_entr(1-p,1-v)-math.log(2400)/n
    return brentq(delta,p,1.) if high else brentq(delta,0.,p)
def verify(x,y):np.testing.assert_allclose(x,float(y),rtol=0,atol=1.e-9)
def records(d,n,e):
    return max([0]+[k for k in range(1,n) if (n-k)*e>(n-1)*d])
def read(name):return list(csv.DictReader(open('results/nquire_'+name+'.csv')))
def entropy(x):return -x*math.log2(x)-(1-x)*math.log2(1-x)
raw=json.load(open('data/nquire_ibm.json'))
b=read('bounds');rc=read('records');rs=read('stress')
assert len(b)==30 and len(rc)==len(rs)==150
i=0
for run in raw['runs']:
    for row in run['sizes']:
        n=row['N'];m=row['shots'];r=b[i]
        assert run['run']==r['run'] and n==int(r['N']) and m==int(r['m'])
        w=row['counts_w']
        # Explicit random-pair mismatch using the fraction of matching unordered pairs.
        v=np.array([1-(math.comb(t,2)+math.comb(n-t,2))/math.comb(n,2) for t in range(n+1)])
        err=np.average(v,weights=w);hi=v.max()*bound(err/v.max(),m,True)
        bal=min(bound(w[0]/m,m),bound(w[n]/m,m))
        cl=1-2*bound((1-row['C'])/2,n*m,True)
        for key,x in [('z_balance_lo',bal),('pair_error',err),('pair_hi',hi),('C_lo',cl),('trace_dist_lo',max(0,cl)/2),('decode_plus_lo',(1+cl)/2)]:
            verify(x,r[key])
        for y in rc[5*i:5*i+5]:
            e=float(y['epsilon']);k=records(hi,n,e) if bal>=.2 else 0
            assert k==int(y['records_lo'])
            verify(max(0,entropy(bal)-entropy(e)) if k else 0,y['info_per_copy_lo'])
            if e==.1:assert k==int(r['records10'])
        for y in rs[5*i:5*i+5]:
            a=float(y['max_asymmetry'])
            leak=sum(math.comb(n,j)*a**j*(1-a)**(n-j) for j in range(1,n+1,2))
            verify(max(0,cl-leak),y['C_lo'])
            k=records(hi/((1-a)**2+a*a),n,.1) if bal>=.2+.8*a else 0
            assert k==int(y['latent_records10'])
        i+=1
print('Checked 30 NQUIRE inputs, 150 error criteria, 150 stress rows')
