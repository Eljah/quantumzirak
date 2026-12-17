"""Independent check with explicit day indicators and endpoint refits using NumPy SVD."""
import csv
import numpy as np

def read(name):
    with open(name+'.csv',newline='') as f:
        return list(csv.DictReader(f))

def same(got,want):
    np.testing.assert_allclose(np.asarray(got,float),np.asarray(want,float),rtol=0,atol=3e-10)

ion=read('data/ion_runs')
aux=read('data/selection')
assert len(ion)==len(aux)==11998
assert all(a['unix_s']==b['unix_s'] for a,b in zip(ion,aux))
t,b,n=np.array([[r[k] for k in ['unix_s','bright','valid']] for r in ion],float).T
h,e,q=np.array([[r[k] for k in ['det_num_hot','det_num_no_exc','det_num_quench']] for r in aux],float).T
m=np.array([20 if r['source']=='20220127-02' else 50 for r in ion])
start=np.array([int(r['source'][:8]) for r in ion])
t-=1643241600
k=m-n-e-q
assert np.all((k>=0)&(h>=k))
good=np.ones(len(t),bool)
issue=np.isin(start,[20220203,20220204])
for row,take in zip(read('results/selection_counts'),[good,start<=20220202,issue,start>=20220205],strict=True):
    same(list(row.values())[1:],[take.sum(),*(v[take].sum() for v in [m,b,n-b,e,q,k,h,h!=k,n==0]),h[take].max()])
days=np.unique(t//86400,return_inverse=True)[1].ravel()
dummies=np.eye(38)[days]
phase=2*np.pi*np.outer(t,np.r_[np.arange(1,5)/86400,np.arange(1,5)/86164.0905])
z=np.stack([np.cos(phase),np.sin(phase)],axis=2).reshape(len(t),16)

def fit(w,y,drift=False):
    x=np.c_[dummies,z]
    if drift:
        x=np.c_[x,z[:,:8]*(t[:,None]/86400-19)/19]
    mask=w>0
    s=np.sqrt(w[mask])[:,None]
    return np.linalg.lstsq(x[mask]*s,np.asarray(y)[mask,None]/s,rcond=None)[0][52:54,0]

for row,y in zip(read('results/selection_channels'),[b,n-b,e,q,k,n,h],strict=True):
    v=fit(m,y)
    same(list(row.values())[1:],[*v,np.linalg.norm(v)])
for row,use in zip(read('results/selection_bounds'),[good,~issue,h==0,q==0,good],strict=True):
    drift=row['scheme']=='solar_drift'
    v=fit(n*use,b,drift)
    same(list(row.values())[1:7],[use.sum(),n[use].sum(),q[use].sum(),*v,np.linalg.norm(v)])
    w=(n+q)*use
    take=w>0
    x=np.c_[dummies,z]
    if drift:
        x=np.c_[x,z[:,:8]*(t[:,None]/86400-19)/19]
    s=np.sqrt(w[take])
    u=np.linalg.pinv(x[take]*s[:,None])[52:54]/s
    for j,name in enumerate(['c','s']):
        # Assign all quench events at each time to bright or dark and refit at both extremes.
        for suffix,sign in [('_min',-1),('_max',1)]:
            response=b.copy()
            response[take]+=q[take]*(sign*u[j]>0)
            same(row[name+suffix],fit(w,response,drift)[j])
c=fit(n,b)
for row in read('results/selection_demo'):
    p=np.full(len(t),b.sum()/n.sum())
    if row['baseline']=='daily':
        p=(np.bincount(days,weights=b)/np.bincount(days,weights=n))[days]
    pa=p+z[:,14:]@c
    odds=pa*(1-p)/(p*(1-pa))
    norm=n/m/(1-p+p*odds)
    pass1=norm*odds
    assert np.all((norm>=0)&(norm<=1)&(pass1>=0)&(pass1<=1))
    same(m*(p*pass1+(1-p)*norm),n)
    same(list(row.values())[1:],[odds[n>0].min(),odds[n>0].max(),max(pass1),max(norm),*fit(n,m*p*pass1)])
print('Selection: count balance, 7 channels, 20 explicit extremal fits and 2 selection examples verified')
