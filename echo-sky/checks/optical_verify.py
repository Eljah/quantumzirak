"""Independent NumPy fits; reproduce all 119988 null fits by vectorized sign flips."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import csv
import numpy as np

def read(name, raw=False):
    with open(('data' if raw else 'results')+'/optical_'+name+'.csv') as f:
        return list(csv.DictReader(f))
ticks=read('ticks',True)
def axis(tag):
    f=[r for r in ticks if r['axis']==tag]
    b,a=np.polyfit([float(r['value']) for r in f],[float(r['coordinate_pt']) for r in f],1)
    return lambda x:(x-a)/b

pts=read('bins',True)
t=axis('h')(np.array([float(r['x_pt']) for r in pts]))
y=axis('mHz')(np.array([float(r['y_pt']) for r in pts]))
assert len(t)==2426 and np.all(np.diff(t)>0) and np.max(np.abs(y))<148.
F=[1/24,2/24,3600/86164.0905,7200/86164.0905]
def matrix(times):
    cols=[np.ones_like(times),times/5000]
    for f in F:
        z=np.exp(2j*np.pi*f*times)
        cols.extend((z.real,z.imag))
    return np.column_stack(cols)
sid=[0,1,6,7,8,9]
fit=read('fit')
stats=read('test')
def signs(n,g):
    # SplitMix64, bit 63; seed fixed in the Java implementation.
    u=np.arange(1,1+n*g,dtype=np.uint64).reshape(n,g)*np.uint64(0x9e3779b97f4a7c15)+np.uint64(160317)
    u=(u^(u>>30))*np.uint64(0xbf58476d1ce4e5b9)
    u=(u^(u>>27))*np.uint64(0x94d049bb133111eb)
    return np.where((u^(u>>31))>>63,-1.,1.)
def check_test(r):
    ts=t*float(r['scale'])
    X=matrix(ts)
    n,k=X.shape
    clusters=(ts+float(r['shift']))//float(r['hours'])
    groups=[np.flatnonzero(clusters==i) for i in np.unique(clusters)]
    G=len(groups)
    assert G==int(r['clusters']) and n==int(r['n'])
    P=np.linalg.pinv(X)
    beta=P@y
    residuals=y-X@beta
    cr=G/(G-1)*(n-1)/(n-k)
    e=np.array([P[:,s]@residuals[s] for s in groups])
    covariance=e.T@e*cr
    W=beta[-4:]@np.linalg.solve(covariance[-4:,-4:],beta[-4:])
    assert abs(W-float(r['W']))<1e-7
    items=[a for a in fit if a['case']==r['case']]
    assert len(items)==4
    for j,row in enumerate(items):
        i=2+2*j
        np.testing.assert_allclose([float(row[c]) for c in ['cos_mHz','sin_mHz','se_cos','se_sin','covariance']],
            [beta[i],beta[i+1],np.sqrt(covariance[i,i]),np.sqrt(covariance[i+1,i+1]),covariance[i,i+1]],atol=2e-8)
        amp=np.linalg.norm(beta[i:i+2])
        c=np.linalg.eigvalsh(covariance[i:i+2,i:i+2])
        assert abs(float(row['upper95_mHz'])-amp-np.sqrt(5.991464547*c[-1]))<2e-8
        assert abs(float(row['fractional_1e18'])-amp/.642121)<2e-8
        if j>=2:
            reduced=np.linalg.lstsq(X[:,sid],y,rcond=None)[0]
            assert abs(np.linalg.norm(reduced[i-4:i-2])-float(row['amplitude_if_solar_omitted_mHz']))<2.e-8
    # Restricted OLS residuals. Multiply random signs by the fixed-design score and subtract
    # the refitted model's projection within each cluster. Only last four scores enter W.
    S=X[:,:6]
    null=y-S@np.linalg.lstsq(S,y,rcond=None)[0]
    groupscores=np.array([P[:,s]@null[s] for s in groups])
    H=np.array([P[-4:,s]@X[s,:] for s in groups])
    count=0;B=int(r['B']);assert B==9999
    bits=signs(B,G)
    for a in range(0,B,256):
        eps=bits[a:a+256]
        db=eps@groupscores
        scores=eps[:,:,None]*groupscores[None,:,-4:]-np.einsum('gij,bj->bgi',H,db,optimize=True)
        C=np.swapaxes(scores,1,2)@scores*cr
        q=db[:,-4:]
        WB=np.einsum('bi,bij,bj->b',q,np.linalg.inv(C),q)
        count+=np.count_nonzero(WB>=W)
    assert count==int(r['exceed']) and abs((1+count)/(1+B)-float(r['p']))<1.e-9
for stat in stats:
    check_test(stat)
X=matrix(t)
omit=read('omit')
assert len(omit)==len(np.unique(t//24))
for r in omit:
    keep=(t//24)!=int(r['day'])
    assert len(t)-keep.sum()==int(r['n_dropped'])
    b=np.linalg.lstsq(X[keep],y[keep],rcond=None)[0]
    for i,k in [(6,'first_mHz'),(8,'second_mHz')]:
        assert abs(np.linalg.norm(b[i:i+2])-float(r[k]))<1.e-8
for r in read('inject'):
    f=F[['solar','solar2','sidereal','sidereal2'].index(r['source'])]
    dy=5*np.cos(2*np.pi*f*t-np.radians(float(r['phase_deg'])))
    for use,key in [(X,''),(X[:,sid],'no_solar_')]:
        diff=np.linalg.lstsq(use,y+dy,rcond=None)[0]-np.linalg.lstsq(use,y,rcond=None)[0]
        assert abs(np.linalg.norm(diff[-4:-2])-float(r[key+'first_change_mHz']))<1.e-8
        assert abs(np.linalg.norm(diff[-2:])-float(r[key+'second_change_mHz']))<1.e-8
windows=read('window',True)
for r in read('separation'):
    if r['dataset']=='Yb_Yb':
        M=X.T@X
    else:
        M=np.array([[float(s['g%d'%i]) for i in range(10)] for s in windows if s['year']==r['dataset'][-4:]])
    S=M[np.ix_(sid,sid)]
    j=2*int(r['harmonic'])
    transfer=np.linalg.solve(S,M[sid,j:j+2])[j:j+2,:]
    singular=np.linalg.svd(transfer,compute_uv=False)
    np.testing.assert_allclose(singular,[float(r['leak_max']),float(r['leak_min'])],atol=1e-7)
    penalty=np.sqrt(np.diag(np.linalg.inv(M))[j+4:j+6].sum()/np.diag(np.linalg.inv(S))[j:j+2].sum())
    assert abs(penalty-float(r['noise_multiplier']))<1e-7
print('Optical: 2426 bins, 12 fits and 119988 wild bootstrap draws, 95 deletions, 96 injections and 6 window checks verified.')
