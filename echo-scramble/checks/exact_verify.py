"""Independent state-vector and distribution checks on H2. Python 3.10+, NumPy and SciPy.
Run from module root. No further downloads needed.
"""
import csv,gzip,math
import numpy as np
from scipy.linalg import expm
if not __debug__:raise RuntimeError("do not disable checks")
def read(name):
    with open('results/exact_'+name+'.csv') as f:return list(csv.DictReader(f))
def eq(x,y,tol=2e-10):np.testing.assert_allclose(x,np.asarray(y,float),rtol=0,atol=tol)
C=read('circuits');F=read('faults');P=read('purity');W=read('weights')
assert len(C)==50 and len(F)==2400 and len(P)==300 and len(W)==850
def column(rows,k):return np.array([float(x[k]) for x in rows])
R=column(F,'exact_return').reshape(50,48);Z=column(F,'exact_weight').reshape(50,48)
eq(R.mean(axis=1),column(C,'exact_return'));eq(Z.mean(axis=1),column(C,'exact_weight'))
for item in ['walk_weight','walk_return']:
    eq(column(F,item).reshape(50,48).mean(axis=1),column(C,item))
    eq((column(F,item+'_se').reshape(50,48)**2).sum(axis=1)**.5/48,column(C,item+'_se'))
w=column(W,'exact_probability').reshape(50,17)
eq(w.sum(axis=1),1);eq(w@np.arange(17),column(C,'exact_weight'))
cnt=column(W,'observed_count').reshape(50,17)
eq(cnt.sum(axis=1),20);eq(cnt@np.arange(17)/20,column(C,'observed_weight'))
eq(cnt[:,0]/20,column(C,'observed_return'))
def check_stats():
    obs=read('tails');cluster=read('clusters')
    assert len(obs)==len(cluster)==15
    p0=np.cumsum(w[:,1:],axis=1)/(1-w[:,0,None])
    n=(20-cnt[:,0]).astype(int)
    for k in range(1,16):
        row=obs[k-1];t=int(cnt[:,1:k+1].sum())
        assert t==int(row['observed'])
        ps=np.repeat(p0[:,k-1],n)
        eq(ps.sum(),float(row['expected']),2e-8)
        block=cluster[k-1];s=int(n@n)
        assert k==int(block['k']) and s==int(block['sum_n_squared'])==1054
        delta=max(0,t-ps.sum())
        bound=min(1,15*math.exp(-2*delta**2/s))
        eq(math.log10(bound),math.log10(float(block['p_upper_family'])),1e-6)
        for result,scale in [(row,n.sum()),(block,s)]:
            eq(max(0,(delta-math.sqrt(scale/2*math.log(300)))/n.sum()),result['min_other_lower95'],1e-8)
        prob=np.array([1.])
        for p in ps:prob=np.convolve(prob,[1-p,p])
        hi=prob[t:].sum();lo=prob[:t+1].sum()
        eq(math.log10(min(1,min(hi,lo)*2)),math.log10(float(row['p_double'])),1e-6)
    for row in read('comparison'):
        x=column(C,row['predictor']);y=column(C,row['target'])
        eq(np.corrcoef(x,y)[0,1],row['pearson'],1e-8)
    print("15 conditional tails, clustered bounds and correlation coefficients checked")

idx=np.arange(65536);I=np.eye(2)
X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z0=np.diag([1,-1])
def act(x,U,q):
    return np.einsum('ij,bjk->bik',U,x.reshape(-1,2,1<<q)).reshape(-1)
def load(inf):
    steps=[]
    for op in range(176):
        tag,qubit,*params=inf.readline().strip().split();q=int(qubit)
        if tag=='ZZ':
            b=int(params[0])
            steps.append((q,b))
        else:
            u=float(params[0])*np.pi
            if tag=='U':
                v=float(params[1])*np.pi;A=np.cos(v)*X+np.sin(v)*Y
            else:A=Z0
            steps.append((q,expm(-.5j*u*A)))
    return steps
def apply(x,steps,record=False):
    for j,(q,a) in enumerate(steps):
        if isinstance(a,int):
            sign=1-2*(((idx>>a)^(idx>>q))&1)
            x*=np.sqrt(.5)*(1-1j*sign)
        else:x=act(x,a,q)
        if record and j<144 and j%24==23:
            values=[]
            for t in range(16):
                u=x.reshape(-1,2,1<<t).transpose(1,0,2).reshape(2,-1)
                b=u@u.conj().T
                values.append(np.trace(b@b).real)
            row=P[(n-1)*6+j//24]
            eq([np.mean(values),min(values),max(values)],[row['mean_purity'],row['minimum'],row['maximum']])
    return x
with gzip.open('data/exact_circuits.txt.gz','rt') as inf:
    for n in range(1,51):
        ident,target,*masks=inf.readline().split();target=int(target)
        assert int(ident)==n
        eq(np.bincount([int(text,16).bit_count() for text in masks],minlength=17),cnt[n-1])
        front=load(inf);back=load(inf)
        if n not in [1,23,50]:continue
        x=np.zeros(65536,complex);x[0]=1
        state=apply(x,front,True)
        eq(abs(apply(state.copy(),back)[target])**2,1.)
        weights=np.array([int(v^target).bit_count() for v in idx])
        for q in [0,7,15]:
            for j,A in enumerate([X,Y,Z0]):
                a=apply(act(state,A,q),back)
                eq(abs(a[target])**2,R[n-1,q*3+j])
                eq(abs(a)**2@weights,Z[n-1,q*3+j])
        print('Checked circuit',n,flush=True)
print("State-vector audit complete")
if __name__=='__main__':check_stats()
