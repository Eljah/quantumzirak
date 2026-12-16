"""Regenerate sufficient statistics after simulations. No fitting on the evaluation set."""
import argparse,csv,os
from pathlib import Path
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np

def config(k):
    rng=np.random.RandomState(10)
    t,i=np.where(rng.binomial(1,k/10,306).reshape(17,18))
    return t,i,rng

def analytic(k,sep):
    """Best linear unbiased estimate for the classical uniformly mixed sectors."""
    t,i,rng=config(k)
    n=len(i)
    prop=np.zeros((18,n))
    C=np.zeros((n,n))
    for s in range(17):
        for j in range(s%2,17,2):
            th=4*np.pi*rng.rand(6)
            v=.5 if sep else np.sin(2*th[3])**2
            prop[j:j+2]=np.array([[1-v,v],[v,1-v]])@prop[j:j+2]
        ix=np.where(t==s)[0]
        prop[i[ix],ix]=1
        C[ix]=prop[i[ix]]
    C=C+np.tril(C,-1).T
    C=(18*C-1)/17
    w=np.linalg.solve(C+np.eye(n)*1e-9,np.ones(n))
    w*=18/w.sum()
    assert abs(w.sum()-18)<1e-7
    return w

def unpack(arr,d):
    return np.unpackbits(arr.view(np.uint8).reshape(-1,8*((d+63)//64)),axis=1,bitorder='little')[:,:d]

def load(k):
    t,i,_=config(k)
    d=len(i)
    if k==1:
        p0,p1=[np.fromfile(a.exact/f'q{q}.bin','<f8') for q in (9,10)]
        train=[np.searchsorted(p.cumsum(),np.random.default_rng(1302+j*500).random(256000)).astype('<u8') for j,p in enumerate((p0,p1))]
        z=np.arange(len(p0),dtype='<u8')
        label=np.zeros(len(p0))
        fixed=np.zeros(len(p0),dtype='int8')
        # Deliberately no adaptive flow test at p=.1.
        assert abs(p0.sum()-1)<1e-11 and abs(p1.sum()-1)<1e-11
    else:
        base=a.phase if k==2 else a.phase/f'p{k}'
        train=[np.fromfile(base/f's{q}.bin','<u8') for q in (9,10)]
        with open(base/'eval.csv') as f:
            rows=list(csv.DictReader(f))
        code=[int(r['record']) for r in rows]
        z=np.array([[(x>>(64*j))%(2**64) for j in range((d+63)//64)] for x in code],dtype='<u8')
        label=np.array([int(r['sector'])-9 for r in rows])
        p0,p1=[np.array([float(r[key]) for r in rows]) for key in ('p9','p10')]
        fixed=np.fromfile(a.cut/f'forced{k}.bin','u1')
        assert len(fixed)==len(p0)==128000 and np.array_equal(label,np.repeat([0,1],64000))
        assert np.all((fixed==0)|(fixed==9+label))
        assert np.array_equal(fixed==0,(p0>0)&(p1>0))
    return [unpack(x,d) for x in train],unpack(z,d),p0,p1,label,fixed

def linear(x0,x1,xx,k):
    d=xx.shape[1]
    gram=np.zeros((d,d))
    sums=np.zeros((2,d))
    off=0
    for n in (4000,8000,16000,32000,64000,128000,256000,512000):
        for j,x in enumerate((x0,x1)):
            z=x[off:n//2].astype(float)
            gram+=z.T@z
            sums[j]+=z.sum(axis=0)
        off=n//2
        mean=sums.sum(axis=0)/n
        cov=gram/n-np.outer(mean,mean)
        w=np.linalg.solve(cov+1e-5*np.eye(d),(sums[1]-sums[0])/n)
        cutoff=mean@w
        weights.writerow([k,'linear',n,cutoff,' '.join(map(str,w))])
        yield ('linear',n,decision(xx@w-cutoff))

def decision(score):
    return .5*(1+np.where(abs(score)<1e-10,0.,np.sign(score)))

def score(k):
    tr,x,p0,p1,y,fix=load(k)
    post=np.divide(p1,p0+p1,out=np.ones(len(p0))*.5,where=(p0+p1)>0)
    opt=np.maximum(post,1-post)
    def E(z):
        return .5*np.sum(z*(p0+p1)) if k==1 else np.mean(z)
    def moments(z):
        if k==1:
            return [E(z),E(z*z),0,0]
        z=z.reshape(2,-1)
        return [z[0].mean(),np.mean(z[0]**2),z[1].mean(),np.mean(z[1]**2)]
    def eval_one(method,n,hat):
        tag=(method,n)
        regret=opt-(post*hat+(1-post)*(1-hat))
        assert np.all(regret>=-1e-12)
        empirical=E(opt-regret) if k==1 else np.mean(1-np.abs(hat-y))
        gap[tag]=regret
        sums.writerow([k,method,n,0 if k==1 else len(y),E(opt),empirical,*moments(regret)])
    def add(method,n,hat):
        eval_one(method,n,hat)
        if k>1:
            corrected=np.where(fix==0,hat,fix.astype(float)-9)
            eval_one(method+'_cut',n,corrected)
            difference(method,n,method+'_cut',n)
    def difference(m,n,g,q):
        z=gap[m,n]-gap[g,q]
        pairs.writerow([k,m,n,g,q,0 if k==1 else len(y),*moments(z)])
    gap={}
    eval_one('optimal',0,(post>.5)+.5*(post==.5))
    if k>1:
        eval_one('cut_only',0,np.where(fix==0,.5,fix.astype(float)-9))
    if not a.nets_only:
        for name,b in [('uniform',True),('known',False)]:
            w=analytic(k,b)
            weights.writerow([k,name,0,9.5,' '.join(map(str,w))])
            add(name,0,decision(x@w-9.5))
        for model,n,hat in linear(*tr,x,k):
            add(model,n,hat)
            if n>4000:
                difference('linear',n//2,'linear',n)
        difference('linear',64000,'linear',512000)
        if k>1: difference('linear_cut',64000,'linear_cut',512000)
    for name in ('erase','sep'):
        if k==1:
            prefix='dephased' if name=='erase' else name
            a0,a1=[np.fromfile(a.exact/f'{prefix}{i}.bin','<f8') for i in (9,10)]
            z=np.where(abs(a0-a1)<=1e-12*(a0+a1),.5,(a1>a0).astype(float))
        else:
            base=a.phase if k==2 else a.phase/f'p{k}'
            if not (base/(name+'.bin')).exists():
                if a.partial: continue
                raise ValueError(str(base/(name+'.bin')))
            raw=np.fromfile(base/(name+'.bin'),'u1')
            assert len(raw)==len(p0) and raw.max()<=2
            z=np.where(raw==2,.5,raw.astype(float))
        eval_one(name,0,z)
    if ('erase',0) in gap: difference('sep',0,'erase',0)
    for file in sorted(Path('data').glob(f'lstm_{k}_*.bits')):
        _,_,n,h,seed=file.stem.split('_')
        pred=np.unpackbits(np.fromfile(file,'u1'),bitorder='little')
        assert len(pred)==len(p0)
        add('lstm'+h,int(n),pred)
        if ('erase',0) in gap: difference('lstm'+h,int(n),'erase',0)
        if ('linear',int(n)) in gap: difference('lstm'+h,int(n),'linear',int(n))
    if ('lstm128',512000) in gap:
        difference('lstm128',64000,'lstm128',512000)
        if k>1: difference('lstm128_cut',64000,'lstm128_cut',512000)
    print('p',k/10,'Bayes',round(E(opt),6),{str(m):round(E(v)*100,4) for m,v in gap.items() if m[1] in [64000,512000,320000,0]},flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('exact',type=Path)
    parser.add_argument('phase',type=Path)
    parser.add_argument('cut',type=Path)
    parser.add_argument('--nets-only',action='store_true')
    parser.add_argument('--out',type=Path,default=Path('data'))
    parser.add_argument('--partial',action='store_true')
    parser.add_argument('--rates',default='12345')
    a=parser.parse_args()
    with open(a.out/'scores.csv','w') as s,open(a.out/'pairs.csv','w') as g,open(a.out/'coefficients.csv','w') as w:
        sums,pairs,weights=[csv.writer(f,lineterminator='\n') for f in (s,g,w)]
        sums.writerow('tenths,method,train,test,bayes,empirical,mean0,m2_0,mean1,m2_1'.split(','))
        pairs.writerow('tenths,from,n1,to,n2,test,mean0,m2_0,mean1,m2_1'.split(','))
        weights.writerow(['tenths','method','train','cutoff','coefficients'])
        for k in map(int,a.rates):
            score(k)
