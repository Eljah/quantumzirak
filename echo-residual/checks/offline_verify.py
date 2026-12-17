"""Reconstruct train/test gains and blocked flips from compact matrices with NumPy."""
from itertools import groupby
from pathlib import Path
import csv
import numpy as np

def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))
def blocks():
    for mode,group in groupby(read("data/groups"),lambda x:x["file"]):
        axes=[]
        with open('data/'+mode+'.bin','rb') as f:
            assert f.read(4)==b'R25A'
            def read_one(n,divisor=1):
                m=np.zeros((66,66))
                assert int.from_bytes(f.read(4),'big')==n
                ix=np.triu_indices(66)
                m[ix]=np.frombuffer(f.read(8844),dtype='>i4')*float(divisor)/1e5
                m[ix[::-1]]=m[ix]
                return m
            for axis,g in groupby(group,lambda x:x['axis']):
                test={'main':[],'odd':[]};n=0
                for r in g:
                    if r['sample']=='main':n+=int(r['n_train'])
                    test[r['sample']].append(read_one(int(r['n_test'])))
                axes.append((n,read_one(n,64),test))
            assert len(axes)==3 and not f.read(1)
        yield mode,axes
def subspace(rabi,f,order):
    x=np.arange(32)*.04
    a=2*np.pi*rabi*x
    u=np.column_stack([np.ones(32),np.sin(a),np.cos(a)])
    b=np.column_stack([u*((x-x.mean())**k)[:,None] for k in range(order+1)])
    if f:b=np.column_stack([b,np.sin(2*np.pi*f*x),np.cos(2*np.pi*f*x)])
    return np.kron(np.eye(2),np.linalg.qr(b)[0])
def residual(m,z,col):
    v=np.zeros(66);v[col]=1
    v[:64]=-z@np.linalg.solve(z.T@m[:64,:64]@z,z.T@m[:64,col])
    return v
def flips(k):
    x=250172^0x5deece66d
    def draw():
        nonlocal x
        while True:
            x=(25214903917*x+11)&((1<<48)-1)
            yield (x>>47)*2-1
    return np.fromiter(draw(),np.int8,count=19999*k).reshape(-1,k).astype(float)
def check():
    groups=read("data/groups")
    rows=lambda name:read("results/"+name)
    freq={r['file']:float(r['f_mhz']) for r in rows('rabi')}
    scan={(r['file'],float(r['f_mhz'])):float(r['train_gain']) for r in rows('scan')}
    profile={(r['file'],float(r['f_mhz'])):r for r in rows('profile')}
    direction={(r['file'],float(r['f_mhz'])):r for r in rows('direction')}
    grid=sorted(list(np.arange(60,231)/20)+[3.125])
    disc=['0.0014','0.0103','0.0171']
    assert len(scan)==516 and len(profile)==len(direction)==1032
    chosen=max(grid,key=lambda f:min(scan[m,f] for m in disc))
    assert all(float(r['f_mhz'])==chosen for r in rows('test'))
    signs={k:flips(k) for k in (31,16,15)}
    tests=rows('test')
    alt=rows('alternatives')
    for mode,axes in blocks():
        f0=freq[mode]
        ns={sample:np.array([sum(int(r['n_test']) for r in groups if r['file']==mode and r['sample']==sample and int(r['t_ns'])==t) for t in sorted({int(r['t_ns']) for r in groups if r['file']==mode and r['sample']==sample})]) for sample in ('main','odd')}
        def score(f,order=1,col=64,sample='main'):
            n=ns[sample];N=sum(n)
            z0=subspace(f0,0,order);z1=subspace(f0,f,order)
            L=np.zeros((len(n),2,2))
            gap=0
            for nt,m,q in axes:
                u=residual(m,z0,col);v=residual(m,z1,col)
                gap+=(u-v)@m@(u+v)
                B=np.column_stack([u,v])
                L+=B.T@np.array(q[sample])@B
            d=L[:,0,0]-L[:,1,1]
            g=d.sum()/N
            se=np.linalg.norm(d-n*g)*np.sqrt(len(n)/(len(n)-1))/N
            return gap/sum(x[0] for x in axes),L,d,g,se
        cross=[]
        n=ns['main'].sum()
        for f in grid:
            gap,L,d,g,se=score(f)
            if mode in disc:assert abs(gap-scan[mode,f])<3e-12
            C=L[:,0,0]-L[:,0,1];cross.append(C)
            Q=(L[:,0,0]+L[:,1,1]-2*L[:,0,1]).sum()
            a=np.clip(C.sum()/Q,0,1)
            m=profile[mode,f];r=direction[mode,f]
            assert int(m['n'])==int(r['n'])==n
            assert abs(float(r['alpha_oracle'])-a)<1e-7
            np.testing.assert_allclose(
                [L[:,0,0].sum()/n,L[:,1,1].sum()/n,g,se,C.sum()/n,Q/n,(2*a*C.sum()-a*a*Q)/n],
                [float(m[k]) for k in ('base_mse','full_mse','gain','se')]+[float(r[k]) for k in ('cross','penalty','gain_oracle')],atol=4e-12,rtol=0)
        c=np.array(cross).T
        counts=(signs[len(c)]@c>=c.sum(axis=0)-1e-10).sum(axis=0)
        for f,b in zip(grid,counts):
            r=direction[mode,f]
            assert int(r['hits'])==b and float(r['p'])==(b+1)/20000
        for r in [x for x in tests+alt if x['file']==mode]:
            sample=r.get('sample','main')
            n=ns[sample].sum()
            _,L,d,g,se=score(float(r['f_mhz']),int(r.get('order',1)),65 if r.get('target')=='shift' else 64,sample)
            if 'sample' in r:
                tab=[v for v in rows('clusters') if v['file']==mode and v['sample']==sample]
                assert np.array_equal(ns[sample],[int(v['n']) for v in tab])
                np.testing.assert_allclose(d,[float(v['delta']) for v in tab],rtol=0,atol=1e-8)
            np.testing.assert_allclose([L[:,0,0].sum()/n,L[:,1,1].sum()/n,g,se],
                [float(r[k]) for k in ('base_mse','full_mse','gain','se')],atol=1e-10,rtol=0)
            hits=int((signs[len(d)]@d>=d.sum()-1e-10).sum())
            assert int(r['n'])==n and int(r['hits'])==hits and float(r['p'])==(hits+1)/20000
        print(mode,'offline checks OK')
if __name__=='__main__':
    check()
