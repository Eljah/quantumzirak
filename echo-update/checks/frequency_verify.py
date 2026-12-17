"""Standalone check of the frequency transfer and the common-frequency search."""
import numpy as np
import csv
from itertools import groupby
def read(file):
    with open(file+'.csv') as f:
        return list(csv.DictReader(f))
pools={}
with open('data/qnl_gram.bin','rb') as f:
    assert f.read(4)==b'QNL1'
    tri=np.triu_indices(67)
    def matrix(n):
        assert int.from_bytes(f.read(4),'big')==n
        a=np.empty((67,67))
        a[tri]=np.frombuffer(f.read(4*len(tri[0])),dtype='>i4')/1e5
        a[tri[::-1]]=a[tri]
        return a[:65,:65]
    for (file,axis),g in groupby(read('data/qnl_groups'),lambda r:(r['file'],r['axis'])):
        counts=np.zeros(2,dtype=int)
        a=np.zeros((2,65,65))
        for r in g:
            for j,k in enumerate(['n_train','n_test']):
                counts[j]+=int(r[k])
                a[j]+=matrix(int(r[k]))
        for _ in range(4):matrix(int(sum(counts)))
        pools.setdefault(file,[]).append((counts,*a))
    assert not f.read(1)
def score(file,mhz,off):
    t=np.arange(32)*40
    clock=(t-off)//320
    base=np.ones((32,1)) if off<0 else np.equal.outer(clock,np.unique(clock))
    phi=2*np.pi*mhz*t/1000
    x=np.kron(np.eye(2),np.column_stack((base,np.cos(phi),np.sin(phi))))
    size=np.zeros(2)
    sse=np.zeros(2)
    for n,a,b in pools[file]:
        size+=n
        # QR basis spans the same feature space even for narrow edge blocks.
        q=np.linalg.qr(x)[0]
        w=q@np.linalg.solve(q.T@a[:-1,:-1]@q,q.T@a[:-1,-1])
        e=np.r_[w,-1]
        sse+=[e@a@e,e@b@e]
    return sse,size,x.shape[1]
rabi={r['file']:float(r['f_mhz']) for r in read('results/rabi_fit') if r['observable']=='final'}
files=['middle','fast']
tab=read('results/qnl_frequency')
assert len(tab)==54
for off in [-1]+list(range(0,320,40)):
    best=min(np.arange(1,101)/20,key=lambda mhz:sum(score(file,mhz,off)[0][0] for file in files))
    for r in tab:
        if int(r['block_offset_ns'])!=off:continue
        file=r['file']
        u={'own':rabi[file],'swapped':rabi[files[1-files.index(file)]],'shared':best}[r['source']]
        assert abs(float(r['f_mhz'])-u)<1e-10
        sse,n,p=score(file,u,off)
        assert p==int(r['parameters'])
        assert list(n)==[int(r[k]) for k in ['n_train','n_test']]
        np.testing.assert_allclose(sse/n,[float(r[k]) for k in ['train_mse','test_mse']],rtol=0,atol=1e-11)
print('Frequency transfer: 54 rows and 9 common-frequency searches verified')
