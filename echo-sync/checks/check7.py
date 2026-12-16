"""Independent check of all trial-level sufficient statistics via high level array operations.
Run from echo-sync with Python 3, NumPy and h5py:
    python check7.py data target/packed target/with-headers target/nist2.hdf5
The inputs are the statistics directory, the two directories written by EthImport,
and the uncompressed NIST HDF5 file containing the 03_43 run.
"""
from pathlib import Path
from collections import defaultdict
import sys,gzip,csv
import numpy as np
import h5py
B=4096
if not __debug__:
    raise SystemExit("Do not disable the checks with python -O")
if len(sys.argv)!=5:
    raise SystemExit(__doc__)
data,packed,with_headers,nist=map(Path,sys.argv[1:])
pending={}
with gzip.open(data/'paired.csv.gz','rt',newline='') as f:
    for line in csv.DictReader(f):
        key=line['source'],int(line['run']),int(line['group']),line['metric'],int(line['lag'])
        assert key not in pending,key
        pending[key]=tuple(int(line[k]) for k in ('width','n','a1','b1','equal','expected_numerator'))
with (data/'edges.csv').open() as f:
    edges=list(csv.reader(f))[1:]
totals=defaultdict(lambda:np.zeros(5,dtype=np.int64))
def jrand(seed):
    # Only needed to reproduce the artificial copy control.
    state=(seed^0x5deece66d)
    while True:
        state=(state*0x5deece66d+11)&((1<<48)-1)
        yield state>>38
def check(key,values):
    reference=pending.pop(key)
    assert values==reference,(key,values,reference)
    totals[key[0],key[3],key[4]]+=np.asarray(values[1:])
def series(source,run,group,x,y,metric,lags):
    nrows,width=x.shape
    sx=np.zeros((nrows,width+1),dtype='int32')
    sy=np.zeros_like(sx)
    np.cumsum(x,axis=1,dtype='int32',out=sx[:,1:])
    np.cumsum(y,axis=1,dtype='int32',out=sy[:,1:])
    for lag in lags:
        left,right=max(0,-lag),max(0,lag)
        m=width-abs(lag)
        a=sx[:,left+m]-sx[:,left]
        b=sy[:,right+m]-sy[:,right]
        equal=np.count_nonzero(x[:,left:left+m]==y[:,right:right+m])
        e=np.sum(a*b+(m-a)*(m-b),dtype='int64')
        check((source,run,group,metric,lag),(m,m*nrows,a.sum(),b.sum(),equal,e))
def testgroup(source,run,group,x,y,rng):
    l=[0] if rng is None else [0]+[s*(1<<p) for s in (-1,1) for p in range(11)]
    series(source,run,group,x,y,'bit',l)
    series(source,run,group,x[:,1:]^x[:,:-1],y[:,1:]^y[:,:-1],'flip',l)
    if rng is not None:
        ids=np.arange(0,x.size,1024)+np.fromiter(rng,dtype=np.int64,count=x.size//1024)
        copy=y.copy()
        copy.ravel()[ids]=x.ravel()[ids]
        series(source,run,group,x,copy,'injected',[0])
def run_nist():
    rng=jrand(71639)
    with h5py.File(nist,'r') as f:
        A,Bob=f['alice'],f['bob']
        L=len(A['settings'])//B
        X,Y=[node['settings'][:L*B].reshape(L,B) for node in (A,Bob)]
        ids=np.arange(L)
        valid=np.ones(L,bool)
        for node in (A,Bob):
            for start,end in node['badSyncInfo'][0,:].reshape(-1,2):
                valid&=(ids+1 < int(start)//B)|(ids-1 > int(end)//B)
        assert valid.sum()==26116
        for v in (X,Y): valid&=(v.min(axis=1)>=1)&(v.max(axis=1)<=2)
        assert valid.sum()==26114
        for g in range((L+255)//256):
            use=valid&(ids//256==g)
            testgroup('NIST',1,g,X[use]-1,Y[use]-1,rng)
    print('NIST complete',flush=True)
def run_eth():
    rng=jrand(71638)
    for r in range(1,21):
        clean,header=[np.fromfile(d/f'{r:02d}.bin',dtype='uint8') for d in (packed,with_headers)]
        assert np.array_equal(clean[:-128],header[128:]),r
        assert [r]+[np.count_nonzero(v[:,0]==v[:,1]) for v in [np.unpackbits(b).reshape(-1,2) for b in (header[:128],clean[:128],clean[-128:])]]==list(map(int,edges[r-1]))
        for source,settings,gen in [('ETH',clean,rng),('header',header,None)]:
            for group,raw in enumerate(settings.reshape(32,-1)):
                x,y=np.unpackbits(raw).reshape(-1,B,2).transpose(2,0,1).copy()
                testgroup(source,r,group,x,y,gen)
        print('ETH',r,'complete',flush=True)
print('checking',len(pending),'rows',flush=True)
run_nist()
run_eth()
assert not pending,len(pending)
for k in sorted(totals):
    if k[-1]==0:print(k,*totals[k])
print('all passed')
