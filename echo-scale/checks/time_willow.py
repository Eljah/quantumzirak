"""Re-run from echo-scale: python checks/time_willow.py hardware_data.zip new_timings.csv [replicate]
Uses the authors' archived models and shots. The clock readings WILL vary.
"""
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
import csv, hashlib, sys, time, gc, platform, random
import numpy as np
import stim, pymatching as pm
if not __debug__: raise RuntimeError("Checks required")
assert pm.__version__=='2.3.1' and stim.__version__=='1.16.0'
zip_path=Path(sys.argv[1])
target=Path(sys.argv[2])
assert target.resolve()!=Path('data/time_willow.csv').resolve()
replicate=len(sys.argv)==4 and sys.argv[3]=='replicate'
assert len(sys.argv)==3 or replicate
seed=16122026
B=2048
def read(s):
    with open('data/willow_'+s+'.csv',newline='') as f:return list(csv.DictReader(f))
def training(rows):
    n=[0]*5;g=[0]*5
    for r in rows:
        if r['split']=='train':
            j=int(r['d_bin'])
            n[j]+=int(r['n']);g[j]+=int(r['rescued'])-int(r['spoiled'])
    assert sum(n)==100000
    scores=[Fraction(200*v+sum(g),200*(m+500)) for m,v in zip(n,g)]
    for budget in [0,10,25,50,75,100]:
        prob=[None]*5;left=budget*1000
        for v in sorted(set(scores),reverse=True):
            ids=[i for i in range(5) if scores[i]==v]
            size=sum(n[i] for i in ids)
            p=Fraction(min(left,size),size) if size else Fraction(int(left>0))
            for i in ids:prob[i]=p
            left-=min(left,size)
        assert left==0
        if sum(g)-sum(a*b for a,b in zip(g,prob))<=750:
            return budget,np.array(list(map(float,prob)))
def unpack(z,path,name,idx):
    with np.load(BytesIO(z.read('hardware_data/'+path+'.npz')),allow_pickle=False) as data:
        return np.ascontiguousarray(data[name][idx],dtype=np.uint8)
def bench(z,key,writer,rows,cuts):
    sample=np.random.default_rng(seed+int(hashlib.sha256(key.encode()).hexdigest()[:8],16))
    idx=sample.choice(100000,B,replace=False)+100000
    if replicate:
        sample=np.random.default_rng(seed+1+int(hashlib.sha256(key.encode()).hexdigest()[:8],16))
        pool=np.setdiff1d(np.arange(100000,200000),idx)
        idx=sample.choice(pool,B,replace=False)
    coins=sample.random(B)
    budget,probs=training(rows)
    with np.load(BytesIO(z.read('hardware_data/raw_shots/shots_'+key+'.npz')),allow_pickle=False) as f:
        x=np.ascontiguousarray(f['det_shots'][idx],dtype=np.uint8)
        obs=np.ascontiguousarray(f['obs_shots'][idx],dtype=np.uint8)
    dem=stim.DetectorErrorModel(z.read('hardware_data/decoded/dem/dem_'+key+'.dem').decode())
    graphs=[pm.Matching.from_detector_error_model(dem,enable_correlations=c) for c in (False,True)]
    assert x.shape==(B,graphs[0].num_detectors) and obs.shape==(B,2)
    def basic(data):return graphs[0].decode_batch(data)
    def corr(data):return graphs[1].decode_batch(data,enable_correlations=True)
    def route(data):
        return coins[:len(data)]<probs[np.searchsorted(cuts,data.sum(axis=1,dtype=np.int32),side='left')]
    def mix(data):
        if budget==0:return basic(data)
        if budget==100:return corr(data)
        c=route(data);v=np.empty((len(data),2),dtype=np.uint8)
        if c.any():v[c]=corr(data[c])
        if not c.all():v[~c]=basic(data[~c])
        return v
    expected=[unpack(z,'decoded/predictions/'+prefix+'_pred_'+key,'corrected_obs',idx)^obs for prefix in ['std','corr']]
    c=route(x)
    expected.append(np.where(c[:,None],expected[1],expected[0]))
    funcs=[basic,corr,mix]
    for fun in funcs:fun(x[:256])
    gc.collect()
    print(key,'L',x.shape[1],'quota',budget,'n_corr',c.sum(),flush=True)
    order=random.Random(seed+int(replicate)+int.from_bytes(key.encode(),'big'))
    for trial in range(5):
        methods=[0,1,2];order.shuffle(methods)
        for slot,j in enumerate(methods):
            f=funcs[j]
            gc.disable()
            wall=time.perf_counter_ns();start=time.thread_time_ns()
            got=f(x)
            cpu=time.thread_time_ns()-start;wall=time.perf_counter_ns()-wall
            gc.enable()
            errors=np.any(got!=expected[j],axis=1).sum()
            writer.writerow([key,x.shape[1],graphs[0].num_edges,budget,int(c.sum()),int(x.sum()),B,
                             ['MWPM','Corr','Mix'][j],trial+1,slot+1,cpu,wall,int(errors)])
            if errors:print('WARNING',key,j,errors,'disagreements',flush=True)
            del got
def main():
    h=hashlib.sha256()
    with zip_path.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    assert h.hexdigest()=='ff45035f023910b9966e960f3beec5af3c0aab86adc25f18395bef7b6a564938'
    print(platform.python_version(),pm.__version__,stim.__version__,np.__version__,time.get_clock_info('thread_time'))
    bykey=defaultdict(list);cuts={}
    for r in read('cells'):bykey[r['key']].append(r)
    for r in read('cuts'):cuts[r['key']]=np.array([int(r['d'+str(k)]) for k in range(20,81,20)])
    keys=sorted(bykey);assert len(keys)==32
    random.Random(seed+int(replicate)).shuffle(keys)
    with ZipFile(zip_path) as z,target.open('x',newline='') as fp:
        w=csv.writer(fp,lineterminator='\n')
        w.writerow('key,detectors,edges,quota_pct,corr_in_mix,total_clicks,sample,method,trial,slot,cpu_ns,wall_ns,mismatches'.split(','))
        for key in keys:
            bench(z,key,w,bykey[key],cuts[key])
            fp.flush()
if __name__=='__main__':main()
