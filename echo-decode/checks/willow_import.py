"""Build sufficient statistics. From echo-decode: python checks/willow_import.py hardware_data.zip"""
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import csv, hashlib, re, sys
from collections import defaultdict
if not __debug__: raise RuntimeError("Checks required")
raw=Path(sys.argv[1])
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as fd:
        for b in iter(lambda:fd.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
assert sha(raw)=='ff45035f023910b9966e960f3beec5af3c0aab86adc25f18395bef7b6a564938'
counts=Path('data/willow_outcomes.csv')
assert sha(counts)=='00d746b517b198b986ca791ae5e4fc6d3061d01220a39878b17f3af5065f62b6'
ref=defaultdict(dict)
for r in csv.DictReader(counts.open()):
    key="t{t}rv{r_v}_ro{r_o}_{memory}".format(**r)
    ref[key][r['decoder']]=list(map(int,[r[k] for k in ['no_error','L0_only','L1_only','both']]))
assert len(ref)==32
N=200000
def features(z,key):
    with z.open("hardware_data/raw_shots/shots_"+key+".npz") as fd, np.load(fd,allow_pickle=False) as f:
        det=f['det_shots']
    assert len(det)==N and det.dtype==np.bool_
    d=det.sum(axis=1,dtype=np.int32)
    m=det.shape[1]
    bits=[int.from_bytes(row.tobytes(),'little') for row in np.packbits(det,axis=0,bitorder='little').T]
    del det
    dem=z.read("hardware_data/decoded/dem/dem_"+key+".dem").decode()
    supports=set()
    for line in dem.splitlines():
        if not line.startswith('error('):
            assert line.startswith('detector') or not line
            continue
        mask=set()
        for j in re.findall(r'\bD(\d+)',line):
            mask.symmetric_difference_update([int(j)])
        if len(mask)>=3: supports.add(tuple(sorted(mask)))
    # Bit-sliced binary counter, one lane per archived shot.
    planes=[]
    for support in sorted(supports):
        carry=bits[support[0]]
        for j in support[1:]: carry&=bits[j]
        k=0
        while carry:
            if k==len(planes): planes.append(0)
            carry,planes[k]=carry&planes[k],carry^planes[k]
            k+=1
    h=np.zeros(N,dtype=np.int32)
    for i,v in enumerate(planes):
        h+=np.unpackbits(np.frombuffer(v.to_bytes(N//8,'little'),np.uint8),bitorder='little').astype(np.int32)<<i
    return d,h,m,len(supports)
def thresholds(a):
    n=len(a)
    return np.sort(a)[[(k*n+4)//5-1 for k in range(1,5)]]
def one(z,key):
    d,h,m,s=features(z,key)
    lim=thresholds(d[:N//2]);x=np.searchsorted(lim,d,side='left');y=np.zeros_like(x)
    bounds=[]
    for j in range(5):
        rows=x==j
        if not rows.any():continue
        fit=h[:N//2][rows[:N//2]]
        cut=thresholds(fit) if len(fit) else [0,0,0,0]
        y[rows]=np.searchsorted(cut,h[rows],side='left')
        bounds.append([key,m,s,*lim,j,*cut])
    predictions=[]
    for short,alg in [('std','matching'),('corr','correlated_matching')]:
        with z.open('hardware_data/decoded/predictions/'+short+'_pred_'+key+'.npz') as fd, np.load(fd,allow_pickle=False) as f:
            a=f['corrected_obs']
        assert a.shape==(N,2) and a.dtype==np.bool_
        codes=a[:,0].astype(int)+2*a[:,1]
        assert list(np.bincount(codes,minlength=4))==ref[key][alg]
        predictions.append(codes==0)
    first,second=predictions
    which=(np.arange(N)>=N//2)*25+x*5+y
    joint=np.bincount(4*which+2*first+second,minlength=200).reshape(50,4)
    rows=[]
    for idx,(none,plus,minus,both) in enumerate(joint):
        n=none+plus+minus+both
        if n:rows.append([key,'test' if idx>=25 else 'train',(idx//5)%5,idx%5,n,both+minus,both+plus,plus,minus])
    return rows,bounds
cells=[];cuts=[]
with ZipFile(raw) as z:
    for key in sorted(ref):
        a,b=one(z,key);cells.extend(a);cuts.extend(b)
        print(key,len(a),b[0][1:3],flush=True)
for name,head,rows in [
    ('cells','key,split,d_bin,h_bin,n,std_success,corr_success,rescued,spoiled',cells),
    ('cuts','key,detectors,supports,d20,d40,d60,d80,d_bin,h20,h40,h60,h80',cuts)]:
    with open('data/willow_'+name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head.split(','));w.writerows(rows)
