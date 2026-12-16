"""Import the first three repeated movies of CaltechData 10.22002/4m9sp-yzr58.
Use python checks/atom_import.py CACHE_DIR from module root. Raw camera data
require 6.5 GB of space. Python >=3.10 with NumPy, SciPy. No other source files.
"""
import numpy as np
from scipy.ndimage import maximum_filter,gaussian_filter
from scipy.spatial import cKDTree
from pathlib import Path
import hashlib, urllib.request, csv, sys, time
URL='https://data.caltech.edu/api/records/4m9sp-yzr58/files/fig3_repeated_imaging.npy/content'
W=1041
F=W*W*2
T=1001
def fetch(n,cache):
    dst=cache/f'chunk_{n}.raw'
    if not dst.exists():
        temp=dst.with_suffix('.downloading')
        with temp.open('wb') as o:
            for m in range(0,T,200):
                lo=128+(n*T+m)*F
                hi=lo+min(200,T-m)*F-1
                for attempt in range(3):
                    try:
                        req=urllib.request.Request(URL,headers={'User-Agent':'QuantumZirak 1.0','Range':f'bytes={lo}-{hi}'})
                        with urllib.request.urlopen(req,timeout=150) as f:
                            assert f.status==206 and f.headers['Content-Range']==f'bytes {lo}-{hi}/32542940558'
                            while b:=f.read(1<<20):o.write(b)
                        assert o.tell()==(m+min(200,T-m))*F
                        break
                    except Exception:
                        if attempt>=2:raise
                        o.seek(m*F)
                        time.sleep(3)
        temp.rename(dst)
    assert dst.stat().st_size==T*F
    return dst
def locate(a):
    # First sixteen frames define both sites and a per-site initial gain.
    b=gaussian_filter(a[:16].mean(0,dtype='f'),.95)
    xy=np.argwhere((b==maximum_filter(b,7))&(b>3))
    assert len(xy)>5000 and xy.min()>2 and xy.max()<W-3
    return xy
def scores(a,xy):
    d=np.arange(-2,3)
    kernel=np.exp(-d*d/(2*1.15**2))
    weights=np.outer(kernel,kernel)
    weights=weights/weights.sum()
    y,x=xy.T
    ids=(W*y+x)[:,None,None]+d[:,None]*W+d
    # Evaluate only 25 pixels per site. Read 16 frames per batch.
    flux=np.empty((len(a),len(xy)))
    for i in range(0,len(a),16):
        view=a[i:i+16].reshape(-1,W*W)
        flux[i:i+len(view)]=(view[:,ids].astype(float)*weights).sum((-1,-2))
    return flux/flux[:16].mean(0)
def intervals(a):
    d=np.diff(np.r_[0,a*1,0])
    return ' '.join(f'{l}-{r}' for l,r in zip(np.where(d==1)[0],np.where(d==-1)[0]))
def process(n,dst,info,table):
    a=np.memmap(dst,dtype='<f2',shape=(T,W,W),mode='r')
    xy=locate(a)
    z=scores(a,xy)
    with dst.open('rb') as f:
        sha=hashlib.sha256()
        while b:=f.read(1<<20):sha.update(b)
    # Median nearest-neighbour separation, including only confirmed first peaks.
    nn=cKDTree(xy).query(xy,k=2)[0][:,1]
    info.writerow([n,128+n*T*F,T*F,sha.hexdigest(),len(xy),np.median(nn),np.round(np.mean(nn<6),6)])
    for j,(y,x) in enumerate(xy):
        table.writerow([n,j,y,x]+[intervals(z[:,j]<cut) for cut in [.25,.35,.45]])
    print(n,len(xy),np.quantile(nn,[0,.01,.5,.99,1]),sha.hexdigest(),flush=True)
if __name__=='__main__':
    cache=Path(sys.argv[1])
    cache.mkdir(exist_ok=True,parents=True)
    with open('data/atom_movies.csv','w',newline='') as f,open('data/atom_dips.csv','w',newline='') as g:
        info=csv.writer(f,lineterminator='\n')
        table=csv.writer(g,lineterminator='\n')
        info.writerow(['movie','offset','bytes','sha256','sites','pitch_px','fraction_nn_under6px'])
        table.writerow(['movie','site','y_px','x_px','below_025','below_035','below_045'])
        for n in range(3):
            process(n,fetch(n,cache),info,table)
