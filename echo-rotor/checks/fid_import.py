"""Rebuild reduced glycine tables. Run in the module via python checks/fid_import.py /path/to/cache"""
import csv, hashlib, subprocess, sys
from pathlib import Path
import numpy as np
from scipy.io import loadmat

root=Path(sys.argv[1]);root.mkdir(exist_ok=True,parents=True)
Path("data").mkdir(exist_ok=True)
BASE="https://raw.githubusercontent.com/smeerten/ssnake_tutorials/fed3b8ce0df34f887beb68d84bc909dec3296926/CSAfitting/"
def fetch(src,sha):
    f=root/Path(src).name
    if not f.exists():
        subprocess.run(["curl","-fLsS", "--retry","2",BASE+src,"-o",str(f)],check=True)
    assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
    return f
def spectrum(path,sha,name,n):
    s=loadmat(fetch("data/"+path,sha),simplify_cells=True)[name]
    assert s["spec"]==1 and s["dim"]==1 and len(s["data"])==n
    assert int(s["metaData"]["# Scans"])==5372 and np.all(np.diff(s["xaxArray"])>0)
    return s["xaxArray"],s["data"].real,s["ref"]*1e-6
def table(name,headers,rows):
    with open("data/fid_"+name+".csv","w",newline="") as f:
        out=csv.writer(f,lineterminator="\n")
        out.writerow(headers.split())
        out.writerows(rows)
guide=fetch("src/CSAfitting.tex","b396ef899ea1792677cf22f81646125a82c55547b33d2b9d86c6cd08516406f1").read_text()
for a in ("244.8, 180.2, and 106.1","1.0590 kHz","176.54","69.457","0.91502"):assert a in guide
x,y,ref=spectrum("GlycineStatic.mat","d01185ca4d68bdf2157843fa1d303ef50c4953d3339ec4280648cbcbb1812cef","004_13C_gly_CP_static_overnight",4112)
xs=(x/ref).reshape(-1,16).mean(1)
ys=y.reshape(-1,16).mean(1)*10000
table("static","ppm mean_scaled",[(f"{p:.11f}",f"{v:.12f}") for p,v in zip(xs,ys)])
x,y,r=spectrum("Glycine1kHzMAS.mat","fdbb44d91e95843f9e450b28a66d606e8fdc2a20b14ac39e562a3628d814c39a","005_13C_gly_CP_1kHzMAS_overnight",65536)
assert ref==r
dx=(x[-1]-x[0])/(len(x)-1)
assert np.allclose(x,x[0]+dx*np.arange(len(x)),atol=1e-9,rtol=0)
table("meta","Hz_per_ppm dx_Hz anchor_ppm guide_step_Hz static1 static2 static3 guide_aniso guide_eta",[[r,dx,176.54,1059,244.8,180.2,106.1,-69.457,.91502]])
bins=[]
for k in range(-6,7):
    off=x-176.54*r-1059*k
    for left in range(-400,400,10):
        idx=np.flatnonzero((off>=left)&(off<left+10))
        i=idx[y[idx].argmax()]
        bins.append([k,left,len(idx),f"{x[i]:.10f}",f"{y[i]:.13g}",f"{np.sum(y[idx])*dx:.13g}"])
table("bins","order left_Hz nodes argmax_Hz max_real integrated",bins)
print("Two hashed spectra and tutorial checked. 257 static bins and 1040 local MAS bins.")
