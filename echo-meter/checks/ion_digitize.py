"""Locate the published markers, not the fitted sinusoids. Usage: python checks/ion_digitize.py Fig6.png"""
import csv,hashlib,sys
from pathlib import Path
from PIL import Image
import numpy as np

url='https://media.springernature.com/full/springer-static/image/art%3A10.1134%2FS0021364026608389/MediaObjects/11448_2026_4567_Fig6_HTML.png'
src=Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest()=='14cf1dd07f68d62435d3d11cb8d88baa8a41af6e0feedb6750b8c3b0f90c0b0e'
im=np.asarray(Image.open(src).convert('RGB'),float)
assert im.shape==(668,895,3)
output=[]
names=['idle','read','echo']
colors=np.array([[51,75,150],[195,27,25],[67,125,61]])
for num,(name,color) in enumerate(zip(names,colors)):
    f=255.-color
    d=255-im
    sat=(d@f)/(f@f)
    valid=(np.linalg.norm(sat[:,:,None]*f-d,axis=2)<32)
    alpha=valid*sat
    alpha[25:123,609:880]=0
    rr=6.15 if num==0 else 4.15
    for ind,x in enumerate(np.linspace(159.5,858.5,20)):
        rb=int(np.rint(x))
        X=np.arange(rb-8,rb+9)
        W=np.abs(X-x)
        Y=np.arange(14,561)
        # Locate candidate center based on disk.
        dist=np.hypot(W[None,:],np.arange(-8,9)[:,None])
        temp=(dist<rr).astype(float)-.42*((dist<rr+2)&(dist>rr))
        temp[:,W<1.5]=0
        col=alpha[:,X]
        z=np.lib.stride_tricks.sliding_window_view(col,(17,17))[:,0]
        approx=Y[((z[Y-8]*temp).sum((1,2))).argmax()]
        cand=np.arange(approx-4,approx+4.05,.05)
        y=np.arange(approx-11,approx+12)
        disk=np.clip(rr+.5-np.hypot((y[None,:,None]-cand[:,None,None]),W[None,None,:]),0,1)
        tmp=col[y,:]
        weights=((np.max(im[y[:,None],X],axis=-1)-np.min(im[y[:,None],X],axis=-1)<25)|valid[y[:,None],X])*(y[:,None]>15)*(y[:,None]<559)*(W>1.35)
        errs=np.sum((disk-tmp[None,:,:])**2*weights,axis=(1,2))
        yi=cand[np.argmin(errs)]
        yi=round(float(yi),2)
        output.append([name,ind,f"{2*ind/19:.12f}",f"{x:.6f}",f"{yi:.2f}",f"{(560-yi)/546:.12f}"])
assert len(output)==60
with open('data/ion_ramsey.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('mode,index,phase_pi,x_px,y_px,p1'.split(','))
    w.writerows(output)
