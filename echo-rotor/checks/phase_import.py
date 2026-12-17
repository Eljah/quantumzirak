"""Digitize the 85 displayed markers in Hempel et al. (2021), Fig. 8, from their native image.
Run inside the module with optional argument path/to/hempel.pdf.
Uses Python 3, PyMuPDF, Pillow and NumPy. CC BY 4.0, DOI 10.5194/mr-2-589-2021.
"""
import csv, io, hashlib, subprocess, sys
from pathlib import Path
import fitz
from PIL import Image
import numpy as np

p=Path(sys.argv[1] if len(sys.argv)>1 else 'cache/hempel.pdf')
if not p.exists():
    p.parent.mkdir(parents=True,exist_ok=True)
    subprocess.run(['curl','-fsSL','https://mr.copernicus.org/articles/2/589/2021/mr-2-589-2021.pdf','-o',p],check=True)
assert hashlib.sha256(p.read_bytes()).hexdigest()=='d879df39ca5d3de7edcb9941f889799e84367448a44041ac7d479687f1523443'
doc=fitz.open(p)
xref,=[img[0] for img in doc[13].get_images() if img[2:4]==(2067,1530)]
I=np.array(Image.open(io.BytesIO(doc.extract_image(xref)['image']))).astype(int)
R,G,B=I.transpose(2,0,1)
dark=I.max(axis=2)<70
def centers(v):
    w=np.where(v)[0]
    return np.array([s.mean() for s in np.split(w,np.where(np.diff(w)>1)[0]+1)])
# Select the two endpoints of each labeled segment, omitting the break and the outer bounds.
xt=centers(dark[1356:1369,:].sum(axis=0)>7)
yt=centers(dark[:,241:250].sum(axis=1)>3)
assert len(xt)==5 and len(yt)==11
assert abs(xt[2]-(xt[1]+xt[3])/2)<1
masks=[(-2,(R>180)&(B>180)&(G<50),1100,1255),(-1,(R<60)&(B>95)&(G>95),880,1070),
       (0,(B>180)&(R<55)&(G<55),60,295),(1,(R>180)&(B<55)&(G<55),660,850),(2,dark,1230,1342)]
Path('data').mkdir(exist_ok=True)
with open('data/phase_markers.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('ssb,index,x_tick_px,marker_top_px,marker_bottom_px,zero_tick_px,tenth_tick_px'.split(','))
    for m,mask,top,bottom in masks:
        # Vertical extent includes the triangle tip. Any uniform symbol offset only affects the mean.
        zero,tenth=(yt[2],yt[0]) if m==0 else (yt[9],yt[7])
        for j,x in enumerate(np.linspace(xt[1],xt[3],17)):
            i=round(x)
            y=np.where(mask[top:bottom,i-28:i+29])[0]+top
            assert 32<=np.ptp(y)<=54 and y.min()>top and y.max()<bottom-1
            w.writerow([m,j,x,y.min(),y.max(),zero,tenth])
print('85 rotor-phase markers extracted, including 5 repeated phase positions.')
