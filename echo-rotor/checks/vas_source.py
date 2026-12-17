"""Audit hand-marked coordinates against the embedded bitmap in Fig. 2. Argument: local PDF path."""
from pathlib import Path
import hashlib, sys, subprocess, csv
import numpy as np
import fitz
pdf=Path(sys.argv[1])
if not pdf.exists():
    pdf.parent.mkdir(exist_ok=True,parents=True)
    subprocess.run(['curl','-fsSL','https://users.cs.duke.edu/~brd/Teaching/Bio/asmb/current/2papers/NMR/Residual-dipolar-coupling/Spinning/ja0019326.pdf','-o',pdf],check=True)
assert hashlib.sha256(pdf.read_bytes()).hexdigest()=='0c2626dc1d8f34426bae7812c97a5c9b18d7dbb2b6a4bf2eb6cd34c4a0cfdcfc'
doc=fitz.open(pdf)
obj,=doc[1].get_images()
assert obj[2:5]==(956,981,1)
a=np.frombuffer(fitz.Pixmap(doc,obj[0]).samples,dtype=np.uint8).reshape(981,956)
with open('data/vas_ticks.csv') as f:
    for r in csv.DictReader(f):
        x,y=[round(float(r[k])) for k in ('x_px','y_px')]
        assert a[y-1:y+2,x-1:x+2].max()>0
with open('data/vas_marks.csv') as f:
    for r in csv.DictReader(f):
        for k in ['y_top_px','y_bottom_px']:
            x,y=float(r['x_px']),float(r[k])
            # Check for circular ink around each annotated position. Does not count overlapping marks.
            ang=np.arange(96)*np.pi/48
            radii=np.arange(4,11,.25)[:,None]
            ix=np.rint(x+radii*np.cos(ang)).astype(int)
            iy=np.rint(y+radii*np.sin(ang)).astype(int)
            assert np.mean(np.any(a[iy,ix]>0,axis=0))>.95
print('VAS original PDF, bitmap dimensions, tick marks and ring support at annotated centers checked.')
