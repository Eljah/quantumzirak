"""Extract Suter et al. Fig. 5 from the PDF hosted by TU Dortmund.

Usage from the module directory: python checks/mag_import.py suter.pdf
Needs PyMuPDF, NumPy and SciPy. Report any change of raster coordinates.
"""
import hashlib, sys
from pathlib import Path
import fitz
import numpy as np
from scipy.ndimage import distance_transform_edt, label

src = Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest() == 'ebbf33c7504cbae2e964a9de88af91d1cf4b4bbe91f42cb1da18f0eab681b459'
pdf=fitz.open(src)
pix=pdf[5].get_pixmap(matrix=fitz.Matrix(4,4),clip=fitz.Rect(120,350,380,730),colorspace=fitz.csRGB)
a=np.frombuffer(pix.samples,dtype='uint8').reshape(1520,1040,3).mean(axis=-1)<128
dist=distance_transform_edt(a)
cores,n=label(dist>6.5)
assert n==22
out=['panel,pair_id,x_px,y_px']
ticks=['panel,theta_deg,B1_kHz,left_px,right_px,x_minus1_px,x_plus1_px,y1_left_px,y1_right_px,y2_left_px,y2_right_px']
for i,(tag,theta,left,right,xline,yline,y1,y2) in enumerate([
        ('a',62.1,121,994,55,649,414,224),('b',116.1,122,992,760,1395,1158,969)]):
    marks=[]
    for k in range(1,n+1):
        y,x=np.where(cores==k)
        if int(y.mean()>700)==i: marks.append((x.mean(),y.mean()))
    assert len(marks)==11
    for j,(x,y) in enumerate(sorted(marks)):
        out.append(f'{tag},{abs(j-5)},{x:.4f},{y:.4f}')
    # Printed 0 on the upper horizontal axis is shifted; define the origin
    # halfway between -1 and +1. Use the average of top and bottom tick x.
    def at(line,c,r):
        v=np.where(line)[0]
        return v[np.abs(v-c)<=r].mean()
    x=[.5*(at(a[xline,:],c,4)+at(a[yline,:],c,4)) for c in (160,950)]
    # Ignore a second nearby line at the y=1 left tick in the upper panel.
    y=[np.mean([at(a[:,x0],yy,2) for x0 in xs]) for yy0 in [y1,y2]
       for yy,xs in [(yy0,[136,137,138,139,140]),(yy0+4,[978,979,980,981,982])]]
    ticks.append(f'{tag},{theta},1.16,{left},{right},'+','.join(f'{v:.4f}' for v in x+y))
for fname,lines in [('mag_markers',out),('mag_ticks',ticks)]:
    s='\n'.join(lines)+'\n'
    assert 'nan' not in s
    p=Path('data',fname+'.csv')
    if p.exists():
        ref=p.read_text().splitlines()
        assert len(ref)==len(lines) and ref[0]==lines[0]
        for r,l in zip(ref[1:],lines[1:]):
            u,v=r.split(','),l.split(',')
            assert u[0]==v[0]
            np.testing.assert_allclose(np.array(u[1:],float),np.array(v[1:],float),rtol=0,atol=.15)
    else:
        p.write_text(s)
print('Suter Fig. 5: 22 markers, two calibrations checked')
