"""Run from the module root: python checks/sound_import.py paper.pdf. Requires PyMuPDF and NumPy."""
from pathlib import Path
import csv
import hashlib
import sys

import fitz
import numpy as np

pdf=Path(sys.argv[1])
assert hashlib.sha256(pdf.read_bytes()).hexdigest()=='dea8af42a5975191057db64a0f0ffb050ad410ea8ceecd0dfb5ef533c4d8c9aa'
doc=fitz.open(pdf)
def center(obj):
    r=obj['rect']
    return [(r.x0+r.x1)/2,(r.y0+r.y1)/2]
def ticks(paths,indices,coord,values):
    positions=[center(paths[k])[coord] for k in indices]
    f=np.polyfit(positions,values,1)
    assert np.max(abs(np.polyval(f,positions)-values))<1e-5*np.ptp(values)
    return f

# Fig. 4 A,D,G only. Each blue symbol is a raw parity outcome.
d=doc[3].get_drawings()
assert 'FIG. 4.' in doc[3].get_text()
f=ticks(d,range(296,310,2),0,np.arange(0,3500,500))
a=np.array([center(v) for v in d if v['type']=='fs' and 2.75<v['rect'].width<2.77])
assert a.shape==(882,2)
bits=[]
for x,y in a.reshape(3,294,2).transpose(0,2,1):
    t=np.polyval(f,x)
    assert np.max(abs(t-11.728*np.arange(294)))<.03
    assert 18.67<np.ptp(y)<18.68 and len(np.unique(y))==2
    bits.append((y<y.mean()).astype(int))

# Fig. S6, secondary ordinate. Do not use the fitted line or the voltage markers.
d=doc[9].get_drawings()
assert 'FIG. S6.' in doc[9].get_text()
fx=ticks(d,range(2,14,2),0,np.arange(0,12000,2000))
fy=ticks(d,range(99,139,5),1,.3+.05*np.arange(8))
marks=d[143:437]
assert all(len(v['items'])==2 and 2.028<v['rect'].width<2.031 for v in marks)
x,y=np.array([center(v) for v in marks]).T
t6=np.polyval(fx,x)
assert np.max(abs(t6-11.624*np.arange(294)))<.06
means=np.polyval(fy,y)
assert np.all((means>.29)&(means<.66))

dst=Path('data/sound.csv')
with dst.open('w',newline='') as fp:
    out=csv.writer(fp,lineterminator='\n')
    out.writerow(['index','fig4_us','qA','qD','qG','s6_us','s6_mean'])
    for j in range(294):
        out.writerow([j,f'{t[j]:.4f}',*[v[j] for v in bits],f'{t6[j]:.4f}',f'{means[j]:.9f}'])
print('Extracted three 294-bit trajectories and 294 ensemble markers')
