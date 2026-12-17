"""Run from echo-axis. Usage: python checks/frf_import.py main.pdf supp.pdf
Extract the ordinate of the colored stroke, not independent experimental shots.
"""
import sys, hashlib, fitz, io
import numpy as np
from PIL import Image
from pathlib import Path

def source(i,digest):
    f=Path(sys.argv[i])
    assert hashlib.sha256(f.read_bytes()).hexdigest()==digest
    return fitz.open(f)
d=source(1,'e334f972e17a7e77bfddfa51e5e6e2be7a73cb35522a3dfcf261a57bac7769e1')
assert d[4].get_images()[0][0]==194
rgb=np.asarray(Image.open(io.BytesIO(d.extract_image(194)['image'])).convert('RGB')).astype(float)
assert rgb.shape==(653,1000,3)
def ticks(a):
    x=np.where(a<150)[0]
    return np.array([z.mean() for z in np.split(x,np.flatnonzero(np.diff(x)>1)+1)])
x=ticks(rgb[569,:,0])
y=ticks(rgb[:,137,0])
assert np.allclose(x,[150,277,403.5,530.5,657.5,784,911])
assert np.allclose(y,[14.5,86,157.5,229,304.5,376,447.5,519])
px,x0=np.polyfit(np.arange(0,31,5),x,1)
print('pixels/ms, origin',px,x0)
C=np.ptp(rgb,axis=2)
out=['panel,shot,x_px,local_ms,cy_px,mid_px,span_px,rad,mid_rad']
for j,base in enumerate([15,305]):
    for k in range(4):
        onset=x0+px*(2+4*k)/.48
        # Round inward and stay within the visible stroke.
        for i in range(int(np.ceil(onset)), int(np.floor(onset+2*px/.48))+1):
            c=C[base:base+251,i]
            a=np.where(c>=45)[0]+base
            if not len(a):continue
            cy=np.average(a,weights=C[a,i])
            mid=(a.min()+a.max())/2
            rad=lambda v: np.pi+(y[4*j+2]-v)*(np.pi/2)/71.5
            out.append(f'{j},{k+1},{i},{(i-onset)/px:.9f},{cy:.6f},{mid:.4f},{a.max()-a.min()+1},{rad(cy):.10f},{rad(mid):.10f}')
Path('data/frf_trace.csv').write_text('\n'.join(out)+'\n')
print(len(out)-1,'stroke columns')
s=source(2,'bfe10cad107623491fcda8ceeea8438c3fa4b421878e3f8cd341c2e3b6811055')
g=s[1].get_drawings()
assert [len(v['items']) for v in g]==[127,127,90,24,21,1]
pt=[g[0]['items'][0][1]]
for v in g[:3]:
    for kind,a,b in v['items']:
        assert kind=='l' and abs(pt[-1]-a)<1e-3
        pt.append(b)
x0=g[4]['items'][0][1].x
x1=g[4]['items'][4][1].x
y0=g[3]['items'][-1][1].y
y1=g[3]['items'][-6][1].y
assert np.isclose(y1-y0,23.9018,atol=.001) and abs(x1-x0-179.577)<.001
out=['local_ms,delay_us']
for a in pt:
    out.append(f'{2*(a.x-x0)/(x1-x0):.6f},{1.495-.005*(a.y-y0)/(y1-y0):.8f}')
Path('data/frf_off.csv').write_text('\n'.join(out)+'\n')
print(len(pt),'vertices of Supplementary Fig. 1')
