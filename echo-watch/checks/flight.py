"""python checks/flight.py minev.pdf > data/flight.csv  (PyMuPDF)"""
import hashlib,sys,fitz
from pathlib import Path
p=Path(sys.argv[1])
if hashlib.sha256(p.read_bytes()).hexdigest()!='7ed620405286a17a42fd60915099c8ab460e3171678eec1481d414a5dc71c619':
    raise SystemExit('Use https://arxiv.org/pdf/1803.00545, as specified in FLIGHT.md')
doc=fitz.open(p)
ds=doc[3].get_drawings()
print('panel,time_ns,x,y,z')
for panel,top,bottom,start in [('b',119.899307,206.512299,900),('c',232.697388,319.310364,2200)]:
    cols=[]
    for color in (7,5,0):
        pts=[]
        for v in ds:
            r=v['rect']
            if v['type']=='fs' and abs(r.width-2.251)<.002 and round(v['fill'][1]*10)==color and top<r.y0<bottom:
                u=(r.x0+r.x1)/2
                t=12000*(u-100.953911)/(259.052948-100.953911)
                height=1-((r.y0+r.y1)-2*top)/(bottom-top)
                if abs(t-start-len(pts)*260)>.06:raise ValueError(t)
                pts.append(height)
        if len(pts)!=42:raise ValueError(len(pts))
        cols.append(pts)
    for i,triple in enumerate(zip(*cols)):
        if start+i*260<=12000: # exclude four right-clipped time points in panel c
            print(panel,start+i*260,*('%.6f'%a for a in triple),sep=',')
