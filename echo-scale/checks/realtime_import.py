"""Extract 100 vector markers and 10 independent horizontal lines from Fig. 4d, arXiv:2408.13687v1.
Run from module root with python checks/realtime_import.py 2408.13687.pdf (PyMuPDF 1.26.6).
"""
import csv, hashlib, math, statistics, sys
from pathlib import Path
import fitz
if not __debug__: raise RuntimeError('Run with assertions enabled')
pdf=Path(sys.argv[1])
assert hashlib.sha256(pdf.read_bytes()).hexdigest()=='9ba05a64dfec13f5d733e0e22484e8f22db2482dc2a5a0d63e6f0766c9c3d368'
doc=fitz.open(pdf)
draw=doc[5].get_drawings()
xticks=[]; yticks=[]; markers=[]; medians=[]
for item in draw:
    r=item['rect']; x=(r.x0+r.x1)/2; y=(r.y0+r.y1)/2
    if item['type']=='s' and r.width<0.001 and 3.4<r.height<3.41 and abs(r.y0-248.076)<0.01 and 355<x<550:
        xticks.append(x)
    if item['type']=='s' and r.height<0.001 and 1.94<r.width<3.41 and abs(r.x1-348.543)<0.01 and 174<y<249:
        yticks.append(y)
    blue=item['color'] and item['color'][2]>.88 and item['color'][0]<.15
    if not (blue and 175<y<248 and 350<x<550):continue
    if item['type']=='fs' and len(item['items'])==8 and max(abs(r.width-.973),abs(r.height-.973))<.01:
        markers.append((x,y))
    if item['type']=='s' and 4.68<r.width<4.71 and r.height<.001:
        medians.append((x,y))
xticks.sort();yticks.sort(reverse=True);medians.sort()
assert (len(markers),len(medians),len(xticks),len(yticks))==(100,10,4,11)
def lx(x):return 3+3*(x-xticks[0])/(xticks[-1]-xticks[0])
def lat(y):return 20*15**((yticks[0]-y)/(yticks[0]-yticks[-1]))
assert max(abs(lx(x)-i-3) for i,x in enumerate(xticks))<0.0001
assert max(abs(lat(y)/v-1) for y,v in zip(yticks,[20,30,40,50,60,70,80,90,100,200,300]))<.0002
rows=[]
for j,(u,m) in enumerate(medians):
    hits=sorted((x,y) for x,y in markers if abs(u-x)<.01)
    assert len(hits)==10 and max(abs(lx(x)-3-j/3) for x,y in hits)<.0001
    assert abs(lat(m)-statistics.median(lat(y) for x,y in hits))<.011
    for rank,(x,y) in enumerate(sorted(hits,key=lambda t:-t[1]),1):
        rows.append([j,rank]+['%.6f'%v for v in [x,y,m,xticks[0],xticks[-1],yticks[0],yticks[-1]]])
with open('data/realtime_markers.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('group,rank,x_pt,y_pt,median_y_pt,x_1k,x_1m,y_20,y_300'.split(','))
    w.writerows(rows)
print('Fig. 4d: 100 end-of-shot points, 10 medians, 4 x ticks and 11 y ticks verified.')
