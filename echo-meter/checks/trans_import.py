"""Extract the published marks (not screenshots) of Heinsoo et al., arXiv 1801.07904 v1."""
from pathlib import Path
import csv, hashlib, sys
import fitz

pdf = Path(sys.argv[1])
assert hashlib.sha256(pdf.read_bytes()).hexdigest() == 'de502e220ec05d22da8850b029848d6be98e56fe09a775e0e27c39d8658a2710'
doc = fitz.open(pdf)
g = doc[5].get_drawings()
assert len(g)==402 and len(g[59]['items'])==50
r = [t['rect'] for t in g]
axis = [r[5].y0, r[6].y0, r[7].y0, r[74].y0, r[75].y0, r[76].y0]
with open('data/trans_axes.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['c100','c97','c94','khz_0p001','khz_1','khz_1000','pulse_ns'])
    w.writerow([*(round(v,6) for v in axis),80])
with open('data/trans_points.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['amplitude_pct','x','y'])
    for j in range(51):
        i=j+8
        assert g[i]['fill']==(0.,0.,0.) and len(g[i]['items'])==8
        x,y=(r[i].x0+r[i].x1)/2,(r[i].y0+r[i].y1)/2
        # Ticks 50, 100, 150 and 200. The nominal zero tick does not align.
        xt=r[4].x0 + (r[4].x0-r[1].x0)*(4*j-200)/150
        assert abs(x-xt)<.01
        w.writerow([4*j,round(x,6),round(y,6)])
with open('data/trans_bars.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['spectator','drive','bar_y','fit_model_y','whisker_top_y','whisker_bottom_y'])
    q=[2,3,5,6,7]
    for k in range(25):
        i=77+5*k
        assert g[i]['fill'] is not None and g[i+1]['fill'] is None and g[252+k]['fill'] is None
        assert abs(r[i].x0-r[252+k].x0)<.01 and abs(r[i].y1-263.813)<.01
        lo,hi=r[i+3].y0,r[i+4].y0
        assert lo<=r[i].y0+.002 and hi>=r[i].y0-.002
        # lower whisker sometimes clips at the lower plotting limit
        w.writerow([q[k//5],q[k%5],round(r[i].y0,6),round(r[252+k].y0,6),round(lo,6),round(hi,6)])
print("Heinsoo Fig. 7: 51 experiment points and 25 pairs extracted")
