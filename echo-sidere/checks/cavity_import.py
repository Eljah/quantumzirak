"""Optional extraction from arXiv:1412.6954v2. Run from echo-sidere with the PDF path."""
from pathlib import Path
import sys, hashlib, fitz, numpy as np, csv

source = Path(sys.argv[1])
assert hashlib.sha256(source.read_bytes()).hexdigest() == 'd8b39cda38a5e70c08a865a772226b91e11510f545ccab88498efed43ec3d3bc'
pdf = fitz.open(source)
series = []
for panel in range(8):
    page = pdf[11 + panel // 2]
    graph = [g for g in page.get_drawings() if (g['rect'].y0 > 390) == (panel % 2)]
    grid_x = [r.x0 + r.width/2 for g in graph if g['fill']==(0,0,0)
              and (r:=g['rect']).height>200][:9]
    grid_y = [g['rect'].y0 for g in graph if g['color']==(0,0,0)]
    # 0...400 days, -6...+6 microhertz. The last two verticals duplicate the frame.
    assert len(grid_x)==9 and len(grid_y)==7
    x = np.poly1d(np.polyfit(grid_x,np.arange(0,401,50),1))
    y = np.poly1d(np.polyfit(grid_y,np.arange(-6000,6001,2000),1))
    assert abs(x(grid_x)-np.arange(0,401,50)).max()<.005
    assert abs(y(grid_y)-np.arange(-6000,6001,2000)).max()<5
    points = [g['rect'] for g in graph if g['fill'] and g['fill'][0]==1 and g['fill'][1]<0.5]
    stems = [g['rect'] for g in graph if g['fill'] and g['fill'][0]==0 and g['fill'][2]>.5 and g['rect'].width<.5]
    assert len(points)==191 and len(stems)==382
    rows=[]
    for i, (mark, upper, lower) in enumerate(zip(points,stems[::2],stems[1::2])):
        # Red circles have a constant drawing offset. Join of blue stems indicates center.
        xx = (upper.x0 + upper.x1)/2
        yy = (upper.y1 + lower.y0)/2
        assert abs(xx - (mark.x0+mark.x1)/2) < .055 and abs(yy - (mark.y0+mark.y1)/2) < .055
        half_width = (upper.y1 - lower.y0)/2
        a, b = y(upper.y0 + half_width)-y(yy), y(yy)-y(lower.y1-half_width)
        if panel==1 and i==188:
            assert a < b/5  # clipped at +6 microhertz
            a = b
        assert abs(a-b)<10 and min(a,b)>0
        rows.append([x(xx),y(yy),(a+b)/2])
    series.append(rows)
a = np.asarray(series)
assert np.ptp(a[:,:,0],axis=0).max()<0.15
day = a[:,:,0].mean(axis=0)
assert min(np.diff(day))>0
labels='CC1 CS1 CC2 CS2 SC1 SS1 SC2 SS2'.split()
with open('data/cavity.csv','w',newline='') as out:
    w = csv.writer(out,lineterminator='\n')
    w.writerow(['window','day']+[tag+s for tag in labels for s in ['_nHz','_se_nHz']])
    for i in range(191):
        w.writerow([i+1,'%.3f'%max(0.,day[i])]+['%.2f'%v for v in a[:,i,1:].ravel()])
print('Recovered 191 windows × 8 amplitudes and 1σ errors from Figs 4–11.')
