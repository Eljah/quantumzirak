"""python checks/spin_import.py path/to/physics0309070.pdf path/to/1006.4967.pdf"""
import csv, hashlib, io, sys
from pathlib import Path
from datetime import datetime
import fitz
import numpy as np

def read(path, digest):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest
    return fitz.open(path)

def save(path, rows):
    b = io.StringIO()
    csv.writer(b, lineterminator='\n').writerows(rows)
    p = Path('data')/path
    if p.exists():
        assert p.read_text(encoding='utf8') == b.getvalue(), path
    else:
        p.write_text(b.getvalue(), encoding='utf8')
    print(path, len(rows)-1, 'observations')

doc = read(sys.argv[1], '6690f88f7842d7e01ab90453f27587307d352b69a3788b46d63c4641bfe0ea7a')
lines = doc[2].get_text().split('TABLE I:')[0].replace('−','-').splitlines()[-12:]
rows = [['mean_date','x_nhz','x_se_nhz','y_nhz','y_se_nhz']]
for k in range(0,12,3):
    rows.append([datetime.strptime(lines[k],'%m/%d/%y').date(), *[int(x) for s in lines[k+1:k+3] for x in s.split('±')]])
save('spin.csv',rows)
doc = read(sys.argv[2], '49fc5685ef823a60ca9f25d7201f5fd2717948d347859e23c2f587d94b4c22c8')
paths=doc[2].get_drawings()
def rect(i):
    return paths[i]['rect']
x = [rect(i).x0 for i in range(13,26)]
y = [rect(i).y0 for i in range(5,10)]
hour = np.poly1d(np.polyfit(x,np.arange(0,25,2),1))
ppm = np.poly1d(np.polyfit(y,np.arange(-10,11,5),1))
assert np.max(abs(hour(x)-np.arange(0,25,2)))<0.01
assert np.max(abs(ppm(y)-np.arange(-10,11,5)))<0.02
rows=[['electric_sign','hour_center','marker_id','hour_drawn','ratio_axis_ppm','bar_ppm','clipped_end']]
for sign,marker,start,n in [(1,78,79,24),(-1,369,250,24),(0,249,175,15)]:
    for k in range(n):
        i=marker-k
        m=rect(i)
        assert paths[i]['type']=='f'
        cx,cy = (m.x0+m.x1)/2,(m.y0+m.y1)/2
        upper, lower = rect(start+4*k), rect(start+4*k+2)
        assert abs(cx-upper.x0)<.1 and abs(cx-lower.x0)<.1
        assert abs(cy-.5*(upper.y1+lower.y0))<.10
        h=hour(cx)
        assert abs(h%1-.5)<.21
        up,down = cy-upper.y0,lower.y1-cy
        clipped=upper.y0<=rect(1).y0+.01 or lower.y1>=rect(1).y1-.01
        assert clipped or abs(up-down)<.15
        err=abs(ppm[1])*(max(up,down) if clipped else (up+down)/2)
        rows.append([sign,int(h)+.5,i,f'{h:.6f}',f'{ppm(cy):.6f}',f'{err:.6f}',int(clipped)])
assert sum(r[-1] for r in rows[1:])==2
save('spin_ill.csv',rows)
