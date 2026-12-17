"""Extract 12 unique measurements and displayed half-bars from Fig. 7 of arXiv:2306.01486v2.
Run from the module directory with Python 3 and PyMuPDF. The curves are simulations.
"""
import csv
import sys
from hashlib import sha256
from pathlib import Path

import fitz

path = Path(sys.argv[1])
assert sha256(path.read_bytes()).hexdigest() == '7aa68718885db51922d1057facbc8f1773bae756ec2db0b36201bf8f1a0ae495'
doc = fitz.open(path)
page = doc[14]
assert 'Figure 7.' in page.get_text()
paths = page.get_drawings()

# Complete axes and x tick at 3 s, in PDF points with y increasing down the page.
x0, y1, _, y0 = paths[133]['rect']
x3 = paths[145]['rect'].x0
sx, sy = (x3-x0)/3, y0-y1
assert 73.42 < sx < 73.44 and 147.48 < sy < 147.50
assert abs((y0-paths[106]['rect'].y0)/sy - .75) < .00002
for i, level in enumerate((.2,.4,.6,.8),9):
    assert abs((y0-paths[i]['rect'].y0)/sy - level) < .00002

# Same RGB, same x, a filled disc and two vertical error segments meeting at its center.
out = []
for series, first, n in [(202,91,8),(237,99,5)]:
    seen = {}
    for j in range(first,first+n):
        mark = paths[j]
        box = mark['rect']
        assert mark['type']=='f' and 4 < box.width < 4.1 and 4 < box.height < 4.1
        assert mark['fill'][0] == (1 if series==237 else 0)
        x, y = (box.x0+box.x1)/2, (box.y0+box.y1)/2
        bars = [d['rect'] for d in paths if d['color']==mark['fill']
                and d['rect'].width < .001 and d['rect'].height > 1
                and abs(d['rect'].x0-x)<.002]
        assert len(bars) in (2,4)
        top, bottom = min(b.y0 for b in bars), max(b.y1 for b in bars)
        mid = (top + bottom) / 2
        assert abs(mid-y) < .002
        for bar in bars:
            assert min(abs(bar.y0-y),abs(bar.y1-y)) < .002
        t = (x-x0)/sx
        assert abs(t-round(t,1)) < .00003
        t = round(t,1)
        # The green point at 2 s appears twice, with coincident bars and marker.
        if t in seen:
            assert series==202 and t==2 and seen[t]==(x,y,top,bottom)
            continue
        seen[t]=(x,y,top,bottom)
        out.append([series,len(seen),f'{t:.1f}',f'{(y0-mid)/sy:.6f}',f'{(bottom-top)/2/sy:.6f}'])
    assert len(seen)==(7 if series==202 else 5)
with Path('data/yeh.csv').open('w',newline='') as stream:
    writer = csv.writer(stream,lineterminator='\n')
    writer.writerow(['series','point','t_s','p','err'])
    writer.writerows(out)
print('Yeh et al. Fig. 7: green 7, orange 5, one coincident duplicate dropped')
