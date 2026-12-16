"""Reconstruct the plotted markers, not the fitted curves, in Kim et al.
Run from module directory: python checks/eraser_extract.py <path to quant-ph/9903047.pdf>.
Requires PyMuPDF 1.26.6. The archived article itself is not redistributed.
"""
from pathlib import Path
from collections import Counter
from hashlib import sha256
import sys,fitz

pdf=Path(sys.argv[1]).read_bytes()
if sha256(pdf).hexdigest()!='164a96a6c4cc49310748ad26a969ac5fae398c47cab254fbbbff444c38bee1d5':
    raise SystemExit("Unexpected source hash, check the March 1999 version")
doc=fitz.open(stream=pdf,filetype="pdf")
drawing=doc[3].get_drawings()
rows=['coincidence,x_mm,value,x_digitized_mm,value_digitized']
for label,y0,y1,n,dx in [('R01',55,190,28,0.1),('R02',256,391,28,0.1),('R03',460,600,15,0.2)]:
    points=[]
    grid_x,grid_y=Counter(),Counter()
    for obj in drawing:
        r=obj['rect']
        if not (r.x0>360 and y0<r.y0<y1):continue
        x,y=(r.tl+r.br)*.5
        if obj['type']=='fs' and len(obj['items'])==48:
            if x>495 and y<y0+22:continue  # small filled circle inside plot legend
            points.append((x,y))
        if obj['type']=='f':
            if r.width>0.15 and r.height<0.09:grid_y[round(y,3)]+=1
            if r.height>0.15 and r.width<0.09:grid_x[round(x,3)]+=1
    # Quantized coordinates of dashed grid segments. Axis labels run 0..3 mm and 0..140.
    xgrid=sorted(z for z,c in grid_x.items() if c>=80)
    ygrid=sorted(z for z,c in grid_y.items() if c>=80)
    if len(points)!=n or len(ygrid)!=8 or len(xgrid)!=(14 if label=='R03' else 13):raise ValueError((label,len(points),xgrid,ygrid))
    for j,(x,y) in enumerate(sorted(points)):
        u=(x-xgrid[0])*3/(xgrid[12]-xgrid[0])
        v=(y-ygrid[-1])*140/(ygrid[0]-ygrid[-1])
        if abs(u-dx*j)>.01 or abs(v-round(v))>.10:raise ValueError((label,u,v))
        rows.append(f'{label},{dx*j:.1f},{round(v)},{u:.5f},{v:.5f}')
Path('data/eraser_kim.csv').write_bytes(('\n'.join(rows)+'\n').encode('ascii'))
