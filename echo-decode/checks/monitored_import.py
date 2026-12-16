"""Re-read S18 vector vertices, symbols, and S14 geometry from arXiv:2303.04792v2.
Usage from the module: python checks/monitored_import.py 2303.04792.pdf
"""
from pathlib import Path
import fitz, csv, hashlib, sys, collections
if not __debug__: raise RuntimeError("checks required")
src=Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest()=="70ebff46c62ebcc7010c04eb3cbcd8a20636364441a5ecee24aa524441fbfdef"
doc=fitz.open(src)
# S14, N=70. Count dark crosses and one magenta probe by sampling at site centres.
pix=doc[22].get_pixmap(matrix=fitz.Matrix(6,6),clip=fitz.Rect(460,60,559,157))
sites=[];probes=[]
for x in range(12):
    for y in range(12):
        r,g,b=pix.pixel(round(48.6+45.35*x),round(44.25+45.35*y))
        if max(r,g,b)<90: sites.append((x,y))
        elif r>110 and g<60 and b>60: probes.append((x,y))
assert len(sites)==69 and probes==[(0,5)],(len(sites),probes)
sizes=[sum(x<radius for x,y in sites) for radius in range(13)]
assert sizes==[0,5,11,17,23,29,35,41,47,53,59,64,69],sizes
# S18, first row only. Left-to-right panels, legend colours rounded to 3 digits.
ds=doc[28].get_drawings()
colors={(0.741,0.873,0.15):'16',(0.267,0.749,0.441):'32',(0.128,0.567,0.551):'64',
        (0.207,0.372,0.553):'128',(0.267,0.005,0.329):'256',(0.992,0.255,0.118):'exact'}
areas=[d['rect'] for d in ds if d['type']=='f' and abs(d['rect'].width-107.087)<.01 and abs(d['rect'].y0-61.494)<.01]
assert len(areas)==4
ticks=[d['rect'] for d in ds if d['type']=='fs' and 86.8<d['rect'].x0<87 and 61<=d['rect'].y0<128]
assert len(ticks)==6
for j,t in enumerate(ticks):assert abs((areas[0].y1-t.y0)/areas[0].height-j/5)<1e-5
out=[]
for i,d in enumerate(ds):
    col=tuple(round(x,3) for x in (d['color'] or ()))
    if col not in colors or len(d['items'])!=6 or d['rect'].y0>=128:continue
    kind=colors[col]
    panel=next(j for j,r in enumerate(areas) if r.x0<d['rect'].x0<r.x1)
    box=areas[panel]
    pts=[d['items'][0][1]]+[line[2] for line in d['items']]
    for k,(x,y) in enumerate(pts):
        sym=ds[i+k+1];r=sym['rect']
        assert sym['color']==d['color'] and len(sym['items'])==(4 if kind=='exact' else 8)
        assert abs(x-(r.x0+r.x1)/2)<.001 and abs(y-(r.y0+r.y1)/2)<.001
        assert abs((x-box.x0)/box.width*14-1-2*k)<1e-4
        score=(box.y1-y)/box.height
        out.append((['0.3','0.5','0.7','1.0'][panel],kind,2*k,sizes[2*k],f'{x:.6f}',f'{y:.6f}',f'{box.y0:.6f}',f'{box.y1:.6f}',f'{score:.8f}'))
assert len(out)==len(set(r[:3] for r in out))==168
with open('data/monitored_s18.csv','w',newline='') as f:
    csv.writer(f,lineterminator='\n').writerows([['rho','chi','radius','bits','x','y','axis_top','axis_bottom','zeta']]+out)
for a in range(0,len(out),7):print(*out[a][:2],*(round(50+25*float(q[-1]),3) for q in out[a:a+7]))
