"""Retrieve all round markers in Fig. 3(a), page 8 of Roos et al. Run inside echo-turn."""
import csv, hashlib, sys, urllib.request
from pathlib import Path
import fitz
pdf=Path(sys.argv[1])
if not pdf.exists():
    urllib.request.urlretrieve("https://arxiv.org/pdf/quant-ph/0701215",pdf)
assert hashlib.sha256(pdf.read_bytes()).hexdigest()=="73664a05987462d24cac5b423969c3fe533f616279e8d5b63e3b1d1fb0433619"
doc=fitz.open(pdf)
items=doc[7].get_drawings()
marks=[]
xs=[(0.,items[1]["rect"].x0)]
ys=[]
for n,d in enumerate(items):
    r=d["rect"]
    if d["type"]=="f" and len(d["items"])==4 and all(s[0]=="c" for s in d["items"]) and d["fill"]==(0.,0.,0.) and abs(r.width-7.72)<0.05 and abs(r.height-7.72)<0.05:
        marks.append((n,(r.x0+r.x1)/2,(r.y0+r.y1)/2))
    if d["type"]=="s" and len(d["items"])==2:
        if r.width<0.01 and r.height>250: xs.append((20.*len(xs),r.x0))
        if r.height<0.01 and r.width>350: ys.append((-40.+20.*len(ys),r.y0))
assert len(xs)==7 and len(ys)==6 and len(marks)==7
def write(name,header,rows):
    with open('data/ion_'+name+'.csv','w',newline='',encoding='utf8') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(header.split())
        for r in rows:w.writerow([f'{x:.6f}' if isinstance(x,float) else x for x in r])
write('markers','path x_pt y_pt',marks)
write('ticks','axis value point',[(a,*r) for a,data in [('deg',xs),('Hz',ys)] for r in data])
