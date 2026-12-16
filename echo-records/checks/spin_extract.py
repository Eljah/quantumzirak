"""Run from module: python checks/spin_extract.py path/to/1809.10456.pdf
Directly reads experimental markers in arXiv:1809.10456v3 via PyMuPDF 1.26.6.
"""
from pathlib import Path
import csv, hashlib, sys
import fitz

src=Path(sys.argv[1])
if not __debug__ or hashlib.sha256(src.read_bytes()).hexdigest()!='97043a1962f80f8fa4d724e19cf011bcfc74aa4bfe7828cac2937d43e8f15851':
    raise ValueError('Unexpected arXiv version or disabled checks')
doc=fitz.open(src)
f=doc[4].get_drawings()
s=doc[11].get_drawings()
def middle(d):
    r=d['rect']
    return (r.x0+r.x1)/2,(r.y0+r.y1)/2

# Time grid determined independently from the blue symbols in S5.
# Correct a constant glyph offset by aligning long-time data to their
# labelled integer or half-integer positions. Time 32 lies outside fig 3c.
import statistics
blue=[middle(d)[0] for d in s if d['type']=='fs' and abs(d['rect'].width-5.388)<.002]
assert len(blue)==24
r=s[3]['rect']
tb=[50*(x-r.x0)/r.width for x in blue]
dt=statistics.median(round(t*2)/2-t for t in tb)
ts=sorted(round(t+dt,4) for t in tb if t+dt<30)
assert len(ts)==23 and ts.count(8.0)==2 and 14.5 in ts

# Fig 3c. Each oblique floor gridline is parametrized by time.
# Vertical scale from horizontal grid lines at height 0 and 1.
bases=[f[147+j]['items'][0][1:] for j in range(4)]
h=f[166]['rect'].y1-f[168]['rect'].y1
points=[middle(d) for d in f if d['type']=='fs' and abs(d['rect'].width-3.76)<.002]
assert len(points)==92 and 33.78<h<33.79
def floor(k,t):
    a,b=bases[k]
    return a+(b-a)*(t/30.)
# Symbols are offset diagonally by a constant amount. Horizontal offset
# follows from the difference of the two complete sets of x coordinates.
nodes=[(k,t,floor(k,t)) for k in range(4) for t in ts]
offset=statistics.mean(v.x for k,t,v in nodes)-statistics.mean(x for x,y in points)
assert abs(offset-.282)<.001
values={}
for x,y in points:
    err,k,t,Y=min((abs(v.x-x-offset),k,t,v.y) for k,t,v in nodes)
    assert err<.0005
    values.setdefault((k,t),[]).append((Y-y-offset)/h)
for key,v in values.items():
    v.sort()
    assert len(v)==(2 if key[1]==8.0 else 1)
rows=[]
for t in sorted(set(ts)):
    # At 8 us use the mean at EACH size. The individual measurements
    # are also retained, without assuming any pairing across sizes.
    for k in range(4):
        v=values[k,t]
        rows.append(('3c','normalized',t,k+1,*v,*([''] if len(v)==1 else [])))
# Fig 3b. At each marker type, reference the height of the zero fragment.
for t,g,b in [(0.001,85,91),(14.5,129,136)]:
    # Top/bottom panels share the same tick spacing (0, 0.5, 1).
    scale=f[117]['rect'].y0-f[119]['rect'].y0
    for start,mode in [(g,'normalized'),(b,'tomography')]:
        for k in range(4):
            raw=(middle(f[start])[1]-middle(f[start+k+1])[1])/scale
            if mode=='normalized':
                assert abs(raw-values[k,t][0])<.0001
            rows.append(('3b',mode,t,k+1,raw,''))
def save(name,header,rows):
    with open('data/spin_'+name+'.csv','w',newline='') as out:
        writer=csv.writer(out,lineterminator='\n')
        writer.writerow(header.split(','))
        for row in rows:
            writer.writerow(['%.7f'%x if isinstance(x,float) else x for x in row])
save('fragments','panel,correction,time_us,size,chi_bit,chi_duplicate_bit',rows)
# Fig S6. Time points within 0.022 us of an equally spaced 0.5 us grid.
r=s[75]['rect']
ramsey=[]
for d in s:
    if d['type']=='f' and d['fill']==(1.,0.,0.) and len(d['items'])==12:
        x,y=middle(d)
        t=(x-r.x0)*30/r.width
        assert abs(t-(len(ramsey)+1)/2)<.022
        ramsey.append((round(2*t)/2,t,(r.y1-y)/r.height))
assert len(ramsey)==46
save('ramsey','nominal_us,digitized_us,Sx',ramsey)
print('Fig 3c:',len(points),'symbols, offset',offset,'pt. Fig 3b cross-check passed. S6:',len(ramsey))
