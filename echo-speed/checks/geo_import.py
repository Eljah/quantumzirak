"""Run in the module with Yale et al. supplementary PDF and arXiv:1704.00894v1."""
import hashlib, io, sys
from pathlib import Path
import fitz
import numpy as np
from PIL import Image

def read(j,sha):
    f=Path(sys.argv[j]);assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
    return fitz.open(f)

def check(name,lines):
    p=Path("data/geo_"+name+".csv")
    data="\n".join(lines)+"\n"
    if not p.exists():p.write_text(data)
    a,b=p.read_text().splitlines(),data.splitlines()
    assert len(a)==len(b) and a[0]==b[0]
    for x,y in zip(a[1:],b[1:]):
        np.testing.assert_allclose(list(map(float,x.split(","))),list(map(float,y.split(","))),atol=.001,rtol=0)
    print(name,len(lines)-1)

d=read(1,'aecc40885bcc51bdc54de9e61344c73da584c970f1bb7f1525cb98b25aafbb69')
g=d[18].get_drawings()
# Fig. S12. Order and detuning are read from the legend.
ys,off=np.polyfit([g[i]['rect'].y0 for i in range(7,14)],np.arange(-180,361,90),1)
xs,ox=np.polyfit([g[i]['rect'].x0 for i in range(4,7)],[400,800,1200],1)
out=['detuning_MHz,t_ns,dynamic_deg,line_shift_MHz']
for i,delta in zip(range(15,28,2),[1.637,1.377,1.077,.537,.317,-.003,-.423]):
    n=4 if i==15 else 1 if i<21 else 3
    items=g[i]['items']
    assert len(items)==5*n
    _,a,b=g[i+1]['items'][0]
    ref=(b.y-a.y)*ys/1.2/360
    points=[]
    for j in range(5):
        seq=items[n*j:n*(j+1)]
        if n==1:
            box=seq[0][1]
            if seq[0][0]=='qu':box=box.rect
            x,y=(box.x0+box.x1)/2,(box.y0+box.y1)/2
        else:
            x,y=np.mean([[v[1].x,v[1].y] for v in seq],axis=0)
        t=xs*x+ox
        assert abs(t-round(t/200)*200)<1
        points.append((round(t/200)*200,ys*y+off))
    assert sorted(t for t,v in points)==list(range(200,1001,200))
    for t,v in sorted(points):
        out.append(f'{delta:.3f},{t},{v:.6f},{ref:.8f}')
check('nv',out)

d=read(2,'68aaee2e27805adbbc1aa2dd4a5ef0d1375ebccf6e337c619c9603f7ce30f02d')
g=d[4].get_drawings()
# Extract the 36 x 40 body in Fig. 1d. Keep all cells, even the clipped final column.
bar=np.asarray(Image.open(io.BytesIO(d.extract_image(112)['image']))).astype(float)
assert bar.shape==(247,12,3)
palette=bar[:,6,:]
out=['t_ns,j,palette_row,rgb_distance']
x0,x1=(g[i]['rect'].x0 for i in (3168,3176))
y0,y1=(g[i]['rect'].y0 for i in (3178,3186))
for i in range(1440):
    k=g[1727+i]
    assert k['items'][0][0]=='re'
    box=k['rect']
    j=i%36;t=20+i//36
    assert abs((box.x0-x0)/(x1-x0)-2*(1-np.cos(j*np.pi/100)))<.0001
    assert abs(20+40*(box.y1-y0)/(y1-y0)-t)<.002
    diff=np.linalg.norm(np.array(k['fill'])*255-palette,axis=1)
    assert diff.min()<4
    out.append(f'{t},{j},{diff.argmin()},{diff.min():.5f}')
check('echo',out)

# Independent plot of the same 30 ns slice in Fig. 1e, both signs.
x0,x1=(g[i]['rect'].x0 for i in (188,196))
y0,y2=(g[i]['rect'].y0 for i in (209,211))
out=['j,minusplus_pi,plusminus_pi']
for i in range(127,157):
    marks=[]
    for k in (i,i+30):
        b=g[k]['rect']
        S=((b.x0+b.x1)/2-x0)/(x1-x0)
        j=np.arccos(1-S/2)*100/np.pi
        assert abs(j-round(j))<.002
        marks.append((round(j),((b.y0+b.y1)/2-y0)*2/(y2-y0)))
    assert marks[0][0]==marks[1][0]
    out.append(f'{marks[0][0]},{marks[0][1]:.7f},{marks[1][1]:.7f}')
check('marks',out)
