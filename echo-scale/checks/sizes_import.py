"""Agrawal et al., arXiv:2311.00058v1. Run from the module with path to PDF."""
import fitz, csv, hashlib, sys
from pathlib import Path
p = Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest()=='d1af488df5f6aeb603d141f1101e4c12b717c775039f5723d013d6252f168430'
doc=fitz.open(p)
art=doc[3]
g=art.get_drawings()
# Bottom of Fig. 2b. The markers encode inferred sample counts on a logarithmic axis.
lo,mid,high=(g[i]['rect'].y0 for i in (24,28,32))
assert abs((lo+high)/2-mid)<.001
x10,x15=(g[i]['rect'].x0 for i in (3,6))
with open('data/sizes_training.csv','w',newline='') as f:
    out=csv.writer(f,lineterminator='\n')
    out.writerow(['target','L','x_pt','y_pt','y_1e3','y_1e9'])
    for start,target,edges in [(53,'1e-3',5),(60,'1e-4',1),(67,'1e-5',3),(74,'SM',8)]:
        for i in range(7):
            mark=g[start+i]
            assert len(mark['items'])==edges
            r=mark['rect']
            x=(r.x0+r.x1)/2
            # Matplotlib pentagon has its bottom edge above the lower edge of its circumscribed circle.
            y=(r.y0+r.y1)/2 if edges!=5 else r.y0+(g[60]['rect'].width/2)
            L=6+2*i
            assert abs((x-x10)/(x15-x10)*5+10-L)<.001
            out.writerow([target,L,*(round(t,6) for t in [x,y,lo,high])])
# Hardware points: rightmost cloudy cluster in Fig. 2a, accuracy and not credence.
# Keep an envelope over ALL method and size markers, as individual colors overlap.
img,mask=fitz.Pixmap(doc,219),fitz.Pixmap(doc,234)
assert (img.width,img.height,img.n)==(568,496,3)
ticks=[y for y in range(242,455) if mask.pixel(57,y)[0]>40]
assert ticks==[253,290,327,364,402,439]
def colored(rgb):return rgb[2]-rgb[0]>65
ink=[y for y in range(245,450) if any(colored(img.pixel(x,y)) for x in range(549,555))]
assert min(ink)==252 and max(ink)==281
# Table I. Guard against inadvertent change of source.
table=doc[7].get_text()
with open('data/sizes_ions.csv','w',newline='') as f:
    out=csv.writer(f,lineterminator='\n')
    out.writerow(['L','gamma','discard_pct','tick_100','tick_50','last_ink_y'])
    for L,pct in [(6,14.5),(10,38.7),(14,66.5)]:
        assert str(pct)+'%' in table
        out.writerow([L,.71,pct,ticks[0],ticks[-1],max(ink)])
# Top 2b: actual grid of simulated training runs, separate from extrapolated minima.
seen={}
for i in range(140,345):
    mark=g[i]
    if mark['type'] not in ('f','fs'):continue
    x,y=mark['items'][0][1]
    r=mark['rect']
    n=len(mark['items'])
    width={8:64,3:(128 if y>r.y0+1 else 256),10:512}[n]
    levels=[g[j]['fill'] for j in range(140,190,10)]
    l=10+2*levels.index(mark['fill'])
    j=round((x-g[346]['rect'].x0)/(g[357]['rect'].x0-g[346]['rect'].x0))
    assert abs((x-g[346]['rect'].x0)/(g[357]['rect'].x0-g[346]['rect'].x0)-j)<.001
    assert abs(g[359]['rect'].x0-g[346]['rect'].x0-2*(g[357]['rect'].x0-g[346]['rect'].x0))<.001
    key=(l,width,int(10000*2**j))
    point=(r.y0+r.y1)/2 if n!=10 else r.y0+g[140]['rect'].height/2
    if key in seen:assert seen[key]==point and i in (190,192,194,196,198)
    seen[key]=point
assert len(seen)==100
with open('data/sizes_grid.csv','w',newline='') as f:
    out=csv.writer(f,lineterminator='\n')
    out.writerow(['L','hidden','budget','y_pt','y_1e4_neg','y_1e3_neg'])
    for key,point in sorted(seen.items()):
        out.writerow([*key,round(point,6),round(g[373]['rect'].y0,6),round(g[378]['rect'].y0,6)])
