"""Read only vector data markers and vertical error bars from arXiv:1311.2899v1, figures 2d, 3c, 4b."""
import csv, sys, hashlib
from pathlib import Path
import fitz

path = Path(sys.argv[1])
assert hashlib.sha256(path.read_bytes()).hexdigest() == 'd93981947c4d7992a0a54796f7019174050c656b62c5dd8f0bc0acf44d7f9db7'
doc = fitz.open(path)
assert len(doc) == 6
Path('data').mkdir(exist_ok=True)

def bar(ds, j, marker=None):
    r=ds[j]['rect']
    assert r.width < .002 and r.height > .05 and ds[j]['type']=='s'
    if marker is not None:
        m=ds[marker]['rect']
        assert len(ds[marker]['items'])==8
        assert abs((m.x0+m.x1)/2-r.x0)<.002
        assert abs((m.y0+m.y1-r.y0-r.y1)/2)<.002
    return r.x0,(r.y0+r.y1)/2,r.height/2

ds=doc[2].get_drawings()
x0,x1=[ds[k]['rect'].x0 for k in (576,586)]
y0=ds[591]['rect'].y0
dy=(y0-ds[593]['rect'].y0)/5
assert abs((x1+x0)/2-ds[581]['rect'].x0)<.002
assert abs(y0-10*dy-ds[594]['rect'].y0)<.002
with open("data/blok_weak.csv","w",newline="") as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['theta_deg','index','phi_deg','weak','bar','path_id'])
    for theta,b,n,m in [(5,261,25,389),(16,286,21,457),(45,307,32,543)]:
        table=[]
        for j in range(n):
            x,y,e=bar(ds,b+j,m+j)
            table.append((180*(x-x0)/(x1-x0),(y0-y)/dy,e/dy,b+j))
        for i,(phi,y,e,j) in enumerate(sorted(table)):
            w.writerow([theta,i+1,f'{phi:.6f}',f'{y:.7f}',f'{e:.7f}',j])

ds=doc[3].get_drawings()
sx=(ds[276]['rect'].x0-ds[260]['rect'].x0)/100
dy=2*(ds[278]['rect'].y0-ds[285]['rect'].y0)
with open("data/blok_readout.csv","w",newline="") as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['figure','channel','time_us','p','bar','path_id'])
    for name,b in [('conventional',12),('dynamic',22)]:
        for i,t in enumerate([0,4,6,8,10,15,25,50,75,100]):
            x,y,e=bar(ds,b+i)
            assert abs((x-ds[260]['rect'].x0)/sx-t)<.003
            w.writerow(['3c',name,t,f'{.5+(ds[278]["rect"].y0-y)/dy:.7f}',f'{e/dy:.7f}',b+i])
    ds=doc[4].get_drawings()
    x0,x1=[ds[k]['rect'].x0 for k in (302,300)]
    for name,b,m,axis in [('adaptive',201,243,302),('single',211,273,302),('fidelity',313,344,364)]:
        r=ds[axis]['rect']
        dy=r.height*(2 if axis==364 else 1)
        for i,t in enumerate([4,6,8,10,15,25,35,50,75,100]):
            x,y,e=bar(ds,b+i,m+i)
            assert abs(100*(x-x0)/(x1-x0)-t)<.003
            w.writerow(['4b',name,t,f'{1-(y-r.y0)/dy:.7f}',f'{e/dy:.7f}',b+i])
print('Blok et al. 78 conditional estimates, 20 coherence markers, 30 adaptive protocol markers')
