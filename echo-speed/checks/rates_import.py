"""Digitize three graphs in Wang et al., US20250314721A1.
Usage from echo-speed: python checks/rates_import.py <path/to/20250314721.pdf> [<path/to/12517198.pdf>]
Second PDF is an optional check of the later publication of the same figures.
"""
import hashlib, sys
from pathlib import Path
import fitz
import numpy as np

documents = [fitz.open(p) for p in sys.argv[1:]]
assert len(documents) in (1,2)
for p in sys.argv[1:]:
    print(Path(p).name, hashlib.sha256(Path(p).read_bytes()).hexdigest())

# Coordinates in unscaled 1-bit rasters, relative to top left of each crop.
# Seed positions for printed markers and printed ticks are manual.
seed = {
    12: (10,1770,[205,441,678,914,1150],
         {'delay':[83,235,381,526,672]}),
    13: (11,675,[211,389,566,744,921,1099],
         {'Bx':[661,665,671,677,683,688], 'By':[142,146,151,152,157,165]}),
    14: (11,1780,[191,431,672,912,1153],
         {'Bx':[583,593,606,618,634], 'By':[92,94,104,117,129]}),
}
tick = {
    12: (133,716,[133,404,678,950,1224],[-100,-50,0,50,100],[116,249,383,516,649],[200,100,0,-100,-200]),
    13: (135,729,[135,273,409,546,682,820,956,1093,1229],range(8,25,2),[197,419,641],[15,10,5]),
    14: (110,700,[211,711,1212],[500,1000,1500],[155,365,575],[15,10,5]),
}
ticks=['fig,axis,pixel,value']
marks=['fig,channel,point,x_px,y_px,mid_y_px']
for f,(page,top,xs,ys) in seed.items():
    rasters=[doc[page+2*i].get_pixmap(colorspace=fitz.csGRAY,
             clip=fitz.Rect(650,top,1910,top+820)).samples for i,doc in enumerate(documents)]
    assert rasters[0]==rasters[-1]
    z=np.frombuffer(rasters[0],dtype='uint8').reshape(820,1260)<128
    for ch,yy in ys.items():
        for i,(x,y) in enumerate(zip(xs,yy)):
            k=10 if f==12 else 7
            yp,xp=np.nonzero(z[y-k:y+k+1,x-k:x+k+1])
            assert len(yp)>16
            xp+=x-k
            yp+=y-k
            marks.append(f'{f},{ch},{i+1},{xp.mean():.6f},{yp.mean():.6f},{(yp.max()+yp.min())/2:.3f}')
    x,y,ts,vs,us,ws=tick[f]
    for a,profile,loc,vals in [('x',z[y+3:y+20,:].sum(axis=0),ts,vs),
                               ('y',z[:,x-19:x-2].sum(axis=1),us,ws)]:
        for j,value in zip(loc,vals):
            pos=np.arange(j-3,j+4)
            px=np.average(pos,weights=profile[pos])
            ticks.append(f'{f},{a},{px:.6f},{value}')
for label,rows in [('marks',marks),('ticks',ticks)]:
    path=Path(f'data/rates_{label}.csv')
    s='\n'.join(rows)+'\n'
    if path.exists():
        assert path.read_text()==s
    else:
        path.write_text(s)
    print(f'{len(rows)-1} entries in {path}')
