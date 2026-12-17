"""From the module directory run python checks/minev_import.py ar.pdf. Requires PyMuPDF."""
from pathlib import Path
import csv, sys, hashlib, math
import fitz

raw = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='7ed620405286a17a42fd60915099c8ab460e3171678eec1481d414a5dc71c619'
pdf = fitz.open(stream=raw, filetype='pdf')
# In v3 some objects have unrelated invalid color space metadata on p.5.
# The marker geometry is available. Check the expected lengths, shapes, colors and ordering.
fitz.TOOLS.mupdf_display_errors(False)
p3,p4,ex4 = [pdf[i-1].get_drawings() for i in [4,5,11]]
assert [len(p) for p in (p3,p4,ex4)] == [466,458,163]

def series(page, start, n, x0, x1, xmax, y0, y1, shape, fill):
    ans=[]
    for mark in page[start:start+n]:
        assert mark['type']==shape and len(mark['items'])==8
        r=mark['rect']
        assert 2.2 < r.width < 2.7 and abs(r.width-r.height)<.02
        assert (tuple(round(c,2) for c in mark['fill']) if mark['fill'] else None)==fill
        x=(r.x0+r.x1)/2
        y=(r.y0+r.y1)/2
        ans.append(((x-x0)*xmax/(x1-x0),(y-y0)/(y1-y0)))
    return ans

def horizontal(p,idx):
    b=p[idx]['rect']
    assert b.height<.001
    return b.x0,b.x1,b.y0

def times(page,i,n,frame,bottom,start,color):
    x0,x1,top=horizontal(page,frame)
    y0=horizontal(page,frame+2)[2]
    arr=series(page,i,n,x0,x1,bottom,y0,top,'fs',color)
    out={}
    for j,(t,y) in enumerate(arr):
        us=round(t,2)
        assert abs(us-t)<.0001 and abs(us-start-.26*j)<1e-9
        if us<=bottom:
            out[us]= y if bottom==9 else 2*y-1
    return out

Path('data').mkdir(exist_ok=True)
purple=(.45,.27,.91)
red=(1.,0.,0.)
white=(1.,1.,1.)
with open('data/minev_time.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['drive','t_us','x','y','z','caught_g','reversed_g'])
    for mode,i,frame,start,j,h,ng,nr in [('on',1,129,.9,197,258,34,34),('off',188,316,2.2,166,231,29,27)]:
        x,y,z=[times(p3,i+k,42,frame,12,start,color) for k,color in
               [(43,(1.,.67,0.)),(0,(.07,.48,.07)),(86,red)]]
        g=times(p4,j,ng,292,9,start,red if mode=='on' else white)
        r=times(p4,h,nr,292,9,start,purple if mode=='on' else white)
        assert g.keys()==r.keys() and len(g)==(32 if mode=='on' else 27)
        for t in g:
            w.writerow([mode,f'{t:.2f}']+[f'{a[t]:.7f}' for a in [x,y,z,g,r]])

with open('data/minev_phase.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['drive','timing','marker','phi_rad','g','d'])
    for mode,p in [('on',p4),('off',ex4)]:
        x0,x1,_=horizontal(p,127)
        lo,hi=(horizontal(p,i)[2] for i in [142,157])
        for timing,i,j in [('mid',96,64),('random',1,32)]:
            def phase(k,style,color):
                return series(p,k,31,x0,x1,2*math.pi,lo,hi,style,color)
            mid=timing=='mid'
            g=phase(i,'fs',purple if mid else (0.,0.,0.))
            d=phase(j,'fs' if mid else 's',(.87,.31,.60) if mid else None)
            for n,((phi,pg),(psi,pd)) in enumerate(zip(g,d),1):
                assert abs(phi-psi)<.0001 and 0<phi<2*math.pi
                w.writerow([mode,timing,n,f'{phi:.7f}',f'{.2+.6*pg:.7f}',f'{.2+.6*pd:.7f}'])
print('Minev v3: 59 common visible durations and 4 phase scans of 31 marker pairs')
