"""Recreate data/reverse_*.csv from vector graphics, PyMuPDF 1.26.6.
python checks/reverse_import.py /path/to/1307.7754.pdf /path/to/0903.3077.pdf
"""
import sys, csv, hashlib
from pathlib import Path
import fitz

def drawing(path, sha, page):
    if hashlib.sha256(Path(path).read_bytes()).hexdigest()!=sha:
        raise ValueError("Unexpected article version: " + path)
    with fitz.open(path) as doc:
        return doc[page-1].get_drawings()

def readion(path):
    paths=drawing(path,"172595a2fcd63d5bfa76240c6ab345ab6039d155971d0f7e2d4ae4d1baad33bb",4)
    # Detect each panel by its x axis. Read the long y ticks and
    # the horizontal bars whose height gives the measured log10(1-F).
    axes=[v["rect"] for v in paths if v['type']=='s' and 97<v['rect'].width<99 and
          310<v['rect'].y0<312 and v['rect'].height<.001]
    assert len(axes)==4
    for label,axis in zip(['zero','plusX','minusY','one'],sorted(axes,key=lambda q:q.x0)):
        bars=[v['rect'] for v in paths if v['type']=='s' and len(v["items"])==1
              and axis.x0-.01<v['rect'].x0<axis.x1 and 235<v['rect'].y0<312 and v['rect'].height<.001]
        ticks=sorted(t.y0 for t in bars if 4.85<t.width<4.92)
        assert len(ticks)==5
        def eps(y):
            return 10**(-4*(y-ticks[0])/(ticks[4]-ticks[0]))
        measures=sorted((r for r in bars if .8<r.width<3.9 and r.x0>axis.x0+6 and
                  abs(r.width-3.663)>.01),key=lambda q:q.x0)
        assert len(measures)==9
        for j,r in enumerate(measures):
            center=(r.x0+r.x1)/2
            caps=[v for v in bars if abs((v.x0+v.x1)/2-center)<.08 and abs(v.width-3.663)<.01]
            assert len(caps)==(1 if label=='one' and j==0 else 2)
            p=(center-axis.x0)/axis.width
            loP=(r.x0-axis.x0)/axis.width
            hiP=(r.x1-axis.x0)/axis.width
            lo=eps(max(c.y0 for c in caps)) if len(caps)==2 else ''
            hi=eps(min(c.y0 for c in caps))
            yield [label,j+1,p,loP,hiP,eps(r.y0),lo,hi]

def readphoton(path):
    paths=drawing(path,"c6a7a066cd27288d7defd9e796184f7191b42d82458fccb3f17777e2e579c597",3)
    region=[q for q in paths if 360<q['rect'].x0 and 171<q['rect'].y0<240]
    black=[q['rect'] for q in region if q['type']=='s' and q['color']==(0.,0.,0.)]
    xt=sorted(r.x0 for r in black if r.y0<175 and 3<r.height<3.2)
    yt=sorted(r.y0 for r in black if r.x0<370 and 3<r.width<3.2)
    assert len(xt)==7 and len(yt)==5
    dots=sorted([q['rect'] for q in region if q['type']=='f' and len(q['items'])==4 and
                 3.4<q['rect'].width<3.6 and 3.4<q['rect'].height<3.6],key=lambda q:q.x0)
    assert len(dots)==6
    for j,dot in enumerate(dots):
        x=(dot.x0+dot.x1)/2
        y=(dot.y0+dot.y1)/2
        p=.4+.6*(x-xt[0])/(xt[-1]-xt[0])
        f=1-.4*(y-yt[0])/(yt[-1]-yt[0])
        yield [j+1,p,f]

def write_csv(name,header,rows):
    with open("data/reverse_"+name+".csv","w",newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(header.split(","))
        for row in rows:
            out.writerow([f"{s:.6f}" if isinstance(s,float) else s for s in row])

if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3: raise SystemExit(__doc__)
    write_csv("ion","state,index,p,p_low,p_high,infidelity,infid_low,infid_high",readion(sys.argv[1]))
    write_csv("photon","index,p,process_fidelity",readphoton(sys.argv[2]))
