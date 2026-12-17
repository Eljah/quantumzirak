"""Check the tabulated vector coordinates against Kiehl et al., 2310.11017v3.
Use python checks/head_import.py PATH_TO_PDF from the module root."""
import hashlib
import sys
from pathlib import Path
import fitz
import numpy as np

src = Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest() == "51a223e3aa81a1745dfc4713b6ba3253155b7c291a1c52c90a65c657179344fc"
doc = fitz.open(src)
pages = {k:doc[k-1].get_drawings() for k in (4,7,21,22)}

def scale(page, ticks, axis, start, step):
    vals = np.array([page[i]["rect"][axis] for i in ticks])
    target = start + np.arange(len(ticks))*step
    fun = np.poly1d(np.polyfit(vals, target, 1))
    assert max(abs(fun(vals) - target)) < .004
    return fun

def bars(page, start, deg, nt):
    pts = []
    for j in range(start, start+28, 2):
        a,b = [page[k]["rect"] for k in (j,j+1)]
        assert a.x0 == b.x0 and a.width == b.width == 0 and abs(a.y0-b.y1)<.0001
        pts.append((deg(a.x0), nt(a.y0), (nt(b.y0)-nt(a.y1))/2))
    return np.array(sorted(pts))

p=pages[4]
series = {"Ramsey":bars(p,6931,scale(p,[7036,7039,7043,7047,7051,7056],0,0,30),
                         scale(p,[7062,7069,7076,7082,7088,7094,7100,7106],1,-2,1))}
p=pages[7]
for label,offset in (("a",0),("c",456)):
    deg=scale(p,range(offset+394,offset+401),0,0,30)
    nt=scale(p,range(offset+403,offset+439,5),1,-2,1)
    for mpe in (1,2,3):
        series[f"Rabi_{label}{mpe}"]=bars(p,offset+1+28*(mpe-1),deg,nt)
p=pages[21]
series["Rabi_model_diff"]=bars(p,1,scale(p,range(116,123),0,0,30),
                               scale(p,range(125,180,9),1,-4,0.5))
p=pages[22]
deg=scale(p,[11,15,19,23,27,32,37],0,20,20)
nt=scale(p,[44,50,56,62,67,72],1,-6,2)
for j in range(1,6):
    segments=p[j]["items"]
    points=[segments[0][1]]+[s[2] for s in segments]
    assert len(points)==14 and abs(p[j]["stroke_opacity"]-.2*j)<0.005
    series[f"sim_psi_minus_{18-2*j}"]=np.array([(deg(x),nt(y),np.nan) for x,y in points])

reference=series["Ramsey"][:,0]
lines=["series,beta_deg,difference_nT,halfbar_nT"]
for s,rows in series.items():
    assert max(abs(rows[:,0]-reference))<0.006
    for x,y,e in rows:
        lines.append(f"{s},{x:.4f},{y:.5f},"+("" if np.isnan(e) else f"{e:.5f}"))
out = Path("data/head_vectors.csv")
raw = "\n".join(lines)+"\n"
if "--write" in sys.argv:
    out.write_text(raw,encoding="ascii")
else:
    # Allow for minor rounding changes across PyMuPDF versions.
    ref=out.read_text().splitlines()
    assert len(ref)==len(lines) and ref[0]==lines[0]
    for row,expected in zip(lines[1:],ref[1:]):
        a,b=row.split(","),expected.split(",")
        assert a[0]==b[0]
        for i,eps in enumerate((.0003,.00003,.00003),1):
            if a[i] or b[i]:
                assert abs(float(a[i])-float(b[i]))<=eps
print("Verified 112 measurements and 70 simulations from figures 3, 7, 24, 26.")
