"""Extract 10 plotted values and bar endpoints from Yeh (2024), Fig. 5.11(b).
Use python checks/allan_import.py PhD_thesis_YEH.pdf in the module root.
The PDF uses external graphics state 'gs0' in some paths. No rendering needed.
"""
import hashlib
import math
from pathlib import Path
import sys
import fitz

source = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(source).hexdigest() == "e329f4748aac3437f7ed3b765a685955db29ff1a4f3f09ac7e0b1c963569ed32"
fitz.TOOLS.mupdf_display_errors(False)
pdf = fitz.open(stream=source, filetype="pdf")
page = pdf[61]  # printed 54
paths = page.get_drawings()
# Major black ticks are labelled 1,10,100,1000 s and 10^-5,10^-4.
ticks = [d["rect"] for d in paths if d["color"] == (0, 0, 0) and d["rect"].x0 > 340]
xt = sorted(r.x0 for r in ticks if r.width < .01 and 1.4 < r.height < 1.45)
yt = sorted((r.y0 for r in ticks if r.height < .01 and 1.4 < r.width < 1.45), reverse=True)
assert len(xt) == 4 and len(yt) == 2
assert max(abs((x-xt[0])/(xt[3]-xt[0])*3-i) for i,x in enumerate(xt)) < .0001
def adev(y):
    return 10**(-5+(y-yt[0])/(yt[1]-yt[0]))
blue = (0.0, 0.0, 1.0)
vertical = [d["rect"] for d in paths if d["color"] == blue and d["rect"].width < .01 and d["rect"].x0 > 340]
dots = sorted((d["rect"] for d in paths if d["fill"] == blue and d["rect"].x0 > 340),key=lambda r:r.x0)
assert len(dots) == 10 and len(vertical) == 20
rows = ["tau_s,adev,bar_low,bar_high"]
for i,point in enumerate(dots):
    x,y = (point.x0+point.x1)/2, (point.y0+point.y1)/2
    parts = [r for r in vertical if abs(r.x0-x)<.01]
    assert len(parts)==2
    ends=sorted(v for r in parts for v in (r.y0,r.y1))
    assert max(abs(ends[j]-y) for j in (1,2)) < .01
    t=10**(3*(x-xt[0])/(xt[3]-xt[0]))
    assert abs(math.log2(t)-i) < .0004
    # Average shared endpoint of the upper and lower strokes for the marker.
    center=adev((ends[1]+ends[2])/2)
    rows.append(f"{2**i},{center:.5e},{adev(ends[3]):.5e},{adev(ends[0]):.5e}")
Path("data/allan.csv").write_bytes(("\n".join(rows)+"\n").encode())
