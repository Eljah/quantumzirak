"""Rebuild the two input tables from Mi et al., arXiv 2101.08870v1.
Use: python checks/otoc_extract.py /path/to/mi.pdf /tmp/out
Requires PyMuPDF, NumPy and SciPy. Coordinates are zero-based pixel centres.
"""
import hashlib
from pathlib import Path
import sys
import fitz
import numpy as np
from scipy.signal import fftconvolve

pdf = Path(sys.argv[1])
assert hashlib.sha256(pdf.read_bytes()).hexdigest() == "bf170a5790674b1f44c80699473aed13065890380c6d70e52f9dcc206c4101e8"
doc = fitz.open(pdf)
dst = Path(sys.argv[2])
dst.mkdir(exist_ok=True, parents=True)

def mask(ref):
    px = fitz.Pixmap(doc, ref)
    v = np.frombuffer(px.samples, dtype=np.uint8).reshape(px.height, px.width, px.n).astype(int)
    if px.n == 1:  # alpha masks of the square markers
        area = v[:,:,0] > 128
        area[:38] = False
        area[220:] = False
        return area
    return (v[:,:,0] > 140) & (v[:,:,0] - v[:,:,1] > 50)

def centres(ref):
    axis = np.arange(-13,14)
    x,y = np.meshgrid(axis,axis)
    radius = np.hypot(x,y) if ref == 1260 else np.maximum(abs(x),abs(y))
    kernel = np.where(radius <= 8.6,1.,np.where(radius <= 11.75,-.65,0.))
    score = fftconvolve(mask(ref),kernel,mode="same")
    cols = np.rint(46.5+7.92*np.arange(100)).astype(int)
    return score[:,cols].argmax(axis=0)

with (dst / "otoc_s13b.csv").open("w") as out:
    print("i,y0_px,y1_px,y2_px",file=out)
    for i,pts in enumerate(zip(*map(centres,(1271,1270,1260)))):
        print(i,*pts,sep=",",file=out)

# Manual marker centres from each figure. The SNR
# coordinate is from the lower row, an independent axis calibration.
rows = [
    ("4B",208,64,330,293.5,341.5,147.5,597),
    ("4B",251,40,567,356,339,217.5,530),
    ("S6B",208,24,381,260.5,287.5,250.5,504),
    ("S6B",251,24,523.5,264.5,312.5,218,470)
]
with (dst / "otoc_matched.csv").open("w") as out:
    print("panel,ns,nd,x_px,signal_px,error_px,snr_px,stat_px",file=out)
    for row in rows:
        print(*row,sep=",",file=out)
