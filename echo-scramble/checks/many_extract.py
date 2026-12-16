"""From module/ run python checks/many_extract.py path/to/PDFdir.
Files 1902.06628.pdf and 2112.00607.pdf from arXiv. Requires PyMuPDF,
numpy, scipy, Pillow. First panel manually transcribed at native resolution.
Second panel dark/blue disk matched filter, no extraction from fit curves."""
from pathlib import Path
import hashlib,sys,io
import fitz
from PIL import Image
import numpy as np
from scipy import ndimage as nd, signal
def load(key,digest,xref):
    src=Path(sys.argv[1],key+'.pdf').read_bytes()
    assert hashlib.sha256(src).hexdigest()==digest
    with fitz.open(stream=src,filetype='pdf') as pdf:
        im=Image.open(io.BytesIO(pdf.extract_image(xref)['image']))
        return np.asarray(im.convert("RGB"))
a=load('1902.06628','b03e55b573859a41f21547b0c327fa36b147a49c105e3085fd33d5c588534b4f',289)
b=load('2112.00607','f86f98f6a8e710a7f2f19c3cfa3ba8b8503cc8ad113e4044d65f68658c9f85e1',319)
assert a.shape==(1599,2927,3) and b.shape==(3039,4024,3)
# Origin upper left, x positive right, y positive down. 2019 Fig 5 inset
# x=0,.25 at 1788,2703.5 and y=.1,.25 at 1193,841.
pts={'8P':[(2085,1030),(2100,1019),(2149,997),(2216,964),(2312,977),(2464,840),(2739,669)],
     '16P':[(1969,1084),(1996,1088),(2035,1079),(2091,1057),(2179,1034),(2337,964),(2714,761)]}
for group,marks in pts.items():
    for u,v in marks:
        assert tuple(a[v,u])==((0,0,255) if group=='8P' else (85,176,149))
# 2021 Fig 6 x=0,1 at 507.5,3775.5; y=0,1 at 2647.5,121.5.
r,g,bl=b.transpose(2,0,1)
i,j=np.mgrid[-34:35,-34:35]
z=np.hypot(i,j)
kernel=((z<=26)*1.-(z>26)*.8).astype('f')
for name,c in [('S1',(r<70)&(g<70)&(bl>120)),('S2',(r<50)&(g<50)&(bl<50))]:
    score=signal.fftconvolve(c.astype('f'),kernel,mode='same')
    centers=np.argwhere((score==nd.maximum_filter(score,39))&(score>650))
    pts[name]=sorted((int(u),int(v)) for v,u in centers if 520<u<3740 and v<2480 and (u>1850 or v>1350))
    assert len(pts[name])==9
out=['series,u_px,v_px,x,y']
for name,marks in pts.items():
    for u,v in marks:
        if name.endswith('P'):
            x,y=(u-1788)/3662,.1+(1193-v)/2347
        else:
            x,y=(u-507.5)/3268,(2647.5-v)/2526
        out.append(f'{name},{u},{v},{x:.9f},{y:.9f}')
Path('data/many_points.csv').write_text('\n'.join(out)+'\n')
# Fig 8. Solid connectors pass through 8P symbol centers. Hollow symbols (16P)
# interrupt the line, so take midpoints of adjacent ends surrounding each gap.
with fitz.open(Path(sys.argv[1],'1902.06628.pdf')) as pdf:
    drawings=pdf[7].get_drawings()
rows=['series,delta,scaled_ms,normalized_echo']
for label,ids in [('8P',[603,644,662,691,713,750]),('16P',[771,773,775,777,779,781])]:
    for delta,k in zip([.2,.25,.3,.35,.4,.42],ids):
        segs=drawings[k]['items']
        assert all(s[0]=='l' for s in segs)
        for s,t in zip(segs[::-1],segs[-2::-1]):
            u,v=(s[1]+t[2])*.5
            assert abs(s[1]-t[2])<4
            x=(u-363.101)*.7/(578.768-363.101)
            y=(341.892-v)/(341.892-181.915)
            if 0<x<.7:rows.append(f'{label},{delta:.2f},{x:.8f},{y:.8f}')
Path('data/many_signal.csv').write_text('\n'.join(rows)+'\n')
