"""Run from the module root with paths to arXiv 2402.03208v1 and 2405.04642v3 in that order."""
import csv,sys,io,hashlib
from pathlib import Path
import fitz
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
def source(path,digest):
    b=Path(path).read_bytes()
    assert hashlib.sha256(b).hexdigest()==digest
    return fitz.open(stream=b,filetype='pdf')
def save(key,fields,rows):
    with open('data/cosmic_'+key+'.csv','w',newline='') as o:
        c=csv.writer(o,lineterminator='\n')
        c.writerow(fields.split())
        c.writerows(rows)
h=source(sys.argv[1],'448bc97332fb8f96180d28bdc70b17e0864a65d71797779e6f3cf0b13a954d59')
b=source(sys.argv[2],'01047e4a965bb275480870f0b6c4360034936106680b25777780c837c5a64eec')
def drawing(i):return [a['rect'] for a in h[i-1].get_drawings()]
def v(x): return f'{x:.5f}'
r=drawing(6)
save('extent','qubits y0 y800 y_all y_tag y_count_error_top y_count_error_bottom',[
 [i+1,*map(v,[r[892].y0,r[906].y0,r[855+i].y0,r[845+i].y0,r[907+i].y0,r[907+i].y1])] for i in range(10)])
r=drawing(21)
save('timing','cycles y0 y100 y_dot',[[i-20,*map(v,[r[175].y0,r[180].y0,(r[187+i].y0+r[187+i].y1)/2])] for i in range(41)])
r=drawing(4)
save('audit','cycles y0 y200 y_dot',[[3*(i-20),*map(v,[r[1].y0,r[9].y0,(r[52+i].y0+r[52+i].y1)/2])] for i in range(41)])
# Bratrud v3, tables 1, 2 and S2. Rates in mHz, corrected for detection efficiency.
meta=[('open',23.949,[.42,.60,.52,.51],[.83,.79,.87,.74],[.27,.29,.03,.08,.05,.08]),
      ('closed',22.075,[.20,.19,.19,.16],[.83,.79,.87,.72],[.10,.04,.03,.04,.03,.04])]
save('shield','mode hours pair um rate_i rate_j efficiency_i efficiency_j reported_mHz upper_only',
     [[mode,hours,pair,dist,rate[int(pair[0])-1],rate[int(pair[1])-1],eff[int(pair[0])-1],eff[int(pair[1])-1],p,int(mode=='closed' and dist>3000)]
      for mode,hours,rate,eff,pairs in meta for pair,dist,p in zip(('12','34','13','14','23','24'),(640,340,3195,3330,3180,3240),pairs)])
# Fig. 2. Raster pixels, no interpolation. Dark spots are open-shield observations.
img=Image.open(io.BytesIO(b.extract_image(b[4].get_images()[0][0])['image']))
assert img.size==(5379,4034)
out=[]
# Include all six panels, bounding merged spots conservatively.
for key,x0,y0 in [('12',430,170),('13',430,1340),('23',1630,1340),('14',430,2520),('24',1630,2520),('34',2830,2520)]:
    a=np.asarray(img.crop((x0,y0,x0+1020,y0+1050)))
    labs,_=ndi.label(a.max(axis=2)<110)
    for ys,xs in ndi.find_objects(labs):
        w,h=xs.stop-xs.start,ys.stop-ys.start
        if min(w,h)<15 or max(w,h)>65: continue
        out.append([key,x0+xs.start,x0+xs.stop-1,y0+ys.start,y0+ys.stop-1])
assert [sum(a[0]==k for a in out) for k in ('13','23','14','24','34')]==[2,3,4,4,15]
save('spots','pair left right top bottom',out)
