"""Extract markers and the separate illustrative line on slide 34. Use original JPEG."""
from pathlib import Path
from hashlib import sha256
from io import BytesIO
import csv,sys
import fitz
import numpy as np
from PIL import Image

path=Path(sys.argv[1])
assert sha256(path.read_bytes()).hexdigest()=='da5414e64339bf6faa9a0d1b9e67cae16f1c69ccb61a21ef93586cc54a2a8b87'
doc=fitz.open(path)
xref=[x[0] for x in doc[33].get_images() if x[2:4]==(511,340)]
assert xref==[742]
rgb=np.array(Image.open(BytesIO(doc.extract_image(xref[0])['image'])),dtype=float)
r,g,b=rgb.transpose(2,0,1)
score=r-np.maximum(g,b)
x0=50.;sx=143.7;y0=294.;sy=284.5
centers=[79,194,337,409,481]
with Path('data/slide.csv').open('w',newline='') as stream:
    out=csv.writer(stream,lineterminator='\n')
    out.writerow(['part','threshold','index','x_px','y_px','time_s','retrieval'])
    def report(part,c,i,x,y):
        out.writerow([part,c,i,*[f'{value:.10f}' for value in [x,y,(x-x0)/sx,(y0-y)/sy]]])
    for c in [120,150,180]:
        for i,j in enumerate(centers,1):
            yy,xx=np.where(score[:,j-3:j+4]>c)
            assert 5<=len(xx)<=35 and np.ptp(yy)<=8
            report('marker',c,i,j-3+xx.mean(),yy.mean())
    n=0
    for j in range(53,510):
        if any(abs(j-i)<=5 for i in centers):continue
        w=score[45:294,j]
        if w.max()<35:continue
        z=np.flatnonzero(w>=w.max()*.5)
        n+=1
        report('line',0,n,j,45+np.average(z,weights=w[z]))
    assert n==402
print('Dreissen MITP 2022 slide 34: 5 points at each of 3 thresholds and 402 pixels along the line')
