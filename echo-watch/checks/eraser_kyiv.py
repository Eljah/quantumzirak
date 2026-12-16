"""Extract the centre of orange experimental markers from Chen et al. figures 10–13.
Run from module with PyMuPDF 1.26.6 and NumPy: python checks/eraser_kyiv.py 2409.08053.pdf
"""
from pathlib import Path
from hashlib import sha256
import fitz, numpy as np, sys
pdf=Path(sys.argv[1]).read_bytes()
if sha256(pdf).hexdigest()!='c3293f4509bb2035c6bc692e08f874c61b17f4ecfcd05bf3c43ea76140c840b8':
    raise SystemExit("Unexpected source hash, use arXiv v3")
doc=fitz.open(stream=pdf,filetype="pdf")
rows=['delay_dt,phi_when_activated,choice,subset,phase_index,p0,p0_marker']
for i in range(875,883):
    dt=[0,5000,25000,40000][(i-875)//2]
    phi='pi_2' if i%2==0 else 'pi_4'
    p=fitz.Pixmap(doc,i)
    if (p.width,p.height,p.n)!=(1200,1440,3):raise ValueError(i)
    rgb=np.frombuffer(p.samples,dtype='u1').reshape(p.height,p.width,3)
    mask=(rgb==[255,165,0]).all(axis=2)
    for choice in (0,1):
        for subset,top,bottom in [('both',155.5,462.5),('11',587.5,893.5),('01',1019.5,1325.5)]:
            for j in range(21):
                # Markers of the experimental p(0_s) are saturated orange.
                x=round(145.5+575.5*choice+22.35*j)
                low,high=int(top)-3,int(bottom)+5
                n=mask[low:high,x-8:x+9].sum(1)
                idx=np.flatnonzero(n)
                a,b=idx[0],idx[-1]
                marker=np.flatnonzero((n>=5)&(np.arange(len(n))>a+2)&(np.arange(len(n))<b-2))
                y=(a+b)/2+low
                ym=(marker[0]+marker[-1])/2+low if len(marker) else np.nan
                if not (np.isfinite(ym) and abs(ym-y)<=1 and n[a:a+2].max()>=8 and n[b-1:b+1].max()>=8):
                    raise ValueError((i,choice,subset,j,y,ym,n[a:b+1]))
                p0,pm=[(bottom-q)/(bottom-top) for q in (y,ym)]
                rows.append(f'{dt},{phi},{choice},{subset},{j},{p0:.7f},{pm:.7f}')
Path('data/eraser_kyiv.csv').write_bytes(('\n'.join(rows)+'\n').encode('ascii'))
