"""Import *published figures*, not raw measurements. Run inside the module with a cache directory argument."""
import csv,hashlib,sys,subprocess
from pathlib import Path
import fitz
import numpy as np

def source(file,identifier,sha):
    p=Path(sys.argv[1])/file
    p.parent.mkdir(exist_ok=True,parents=True)
    if not p.exists():
        subprocess.run(['curl','-fsSL','https://arxiv.org/pdf/'+identifier,'-o',str(p)],check=True)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha, 'Check PDF version, hash and layout'
    return fitz.open(p)

def zhang():
    d=source('c.pdf','2204.05071','a4b3acdc2bc25f7894e243b9cb3a985674beee439a4dbda9d9fd294c6efb0627')
    page=d[3]
    pm=fitz.Pixmap(d,page.get_images()[0][0])
    pixels=np.frombuffer(pm.samples,dtype=np.uint8).reshape(pm.height,pm.width,-1)[:,6,:].astype(float)/255
    colors=[]
    for x in pixels[::-1]:
        if not colors or any(x!=colors[-1]):colors.append(x)
    assert len(colors)==64
    colors=np.array(colors)
    dr=page.get_drawings()
    frames=[dr[i]['rect'] for i in (2,4865,9702,14491)]
    a=np.zeros((4,12,160),int)
    counts=np.zeros_like(a)
    for r in dr:
        v=r['rect']
        if not (r['fill'] and abs(v.width-1.033)<.02 and abs(v.height-4.13)<.02):continue
        i=2*int(v.x0>300)+int(v.y0>120)
        b=frames[i]
        row=12*(v.y0-b.y0)/b.height
        col=160*(v.x0-b.x0)/b.width
        j,k=round(row),round(col)
        assert abs(row-j)<.01 and abs(col-k)<.01 and 0<=k<160 and 0<=j<12
        diff=np.linalg.norm(colors-r['fill'],axis=1)
        l=int(diff.argmin())+1
        assert diff.min()<.008 and np.partition(diff,1)[1]>.008
        assert a[i,j,k] in [0,l]
        a[i,j,k]=l
        counts[i,j,k]+=1
    assert np.all((counts==1)|(counts==2)) and (counts==2).sum()==2881
    with open('data/spin_spectra.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['panel','angle_center_deg']+[f'color_{k}' for k in range(160)])
        for i,arr in enumerate(a):
            for j,x in enumerate(arr):w.writerow(['abcd'[i],55-10*j,*x])

def wang():
    d=source('e.pdf','2609.04847','10ad83e44e7aa16775076e2d55b7f3eaea4bb5268844e33862c373cbfee7b3c0')
    dr=d[6].get_drawings()
    frame=dr[29]['rect']
    with open('data/spin_heading.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['phi_deg','theta_deg','path','x_pt','y_pt','field_nT'])
        for phi,ids in zip((0,60,90),(range(30,80,2),range(80,105),range(105,155,2))):
            for k,i in enumerate(ids):
                shape=dr[i]
                v=shape['rect']
                x=(v.x0+v.x1)/2
                y=(v.y0+v.y1)/2
                if phi==60:y+=v.height/6 # triangle centroid
                assert abs((x-frame.x0)*360/frame.width-15*k)<.01 and shape['fill']
                w.writerow([phi,k*15,i,f'{x:.6f}',f'{y:.6f}',f'{6-12*(y-frame.y0)/frame.height:.9f}'])

if __name__=='__main__':
    Path('data').mkdir(exist_ok=True)
    zhang()
    wang()
