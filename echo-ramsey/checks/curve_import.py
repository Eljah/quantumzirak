"""Digitize the two theory curves of Dreissen et al. Supp. Fig. S1.
Usage from echo-ramsey: python checks/curve_import.py sup.pdf [arxiv.pdf]
"""
import csv, hashlib, sys
from pathlib import Path
import fitz
import numpy as np

def extract(path,digest,page):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==digest
    pdf=fitz.open(path)
    g=pdf[page-1].get_drawings()
    result=[]
    for side,offset,n in [('p',0,434),('d',108,355)]:
        # Six large x ticks and four horizontal grid lines in each panel.
        starts=[g[offset+14+5*i]['rect'] for i in range(6)]
        assert all(t.height>2 and t.width==0 for t in starts)
        xx=[t.x0 for t in starts]
        yy=[g[offset+j]['rect'].y0 for j in range(4,8)]
        kappa=np.poly1d(np.polyfit(xx,np.arange(6)*.1,1))
        levels=[.2,.4,.6,.8] if side=='p' else [-4,-2,0,2]
        ordinate=np.poly1d(np.polyfit(yy,levels,1))
        assert abs(kappa(xx)-np.arange(6)*.1).max()<1e-5
        assert abs(ordinate(yy)-levels).max()<.00016
        assert abs(kappa(g[offset+9]['rect'].x0)-.13)<1e-5
        lines=g[offset+8]['items']
        assert len(lines)==n-1 and all(op=='l' for op,_,_ in lines)
        assert all(b==c for (_,a,b),(_,c,d) in zip(lines,lines[1:]))
        x,y=np.array([lines[0][1]]+[b for _,_,b in lines]).T
        assert (np.diff(x)>0).all()
        for i,(u,v) in enumerate(zip(x,y)):
            result.append([side,i,u,v,kappa(u),ordinate(v)])
    return result

rows=extract(sys.argv[1],'2e0b2030e884efee9cf28c3daac6591289e428633bb99f5c2a1f5f1adb0d82ac',3)
if len(sys.argv)>2:
    preprint=extract(sys.argv[2],'b632357ef9735a494456a08b8b9c5f4bbb48718455025f80fb2af9d4c8495eac',11)
    diff=np.asarray([np.subtract(a[-2:],b[-2:]) for a,b in zip(rows,preprint,strict=True)])
    print('Max. arXiv vs supplement calibration difference:',np.max(np.abs(diff),axis=0))
    assert np.max(np.abs(diff))<1e-5
with open('data/curve_graph.csv','w',newline='') as f:
    out=csv.writer(f,lineterminator='\n')
    out.writerow(['panel','vertex','x_pt','y_pt','kappa_rad_s','ordinate'])
    for side,i,*vals in rows:out.writerow([side,i,*[f'{z:.10f}' for z in vals]])
print('Fig. S1:',len(rows),'vertices')
