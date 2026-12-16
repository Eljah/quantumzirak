"""Regenerate compact data. Run from module as python checks/optical_import.py cache
Requires PyMuPDF, NumPy and curl. Same detector bin averages used in all tests.
"""
import csv, hashlib, io, subprocess, sys, zipfile
from pathlib import Path
import fitz
import numpy as np
root=Path(sys.argv[1])
root.mkdir(exist_ok=True,parents=True)
def source(name,url,h):
    p=root/name
    if not p.exists():
        subprocess.run(['curl','-fsSL','--retry','2',url,'-o',str(p)],check=True)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    return p

f=source('1809.10742','https://arxiv.org/pdf/1809.10742',
         'dac3d7128555a7509bad8bbacab4d4f8064886a4010fef139631d5f343f5498a')
doc=fitz.open(str(f),filetype='pdf')
draw=doc[7].get_drawings()
# Axis ticks (labels read from p. 8, figure 2a).
ticks=[]
for path in draw:
    b=path['rect']
    if len(path['items'])!=1 or not path['color']:continue
    if abs(b.y0-331.023)<.01 and abs(b.y1-333.38)<.01 and 170<b.x0<340:
        ticks.append(('h',round((b.x0-133)/41)*1000,b.x0))
    if abs(b.x0-133.139)<.01 and abs(b.x1-135.565)<.01 and 228<b.y0<317:
        ticks.append(('mHz',round((273-b.y0)/20)*50,b.y0))
assert sorted(x[1] for x in ticks if x[0]=='h')==[1000,2000,3000,4000,5000]
assert sorted(x[1] for x in ticks if x[0]=='mHz')==[-100,-50,0,50,100]
def output(name,header,rows):
    with open('data/optical_'+name+'.csv','w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(header.split(','))
        w.writerows(rows)
output('ticks','axis,value,coordinate_pt',[(a,b,'%.8f'%c) for a,b,c in ticks])
pts=[]
for n,path in enumerate(draw):
    if path['fill'] is None or not np.allclose(path['fill'],[0,0,2/3],rtol=1e-5):continue
    if len(path['items'])!=8 or not all(it[0]=='c' for it in path['items']):continue
    b=path['rect']
    assert 1.29<b.width<1.32 and 1.29<b.height<1.32
    pts.append([n,'%.8f'%((b.x0+b.x1)/2),'%.8f'%((b.y0+b.y1)/2)])
assert len(pts)==2426 and np.min(np.diff([float(p[1]) for p in pts]))>0
output('bins','path,x_pt,y_pt',pts)

# Secondary window calculation uses timestamps only. Neither traces nor re-sampled data are distributed.
f=source('ptb_file','https://oar.ptb.de/files/download/681c528953218de84f08e833',
         '58cfad17eb015df9a4097b3df33ff9ed3ad1f6d32a839cc80e68710703458a17')
rows=[]
for year in [2015,2017]:
    with zipfile.ZipFile(f) as z, z.open('instability_yb_sr_%d.csv'%year) as data:
        header=data.readline().decode().strip()
        t=np.loadtxt(data,usecols=0)/3600
    assert np.all(np.diff(t)>0)
    cols=[np.ones_like(t),t/5000]
    for p in [24,12,86164.0905/3600,86164.0905/7200]:
        arg=2*np.pi*t/p
        cols.extend([np.cos(arg),np.sin(arg)])
    X=np.array(cols)
    for i,row in enumerate(X@X.T):
        rows.append([year,t.size,'%.11f'%t.min(),'%.11f'%t.max(),i]+['%.14g'%a for a in row])
output('window','year,n,t0_hour,t1_hour,row,'+','.join('g%d'%i for i in range(10)),rows)
print('Ticks and 2426 vector markers checked. Computed clock-window design moments for 2015 and 2017.')
