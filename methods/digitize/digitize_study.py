import fitz, numpy as np, csv
from PIL import Image
from scipy.ndimage import label,find_objects
from pathlib import Path
folder=Path('echo-study/data')
a=fitz.open('docs/k06.pdf')[2].get_drawings()
with (folder/'spin_markers.csv').open('w') as f:
 print('x_free_pt,y_free_pt,x_mrev_pt,y_mrev_pt',file=f)
 for k in range(14):
  cs=[]
  for i in (517+2*k,489+2*k):
   x,y,x1,y1=a[i]['rect']
   assert a[i]['type'] in ['f','fs'] and x1-x<2.6
   cs.extend([(x+x1)/2,(y+y1)/2])
  print(','.join('%.6f'%z for z in cs),file=f)
b=np.asarray(Image.open('docs/symi.jpeg')).astype(float)
r,g,bl=b.transpose(2,0,1)
for idx,mat in enumerate([(r>140)&(g<90)&(bl<90),(r<85)&(g<85)&(bl<85)]):
 m,k=label(mat)
 cc=[((sx.start+sx.stop-1)/2,(sy.start+sy.stop-1)/2) for sy,sx in find_objects(m) if 4<sx.stop-sx.start<40 and 4<sy.stop-sy.start<40]
 if idx==0:
  pts=sorted((x,y) for x,y in cc if not (y>500 and x<200))
  xx,ye=np.transpose(pts)
  with (folder/'otoc_markers.csv').open('w') as out:
   print('ND,x_px,y_px',file=out)
   N=np.array([0,1,2,4,8,12,16,20,24,28,32])
   for n,x,y in zip(N,xx,ye): print('%d,%.1f,%.1f'%(n,x,y),file=out)
 else:
  pts=sorted((x,y) for x,y in cc if y<590 and not (x==510 and y==357.5))
  with (folder/'otoc_dashes.csv').open('w') as out:
   print('x_px,y_px',file=out)
   for x,y in pts: print('%.1f,%.1f'%(x,y),file=out)
  xd,yd=np.transpose(pts)
  W=np.stack([np.interp(xd,xx,z) for z in np.eye(11)]).T
  ys=np.linalg.lstsq(W,yd,rcond=None)[0]
  z=lambda y:10**((65.5-y)/341)
  print('rmse',np.mean((yd-W@ys)**2)**.5)
  print(np.round(np.stack([N,xx,ye,ys,z(ye),z(ys),z(ye)/z(ys),2**(0.79*N)]).T,5))
a=fitz.open('docs/d21.pdf')[3].get_drawings()
with (folder/'echo_markers.csv').open('w') as f:
 print('perturbation,observable_0_f_1_K,x_pt,y_pt',file=f)
 for p,obs,start,count in [(0.0017,0,171,15),(.108,0,151,10),(.0017,1,44,15),(.108,1,14,15)]:
  R=[]
  for i in range(start,start+2*count,2):
   x,y,x2,y2=a[i]['rect']; x=(x+x2)/2;y=(y+y2)/2
   print(f'{p},{obs},{x:.6f},{y:.6f}',file=f)
   t=(x-82.5922)*.9/(168.852-82.5922) if obs==0 else (x-208.075)*.9/(291.406-208.075)
   v=10**((76.311-y)*2/(149.633-76.311)) if obs==0 else 10**(1+(151.8975-y)*2/(151.8975-95.615))
   R.append((t,v))
  R=np.asarray(R);print(p,obs,np.round(R.T,4));print('interpolated',10**np.interp([.3,.4,.5,.6],R[:,0],np.log10(R[:,1])))
