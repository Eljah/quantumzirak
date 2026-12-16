"""Opt-in re-digitization. Run python digitize_s8.py [li.pdf] with PyMuPDF 1.26.6.
PDF https://arxiv.org/pdf/2506.19915v3 . No network activity.
Produces s8.csv and s8audit.csv in the current working directory.
"""
from pathlib import Path
import sys, fitz, hashlib
pdf=Path(sys.argv[1] if len(sys.argv)>1 else "li.pdf")
expected="f29947ce5b56f889fd039588c3730cfbb12bed274b1985797d9e555502e49ca9"
if hashlib.sha256(pdf.read_bytes()).hexdigest()!=expected:
    print("Warning: source PDF differs from the verified copy. Check page 24 manually.")
doc=fitz.open(pdf)
d=doc[23].get_drawings()
# Coordinates in PDF points from top left; 0.0001 pt precision.
A=[[i,round(v["fill"][0],4),len(v["items"]),*[round(x,4) for x in v["rect"]]]
   for i,v in enumerate(d)]
import statistics as st,math,csv,pathlib
def center(i,ax):return (A[i][3+ax]+A[i][5+ax])/2
def fitgrid(u,v):
 b=sum((x-st.mean(u))*(y-st.mean(v)) for x,y in zip(u,v))/sum((x-st.mean(u))**2 for x in u)
 return st.mean(v)-b*st.mean(u),b
starts=[i for i,p in enumerate(A) if p[1]==.498 and p[5]-p[3]>50 and A[i-1][5]-A[i-1][3]<3]
assert len(starts)==27
rows=[];raw=[];checks=[[],[],[]]
for panel,i in enumerate(starts):
 h=panel//9+1;ax=panel%3;g=panel%9//3
 M=31 if h<3 else 51
 nx=6 if h<3 else 5
 x0,xstep=fitgrid([5*(k+1) if h<3 else 10*(k+1) for k in range(nx)],[center(t,0) for t in range(i-nx,i)])
 m=6 if h!=3 or g!=1 else 5
 y0,ys=fitgrid([(k+6-m)*.2 for k in range(m)],[center(i+k,1) for k in range(m)])
 j=i+m+3
 for n in range(M):
  row=[h,ax,g,n]
  for col,red in enumerate([.1101,.302,.5918]):
   u=j+2*(col*M+n)
   assert A[u][1]==A[u+1][1]==red
   x=(center(u,0)+center(u+1,0))/2
   y=(center(u,1)+center(u+1,1))/2
   t=(x-x0)/xstep
   obs=(y-y0)/ys
   cap=-1
   if h<3:
    z=j+6*M+4*(col*M+n)
    cap=st.mean(center(z+b,1) for b in range(4))
    assert all(A[z+b][1]==red for b in range(4))
    checks[col].append((cap-y)/ys)
   z=j+(18 if h<3 else 6)*M+2*(col*M+n)+1
   assert A[z][1]==red and A[z][2] in (47,8,12)
   ym=center(z,1)
   raw.append([h,ax,g,n,col,u,x,y,x0,xstep,y0,ys,t,obs,cap,ym])
   if col==0:row.extend([round(t,7),round(obs,8)])
   else:row.append(round(obs,8))
  rows.append(row)
print('N',len(rows),'dt',fitgrid([r[3] for r in rows],[r[4] for r in rows]))
DT=fitgrid([r[3] for r in rows],[r[4] for r in rows])[1]
print('maxdt',max(abs(r[4]-DT*r[3]) for r in rows))
print('check cap N',[(len(r),st.mean(r),st.stdev(r),max(map(abs,r))) for r in checks])
for col in range(3):
 xx=[(v[15]-v[7])/v[11] for v in raw if v[4]==col]
 print('glyph',col,st.mean(xx),st.stdev(xx),max(map(abs,xx)))
print('Nobs',len(raw),'F0 minmax',min(r[5] for r in rows if r[3]==0),max(r[5] for r in rows if r[3]==0))
for path,head,dat in [('s8.csv','H,alpha,gamma,n,Jt,F0,F1,F2',rows),('s8audit.csv','H,alpha,gamma,n,phi,path_i,x,y,x0,xstep,y0,ystep,Jt,F,ycaps,yglyph',raw)]:
 with open(path,'w') as f:
  print(head,file=f)
  csv.writer(f,lineterminator='\n').writerows(dat)
