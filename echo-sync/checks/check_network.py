import numpy as np, csv, glob, gzip, math
from collections import Counter
def km(a,b):
 la1,lo1=map(math.radians,a); la2,lo2=map(math.radians,b)
 h=math.sin((la1-la2)/2)**2+math.cos(la1)*math.cos(la2)*math.sin((lo1-lo2)/2)**2
 return 2*6371*math.asin(math.sqrt(h))
for f in sorted(glob.glob('basketdata-*.gz')):
 day=f[11:21]
 with gzip.open(f,'rt') as h:
  for _ in range(8): next(h)
  ids=list(map(int,next(h).split(',')[3:]))
  data=np.asarray([[int(x) if x else -999 for x in row[3:]] for row in csv.reader(h)],dtype=float)
 assert data.shape==(86400,len(ids))
 rows=[row for row in csv.DictReader(open('sites.csv')) if row['day']==day]
 counter=Counter(int(r['id']) for r in rows)
 for opt in [set(),{2222,103,108}]:
  pos={}
  for i in sorted(ids):
   if counter[i]!=1 or i in opt or (i==3101 and day=='2024-01-01'):continue
   r=next(r for r in rows if int(r['id'])==i)
   if r['reason'] in ('ambiguous','unknown'):continue
   c=(float(r['latitude']),float(r['longitude']))
   if c not in pos.values():pos[i]=c
  w=[i for i in pos if pos[i][1]<-30.]
  e=[i for i in pos if pos[i][1]>=-30.]
  print(day,'optout',opt,'west=',len(w),w,'east=',len(e),e)
  print('closest',min((km(pos[i],pos[j]),i,j) for i in w for j in e))
  z=np.zeros((96,3)); npairs=[]; mw=[]; me=[]
  for b in range(96):
   t=data[b*900:(b+1)*900,:]
   valid=((t>=55)&(t<=145)).all(axis=0)
   iw=[ids.index(i) for i in w if valid[ids.index(i)]]
   ie=[ids.index(i) for i in e if valid[ids.index(i)]]
   mw.append(len(iw));me.append(len(ie))
   npairs.append(len(iw)*len(ie))
   x=t[:,iw+ie]-100.
   for k,m in enumerate([x,x*x,x[:-1,:]*x[1:,:]]):
    s=(m-m.mean(axis=0))/m.std(axis=0,ddof=0)
    corr=s[:,:len(iw)].T@s[:,len(iw):]/len(m)
    z[b,k]=corr.sum()
  print('counts',sum(npairs),sum(mw),sum(me),min(npairs),max(npairs))
  for k in range(3):
   r=z[:,k].sum()/sum(npairs)
   db=z[:,k]-r*np.array(npairs)
   se=math.sqrt(sum(db*db)*96./95.)/sum(npairs)
   print(k,'%.14g'%r,'se %.14g'%se,'z %.8g'%(r/se),'first %.14g'%(sum(z[:48,k])/sum(npairs[:48])),'last %.14g'%(sum(z[48:,k])/sum(npairs[48:])))
  if day=='2024-01-01':break
