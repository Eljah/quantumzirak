from pathlib import Path
from collections import defaultdict
import csv
import numpy as np
from scipy.stats import spearmanr
root=Path('.')
def load(f):
 with (root/f).open() as csvfile:
  return list(csv.DictReader(csvfile))
inv=load('inventory.csv')
obs=load('monitor.csv')
res=load('summary.csv')
assert len(inv)==264 and len(obs)==528 and len(res)==17
assert len({r['sha256'] for r in inv})==264
a=defaultdict(dict)
for row in obs:
 key=row['month'],row['file_gps'],row['site']
 a[key][row['gps']]=row
assert len(a)==66
for (m,t,s),rs in a.items():
 assert sorted(map(int,rs))==list(range(int(t)+64,int(t)+320,32))
for r in res:
 m,k=r['month'],r['channel']
 w=sorted(int(t) for month,t,s in a if month==m and s=='H1')
 xs=np.array([[[float(a[m,str(t),s][str(gps)][k]) for gps in range(t+64,t+320,32)] for s in ('H1','L1')] for t in w])
 med=np.median(xs,axis=(0,2))
 expected=np.mean([spearmanr(x,y).statistic for x,y in xs])
 np.testing.assert_allclose(expected,float(r['mean_file_rho']),atol=6e-9)
 np.testing.assert_allclose(med,[float(r['median_H1']),float(r['median_L1'])],rtol=1.e-7)
 print(m,k,round(expected,4))
profiles=load('profiles.csv')
grouped=defaultdict(list)
for row in profiles:
 m,t,k=row['month'],row['file_gps'],row['channel']
 x,y=np.array([[float(v[k]) for _,v in sorted(a[m,t,s].items())] for s in ('H1','L1')])
 rho=[spearmanr(u,v).statistic for u,v in [(x,y),(np.diff(x),np.diff(y)),(x[:-1],y[1:]),(x[1:],y[:-1])]]
 np.testing.assert_allclose(rho,[float(row[col]) for col in ('rho','rho_diff','rho_H_earlier','rho_H_later')],atol=6e-9)
 grouped[row['group'],k].append(rho)
for row in load('alignment.csv'):
 g=np.array(grouped[row['group'],row['channel']])
 np.testing.assert_allclose(g.mean(0),[float(row[col]) for col in ('mean_rho','mean_rho_diff','mean_rho_H_earlier','mean_rho_H_later')],atol=6e-9)
 assert len(g)==int(row['n_files']) and np.count_nonzero(g[:,0]>1e-10)==int(row['positive_rho'])
print('Independent validation passed')
