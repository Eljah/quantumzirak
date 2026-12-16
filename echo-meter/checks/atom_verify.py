import csv,math
from pathlib import Path
import numpy as np
import scipy.stats as st
a=np.genfromtxt('data/atom_ramsey.csv',delimiter=',',names=True,dtype=None,encoding='utf-8')
results={}
for name in np.unique(a['series']):
    rows=a[a['series']==name]
    X=np.column_stack([np.ones(len(rows)),np.cos(rows['phi_rad']),np.sin(rows['phi_rad'])])
    y=rows['probability']
    for kind in ('ols','bars'):
        std=rows['half_bar'] if kind=='bars' else np.ones(len(rows))
        U=X/std[:,None]
        b=np.linalg.lstsq(U,y/std,rcond=None)[0]
        cov=np.linalg.inv(U.T@U)
        d=len(rows)-3
        chi=np.sum(((X@b-y)/std)**2)
        cov*=max(1 if kind=='bars' else 0,chi/d)
        v=2*np.linalg.norm(b[1:])
        err=2*np.sqrt(2*st.f.isf(.025,2,d)*np.linalg.eigvalsh(cov[1:,1:])[-1])
        ang=np.arctan2(b[2],b[1])
        results[name,kind]=(b[0],b[1],b[2],v,ang,chi,max(0,v-err),v+err)

def read(file):
    with open("results/atom_"+file+".csv") as f:return list(csv.DictReader(f))
def check(row,fields,values):
    np.testing.assert_allclose([float(row[k]) for k in fields.split()],values,atol=1e-9,rtol=1e-9)

for r in read('fits'):
    check(r,'offset cos sin contrast phase_rad weighted_rss lo hi',results[r['series'],r['method']])
for r in read('ratios'):
    a,b=[results[r[key],r['method']] for key in ('on','reference')]
    ratio=a[3]/b[3]
    lo=a[6]/b[7]
    check(r,'ratio lo hi delta_phi_rad in_phase abs_event_cap ratio_event_cap',
          [ratio,lo,a[7]/b[6],np.angle(np.exp(1j*(a[4]-b[4]))),ratio*np.cos(a[4]-b[4]),1-a[6],1-lo])
dist=np.genfromtxt('data/atom_distance.csv',delimiter=',',names=True,dtype=None,encoding='utf-8')
for r in read('geometry'):
    d=dist[dist['mode']==r['method']]
    ab=d['half_bar'][[0,-1]]
    check(r,'delta_V se_independent se_max x_half_linear',
          [d['ratio'][-1]-d['ratio'][0],np.linalg.norm(ab),ab.sum(),np.interp(.5,d['ratio'][:2],d['distance_um'][:2])])
A=np.genfromtxt('data/atom_sites.csv',delimiter=',',names=True)
assert len(A)==384
all_sites=np.array(sorted(set(zip(A['row'],A['col']))),int)
Y=np.full((11,len(all_sites)),np.nan)
for k,(i,j) in enumerate(all_sites):
    obs=A[(A['row']==i)&(A['col']==j)]
    Y[obs['index'].astype(int),k]=obs['probability']
assert np.isnan(Y).sum()==1
phi=np.arange(11)*np.pi/5
X=np.column_stack([np.ones(11),np.cos(phi),np.sin(phi)])
def complex_fit(sel):
    out=np.zeros(Y.shape[1],complex)
    for subset in [np.isnan(Y).any(axis=0),np.isfinite(Y).all(axis=0)]:
        valid=sel&np.isfinite(Y[:,subset]).all(axis=1)
        b=np.linalg.lstsq(X[valid],Y[valid][:,subset],rcond=None)[0]
        out[subset]=2*(b[1]+1j*b[2])
    return out
def cross(a,b):
    return [np.mean(np.real(a*np.exp(-1j*np.angle(b)))),
            np.real(a.mean()*np.exp(-1j*np.angle(b.mean())))]
def values(z,a,b):
    cv=(np.asarray(cross(a,b))+cross(b,a))/2
    mean=abs(z).mean()
    pooled=abs(z.mean())
    return np.array([mean,pooled,mean-pooled,np.sqrt(np.mean(np.angle(z/z.mean())**2)),*cv,cv[0]-cv[1]])
z=complex_fit(np.ones(11,dtype=bool))
d=np.arange(11)%2==0
e,o=complex_fit(d),complex_fit(~d)
for j,r in enumerate(read('sitefits')):
    assert np.array_equal([int(r['row']),int(r['col'])],all_sites[j])
    check(r,'V phi even_V even_phi odd_V odd_phi',[abs(z[j]),np.angle(z[j]),abs(e[j]),np.angle(e[j]),abs(o[j]),np.angle(o[j])])
est=values(z,e,o)
def jack(group):
    arr=np.array([values(z[group!=i],e[group!=i],o[group!=i])for i in set(group)])
    return arr.std(axis=0)*np.sqrt(len(arr)-1)
site,row=jack(np.arange(35)),jack(all_sites[:,0])
for i,r in enumerate(read('alignment')):
    check(r,'estimate jackknife_site_se jackknife_row_se',[est[i],site[i],row[i]])
assert len(read('splits'))==462
for r in read('splits'):
    sel=np.array([bool(int(r['train_mask'])&(1<<i)) for i in range(11)])
    check(r,'local_cv common_cv gain_cv',values(z,complex_fit(sel),complex_fit(~sel))[-3:])
print('Checked 20 fringe fits, 16 contrasts, two distance scans, 35 sites, jackknives and 462 phase splits.')
