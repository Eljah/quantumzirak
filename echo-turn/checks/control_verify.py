"""Independent controls for the field ellipse, full rotations, weights, power and table I."""
import csv
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import ncx2, chi2
from scipy.optimize import brentq
def read(f):
    with Path(f+'.csv').open(encoding='utf8') as src:return list(csv.DictReader(src))
def col(rows,key):return np.array([float(r[key]) for r in rows])
def close(x,y,tol=1e-8):np.testing.assert_allclose(x,y,atol=tol,rtol=0)
r=read('results/ion_scan')
t=np.deg2rad(col(r,'angle_deg'))
y=col(r,'frequency_Hz')
def features(x):
    return np.stack([np.ones_like(x),np.cos(2*x),np.sin(2*x),np.cos(4*x),np.sin(4*x)],axis=-1)
X=features(t)
a,b,c,d,e=np.linalg.lstsq(X,y,rcond=None)[0]
q=(d-1j*e)/(b-1j*c)
M=np.array([[1-q.real,q.imag],[q.imag,1+q.real]])
def calc(x):
    v=M@np.vstack([np.cos(x),np.sin(x)])
    w=v/np.linalg.norm(v,axis=0)
    s=(w[0]+1j*w[1])**2
    return a+((b-1j*c)*(s+q.conjugate())).real/(1-abs(q)**2)
z=calc(t)
p=read('results/coil_scan')
close(z,col(p,'quadratic_ellipse_Hz'))
close(z-X@[a,b,c,d,e],col(p,'curve_difference_Hz'))
u=read('results/coil_summary')[0]
close(float(u['rss_ellipse_Hz2']),sum((z-y)**2))
close(float(u['gain_ratio']),np.linalg.cond(M))
grid=2*np.pi*np.arange(1024)/1024
fc=np.fft.rfft(calc(grid))*2/len(grid)
close([fc[0]/2,fc[2],fc[4],fc[6]],[a,b-1j*c,d-1j*e,(d-1j*e)*q])
close(abs(fc[6]),float(u['amplitude6_Hz']))
close(float(u['tail_bound_Hz']),np.abs(fc[6:]).sum())
assert np.max(abs(calc(grid)-features(grid)@[a,b,c,d,e]))<=float(u['tail_bound_Hz'])+1e-9
F=lambda n:(n**4).sum(axis=-1)-.6
th=np.arccos(1/np.sqrt(3))
for r in read('results/cone_triad'):
    R=Rotation.from_rotvec(np.ones(3)/np.sqrt(3)*np.deg2rad(float(r['rotation_111_deg']))).as_matrix()
    close(F(R.T),float(r['F_static']))
    for i in range(3):
        n=np.cos(th)*R[:,i]+np.sin(th)*(np.outer(np.cos(grid),R[:,(i+1)%3])+np.outer(np.sin(grid),R[:,(i+2)%3]))
        close(F(n).mean(),float(r['F_cone_magic']))
        close(F(n).mean()-F(R.T).mean(),float(r['cone_minus_reference']))
profiles=defaultdict(list)
for r in read('results/cone_profiles'):
    profiles[int(r['m']),r['component'],int(r['sign'])].append(float(r['weight']))
assert len(profiles)==8
rng=np.random.default_rng(17)
phi=np.arange(16)*np.pi/8
for _ in range(80):
    R=Rotation.random(random_state=rng).as_matrix()
    for theta in [th,np.arctan(np.sqrt(2048/81))]:
        n=np.stack([np.sin(theta)*np.cos(phi),np.sin(theta)*np.sin(phi),np.full(16,np.cos(theta))],axis=1)@R
        y=F(n)
        waves=np.fft.rfft(y)/8
        obs=y+np.einsum('ni,ij,nj->n',n,rng.normal(size=(3,3))*100,n)
        for m in [3,4]:
            for comp,expect in [('cos',waves[m].real),('sin',-waves[m].imag)]:
                wp,wm=[np.array(profiles[m,comp,i]) for i in [1,-1]]
                close([wp.sum(),wm.sum()],[1,1])
                assert wp.min()>0 and wm.min()>0
                close((wp-wm)@obs/.8,expect)
crit=chi2.isf(.05,4)
lam=brentq(lambda v:ncx2.sf(crit,4,v)-.8,0,100)
for r in read('results/cone_power'):
    close(lam,float(r['lambda80']))
    close(ncx2.sf(crit,4,8*(float(r['gmin'])*float(r['abs_g80_per_sigma']))**2),.8)
for r,v in zip(read('data/lange_table'),read('results/lange_check')):
    assert r['axis']==v['axis']
    sig=np.hypot(float(r['raw_stat_Hz']),float(r['model_error_Hz']))
    close((float(r['raw_Hz'])-float(r['model_Hz']))/sig,float(v['z_model']))
    close(float(r['comp_Hz'])/float(r['comp_stat_Hz']),float(v['z_stat']))
print('Ellipse, FFT, 3-axis averages, 8 phase weights, 6 designs and 3 Yb+ rows checked.')
