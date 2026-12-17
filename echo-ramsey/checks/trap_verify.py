"""Direct angular-momentum rotation, numerical derivatives and joint SVD with date indicators."""
import csv,numpy as np
from pathlib import Path
from scipy.linalg import expm
from scipy.constants import atomic_mass, elementary_charge as e, h, physical_constants
# The explicit values in Java are CODATA 2022. Use those values also with a pre-2022 SciPy install.
a0=5.29177210544e-11
u=1.66053906892e-27
assert abs(physical_constants['Bohr radius'][0]/a0-1)<1e-7 and abs(atomic_mass/u-1)<1e-7
def rows(path):
    with open(path+'.csv') as f:return list(csv.DictReader(f))
def res(name):return rows('results/trap_'+name)
def check(v,w,atol=1.e-8):np.testing.assert_allclose(np.asarray(v,float),np.asarray(w,float),rtol=1e-8,atol=atol)
m=np.arange(-3.5,4)
J=np.diag(np.sqrt(3.5*4.5-m[:-1]*(m[:-1]+1)),1)
rot=expm(-.25j*np.pi*(J+J.T))
def p(k):return .77*abs((rot.conj().T@np.diag(np.exp(-1j*m*m*1.15*k))@rot)[4,4])**2
def slope(k):return (p(k+1e-6)-p(k-1e-6))/2e-6
def gradient(f):return -171.93584*u*(2*np.pi*f)**2/e
beta=np.deg2rad(25)
def eq8(f,theta):
    v=(3.5*4.5-3*m*m)/(4*3.5*6)*(-.0297*e*a0*a0/h)*gradient(f)*(3*np.cos(theta)**2-1)
    return 2*np.pi*(v[-1]-v[4])/12
for r in res('scale'):
    f=float(r['axial_Hz'])
    k=eq8(f,beta)
    check(list(r.values())[1:],[gradient(f),k,p(k),slope(k),abs(.13/k)])
f=266000
pairs={v['m']:np.array([float(v['cos']),float(v['sin'])]) for v in rows('data/ion_fit') if v['case']=='main' and v['period']=='sidereal'}
for r in res('equiv'):
    k0=eq8(f,beta)
    k=(.13 if r['branch']=='published' else k0)
    b=slope(k) if r['branch']=='eq9_ideal' else -4.4
    vec=pairs[r['m']]/b
    amp=np.linalg.norm(vec)
    a=amp*abs(k0/k)
    d_angle=a*2.e-6/abs(eq8(f,beta+1.e-6)-eq8(f,beta-1.e-6))
    d_axial=a*2/abs(eq8(f+1,beta)-eq8(f-1,beta))
    check(list(r.values())[2:],[k,b,*vec,amp,amp*1000/(2*np.pi),amp*12000/(2*np.pi),100*amp/abs(k),abs(gradient(f))*amp/abs(k),d_axial,np.rad2deg(d_angle),221*d_angle])
rf=np.loadtxt('data/trap_rf.csv',delimiter=',',skiprows=1)
rr=rows('data/ion_runs')
src=np.array([v['source'] for v in rr])
t,freq,B=rf.T
mask=np.where((src[:-2]==src[1:-1])&(src[2:]==src[1:-1]))[0]+1
for r in res('lag'):
    shift=int(r['field_offset'])
    b,a=np.polyfit(B[mask+shift],freq[mask],1)
    dif=(freq[mask]-a-b*B[mask+shift])*1e6
    check(list(r.values())[1:],[len(mask),b,a,np.mean(dif**2)**.5,max(abs(dif))],atol=5.e-8)
headers=rows('data/trap_headers')
alt=[v['source'] for v in headers if float(v['Ut1_V'])!=-8.]
assert alt==['20220223-00','20220304-03','20220304-04']
assert len({(v['Uec1_V'],v['Utc1_V']) for v in headers})==13
assert len({(v['H1_G'],v['H2_G'],v['V_G']) for v in headers})==1
n=np.array([int(v['valid']) for v in rr])
bright=np.array([int(v['bright']) for v in rr])
d=t-1643241600
phase=np.outer(d,np.r_[np.arange(1,5)/86400,np.arange(1,5)/86164.0905])*2*np.pi
step=(freq-np.roll(freq,-1))*1e6
for mode in ['all','common_Ut','nearby_step']:
    m=n>0
    if mode=='common_Ut':m&=~np.isin(src,alt)
    if mode=='nearby_step':m&=np.r_[(src[1:]==src[:-1])&(np.diff(t)<=300),False]
    z=phase[m]
    q=np.unique(d[m]//86400,return_inverse=True)[1].ravel()
    design=np.c_[np.cos(z),np.sin(z),np.eye(q.max()+1)[q]]
    b=bright[m]/n[m]
    w=np.sqrt(n[m])[:,None]
    y=np.c_[b,(B[m]-2.21)*1e5,(freq[m]-3.515)*1e6,step[m],step[m]**2]
    coeff=np.linalg.lstsq(design*w,y*w,rcond=None)[0]
    extended=np.linalg.lstsq(np.c_[design,y[:,-2:]]*w,b*w[:,0],rcond=None)[0]
    coeff=np.c_[coeff,extended[:-2]]
    for v in res('fit'):
        if v['dataset']!=mode:continue
        idx=['bright','B_nT','rf_Hz','step_Hz','step_squared_Hz2','bright_step_adjusted'].index(v['response'])
        j=int(v['m'])+3
        a=coeff[[j,j+8],idx]
        check(list(v.values())[2:],[m.sum(),n[m].sum(),int(v['m']),*a,np.linalg.norm(a)])
print('Trap: eq. 8, signed slopes, 6 response rows, 3 RF alignments and 24 harmonic pairs checked')
