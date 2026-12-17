"""From echo-turn. Check the published-summary calculations and point the detector axes directly."""
import csv
import numpy as np
from scipy.stats import norm
from scipy.spatial.transform import Rotation
def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))
def check(x,y):
    np.testing.assert_allclose(np.asarray(x,float),np.asarray(y,float),atol=1e-9,rtol=1e-11)
tokyo=read('data/quartz_tokyo')
perth=read('data/quartz_perth')
assert len(tokyo)==28 and len(perth)==4
z=norm.isf(.05/8)
tests=read('results/quartz_test')
assert len(tests)==32
for measured in tests:
    k,j,b=measured['turn'],measured['sky'],measured['basis']
    if measured['site']=='Tokyo':
        [m]=[t for t in tokyo if (t['turn'],t['sidereal'],t['turn_basis']+t['sky_basis'])==(k,j,b)]
        r=float(m['value_1e-15'])/float(m['sigma_1e-15'])
        n=28
    else:
        [m]=[t for t in perth if (t['m'],t['part'])==(j,b)]
        r=float(m['value_1e33'])/float(m['sigma_1e33'])
        n=4
    p=2*norm.sf(abs(r))
    check([measured[x] for x in ['z','p_two','p_family']],[r,p,min(1,n*p)])
u=[]
mult=[]
for d,s in zip(perth,read('results/quartz_perth')):
    x=float(d['value_1e33'])
    e=float(d['sigma_1e33'])
    u.append(np.max(abs(x+np.array([1,-1])*z*e)))
    mult.append([float(d[i+'_gain_1e-52'])*1e-1 for i in ['C','S']])
    for f,b in zip(mult[-1],['C','S']):
        check([s[b+q+'_1e-18'] for q in ['_est','_se','_abs_max']],[x*f,e*abs(f),u[-1]*abs(f)])
N=24
angle=2*np.pi*np.arange(N)/N
theta=angle[:,None]; phi=angle[None,:]
chi=np.deg2rad(121.82)
south=np.c_[np.cos(angle)*np.cos(chi),np.sin(angle)*np.cos(chi),np.repeat(-np.sin(chi),N)]
east=np.c_[-np.sin(angle),np.cos(angle),np.zeros(N)]
axis=south[:,None,:]*np.cos(phi)[:,:,None]+east[:,None,:]*np.sin(phi)[:,:,None]
axes=np.vstack((np.eye(3),[1,1,1],[1,1,0],Rotation.random(1000,random_state=811).as_matrix()[:,2]))
cal=[]
for zdir in axes:
    zz=zdir/np.linalg.norm(zdir)
    ee=np.cross(zz,np.eye(3)[np.argmin(abs(zz))])
    ee/=np.linalg.norm(ee)
    ff=np.cross(zz,ee)
    n=axis@np.vstack([ee,ff,zz])
    signal=(n**4).sum(axis=2)
    check(((-n)**4).sum(axis=2),signal)
    delta=signal-np.roll(signal,-N//4,axis=1)
    components=4*np.fft.fft2(delta)/(N*N)
    assert np.abs(components[:,[1,3,4]]).max()<1e-12
    x,y,v=zz**2
    S=x*y+x*v+y*v;P=x*y*v
    h3=abs(np.sum(zz*(ee-1j*ff)**3))
    h4=abs(np.sum((ee-1j*ff)**4))
    check([h3**2,h4**2],[S-4*S*S+27*P,4-8*S+4*S*S-48*P])
    assert 81/32*h3*h3+h4*h4>=2.25-1e-12
    if min(h3,h4)>1e-6:
        c=components[[3,4],2];d=components[[3,4],-2]
        cal.append(np.column_stack([abs(c+d)/2,abs(c-d)/2])/np.array([[h3],[h4]]))
cal=np.array(cal)
assert np.ptp(cal,axis=0).max()<1e-10
factors=np.abs(mult)[::2]
r=np.linalg.norm(np.array(u).reshape((2,2)),axis=1)
for row in read('results/quartz_bounds'):
    key=row['calibration']
    scales=(factors+(.005 if key=='rounded_large' else 0))/cal.mean(axis=0)
    factor=scales[:,['C','S'].index(key)] if key in ('C','S') else scales.max(axis=1)
    m3,m4=factor*r
    check(list(row.values())[2:],[*factor,m3,m4,m3*3/np.sqrt(8),m4/1.5,m4/2,np.sqrt((81/32*m3**2+m4**2)*4/9)])
print('Turntable results verified for 32 estimates, 4 calibrations and',len(axes),'axes by a two-dimensional Fourier transform.')
