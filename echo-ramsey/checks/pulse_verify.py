"""Independent check via SciPy exponentials of full complex Hermitian matrices."""
import csv
import functools
import numpy as np
from scipy.linalg import expm
from scipy.spatial.transform import Rotation

def rows(file):
    with open("results/"+file+".csv") as f:return list(csv.DictReader(f))
def near(a,b,eps=1.5e-7):
    np.testing.assert_allclose(np.asarray(a,float),np.asarray(b,float),rtol=1e-7,atol=eps)
j=7/2
m=np.arange(-j,j+1)
Jp=np.diag(np.sqrt(j*(j+1)-m[:-1]*(m[:-1]+1)),-1)
X=(Jp+Jp.T)/2
Y=(Jp-Jp.T)/2j
Z=np.diag(m)
Q=Z@Z
O=(35*Q@Q-(30*j*(j+1)-25)*Q+(3*j*j*(j+1)**2-6*j*(j+1))*np.eye(8))
D=O/np.ptp(np.diag(O))
near(np.diag(O),[420,-780,-180,540,540,-180,-780,420])
# Transform sum of fourth powers in 120 randomly oriented cubic frames.
for r in Rotation.random(120,random_state=122).as_matrix():
    h=sum(np.linalg.matrix_power(a*X+b*Y+c*Z,4) for a,b,c in r)
    F=np.sum(r[:,2]**4)-.6
    near(8*(np.diag(h).real-np.trace(h).real/8)/1320,np.diag(D)*F,2e-14)
    assert np.max(abs(h-h.conj().T))<1e-12
@functools.lru_cache(maxsize=20000)
def p(angle=90,k=.13,l=0,hz=0,eps=0,width=14.95):
    H=2*np.pi*hz*Z+k*Q+l*D
    def rf(a,phi):return expm(-1j*a*(width*1e-6/np.pi*H+(1+eps)*(X*np.cos(phi)-Y*np.sin(phi))))
    wait=expm(-1j*H*.0001)
    w={i:wait@rf(np.pi,i*np.pi/5)@wait for i in (0,2,4)}
    u=np.eye(8)
    for i in (0,4,2,4,0,0,4,2,4,0): u=w[i]@u
    U=rf(np.deg2rad(angle),np.pi)@np.linalg.matrix_power(u,575)@rf(np.deg2rad(angle),0)
    assert np.max(np.abs(U.conj().T@U-np.eye(8)))<1e-8
    return .77*np.abs(np.diag(U)[3:5])**2
def deriv(a,k,w=14.95,hz=0,eps=0):
    def f(x,y):return np.mean(p(a,k+x,y,hz,eps,w))
    def gradient(da,db):
        u=[(f(da*i,db*i)-f(-da*i,-db*i))/(2*i*(da+db)) for i in [1,2]]
        return (4*u[0]-u[1])/3
    return np.array([f(0,0),gradient(.00035,0),gradient(0,.002)])
with open('data/ion_fit.csv') as f:obs={int(r['m']):r for r in csv.DictReader(f) if r['case']=='main' and r['period']=='sidereal'}
amp=float(obs[4]['amplitude'])
for rec in rows('pulse_response'):
    w,k,a=map(float,list(rec.values())[:3])
    r=deriv(a,k,w)
    near([*r,*(100*amp*r/deriv(90,k,w))[[1,2,0]]],list(rec.values())[3:-1],3e-6)
    assert float(rec['unit_error'])<1e-8
    if a==90 and w==0:
        v=np.array([9,15,5,35])/64
        near(r[0],.77*abs(v@np.exp(-1j*k*1.15*m[4:]**2))**2,1e-10)
for rec in rows('pulse_stress'):
    hz,eps,a=map(float,list(rec.values())[:3])
    near([*p(a,.13,0,hz,eps),*deriv(a,.13,14.95,hz,eps)],list(rec.values())[3:-1],1.5e-6)
    assert float(rec['unit_error'])<1.e-8
for rec in rows('signals'):
    k=rec['channel']=='kappa'
    b=float(rec['matched_rad_s'])
    t=np.arange(48)*np.pi/24
    def ft(a):
        return np.fft.rfft([p(a,.13+v*k,v*(1-k)).mean() for v in b*np.cos(t)]).real/24
    c=ft(90)
    near([c[0]/2,c[1],c[2],ft(35)[1],c[1]], [rec[j] for j in ['dc','primary','harmonic2','angle35','observed']],3e-10)
    near([float(obs[int(rec['order'])]['amplitude'])/deriv(90,.13)[1 if k else 2],1000*b/(2*np.pi)],[rec['linear_rad_s'],rec['matched_over_2pi_mHz']],1e-7)
for k in [.1,.13,.16]:
    for part,terms in [('1',[1]),('2',[2]),('both',[1,2])]:
        u=np.arange(64)*np.pi/32
        d=sum(float(obs[m]['cos'])*np.cos(m*u)+float(obs[m]['sin'])*np.sin(m*u) for m in terms)/deriv(90,k)[1]
        coef=np.fft.rfft([p(90,k+x).mean() for x in d])/32
        for rec in rows('mixing'):
            if rec['component']==part and float(rec['kappa'])==k:
                a=coef[int(rec['order'])]
                near([a.real,-a.imag,abs(a),abs(a)/amp],list(rec.values())[3:],4e-8)
for rec in rows('angles'):
    k,a=map(float,list(rec.values())[:2])
    A=np.array([deriv(b,k) for b in (0,a,90)])
    b=np.linalg.solve(A[[0,2],:2].T,A[1,:2])
    W=np.array([-b[0],1,-b[1]])
    d=W@A[:,2]
    effect=amp*d/A[2,2]
    noise=np.sqrt(6*W**2@(A[:,0]*(1-A[:,0])))
    near([*b,d,effect,noise],list(rec.values())[2:7],8e-7)
    for z in (3,5):
        expected=np.ceil((z*noise/effect)**2)
        assert abs(expected-float(rec[f'cycles_for_{z}se']))/expected<.0001
print('Pulses: 120 cubic frames, independent propagation, nonlinear harmonics and angle combinations OK')

# Check nonlinear transfer without a Fourier approximation at the observations.
from numpy.polynomial.chebyshev import chebinterpolate,chebval
raw=np.loadtxt('data/ion_runs.csv',delimiter=',',skiprows=1,usecols=(0,1,2))
t,bright,n=raw[raw[:,2]>0].T
t=t-1643241600
for fit,replay in zip(rows('sky_fit'),rows('replay'),strict=True):
    assert fit['train']==replay['train'] and fit['test']==replay['test']
    ang=[float(fit[z+'_rad']) for z in ('alpha','beta','gamma')]
    R=Rotation.from_euler('ZYZ',ang).as_matrix()
    def cubic(h):
        a=np.deg2rad(102.1)
        v=np.array([np.cos(h)*np.sin(a),np.sin(h)*np.sin(a),np.full(len(h),np.cos(a))])
        return np.sum((R@v)**4,axis=0)-.6
    S=float(fit['scale'])
    g=S/deriv(90,.13)[2]
    high=float(replay['scale_per_F_rad_s'])
    near(g,high,1e-6)
    sky=np.arange(96)*np.pi/48
    coeff=[]
    for angle in (90,35):
        v=np.array([p(angle,l=f*high).mean() for f in cubic(sky)])
        coeff.append(np.fft.rfft(v)[4]/48)
    lag=np.abs(np.angle(coeff[1]/coeff[0],deg=True))
    near([*np.abs(coeff),lag],[replay['a4_90'],replay['a4_35'],replay['phase_diff_deg']],3e-6)
    use={'early':t<19*86400,'late':t>=19*86400,'all':t>=0}[fit['test']]
    w=np.sqrt(n[use]); u=t[use]
    x=2*np.pi*np.outer(u/86400,[1,2,3,4])
    days=np.unique(u//86400,return_inverse=True)[1].ravel()
    A=w[:,None]*np.c_[np.eye(days.max()+1)[days],np.cos(x),np.sin(x)]
    shift=cubic(2*np.pi*u/86164.0905)
    poly=chebinterpolate(lambda z:np.array([p(90,l=high*h*.4).mean() for h in z]),18)
    q=chebval(shift/.4,poly)
    def rms(z):
        y=w*z
        return np.linalg.norm(y-A@np.linalg.lstsq(A,y,rcond=None)[0])/np.linalg.norm(w)
    near([rms(bright[use]/n[use]-q),rms(q-S*shift)],[replay['rmse_spin'],replay['weighted_nonlin_rms']],1e-9)
print('Replay: response interpolated on the full cubic interval, forecasts at the original epochs OK')
