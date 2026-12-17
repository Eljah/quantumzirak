"""Independent NumPy SVD and direct numerical integration. Run in echo-axis."""
import csv
from pathlib import Path
import numpy as np
from numpy import sin,cos,pi,exp
from numpy.linalg import lstsq
def rows(name):return list(csv.DictReader(open('results/frf_'+name+'.csv')))
def close(x,y,atol=2e-7):np.testing.assert_allclose(x,y,atol=atol,rtol=1e-8)
def ls(x,y):return lstsq(x,y,rcond=None)[0]
def res(x,y):return y-x@ls(x,y)
def stack(parts):return tuple(np.concatenate(a) for a in zip(*parts))
def rms(y):return np.mean(y*y,axis=0)**.5
def load(name):return np.genfromtxt('data/frf_'+name+'.csv',names=True,delimiter=',')
def low(t,u,tau=-1):
    b=np.array([np.ones_like(t),t,sin(u),cos(u),sin(2*u),cos(2*u)]).T
    if tau>=0:
        w=1 if tau==0 else exp(-t/tau)
        b=np.c_[b,w*sin(2*pi*1.39*t),w*cos(2*pi*1.39*t)]
    return b
def design(u,j,f=None):
    d=1-2*(j%2)
    phi=d*u+(j//2)*pi
    r=np.array([fn(m*phi) for m in (3,4) for fn in (cos,sin)]).T
    a=np.array([fn(m*phi)*sign*d/(1 if f is None else m*f) for m in (3,4)
                for fn,sign in ((sin,1),(cos,-1))]).T
    return a,r

pts=load('trace')
T=2/.48
pix=1/25.364285714285714
control=iter(rows('control'));scores=iter(rows('scores'));coeff=iter(rows('coeff'))
test=rows('heldout')
assert len(pts)==837 and len(test)==813
for mode in dict.fromkeys(r['mode'] for r in rows('scores')):
    by={}
    for a in range(2):
        for j in range(4):
            cut={'full':0,'edge':5}.get(mode,2)*pix
            p=pts[(pts['panel']==a)&(pts['shot']==j+1)&(pts['local_ms']>=cut)&(pts['local_ms']<=T-cut)]
            shift=(j+1)*pix if mode=='ramp' else 0
            if mode.startswith('pixel'):shift=(1 if (int(mode[5:])>>j)&1 else -1)*pix
            t=p['local_ms'];u=2*pi*.48*(t+shift)
            y=p['mid_rad' if mode=='mid' else 'rad']
            b=low(t,u,float(mode[4:]) if mode.startswith('beat') else -1)
            r=next(control)
            assert (r['mode'],int(r['panel']),int(r['shot']),int(r['n']))==(mode,a,j+1,len(y))
            close(ls(b,y)[2:6]*1e3,[float(r[k+'_mrad']) for k in ('s1','c1','s2','c2')])
            f,h=design(u,j)
            by[a,j]=tuple(res(b,v) for v in [1000*y,f,h])
    for a in range(2):
        y,f,h=stack([by[a,j] for j in range(4)])
        c=next(coeff)
        close(ls(f,y),[float(c[k+'_mrad']) for k in ['C3','S3','C4','S4']])
        for cross in [False,True]:
            errs=[]
            for j in range(4):
                yt,ft,ht=stack([by[1-a if cross else a,i] for i in range(4) if cross or i!=j])
                y,f,h=by[a,j]
                err=np.c_[y,y-f@ls(ft,yt),y-h@ls(ht,yt)]
                errs.extend(err)
                if mode=='base' and not cross:
                    z=np.array([[float(row[k+'_mrad']) for k in ('residual','frequency','readout')] for row in test
                                if int(row['panel'])==a and int(row['shot'])==j+1])
                    close(np.c_[z[:,0],z[:,[0]]-z[:,1:]],err)
            r=next(scores)
            assert r['mode']==mode and r['holdout']==('panel' if cross else 'shot') and int(r['panel'])==a
            close(rms(np.array(errs)),[float(r[k+'_mrad']) for k in ('zero','frequency','readout')])
# Validate parity signs against quadrature, independent of graphic data.
for j in range(4):
    u=np.arange(20001)*4*pi/20000
    f,r=design(u,j,480)
    integ=np.cumsum((r[:-1]+r[1:])*(u[1]/960),axis=0)
    close(integ,f[1:]-f[0],1e-9)
for r in rows('overlap'):
    cyc,m=int(r['cycles']),int(r['harmonic'])
    t=(np.arange(cyc*128)+.5)/128/.48;u=2*pi*.48*t;g=np.c_[cos(m*u),sin(m*u)]
    close(1-(res(low(t,u,float(r['tau_ms'])),g)**2).sum()/(res(low(t,u),g)**2).sum(),float(r['energy_fraction']))
off=load('off')
for r in rows('off_fit'):
    p=off[off['local_ms']>=float(r['cut_ms'])]
    t=p['local_ms']; y=1000*p['delay_us']
    def value(f,tau):
        b=low(t,2*pi*f*t/1000)[:,:4];b[:,2:]*=np.exp(-t[:,None]/tau)
        return rms(res(b,y))
    f,tau=float(r['frequency_Hz']),float(r['tau_ms'])
    v=value(f,tau)
    close(v,float(r['rms_ns']))
    assert all(v<=value(f+df,tau+dt)+1e-9 for df in ([-2,0,2] if r['mode']=='scan' else [0]) for dt in [-.01,0,.01])
for r in rows('projection'):
    x=np.arange(4096)*2*pi/4096
    phase=np.angle((cos(np.deg2rad(float(r['tilt_deg'])))*cos(x)+1j*sin(x))*exp(-1j*x))
    close(abs(2*np.fft.rfft(phase)[[2,4]]/len(x))*1000,[float(r['second_mrad']),float(r['fourth_mrad'])])
# Full 4-shot matrix, common readout and local nuisance parameters.
t=(np.arange(512)+.5)*T/512
for r in rows('cone'):
    freq=int(r['f_Hz']);t2=float(r['T2_ms']);u=2*pi*freq*t/1000
    f,h=stack([design(u,j,freq) for j in range(4)])
    w=np.tile(np.ones_like(t) if t2==0 else exp(-t/t2),4)
    b=np.c_[np.kron(np.eye(4),low(t,u,float(r['beat_tau_ms']))),h]
    z=res(b*w[:,None],f*w[:,None])*1e6
    gain=rms(z)
    close(z.T@z/len(z),np.diag(gain**2),1e-6)
    close(gain,[float(r[k+'_urad_Hz']) for k in ['C3','S3','C4','S4']])
    def score(deg):
        v=np.deg2rad(deg)
        return np.minimum(np.sqrt(8/9)*sin(v)**3*cos(v)*min(gain[:2]),3/16*sin(v)**4*min(gain[2:]))
    close(score([21,np.rad2deg(np.arccos(1/np.sqrt(3))),float(r['opt_deg'])]),
          [float(r[k+'_urad_Hz']) for k in ['at21','at_magic','opt']],2e-7)
    assert score(np.arange(0,90,.01)).max()<=float(r['opt_urad_Hz'])+1e-7
print('FRF verified: 8 traces, 100 prediction summaries, control without rotation, 60 full 4-shot designs, projection and signs')
