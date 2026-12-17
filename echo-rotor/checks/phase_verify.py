"""Verify the phase analysis by FFT, direct LS on held-out half-turns and scalar minimization."""
import csv
import numpy as np
from scipy.optimize import minimize_scalar
def rows(tag):
    with open(tag+'.csv') as f:return list(csv.DictReader(f))
def check(r,**xs):
    for k,x in xs.items():
        assert abs(float(r[k])-x)<2e-9, (k,x,r[k])
data=np.loadtxt('data/phase_markers.csv',delimiter=',',skiprows=1).reshape(5,17,7)
m,j,x,u,v,y0,y1=data.transpose(2,0,1)
assert np.all(j==np.arange(17)) and np.all(m==np.arange(-2,3)[:,None])
assert np.max(abs(x-317.5-102.5*j))<.1
y=(y0-(u+v)/2)*.1/(y0-y1)+.6*(m==0)
hrows=rows('results/phase_harmonics')
assert len(hrows)==70
for r in hrows:
    h,i=int(r['h']),int(r['start'])
    z=np.fft.rfft(np.roll(y[int(r['ssb'])+2,i:i+16],i))[h]/8
    check(r,cos=z.real,sin=-z.imag,amplitude=abs(z),peak_deg_mod_period=(-np.angle(z,deg=True)%360)/h)
trans=rows('results/phase_transfer')
summary=rows('results/phase_summary')
traces=rows('results/phase_traces')
bounds=rows('results/phase_bounds')
assert list(map(len,[trans,summary,traces,bounds]))==[10,2,80,8]
for start in (0,1):
    z=y[:,start:start+16]
    p=np.pi*np.arange(start,start+16)/8
    X=np.stack([np.ones_like(p),np.cos(2*p),np.sin(2*p),np.cos(4*p),np.sin(4*p)],1)
    predictions=[]
    for k in [1,3,5]:
        fit=lambda x:np.linalg.lstsq(X[x,:k],z[:,x].T,rcond=None)[0]
        predictions.append(np.r_[X[:8,:k]@fit(slice(8,16)),X[8:,:k]@fit(slice(0,8))].T)
    err=np.sqrt(((np.array(predictions)-z)**2).mean(axis=-1))
    keys=['rms_mean','rms_h2','rms_h24']
    for r in trans:
        if int(r['start'])!=start:continue
        a=int(r['ssb'])+2
        check(r,mean=z[a].mean(),closure_signed=y[a,16]-y[a,0],**dict(zip(keys,err[:,a])))
    check(summary[start],better_h2_than_mean=(err[1]<err[0]).sum(),better_h24_than_h2=(err[2]<err[1]).sum(),**dict(zip(keys,np.sqrt((err**2).mean(1)))))
    if not start:
        for r in traces:
            a,k=int(r['ssb'])+2,int(r['index'])
            check(r,intensity=z[a,k],deg=k*22.5,t1_us=k*1e6/88000,**dict(zip(['opposite_mean','opposite_h2','opposite_h24'],[f[a,k] for f in predictions])))
    for r in bounds:
        if int(r['start'])!=start:continue
        # One quadrature lives on four even/odd bins per half-turn. Construct their full predictions.
        d=float(r['pixel_radius'])*.1/(y0[:,0]-y1[:,0])
        delta=0
        extremes=[]
        for side in [1,-1]:
            value=0
            for idx in range(5):
                for w in X[:,3:].T:
                    u0,v0=(w[:8]@z[idx,:8]/4,w[8:]@z[idx,8:]/4)
                    cost=lambda u,v:side*4*((u-v)**2+(v-u)**2-u**2-v**2)
                    cuts=[]
                    for fixed,other in [(u0,v0),(v0,u0)]:
                        for f in [fixed-d[idx],fixed+d[idx]]:
                            low,high=other-d[idx],other+d[idx]
                            cuts.extend([cost(f,low),cost(f,high)])
                            if low<high:cuts.append(minimize_scalar(lambda a:cost(f,a),bounds=(low,high),method='bounded',options={'xatol':1e-15}).fun)
                    value+=min(cuts)*side
            extremes.append(value/80)
        assert np.max(abs(np.array(extremes)-[float(r[k]) for k in ('min_mse_change','max_mse_change')]))<1e-14
print('SyncMAS: 85 markers, 70 harmonic pairs, 2 half-turn comparisons and 8 pixel sensitivity checks verified.')
