"""Check the glycine calculation in the module directory, optionally re-read two original .mat files."""
import csv,sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.special import roots_legendre
from scipy.io import loadmat
def rows(key):return list(csv.DictReader(open("results/fid_"+key+".csv",encoding="utf8")))
def read(key):return np.loadtxt('data/fid_'+key+'.csv',delimiter=',',skiprows=1)
def check(a,b,tol=1e-8):np.testing.assert_allclose(a,b,rtol=0,atol=tol)
ref,dx,anchor,nom,a,b,c,zeta,eta=read('meta')
ppm,stat=read('static').T
# Integrate over the axis opposite to the intermediate principal value in static data.
# Different integration order from Java (complex Lorentzian).
u,weights=roots_legendre(640)
z=((u+1)/2)**2
def profile(p):
    hi,mid,lo,w=p
    m=ppm[:,None]+1j*w-mid*z
    a=(m-hi*(1-z))*(m-lo*(1-z))
    v=abs((1/np.sqrt(a)).imag)@weights/2
    X=np.stack([np.ones_like(v),v],axis=1)
    return X@np.linalg.lstsq(X,stat,rcond=None)[0]
alt=least_squares(lambda p:profile(p)-stat,[245,180,106,1.5]).x
row=rows('static')[0]
static=np.array([float(row[k]) for k in ('d1_ppm','d2_ppm','d3_ppm','HWHM_ppm')])
check(alt,static,.0005)
check(1-np.var(profile(alt)-stat)/np.var(stat),float(row['r2']),2e-6)
print("Static glycine fitted independently:",np.round(alt,5))
klist=np.arange(-6,7)
train=abs(klist)<=2
target=np.isin(abs(klist),[3,4])
B=read('bins').reshape(13,80,6)
check(B[:,:,0],np.repeat(klist[:,None],80,axis=1))
check(B[:,:,1],np.tile(np.arange(-400,400,10),(13,1)))
peaks=np.array([v[10:70][np.argmax(v[10:70,4]),3] for v in B])
f0,step=np.polynomial.polynomial.polyfit(klist[train],peaks[train],1)
r=peaks-f0-step*klist
c0=rows('comb')[0]
check(list(map(float,c0.values())),[f0,f0/ref,step,np.mean(r[target]**2)**.5,abs(r[target]).max(),np.mean((peaks-f0-1000*klist)[target]**2)**.5])
# Directly rotate each crystallite in the instantaneous magnetic frame.
# Integrate the resulting frequency by Fourier antidifferentiation, with no analytic coefficients.
def power(delta):
    c,w=roots_legendre(42)
    a,phi=np.meshgrid(np.arange(100)*np.pi/50,np.arange(120)*np.pi/60,indexing='ij')
    U,V=np.cos(a),np.sin(a)
    C,S=np.cos(phi),np.sin(phi)
    scale,tilt=np.sqrt(2/3),np.sqrt(1/3)
    pr=np.zeros(13)
    freq=np.fft.fftfreq(120,d=1/120)
    for h,v in zip(c,w):
        g=np.sqrt(1-h*h)
        x=tilt*g*U+scale*(h*C*U-S*V)
        y=tilt*g*V+scale*(h*C*V+S*U)
        z=tilt*h-scale*g*C
        nu=(delta[0]*x*x+delta[1]*y*y+delta[2]*z*z-np.mean(delta))*ref
        sp=np.fft.fft(nu,axis=1)/120
        assert abs(sp[:,[0]+list(range(3,118))]).max()<1e-8
        sp[:,1:]/=1j*freq[1:]*step
        phase=np.fft.ifft(sp*120,axis=1).real
        pw=abs(np.fft.fft(np.exp(1j*phase),axis=1)/120)**2
        pr+=pw[:,klist].mean(0)*v/2
    return pr
bands=rows('bands')
assert len(bands)==156 and len(rows('summary'))==12
models={'static_guide':[a,b,c],'static_refit':static[:3],'mas_guide':[-zeta*(1+eta)/2,-zeta*(1-eta)/2,zeta]}
if len(sys.argv)>1:
    src=Path(sys.argv[1])
    d=loadmat(src/'GlycineStatic.mat',simplify_cells=True)['004_13C_gly_CP_static_overnight']
    check(ppm,(d['xaxArray']/ref).reshape(-1,16).mean(1))
    check(stat,d['data'].real.reshape(-1,16).mean(1)*10000)
    d=loadmat(src/'Glycine1kHzMAS.mat',simplify_cells=True)['005_13C_gly_CP_1kHzMAS_overnight']
    x,y=d['xaxArray'],d['data'].real
    check(x[1]-x[0],dx)
    check(peaks,[x[(y*(abs(x-anchor*ref-nom*k)<300)).argmax()] for k in klist])
for name,params in models.items():
    p=power(params)
    for width in [100,200,300,400]:
        area=np.array([v[np.abs(v[:,1]+5)<width,5].sum() for v in B])
        if len(sys.argv)>1:
            check(area,[dx*y[abs(x-anchor*ref-nom*k)<width].sum() for k in klist])
        s=np.linalg.lstsq(p[train,None],area[train],rcond=None)[0][0]
        pred=s*p
        sel=lambda table:[v for v in table if v['tensor']==name and int(v['halfwidth_Hz'])==width]
        for i,line in enumerate(sel(bands)):
            assert int(line['k'])==klist[i]
            assert line['role']==('fit' if train[i] else 'target' if target[i] else 'other')
            check([float(line[z]) for z in ('peak_Hz','comb_Hz','residual_Hz','integral','model_power','predicted','relative_error')],
                    [peaks[i],f0+klist[i]*step,r[i],area[i],p[i],pred[i],pred[i]/area[i]-1])
        obs=area[target].sum()
        exp=pred[target].sum()
        err=abs(pred[target]/area[target]-1)
        row,=sel(rows('summary'))
        check(list(map(float,list(row.values())[2:])),[s,area.sum(),obs,exp,obs/area.sum(),exp/area.sum(),exp/obs-1,err.mean(),err.max()])
print("Glycine: 13 peak positions, 156 band estimates, static tensor and 12 summaries verified.")
