"""Independent SVD, sinusoidal fits, spinor ODE and sensitivity to arrival phase."""
import csv
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.integrate import solve_ivp
from numpy import sin,cos,pi
def read(key):return list(csv.DictReader(open('results/neutron_'+key+'.csv')))
def eq(a,b,atol=1e-6):np.testing.assert_allclose(a,b,rtol=2e-7,atol=atol)
def ls(h,y):return np.linalg.lstsq(h,y,rcond=None)[0]
data=np.loadtxt('data/neutron_counts.csv',skiprows=1,delimiter=',').reshape(2,4,33,6)
summary=np.loadtxt('data/neutron_summary.csv',skiprows=1,delimiter=',').reshape(2,9,8)
for k,g in enumerate(data):
    for wt in ['unit','bars']:
        def fit(x,q):
            u=(x[:,2]-35.5)*q
            h=np.c_[np.ones_like(u),cos(u),sin(u)]
            y=x[:,3]
            w=np.ones_like(y) if wt=='unit' else 1/x[:,4]
            b=ls(h*w[:,None],y*w)
            return np.sum(((h@b-y)*w)**2),np.arctan2(-b[2],b[1]),np.hypot(*b[1:])/b[0]
        def objective(q):return sum(fit(x,q)[0] for x in g)
        grid=np.linspace(6.,10.,241)
        j=np.argmin([objective(q) for q in grid])
        q=minimize_scalar(objective,bounds=(grid[j-1],grid[j+1]),method='bounded',options={'xatol':1e-10}).x
        phases=[]
        rows=[r for r in read('fringes') if int(r['mirror'])==k and r['weights']==wt]
        assert len(rows)==4
        for i,(x,r) in enumerate(zip(g,rows)):
            cost,a,v=fit(x,q);phases.append(a)
            eq(q,float(r['q_rad_per_deg']))
            eq(cost,float(r['fit_cost']),5e-5)
            eq(v,float(r['visibility']))
            eq(a-phases[0],float(r['delta_rad']))
            eq((a-phases[0]-summary[k,1+2*i,2]+summary[k,1,2])*1000,float(r['residual_mrad']),1e-4)
assert len(read('models'))==32
for r in read('models'):
    k=int(r['mirror'])
    s=summary[k]
    s=s[(s[:,1]>=float(r['min_kHz']))&(s[:,1]<=float(r['max_kHz']))]
    f=s[:,1];y=s[:,2]
    X=np.c_[np.ones_like(f),f,1/f]
    use={'linear':[0,1],'inverse':[0,2],'both':[0,1,2],'origin':[1]}[r['model']]
    A=X[:,use]
    b=ls(A,y);p=A@b
    eq(b,np.array([float(r[z]) for z in ('offset_rad','slope_rad_per_kHz','inverse_rad_kHz')])[use])
    err=(y-p)/(1-np.diag(A@np.linalg.pinv(A)))
    eq(np.sqrt(np.mean(err**2))*1000,float(r['loo_mrad']))
    rows=[a for a in read('loo') if all(a[z]==r[z] for z in ['model','mirror','min_kHz','max_kHz'])]
    eq(y-err,[float(a['predicted_rad']) for a in rows])
# Cyclic evolution in laboratory coordinates, beam taken as the z-axis.
# Integrate both the spinor and its derivative w.r.t. a 1 Hz perturbation.
for r in read('window'):
    s=summary[int(r['mirror'])]
    T=(s[:,1]@s[:,2])/(s[:,1]@s[:,1])/(pi*1000)
    f=1000*float(r['f_kHz']);m=int(r['harmonic'])
    nu=np.sqrt(T**-2-f**2)
    eq(nu/1000,float(r['nu1_kHz']))
    factor=float(r['kernel'])*pi*T*(nu*T)*(f*T)
    eq(1e6*abs(factor),float(r['peak_urad_Hz']))
    eq(float(r['uniform_urad_Hz']),0,1e-9)
    eq(float(r['bias01_urad_Hz']),factor*1e4)
    for start in [.18,1.1]:
        def rhs(x,v):
            a=2*pi*f*T*x+start
            e=np.exp(1j*a)
            h=-1j*pi*T*np.array([[0,e.conjugate()],[e,0]])
            return np.r_[nu*h@v[:2],h@(nu*v[2:]+cos(m*a)*v[:2])]
        sol=solve_ivp(rhs,(0,1),[1+0j,0,0,0],rtol=2e-11,atol=1e-14,method='DOP853')
        z=sol.y[:,-1];assert sol.success
        eq(z[0],-np.exp(-1j*pi*f*T),1e-9)
        eq((z[2]/z[0]).imag*1e6,factor*1e6*cos(m*(start+pi*f*T)),5e-8)
print('Neutron data: 264 vector markers, all 32 fits, 224 held-out phases and 64 lab-frame spin responses checked.')
