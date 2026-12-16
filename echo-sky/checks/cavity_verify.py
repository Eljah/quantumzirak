"""Independent linear fits, leave-out covariances and geometric projections from saved arrays."""
import csv,os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
import numpy as np
from scipy.stats import t

def load(stem,dir='results'):
    with open(dir+'/cavity_'+stem+'.csv') as f:return list(csv.DictReader(f))

points=load('points','data')
names=['Cc1','Cs1','Cc2','Cs2','Sc1','Ss1','Sc2','Ss2']
assert len(points)==2039
assert sum(int(r['n']) for r in load('audit','data'))==510
def design(j,times,model):
    block=j//2
    ang=2*np.pi*(1+block%2)*(times-times.min())/365.2422
    cs=np.cos(ang)
    sn=np.sin(ang)*(-1 if model=='solar_minus' else 1)
    I=np.eye(8)[j]
    if model=='constant': return I
    if model=='both': return np.column_stack([I,I*cs[:,None],I*sn[:,None]])
    # Quadrature rotation encoded by its complex phase.
    add=np.zeros_like(I)
    ix=np.arange(len(I))
    add[ix,j]=cs
    add[ix,j^1]=sn*np.where(j%2==0,-1,1)
    return np.column_stack([I,add])
fits={}
for site in ['Optical','Microwave']:
    r=[v for v in points if v['site']==site]
    j=np.array([names.index(v['channel']) for v in r])
    time=np.array([float(v['plot_day']) for v in r])
    y=np.array([float(v['value']) for v in r])
    se=np.array([float(v['error']) for v in r])
    if site=='Microwave':
        assert np.isclose(float(load('pooled')[0]['ivw_signed_nHz']),np.average(y,weights=se**-2))
    for model in ['constant','solar_plus','solar_minus','both']:
        x=design(j,time,model)
        for label,sd in [('equal',np.ones(len(j))),('ivw',se)]:
            w=x/sd[:,None]
            z=y/sd
            coef=np.linalg.lstsq(w,z,rcond=None)[0][:8]
            for b in [0,7,14,28]:
                group=time if b==0 else np.floor((time-time.min())/b)
                sets=np.unique(group)
                mat=w.T@w
                vec=w.T@z
                leave=[]
                for val in sets:
                    sample=group==val
                    a=w[sample]
                    leave.append(np.linalg.solve(mat-a.T@a,vec-a.T@z[sample])[:8])
                g=len(leave)
                cov=np.cov(np.array(leave).T)*(g-1)**2/g
                fits[(site,label,model,b)]=(coef,cov,g,np.array(leave))
def key(row):
    return (row['site'],row['weight'],row['model'],int(row['block_days']))
def check(row,v,s,g):
    q=t.isf(.025/8,g-1)
    pv=min(1,16*t.sf(abs(v/s),g-1))
    for k,a in zip(['jack_se','sim95_low','sim95_high','p_t_Bonf8'],[s,v-s*q,v+s*q,pv]):
        assert abs(a-float(row[k]))<2e-6,(row,k,a)
for row in load('fit'):
    c,h,g,le=fits[key(row)]
    j=names.index(row['channel'])
    assert abs(c[j]-float(row['mean']))<1e-7
    assert abs(le[:,j].min()-float(row['omit_min']))<1e-7
    assert abs(le[:,j].max()-float(row['omit_max']))<1e-7
    check(row,c[j],np.sqrt(h[j,j]),g)
for row in load('cov'):
    c,h,g,_=fits[key(row)]
    assert abs(h[names.index(row['i']),names.index(row['j'])]-float(row['covariance']))<1e-6
for row in load('geometry'):
    site,w,mode,b=key(row)
    switch=row['figure']=='4'
    if switch and mode.startswith('solar'):
        mode='solar_plus' if mode=='solar_minus' else 'solar_minus'
    c,h,g,_=fits[site,w,mode,b]
    a=names.index(row['C_label'])
    z=names.index(row['S_label'])
    u=np.cos(np.radians(37))
    p=[-1/u,1/u,-2*u/(1+u*u),2*u/(1+u*u)][a]
    v=np.zeros(8)
    v[[z,a] if switch else [a,z]]=np.array([1,p] if row['projection']=='projected' else [-p,1])/(1+p*p)
    assert abs(v@c-float(row['estimate']))<1.e-7
    check(row,v@c,np.sqrt(v@h@v),g)
print('Cavity: 2039 amplitudes, 512 marginal estimates, 1152 covariances and 512 projections checked.')
