"""Independent verification by least squares, pseudoinverse and direct leave-one-out."""
import csv, itertools
import numpy as np

def read(path):
    with open(path+'.csv') as f: return list(csv.DictReader(f))
def check(row,key,value):
    assert abs(float(row[key])-value)<2e-8, (key,row[key],value)

obs=read('data/ion_ramsey')
fitted=read('results/ion_fitted')
fits=read('results/ion_fit')
comps=read('results/ion_comparison')
assert len(obs)==len(fitted)==60 and len(fits)==len(comps)==3
t=np.linspace(0,2*np.pi,20)
X=np.column_stack([np.ones(20),np.cos(t),np.sin(t)])
M=np.linalg.pinv(X)
H=X@M
scenario={}
for row in fits:
    m=row['mode']
    y=np.array([(560.-float(r['y_px']))/546 for r in obs if r['mode']==m])
    coeff=np.linalg.lstsq(X,y,rcond=None)[0]
    pred=X@coeff
    cov=(M*((y-pred)/(1-np.diag(H)))**2)@M.T
    a,b,c=coeff
    r=np.hypot(b,c)
    C=2*r
    phi=np.angle(-b-1j*c)
    gc=2*np.array([0,b,c])/r
    gp=np.array([0,-c,b])/(r*r)
    cse=np.sqrt(gc@cov@gc)
    pse=np.sqrt(gp@cov@gp)
    scenario[m]=(C,phi,cse,pse)
    for key,value in zip(('mean','cos','sin','contrast','phase_rad','contrast_se','phase_se','rmse'),(a,b,c,C,phi,cse,pse,np.sqrt(np.mean((pred-y)**2)))):
        check(row,key,value)
    for j,g in enumerate([r for r in fitted if r['mode']==m]):
        check(g,'fitted',pred[j]);check(g,'residual',y[j]-pred[j])
    leave=[]
    for j in range(20):
        idx=np.arange(20)!=j
        leave.append(2*np.linalg.norm(np.linalg.lstsq(X[idx],y[idx],rcond=None)[0][1:]))
    check(row,'loo_low',min(leave));check(row,'loo_high',max(leave))
    delta=2/546*np.sum(np.linalg.norm(M[1:],axis=0))
    check(row,'contrast_bound_2px',2*delta);check(row,'phase_bound_2px',np.arcsin(delta/r))
    bits=np.array(list(itertools.product([0,1],repeat=10)))
    ix=np.hstack((bits*10,(1-bits)*10))+np.arange(20)%10
    ge=np.sum(2*np.linalg.norm((y[ix]@M.T)[:,1:],axis=1)>=C-1.e-12)
    check(row,'permutations_ge',ge)
    check(row,'p_exchangeable',ge/len(ix))
for row in comps:
    C,P,sC,sP=scenario[row['mode']]
    C0,P0,sC0,sP0=scenario[row['reference']]
    q=2.10981557783318
    L=100*(1-C/C0);dp=P-P0
    check(row,'loss_pp',L);check(row,'retention',C/C0);check(row,'delta_phase_rad',dp)
    for d,k in [(-1,'low'),(1,'high')]:
        check(row,'loss95_'+k+'_pp',L+d*q*100*np.sqrt((sC/C0)**2+(C*sC0/C0**2)**2))
        check(row,'delta95_'+k+'_rad',dp+d*q*np.hypot(sP,sP0))
    if row['reference']=='idle':
        check(row,'max_dephase95_abs',1-C+q*sC)
        check(row,'max_dephase95_ratio',1-(C-q*sC)/min(1,C0+q*sC0))
print('Ramsey: 60 markers, 3 HC3 fits, 60 deletions, 3072 swaps, 3 comparisons verified.')
for row in read('results/ion_single'):
    A,B=[[float(f[k]) for k in ['mean','cos','sin']] for name in [row['mode'],row['reference']] for f in fits if f['mode']==name]
    delta=np.array(A)-np.array(B)
    C,P,_,_=scenario[row['mode']]
    C0,P0,_,_=scenario[row['reference']]
    peak=np.sqrt(C*C+C0*C0-2*C*C0*np.cos(P-P0))/2
    check(row,'min_change_pp',100*(delta[0]-peak))
    check(row,'max_change_pp',100*(delta[0]+peak))
    check(row,'rotation_fraction_sq',C*C0*(1-np.cos(P-P0))/(2*peak**2))
print('Single-phase predictions verified.')
