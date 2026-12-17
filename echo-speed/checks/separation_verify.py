"""Independent FFT and direct complex linear regression on the synthetic data."""
import numpy as np
from numpy import pi
import csv
def read(name):return list(csv.DictReader(open('results/'+name+'.csv')))
def check(a,b,atol=1e-8):np.testing.assert_allclose(a,b,rtol=1e-8,atol=atol)
u=2*pi*np.arange(32768)/32768
for r in read("coil"):
    e=float(r['epsilon'])
    field=np.sqrt(50000.**2+18000.**2*(2*e*np.cos(2*u)+e*e))
    b=np.fft.rfft(field).real*2/len(field)
    check(b[[2,4,6]],[float(r['B%d_nT'%m]) for m in (2,4,6)])
    check(7.0056*1000*b[4]/(4*float(r['Hz'])),float(r['phase4_mrad']))
freq=np.arange(480,1441,240)
z=freq/480
for k in ['constant','linear']:
    B=np.c_[1/z,np.ones_like(z)]
    if k=='linear':B=np.c_[B,z]
    coef=np.linalg.pinv(B)[0]
    check(coef,[float(r['c']) for r in read('speed_weights') if r['background']==k])
    for r in read('angle'):
        if r['background']!=k:continue
        worst=0.
        for m in [3,4]:
            ph=np.exp(1j*m*np.deg2rad(float(r['deg'])))
            check(abs(ph-1),float(r['chord%d'%m]))
            v=r['sd%d_Hz'%m]
            if abs(ph-1)<1e-8:assert not v;worst=None;continue
            err=np.linalg.norm(np.linalg.inv([[1,1],[1,ph]])[1])*np.linalg.norm(coef)*m*.480
            check(err,float(v))
            if worst is not None:worst=max(worst,err)
        if worst is None:assert not r['worst_Hz']
        else:check(worst,float(r['worst_Hz']))
for r in read('injection'):
    ph=np.exp(1j*int(r['m'])*np.deg2rad(float(r['angle_deg'])))
    d=1+5*float(r['leakage_fraction'])/(ph-1)
    check(d,complex(float(r['estimated_real_Hz']),float(r['estimated_imag_Hz'])))
for r in read('five_turns'):
    j=np.arange(5);m=int(r['m']);h=int(r['omit_deg'])//72
    ph=np.exp(1j*m*np.deg2rad(j*72))
    k=r['case'];a={'local':0,'external':1,'one_error':1,'locked_error':.05}[k]
    # Assemble a single 25-row complex design rather than two projections.
    q=-1j*1000/(m*freq)
    y=(5+ph*a+.05*((j==2)&(k=='one_error')))[:,None]*q+(3*j+1j*(7-j))[:,None]+(j-1+1j*(1+j))[:,None]*z
    X=np.c_[np.tile(q,5),np.kron(ph,q),np.kron(np.eye(5),np.c_[np.ones(5),z])]
    check(np.linalg.norm(np.linalg.pinv(X)[1]),float(r['sd_all_Hz']))
    sel=np.repeat(j!=h,5)
    b=np.linalg.lstsq(X[sel],y.ravel()[sel],rcond=None)[0][:2]
    check(b,[complex(float(r[t+'_re']),float(r[t+'_im'])) for t in ('local','external')])
    test=np.linalg.lstsq(np.c_[q,np.ones(5),z],y[h],rcond=None)[0][0]
    check(abs(test-b[0]-ph[h]*b[1]),float(r['err_both_Hz']))
    b0=np.linalg.lstsq(np.delete(X[sel],1,axis=1),y.ravel()[sel],rcond=None)[0][0]
    check(abs(test-b0),float(r['err_local_Hz']))
print("Coil FFT, frequency weights, 724 angle designs, 24 paired tests and 40 synthetic holdouts checked")
