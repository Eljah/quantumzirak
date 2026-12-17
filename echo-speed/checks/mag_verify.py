"""Independent Suter calibration, blocked refits and one-turn propagators.
Run after Java from the module root. NumPy and SciPy required.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.integrate import solve_ivp

def read(f, folder='results'):
    with open(Path(folder,'mag_'+f+'.csv')) as fp:
        return list(csv.DictReader(fp))
def close(a,b,eps=1e-5):
    np.testing.assert_allclose(a,b,rtol=0,atol=eps)
def rms(x):
    return np.sqrt(np.mean(x*x))
ticks,marks=read('ticks','data'),read('markers','data')
scores,ps,rs=read('scores'),read('points'),read('pairs')
assert (len(marks),len(scores),len(ps),len(rs))==(22,40,44,10)
solves=0
for cal in ticks:
    label=cal['panel']
    theta,B,l,r,xm,xp,yl,yr,zl,zr=map(float,list(cal.values())[1:])
    theta=np.deg2rad(theta)
    rows=[m for m in marks if m['panel']==label]
    q,x,y=np.array([[float(m[k]) for k in ('pair_id','x_px','y_px')] for m in rows]).T
    scores1=[s for s in scores if s['panel']==label]
    for s in scores1:
        variant,kind=s['variant'],s['model']
        dx,dy=map(int,variant[1:].split('y')) if variant.startswith('x') else (0,0)
        d=np.polyval(np.polyfit([xm,xp],[-1,1],1),x+dx)
        xnew=x+dx if variant!='flat' else np.full_like(x,(l+r)/2)
        y1=np.interp(xnew,[l,r],[yl,yr]);y2=np.interp(xnew,[l,r],[zl,zr])
        v=2-(y+dy-y2)/(y1-y2)
        # In kHz, implement Eq. 9 from the dot product of the two axes.
        def nu(b):
            a=b/np.sin(theta)
            if kind=='adiabatic':return a+(1-np.cos(theta))*d
            return d+np.sqrt(a*a+d*d-2*np.cos(theta)*a*d)
        def fit(mask):
            return least_squares(lambda b:(nu(b[0])-v)[mask],np.array([1.17]),
                        bounds=(.8,1.5),gtol=1e-13,ftol=1e-14,xtol=1e-14).x[0]
        drive=fit(q>=0)
        nom=nu(B);base=v-nom
        test=np.empty_like(v);test2=test.copy()
        for i in range(6):
            m=q==i
            test[m]=nu(fit(~m))[m]
            test2[m]=nom[m]+base[~m].mean()
        close([rms(base)*1000,base.mean()*1000,rms(v-test2)*1000,
               drive*1000,rms(v-nu(drive))*1000,rms(v-test)*1000,rms(((v-test)/abs(d))[q>0])],
              list(map(float,list(s.values())[3:])),3e-5)
        if variant!='base':continue
        points=[p for p in ps if p['panel']==label and p['model']==kind]
        vals=np.array([[float(z) for z in list(p.values())[4:8]] for p in points])
        close(vals,np.c_[d,v,nom,test]*1000,3e-5)
        for j,p in enumerate(points):
            out=list(p.values())[8:]
            if q[j]==0:
                assert not any(out)
            else:
                close(list(map(float,out)),np.array([v[j],nom[j],test[j]])/abs(d[j]))
        if kind!='exact':continue
        for i,row in enumerate([a for a in rs if a['panel']==label],1):
            ii=q==i
            for model,z in [('data',v),('ad',B/np.sin(theta)+(1-np.cos(theta))*d),('exact',nom)]:
                bc=np.linalg.solve(np.c_[np.ones(2),d[ii]],z[ii])
                close([1000*bc[0],bc[1]],[float(row['D_'+model+'_Hz']),float(row['G_'+model+'_cycles'])])
        # Direct detector-frame integration in ms with a field rotating
        # about z. The trace after one period checks the phase modulo 2pi
        # only, without choosing an alias or sign from that trace.
        for f,target in zip(d[q>0],nom[q>0]):
            def rot(t,z):
                a=2*np.pi*f*t
                u,w,h=2*np.pi*np.array([B*np.cos(a),B*np.sin(a),B/np.tan(theta)])
                return (np.array([[0,-h,w],[h,0,-u],[-w,u,0]])@z.reshape(3,3)).ravel()
            o=solve_ivp(rot,(0,1/abs(f)),np.eye(3).ravel(),method='DOP853',rtol=2e-11,atol=2e-12)
            assert o.success
            close(np.trace(o.y[:,-1].reshape(3,3)),1+2*np.cos(2*np.pi*target/abs(f)),2e-8)
            solves+=1
assert solves==20
print('NMR: 22 digitized frequencies, 40 variants, 240 blocked refits, 10 signed pairs, 20 propagators checked.')
