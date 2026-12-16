"""Independent checks from module/ with NumPy and SciPy, no PDFs needed."""
import csv
import numpy as np
from scipy.optimize import least_squares
from scipy.integrate import trapezoid
def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))
def check(row,cols,expect,eps=1e-7):
    np.testing.assert_allclose([float(row[k]) for k in cols.split()],expect,rtol=0,atol=eps)
raw=read('data/many_signal')
pts=read('data/many_points')
assert len(raw)==174 and len(pts)==32
def xy(records):
    x,y=np.array(sorted(records),float).T
    assert (np.diff(x)>0).all()
    return x,y
def signals(g,d):
    t,m=xy([(r['scaled_ms'],r['normalized_echo']) for r in raw if r['series']==g and r['delta']==d])
    j=np.flatnonzero(m<.5)[0]
    return np.interp(.5,m[j-1:j+1][::-1],t[j-1:j+1][::-1]),np.interp(.25,t,m)
for r in read('results/many_signal_stats'):
    t1,a=signals('8P',r['delta'])
    t2,b=signals('16P',r['delta'])
    check(r,'t50_8P_ms t50_16P_ms t50_ratio echo_gain',[t1,t2,t2/t1,b-a])
def group(k):
    return xy([(r['x'],r['y']) for r in pts if r['series']==k])
for r in read('results/many_match'):
    x,y=group(r['series'])
    u=float(r['x'])
    z=np.interp(u,x,y)
    check(r,'y T3_over_T2 T3_over_Tsigma',[z,1/z,u/z])
    assert float(r['y_low_5px'])<z<float(r['y_high_5px'])
for r in read('results/many_contrast'):
    (a,b),(c,d)=map(group,r['comparison'].split('-'))
    z=np.unique(np.r_[a,c])
    z=z[(z>=max(a.min(),c.min()))&(z<=min(a.max(),c.max()))]
    dy=np.interp(z,a,b)-np.interp(z,c,d)
    check(r,'min_delta_y max_delta_y mean_delta_y',[dy.min(),dy.max(),trapezoid(dy,z)/np.ptp(z)])
for r in read('results/many_fit'):
    x,y=group(r['series'])
    h=float(r['h'])
    def resid(t):
        return x*np.sqrt(1+t[0]**2/(x*x+h*h))-y
    def solve(skip):
        return least_squares(lambda t:resid(t)[np.arange(len(x))!=skip],[.15],
             ftol=1e-13,xtol=1e-13,gtol=1e-13).x
    R=solve(-1)
    rms=lambda u:np.sqrt(np.mean(np.square(u)))
    loo=rms([resid(solve(i))[i] for i in range(len(x))])
    check(r,'R rmse loo_rmse identity_rmse',[R[0],rms(resid(R)),loo,rms(x-y)])
print("Many: independent reconstruction passed")
