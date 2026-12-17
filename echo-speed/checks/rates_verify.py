"""Independent coordinate and least squares check of all five output tables."""
from pathlib import Path
import csv
import numpy as np

def rows(name, **kw):
    path = ('data/' if name in ('marks','ticks') else 'results/')+'rates_'+name+'.csv'
    with Path(path).open() as f:
        return [r for r in csv.DictReader(f) if all(r[k]==str(v) for k,v in kw.items())]

def take(rs,key):
    return np.array([float(r[key]) for r in rs])

def eq(a,b):
    np.testing.assert_allclose(a,b,rtol=5e-9,atol=1e-8)

def line(fig,axis,shift=0):
    r=rows('ticks',fig=fig,axis=axis)
    return np.poly1d(np.polyfit(take(r,'pixel')+shift,take(r,'value'),1))

assert list(map(lambda k:len(rows(k)),['marks','ticks','cal','vector','fits','summary','stress']))==[27,28,10,22,48,4,256]
for fig in (12,13,14):
    xmap,ymap=line(fig,'x'),line(fig,'y')
    for method,col in [('centroid','y_px'),('mid','mid_y_px')]:
        if fig==12:
            r=rows('marks',fig=12)
            c=rows('cal',method=method)
            x=xmap(take(r,'x_px')); y=ymap(take(r,col))
            b,a=np.polyfit(x,y,1)
            eq(take(c,'field_nT'),x);eq(take(c,'delay_ns'),y)
            eq(take(c,'intercept_ns'),a);eq(take(c,'slope_ns_nT'),b)
            eq(take(c,'fit_ns'),a+b*x)
            continue
        v=rows('vector',fig=fig,method=method)
        x,y=map(lambda k:rows('marks',fig=fig,channel=k),('Bx','By'))
        a=xmap((take(x,'x_px')+take(y,'x_px'))/2)
        z=ymap(take(x,col))+1j*ymap(take(y,col))
        ph=np.angle(z,deg=True)
        eq(take(v,'setting'),a)
        if fig==14: assert np.max(abs(a-np.arange(480,1441,240)))<1
        for field,values in [('Bx_nT',z.real),('By_nT',z.imag),('norm_nT',abs(z)),('angle_deg',ph)]:
            eq(take(v,field),values)
            for r in rows('fits',fig=fig,method=method,variable=field):
                D={'constant':np.ones((len(a),1)), 'linear':np.c_[np.ones(len(a)),a],
                   'inverse':np.c_[np.ones(len(a)),1/a]}[r['model']]
                pinv=np.linalg.pinv(D)
                coef=pinv@values
                H=D@pinv
                err=values-H@values
                eq([float(r[k]) for k in ('intercept','slope','rms','leave_one_out_rms')],
                   [coef[0],coef[1] if len(coef)>1 else 0,np.mean(err**2)**.5,np.mean((err/(1-H.diagonal()))**2)**.5])
        [s]=rows('summary',fig=fig,method=method)
        eq(list(map(float,list(s.values())[2:])), [(z[-1]-z[0]).real,(z[-1]-z[0]).imag,
            100*(abs(z[-1]/z[0])-1), np.angle(z[-1]/z[0],deg=True),np.polyfit(a,ph,1)[0]])
    if fig==12: continue
    px=np.array([float(r['y_px']) for r in (x[0],y[0],x[-1],y[-1])])
    for row in rows('stress',fig=fig):
        shift=np.array([1 if j=='1' else -1 for j in f"{int(row['mask']):07b}"[::-1]])
        u,v,s,t=line(fig,'y',shift[:3])(px+2*shift[3:])
        ratio=(s+1j*t)/(u+1j*v)
        eq(list(map(float,list(row.values())[2:])),[s-u,t-v,100*(abs(ratio)-1),np.angle(ratio,deg=True)])
print("Rotating field: 27 marks, 28 ticks, 48 least-squares comparisons and 256 perturbations verified.")
