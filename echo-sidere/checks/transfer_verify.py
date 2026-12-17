"""Refit both clock models by SVD. Includes synthetic controls and all six splits."""
import csv
import numpy as np

def read(file):
    with open(file+'.csv') as f:
        return list(csv.DictReader(f))

def close(x,y): np.testing.assert_allclose(np.array(x,float),np.array(y,float),rtol=1e-9,atol=6e-8)
v=np.loadtxt("data/optical_bins.csv",delimiter=",",skiprows=1)
def axis(k):
    a=np.array([[r['coordinate_pt'],r['value']] for r in read("data/optical_ticks") if r['axis']==k],float)
    return np.poly1d(np.polyfit(*a.T,1))
t=axis('h')(v[:,1])/24
y=axis('mHz')(v[:,2])
n=np.argmax(np.diff(t))+1
assert n==94
early,left,right=np.split(np.arange(len(t)),[n,(len(t)+n)//2])
sets=dict(across_gap=(np.r_[left,right],early),forward=(left,right),backward=(right,left))
phase=2*np.pi*np.outer(t,np.r_[np.arange(1,5),np.arange(1,5)*86400/86164.0905])
x=np.c_[np.ones(len(t)),t,np.stack((np.cos(phase),np.sin(phase)),axis=2).reshape(len(t),-1)]
for r in read("results/transfer"):
    u,h=sets[r['case']]
    close([len(u),len(h),t[h[0]],t[h[-1]]],[r[k] for k in ('n_fit','n_test','start_day','end_day')])
    q=x[h,:2+2*int(r['solar_removed'])]
    def residual(v):return v-q@np.linalg.lstsq(q,v,rcond=None)[0]
    def calc(b,m):
        p=np.linalg.lstsq(x[u,:m],b[u],rcond=None)[0]
        p[:6]=p[10:14]=0
        return residual(b[h]-x[h,:m]@p)
    def rms(w):return np.mean(w**2)**.5
    base,full=[calc(y,m) for m in [14,18]]
    s=np.linalg.svd(residual(x[h,14:]),compute_uv=False)*(2/len(h))**.5
    close([rms(base),rms(full),rms(full)-rms(base),s[-1],s[0]], [r[k] for k in ('base_mHz','full_mHz','delta_mHz','min_rms_ratio','max_rms_ratio')])
    for c in read('results/transfer_added'):
        if any(r[k]!=c[k] for k in ('case','solar_removed')):continue
        z=y+x[:,14+2*(int(c['m'])-3)+(c['component']=='sin')]*float(c['added_mHz'])
        a,b=[calc(z,m) for m in (14,18)]
        close([rms(a-base),np.mean(a*a-b*b),rms(b-full)],[c['differential_rms_mHz'],c['base_minus_full_mHz2'],0])
print('Transfer: six forecasts, singular values and 48 injections OK')

# Independently match non-overlapping times by candidate distance (one-based file indices).
for d in (47,52,90):
    a=(t[:,None]-t[None,:]-d)*1440
    j,i=np.nonzero(np.abs(a)<=15)
    used=set()
    pairs=[]
    for k in np.argsort(np.abs(a[j,i]),kind='stable'):
        h,g=i[k],j[k]
        if h not in used and g not in used:
            pairs.append((h,g))
            used.update([h,g])
    expected={(int(v['first_row'])-1,int(v['second_row'])-1):float(v['offset_min']) for v in read('results/pairs_index') if int(v['gap_d'])==d}
    assert set(pairs)==set(expected)
    for h,g in pairs:close(expected[h,g],a[g,h])
    for r in read('results/pairs'):
        if int(r['gap_d'])!=d:continue
        h,g=np.array([(h,g) for h,g in pairs if abs(a[g,h])<=int(r['tolerance_min'])]).T
        close([len(g),len(set(np.floor(t[h]))),np.max(np.abs(a[g,h])),rms(y[g]-y[h])],[r[k] for k in ['pairs','early_dates','max_error_min','rms_difference_mHz']])
        for lab,f in [('sun',1.),('star',86400/86164.0905)]:
            v=np.exp(2j*np.pi*int(r['m'])*f*t)
            z=v[g]-v[h]
            s=np.linalg.svd(np.c_[z.real,z.imag],compute_uv=False)*np.sqrt(2/len(z))
            close(s,[r[lab+'_max'],r[lab+'_min']])
print('Pairs: all day-matched differences and harmonic responses OK')
