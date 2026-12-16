"""Verify the seasonal/solar alias via direct amplitude modulation, not sideband columns."""
import csv
import numpy as np

def read(file):
    with open(file) as f:
        return list(csv.DictReader(f))

ticks=read('data/optical_ticks.csv')
v,w=zip(*[(float(r['value']),float(r['coordinate_pt'])) for r in ticks if r['axis']=='h'])
b,a=np.polyfit(v,w,1)
t=np.array([(float(r['x_pt'])-a)/b for r in read('data/optical_bins.csv')])/24
phi=t*2*np.pi
d=86400/86164.0905-1
for r in read('results/alias_window.csv'):
    m,k=int(r['harmonic']),int(r['max_seasonal_order'])
    columns=[np.ones_like(t),t]+[trig(phi*j) for j in range(1,5) for trig in (np.cos,np.sin)]
    for j in range(1,k+1):
        columns.extend([trig(phi*m)*mod(phi*j*d) for trig in (np.cos,np.sin) for mod in (np.cos,np.sin)])
    x=np.array(columns).T
    sid=phi*m*(1+d)
    z=np.stack((np.cos(sid),np.sin(sid)),axis=-1)
    u=np.linalg.qr(z)[0]
    sv=np.linalg.svd(u-x@np.linalg.lstsq(x,u,rcond=None)[0],compute_uv=False)
    assert np.allclose(sv,[float(r['max_residual_rms']),float(r['min_residual_rms'])],rtol=1e-7,atol=1e-9)
    if m==k: assert sv[0]<1e-9
print("Verified all 14 sidereal / solar modulation subspaces by QR and SVD.")
