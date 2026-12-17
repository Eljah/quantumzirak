"""Independent check of angular fits, quantization envelopes, and direct held-out predictions."""
import csv
from itertools import product
import numpy as np

def read(p):
    with open(p) as f:return list(csv.DictReader(f))

def check(row,**kw):
    for k,v in kw.items():np.testing.assert_allclose(float(row[k]),v,atol=2e-8,rtol=2e-8)

def design(a,orders):
    x=np.deg2rad(a)
    return np.column_stack([np.ones_like(a)]+[f(m*x) for m in orders for f in (np.cos,np.sin)])

def errors(x,y):
    e=[]
    for i in range(len(y)):
        ix=np.arange(len(y))!=i
        b=np.linalg.lstsq(x[ix],y[ix],rcond=None)[0]
        e.append(y[i]-x[i]@b)
    return np.mean(np.square(e))**.5

def fit(tag,k,bg,a,y,bounds=None):
    z=design(a,[int(i) for i in str(bg)]+[4])
    row=fits[tag,k,bg]
    h=np.linalg.pinv(z)
    b=np.linalg.lstsq(z,y,rcond=None)[0]
    check(row,n=len(y),cos4=b[-2],sin4=b[-1],amp4=np.linalg.norm(b[-2:]),
          cv_base=errors(z[:,:-2],y),cv_plus4=errors(z,y),
          max_leverage=max(np.diag(z@h)),noise_gain=np.linalg.norm(h[-2:]))
    if bounds is not None:
        end=np.array(list(product(*bounds)))
        v=(end-y)@h[-2:].T
        check(row,color_vector_radius=np.linalg.norm(v,axis=1).max())
    else:assert row['color_vector_radius']=='NA'

def spectra(tag,k):
    vals=[]
    freq=(np.arange(160)-79.5)*(1 if tag in 'ab' else .5)
    for row in read('data/spin_spectra.csv'):
        if row['panel']!=tag:continue
        a=int(row['angle_center_deg'])
        c=np.array([int(row[f'color_{i}']) for i in range(160)])
        assert c.min()>=1 and c.max()<=64
        y=np.average(freq,weights=(c-.5)**k)
        # For an extremal centroid, optimal weights take opposite endpoints
        # below and above the centroid. Evaluate all 161 split points.
        a1=(c-1).astype(float)**k
        a2=c.astype(float)**k
        mask=np.arange(160)[None,:]<np.arange(161)[:,None]
        w=np.concatenate((np.where(mask,a1,a2),np.where(mask,a2,a1)))
        z=(w@freq)/w.sum(1)
        check(centers[tag,k,a],center_Hz=y,color_min_Hz=z.min(),color_max_Hz=z.max())
        vals.append((a,y,z.min(),z.max()))
    a,y,lo,hi=np.array(vals).T
    for bg in (2,123):fit(tag,k,bg,a,y,np.column_stack([lo,hi]))

fits={(r['series'],int(r['power']),int(r['background'])):r for r in read('results/spin_fits.csv')}
centers={(r['panel'],int(r['power']),int(float(r['angle_deg']))):r for r in read('results/spin_centers.csv')}
assert len(fits)==27 and len(centers)==144
for tag in 'abcd':
    for k in (2,4,8):spectra(tag,k)
for r in read('results/spin_closure.csv'):
    phi=r['phi_deg']
    a,y=np.array([(int(s['theta_deg']),float(s['field_nT'])) for s in read('data/spin_heading.csv') if s['phi_deg']==phi]).T
    np.testing.assert_array_equal(a,np.arange(25)*15)
    check(r,field0_nT=y[0],field360_nT=y[-1],difference_nT=y[-1]-y[0])
    fit('phi'+phi,0,123,a[:-1],y[:-1])
print('Spin: 7680 color cells, 144 centroids and sensitivity intervals, 75 markers, 27 paired held-out comparisons verified.')
for orders in ([2,4],[1,2,3,4]):
    print('Zhang: condition',orders,np.linalg.cond(design(np.arange(-55,56,10),orders)))
shapes=read('results/spin_shape.csv')
assert len(shapes)==4
for r in shapes:
    a=np.array([float(fits[r['panel'],k,2][v]) for k in (8,2) for v in ('cos4','sin4')]).reshape(2,2)
    diff=a[0]-a[1]
    check(r,cos4_difference_Hz=diff[0],sin4_difference_Hz=diff[1],amp4_difference_Hz=np.linalg.norm(diff))
raw=read('data/spin_spectra.csv')
for i in (0,24):
    assert [raw[j]['angle_center_deg'] for j in range(i,i+12) if list(raw[j].values())[2:]==list(raw[j+12].values())[2:]]==['5']
print('Two shared rows confirmed. All four line shape checks passed.')
