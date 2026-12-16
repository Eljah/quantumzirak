"""Independent NumPy check. Run from echo-watch after measure.Replicate.

Recompute k=36 by FFT. Enumerate sign patterns against each actual null,
including both sides of the reported projection confidence limits. No use
of subset order statistics, Java group coefficients or random sampling.
"""
import csv
from pathlib import Path
import numpy as np


def read(path):
    with Path(path).open(newline='') as f:
        return list(csv.DictReader(f))


def assert_near(value, expected, tol=1e-13):
    np.testing.assert_allclose(value, float(expected), rtol=0, atol=tol)


def recover(name, mode, dt):
    with Path('data',name+'_steps.txt').open() as f:
        data = [r for r in csv.reader(f) if r[3]==mode and int(r[4])==dt]
    assert sorted((r[1],int(r[2])) for r in data)==[
        (axis,t) for axis in 'XYZ' for t in range(4400,5001,100)]
    x = np.array([r[6:] for r in data],dtype=np.float64)
    assert x.shape==(21,3200//dt) and np.isfinite(x).all()
    x = x / x.mean(axis=1,keepdims=True) - 1
    coefficients = np.fft.rfft(x,axis=1)[:,36] * (2/x.shape[1])
    return np.array([r[1] for r in data]),np.array([int(r[5]) for r in data]),coefficients


def counts(samples):
    """Two-sided exact tests of zero on columns. Global reversal is redundant."""
    samples = np.array(samples).T
    m, n = samples.shape
    total = 1 << (m-1)
    observed = np.abs(samples.sum(axis=0))
    ge = np.zeros(n,np.int64)
    block = 4096
    for start in range(0,total,block):
        masks = np.arange(start,min(total,start+block),dtype=np.int64)
        signs = 1 - 2*((masks[:,None] >> np.arange(m)) & 1)
        signed = np.einsum('ij,jk->ik',signs,samples,optimize=False)
        ge += (np.abs(signed) >= observed - 1e-14).sum(axis=0)
    return ge,total


if not __debug__:
    raise SystemExit("Run with checks enabled")
specs = [('0.0171','binned',20,'weak'), ('0.0103','recovered',20,'recheck'),
         ('0.0103','binned',40,'other'), ('0.0103','filtered',20,'other')]
series = [recover(name,'binned' if mode=='recovered' else mode,dt)
          for drive, mode, dt, name in specs]
ref = series[0][2].mean()
new = series[1][2]
projection = np.real(new * ref.conjugate()/abs(ref))
sens, = read('results/replication_sensitivity.csv')
assert_near(abs(ref),sens['reference_amplitude'])
assert_near(projection.mean(),sens['projection'])
lo,hi = float(sens['lower95']),float(sens['upper95'])
assert lo < projection.mean() < hi
delta = 1e-10
limits = (lo-delta,lo+delta,hi-delta,hi+delta)
ge,total = counts([item[2] for item in series]+[new-ref]+[projection-b for b in limits])
assert total==int(sens['patterns']) and ge[4]==int(sens['ge_reference_vector'])
assert_near(ge[4]/total,sens['p_reference_vector'],6e-13)
assert np.array_equal(ge[5:]/total>=.05,[False,True,True,False])
print('Reference vector',ge[4],total,ge[4]/total)
for b,hits in zip(limits,ge[5:]):
    print('Projected null',format(b,'.14g'),'hits',hits,'p',hits/total)

results = read('results/replication.csv')
assert len(results)==16
for j,((drive,mode,dt,_),(axes,sizes,z)) in enumerate(zip(specs,series)):
    for axis in ('XYZ','X','Y','Z'):
        row, = [r for r in results if (r['drive'],r['mode'],int(r['step_ns']),r['axis'])
                ==(drive,mode,dt,axis)]
        selected = np.isin(axes,list(axis))
        avg = z[selected].mean()
        assert int(row['groups'])==selected.sum() and int(row['records'])==sizes[selected].sum()
        for value,key in [(avg.real,'real'),(avg.imag,'imag'),(abs(avg),'amplitude')]:
            assert_near(value,row[key])
        assert_near(np.angle(avg,deg=True),row['phase_deg'],6e-8)
        assert_near(np.cos(np.angle(avg/ref)),row['cos_to_reference'],6e-10)
        if axis=='XYZ':
            hits,num = ge[j],total
            print(drive,mode,dt,axis,hits,num,hits/num)
        else:
            hits_all,num = counts([z[selected]])
            hits = hits_all[0]
        assert hits==int(row['ge']) and num==int(row['patterns'])
        assert_near(hits/num,row['p_fixed'],6e-13)
print('Verified all 16 tests, the reference vector and both confidence limits.')
