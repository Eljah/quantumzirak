"""Independent least-squares sweep using a direct SVD and explicit intercept."""
import csv
import numpy as np
from scipy.optimize import minimize_scalar


def read(path):
    with open(path + '.csv') as f:
        return list(csv.DictReader(f))


sources = {'final': read('data/rabi_means'),
           'cov': read('data/rabi_cov'),
           'kernel': [r for r in read('results/qnl_kernels') if r['model']=='block40']}
profile = read('results/rabi_profile')
fits = read('results/rabi_fit')
assert len(profile)==69 and len(fits)==9
by_file = {r['file']:float(r['f_mhz']) for r in fits if r['observable']=='final'}
for estimate in fits:
    mode, kind = estimate['file'], estimate['observable']
    channels = []
    for axis in 'YZ':
        data = [r for r in sources[kind] if r['file']==mode and r['axis']==axis]
        t = np.array([float(r.get('duration_ns',r.get('lag_ns'))) for r in data])/1000
        if kind=='final':
            channels.append([int(r['ones_train'])/int(r['n_train']) for r in data])
        else:
            for q in 'IQ':
                channels.append([float(r[('cov_' if kind=='cov' else 'w_')+q]) for r in data])
    step = abs(t[1]-t[0])
    ny = .5/step
    assert int(estimate['n_times']) == len(t)
    np.testing.assert_allclose(np.abs(np.diff(t)),step)
    np.testing.assert_allclose([ny,1/(len(t)*step)],
                     [float(estimate['nyquist_mhz']),float(estimate['spacing_mhz'])],atol=1e-8)
    y = np.array(channels).T
    tss = float(np.sum((y-y.mean(0))**2))
    def score(f,g):
        envelope = np.exp(-g*t)
        a = np.column_stack([np.ones(len(t)),envelope*np.cos(2*np.pi*f*t),
                             envelope*np.sin(2*np.pi*f*t)])
        residual = y - a @ np.linalg.lstsq(a,y,rcond=None)[0]
        return 1 - np.sum(residual**2)/tss

    rows = [r for r in profile if r['file']==mode and r['observable']==kind]
    np.testing.assert_allclose([float(r['decay_per_us']) for r in rows],
                               np.arange(21)*.05 if kind=='final' else [0])
    peaks = []
    for r in rows:
        g = float(r['decay_per_us'])
        # A different frequency grid and Brent's bounded method.
        grid = np.linspace(.005,ny-.005,round((ny-.01)*132)+1)
        i = np.argmax([score(f,g) for f in grid])
        f = grid[i]
        if 0 < i < len(grid)-1:
            opt = minimize_scalar(lambda hz: -score(hz,g), method='bounded',
                                  bounds=(grid[i-1],grid[i+1]), options={'xatol':1e-10})
            assert opt.success
            f = opt.x
        u = score(f,g)
        peaks.append((u,g,f))
        np.testing.assert_allclose(f,float(r['f_mhz']),atol=3e-6,rtol=0)
        np.testing.assert_allclose(u,float(r['r2']),atol=1e-8,rtol=0)
    u,g,f = max(peaks)
    np.testing.assert_allclose([u,g,f],[float(estimate[k]) for k in
            ('r2','decay_per_us','f_mhz')],atol=3e-6,rtol=0)
    np.testing.assert_allclose(score(by_file[mode],g),float(estimate['r2_at_final']),atol=1e-8)
    if mode!='slow':
        other = 'fast' if mode=='middle' else 'middle'
        np.testing.assert_allclose(score(by_file[other],g),float(estimate['r2_at_other_final']),atol=1e-8)
print("Rabi: 69 frequency searches, 9 fits and frequency exchange checked")
