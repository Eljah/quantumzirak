"""Independent cross-checks of level shifts and sinusoidal Allan deviations."""
import csv
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose as close

def read(path):
    with Path(path+'.csv').open(encoding='utf8') as f:
        return list(csv.DictReader(f))

rows = read('results/scales')
levels = read('results/scales_levels')
assert len(rows)==9 and len(levels)==36
for r in rows:
    f = float(r['axial_kHz'])*1e3
    b = float(r['beta_deg'])*np.pi/180
    grad = -(171.93584*1.66053906892e-27)*(2*np.pi*f)**2/1.602176634e-19
    close(grad, float(r['gradient_V_m2']), rtol=1e-11)
    # The four sublevel factors (15, 9, -3, -21) sum to zero.
    q = -.0297*1.602176634e-19*(5.29177210544e-11)**2
    pref = 2*np.pi*q*grad/(84*6.62607015e-34)
    omega = pref*(3*np.cos(b)**2-1)*np.array([15,9,-3,-21])
    mm = np.arange(.5,4.)**2
    k,off = np.polyfit(mm,omega,1)
    close([float(v['omega_rad_s']) for v in levels if v['setting']==r['setting']],omega,atol=1e-12)
    close([float(r[x]) for x in ('omega_half_rad_s','kappa_m2_rad_s','nu_half_mHz','absolute_ratio',
          'absolute_kappa_max_beta_rad_s','four_abs_kappa_rad_s','four_nu_half_mHz')],
          [off+k/4,k,omega[0]*500/np.pi,abs(omega[0]/k),6*abs(pref),4*abs(k),omega[0]*2000/np.pi],rtol=1e-9)
    if r['setting']=='yeh_fit':
        close([float(r[x]) for x in ('theta_abs_from_123_level','theta_abs_from_123_m2')],
              [.0297*.123/abs(omega[0]),.0297*.123/abs(k)],rtol=2e-8)

signal, = [r for r in read('data/signals') if r['order']=='4' and r['channel']=='kappa']
amplitude = {'slope':float(signal['observed'])/(2*4.4*.13),
             'matched':abs(float(signal['matched_rad_s']))/(2*.13)}
obs = {int(r['tau_s']):r for r in read('data/allan')}
assert len(obs)==10
pred = read('results/allan_probe')
assert len(pred)==20
# Direct integration of adjacent means in two orthogonal phases.
# Eigenvalues of their difference covariance give phase extrema.
tmax = 8*3600
w = 8*np.pi/86164.0905
nodes, weights = np.polynomial.legendre.leggauss(48)
for row in pred:
    tau = int(row['tau_s'])
    amp = amplitude[row['model']]
    def means(t):
        return np.exp(1j*w*(np.asarray(t)[:,None]+tau*(1+nodes)/2)) @ (weights/2)
    def limits(t,wt):
        z = amp*(means(t+tau)-means(t))
        basis = np.vstack([z.real,z.imag])
        return np.sqrt(np.linalg.eigvalsh((basis*wt)@basis.T/2))
    cmin,cmax = limits((1+nodes)*(tmax-2*tau)/2,weights/2)
    grid = np.arange(0,tmax-2*tau+1,tau)
    assert len(grid)==int(row['n_differences'])
    bmin,bmax = limits(grid,np.ones(len(grid))/len(grid))
    rms = np.hypot(cmin,cmax)/np.sqrt(2)
    close([float(row[key]) for key in ('phase_rms','continuous_min','continuous_max','blocks_min','blocks_max')],
          [rms,cmin,cmax,bmin,bmax], rtol=1e-10)
    center, upper = (float(obs[tau][k]) for k in ['adev','bar_high'])
    close([float(row[k]) for k in ['rms_over_marker','min_over_top','amplitude_equivalent_to_top']],
          [rms/center,min(cmin,bmin)/upper,amp*upper/min(cmin,bmin)],atol=5.1e-8)
print('OK: level shifts, fitted coefficients, Allan phase extrema for 10 averaging times and 2 responses')
