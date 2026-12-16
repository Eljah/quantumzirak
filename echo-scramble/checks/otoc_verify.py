"""Independent standard-library arithmetic checks. Run from the module root."""
import csv
import math
import statistics as st

def table(file):
    with open(file, encoding='utf-8') as stream:
        return list(csv.DictReader(stream))

def close(actual, expected):
    if not math.isclose(float(actual), expected, abs_tol=6e-8):
        raise AssertionError((actual,expected))

raw = table('data/otoc_s13b.csv')
pairs = table('results/otoc_echoes.csv')
assert len(raw) == len(pairs) == 100
a, b, c = [], [], []
for i, (r, p) in enumerate(zip(raw, pairs)):
    assert int(r['i']) == int(p['i']) == i
    a.append(.05*(219-int(r['y0_px']))/116)
    b.append(abs(.2*(121.25-int(r['y1_px']))/151))
    c.append(.1*(118.5-int(r['y2_px']))/100.5)
    close(p['c_no_butterfly'],c[-1]/a[-1])
    close(p['c_clifford'],c[-1]/b[-1])
summary, = table('results/otoc_controls.csv')
close(summary['mean_sigma0'],st.mean(a))
close(summary['mean_abs_sigma1'],st.mean(b))
close(summary['median_abs_sigma1_over_sigma0'],st.median(y/x for x,y in zip(a,b)))
close(summary['pearson'],st.correlation(a,b))
limits = table('results/otoc_sensitivity.csv')
assert len(limits)==10
for r in limits:
    pad = int(r['px'])
    ref = r['normalization']=='clifford'
    for suffix, sign in [('min',-1),('max',1)]:
        den = b if ref else a
        v = [max(0.,abs(z)+sign*pad/1005)/(d-sign*pad/(755 if ref else 2320)) for z,d in zip(c,den)]
        close(r['n_out_'+suffix],sum(i>1 for i in v))
        close(r['rms_excess_'+suffix],math.sqrt(st.mean(max(i-1,0)**2 for i in v)))
        close(r['n_abs_ref_gt_echo_'+suffix],sum(y+sign*pad/755>x-sign*pad/2320 for x,y in zip(a,b)))
        if not pad:
            assert math.sqrt(st.mean(max(i-1,0)**2 for i in v))<=float(r['paper_rmse'])

def log_axis(px, tick, step):
    return 10**(-1-(float(px)-tick)/step)
inputs = table('data/otoc_matched.csv')
metrics = table('results/otoc_reconstructed.csv')
assert len(inputs) == len(metrics) == 4
points = {}
for r, m in zip(inputs,metrics):
    main = r['panel']=='4B'
    tick,step = (175,209) if main else (163.5,247.5)
    sd = log_axis(r['signal_px'],tick,step)
    e = log_axis(r['error_px'],tick,step)
    sampling = log_axis(r['stat_px'],*( (98.5,343.5) if main else (tick,step) ))
    net = math.sqrt(e**2-sampling**2)
    for col,value in zip(('ideal_sd','rmse','stat_est','net_rms','snr_calculated'),(sd,e,sampling,net,sd/e)):
        close(m[col],value)
    assert abs(float(m['snr_read'])-sd/e)<0.01
    points[(r['ns'],r['nd'])] = (sd,e,sd/e,net)
contrasts = table('results/otoc_contrast.csv')
assert len(contrasts)==2
for r in contrasts:
    u,v = (points[r['ns'],r[k]] for k in ('nd_high','nd_low'))
    for col,x,y in zip(('sd_ratio','rmse_ratio','snr_ratio','net_ratio'),u,v):
        close(r[col],x/y)
    for name in ('rmse','snr'):
        assert float(r[name+'_min_2px']) < float(r[name+'_ratio']) < float(r[name+'_max_2px'])
print('OTOC checks passed for 100 circuits and two matched iSWAP counts')
