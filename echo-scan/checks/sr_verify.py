"""Recompute Sr probabilities with six-dimensional complex matrix exponentials."""
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares


def read(stem):
    with Path(stem + ".csv").open() as f:
        return list(csv.DictReader(f))


data = read("data/sr_map")
assert len(data) == 2750
for n, r in enumerate(data):
    ion, i, j = n//1375 + 1, (n//25)%55 + 1, n%25
    assert [int(r[k]) for k in ("ion", "row", "col", "t_us", "phi_deg")] == [ion,i,j,600*i,15*j]
    assert float(r["p"]) == (int(r["bin"])+.5)/64
obs = np.array([float(r["p"]) for r in data]).reshape(2,55,25)
ion, i, _ = np.indices(obs.shape) + 1
t = np.arange(1, 56)[:,None] * .0006
phi = np.deg2rad(np.arange(25)*15)
m = np.arange(-2.5, 3.)
up = np.diag(np.sqrt(2.5*3.5-m[:-1]*m[1:]), -1)
X, Y = (up+up.T)/2, (up-up.T)/(2j)
m4 = 35*m**4 - (30*2.5*3.5 - 25)*m**2
D = (m4-m4.mean())/np.ptp(m4)
np.testing.assert_allclose(D, [.2,-.6,.4,.4,-.6,.2], rtol=0, atol=1e-15)


def prob(pulse_us, k, b, f, a, dc, h, j, lam=0.):
    # Same free intervals for all pulse widths. H is in angular units.
    H = np.diag(k*m**2 + lam*D)
    hp = H*(pulse_us*1e-6)
    half = expm(.5j*(hp+np.pi*X))
    w = expm(.00015j*H)
    u = w @ expm(1j*(hp-np.pi*Y)) @ w @ w @ expm(1j*(hp+np.pi*Y)) @ w
    psi = half[:,1]
    states = []
    for row in t:
        psi = u@psi
        states.append(psi)
    amp = np.array(states)*half[1,:]
    phase = np.exp(1j*(phi+b*t+f)[:,:,None]*m)
    ideal = np.abs(np.sum(amp[:,None,:]*phase, axis=2))**2
    return dc+j*t+a*np.exp(-h*t)*ideal


def rms(x):
    return np.sqrt(np.mean(x*x))


def mask(key):
    return {"all":ion>0, "1":ion==1, "2":ion==2, "odd":i%2==1, "even":i%2==0,
            "early":i<=28, "late":i>=29}[key]


replay = read("results/sr_replay")
assert len(replay) == 1375
for k, r in enumerate(replay):
    i0,j0 = divmod(k,25)
    assert [int(r[s]) for s in ("row","col","t_us","phi_deg")] == [i0+1,j0,(i0+1)*600,15*j0]
    assert [float(r[s]) for s in ("ion1","ion2")] == list(obs[:,i0,j0])

rows = read("results/sr_fit")
assert len(rows) == 42
for r in rows:
    train = mask(r["sample"])
    width = float(r["pulse_us"])
    theta = [float(r[key]) for key in ("k","b","f","a","dc","h","j","lambda")]
    if r["model"] == "base":
        assert theta[-1] == 0
    residual = prob(width,*theta) - obs
    np.testing.assert_allclose(rms(residual[train]), float(r["rmse"]), atol=2e-8, rtol=0)
    if not np.all(train):
        np.testing.assert_allclose(rms(residual[~train]), float(r["test_rmse"]), atol=2e-8, rtol=0)
    if r["sample"] == "all" and width == 8.99:
        pred = np.array([float(v[r["model"]]) for v in replay]).reshape(55, 25)
        np.testing.assert_allclose(pred, residual[0]+obs[0], rtol=0, atol=5e-9)
    initial = [68., 6., .016, .91, .01, 26., 5.]
    if r["model"] == "rank4":
        initial.append(0.)
    fit = least_squares(lambda x: (prob(width,*x)-obs)[train], initial, ftol=1e-12,
                        xtol=1e-12, gtol=1e-12)
    assert fit.success
    np.testing.assert_allclose(rms(fit.fun), float(r["rmse"]), rtol=0, atol=2e-8)
    np.testing.assert_allclose(fit.x, theta[:len(initial)], rtol=0, atol=8e-4)
print("Sr maps: 42 fits replayed, including test sets and 42 independent optimizations and both replay maps")

for v in read('results/sr_bins'):
    group=v['sample']
    test=~mask(group) if group!='all' else mask(group)
    pair=[r for r in rows if (r['pulse_us'],r['sample'])==(v['pulse_us'],group)]
    assert len(pair)==2 and sum(test.ravel())==int(v['cells'])
    p0,p1=[np.broadcast_to(prob(float(r['pulse_us']), *[float(r[key]) for key in
          ("k","b","f","a","dc","h","j","lambda")]),obs.shape)[test] for r in pair]
    limits=[]
    for sign in [-1,1]:
        y=obs[test]+sign*np.sign(p1-p0)/128
        limits.append(np.mean((p0-y)**2-(p1-y)**2))
    np.testing.assert_allclose(limits,[float(v['min_gain']),float(v['max_gain'])],atol=1e-10)
print("Sr quantization bounds checked")
