"""Full 18-qubit calculation of the layer-1 marginals. Requires NumPy and SciPy."""
import csv
import os
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

L = 18
SITES = (0, 14)


def gate(a, b, c, d, e, f):
    """Compose elementary gates from U1MRC.py with left qubit most significant."""
    def rz(x):
        return np.diag(np.exp(1j*x*np.array([-0.5, 0.5])))

    def ry(x):
        cs, sn = np.cos(x/2), np.sin(x/2)
        return np.array([[cs, -sn], [sn, cs]])

    cx = np.eye(4)[[0, 1, 3, 2]]
    xc = np.eye(4)[[0, 3, 2, 1]]
    return (np.kron(rz(e-np.pi/2), rz(f)) @ xc @
            np.kron(np.eye(2), ry(2*d-np.pi/2)) @ cx @
            np.kron(rz(2*c-np.pi/2), ry(np.pi/2-2*d)) @ xc @
            np.kron(rz(a), rz(b+np.pi/2)))


def evolve(state, layer, diagonal=False):
    # Disjoint pairs. On a fully dephased input the diagonal of the output
    # follows the product of the individual transition matrices |U|^2.
    for j, u in layer:
        matrix = np.abs(u)**2 if diagonal else u
        view = state.reshape(1 << j, 4, -1)
        state = (matrix @ view).ravel()
    return state


def marginal(prob):
    return np.array([prob.reshape(1 << j, 2, -1)[:, 1].sum() for j in SITES])


def compute():
    rng = np.random.RandomState(10)
    mask = rng.binomial(1, 0.1, L*(L-1)).reshape(L-1, L)
    assert np.argwhere(mask[:2]).tolist() == [[0, 11], [1, 0], [1, 14]]
    layers = [[(j, gate(*rng.uniform(0, 4*np.pi, 6))) for j in range(t, L-1, 2)]
              for t in (0, 1)]
    basis = np.arange(1 << L)
    weight = sum((basis >> j) & 1 for j in range(L))
    bit11 = (basis >> (L-1-11)) & 1
    result = {}
    for q in (9, 10):
        dicke = (weight == q).astype(np.complex128)
        state = evolve(dicke / np.linalg.norm(dicke), layers[0])
        bit14=(basis>>(L-1-14))&1
        def p(phi):
            vector=state*np.exp(1j*phi*bit14)
            prob=sum(np.abs(evolve(vector*(bit11==b),layers[1]))**2 for b in (0,1))
            return marginal(prob)[1]
        full=marginal(evolve(abs(state)**2,layers[1],diagonal=True))[1]
        r=next(row for row in table('results/phase_summary') if int(row['Q'])==q)
        expected=next(row for row in table('data/witness13') if int(row['Q'])==q and row['wire']=='14')
        assert abs(full-float(expected['extra']))<1e-11
        assert abs(p(0)-float(expected['usual']))<1e-11
        delta=float(r['shift_rad'])
        assert abs(p(delta)-full)<1e-11
        for row in table('results/phase_scan'):
            if int(row['Q'])!=q or int(row['phase_degrees'])%90:continue
            phi=np.deg2rad(float(row['phase_degrees']))
            assert abs(p(phi)-float(row['local']))<1e-10
            assert abs(p(phi+delta)-float(row['rotation']))<1e-10
        result[q]=full,np.hypot(p(0)-full,p(np.pi/2)-full)
    return result

def table(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))

def check(exact):
    from scipy.stats import binom
    from scipy.signal import fftconvolve
    for row in table('results/phase_power'):
        n=int(row['n'])
        k=int(row['critical_difference'])
        # The null tail is at most twice the upper tail of Bin(2n,.5).
        assert 2*binom.sf(n+k-1,2*n,.5)<=.025<2*binom.sf(n+k-2,2*n,.5)
        size=1-(1-2*binom.sf(n+k-1,2*n,.5))**2
        assert abs(size-float(row['null_size_max']))<1e-8
        if n!=3000:continue
        a,r=exact[int(row['Q'])]
        r*=float(row['retained'])
        vals=[]
        for t in range(46):
            def accept(d):
                grid=np.arange(n+1)
                probs=fftconvolve(binom.pmf(grid,n,a+d),binom.pmf(grid,n,a-d)[::-1])
                return probs[n-k+1:n+k].sum()
            vals.append(1-accept(r*np.cos(np.deg2rad(t)))*accept(r*np.sin(np.deg2rad(t))))
        assert abs(min(vals)-float(row['power_min_grid']))<1e-8
        assert abs(max(vals)-float(row['power_max_grid']))<1e-8
    print('Verified 18-qubit marginal probabilities, four settings, cutoffs and power at 24000 trials.')

if __name__=='__main__':
    check(compute())
