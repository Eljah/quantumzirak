"""Optional independent density-matrix check. Run in the module with NumPy."""
import numpy as np
from csv import DictReader
from pathlib import Path
from math import pi, sqrt
def rows(name):
    with Path(name).open(encoding="utf-8") as f:
        return list(DictReader(f))

if not __debug__:
    raise SystemExit("Run without Python -O")
source=rows("data/reverse_ion.csv")
calc=rows("results/reverse_ion.csv")
assert len(source)==len(calc)==36
basis={'plusX':np.array([1,1])/sqrt(2),'minusY':np.array([1,-1j])/sqrt(2),
       'zero':np.array([1,0]),'one':np.array([0,1])}
Y=np.array([[0,-1j],[1j,0]])
for s,t in zip(source,calc):
    assert s['state']==t['state'] and s['index']==t['index']
    state=basis[s['state']]
    p=float(s['p'])
    M=np.diag([1,sqrt(1-p)])
    E=np.array([[0,sqrt(p*.0355)],[0,0]])
    rho=np.outer(state,state.conj())
    post=M@rho@M
    def F(a):
        return sqrt((state.conj()@a@state/np.trace(a)).real)
    assert abs(F(post)-float(t['F_single_ideal']))<1e-8
    for dephase in (False,True):
        a=rho
        for stage in range(2):
            a=M@a@M + E@a@E.T
            if stage==0 and dephase: a=np.diag(a.diagonal())
            a=Y@a@Y
        assert abs(np.trace(a)-float(t['success_recovery_model']))<1e-8
        key='F_full_dephasing_model' if dephase else 'F_recovery_model'
        assert abs(F(a)-float(t[key]))<1e-8
print('36 ion markers and both two-step channels checked')
source=rows("data/reverse_photon.csv")
calc=rows("results/reverse_photon.csv")
assert len(source)==len(calc)==6
for s,t in zip(source,calc):
    p=float(s['p'])
    M=np.diag([1,sqrt(1-p)])
    X=np.array([[0,1],[1,0]])
    K=X@M@X@M
    assert np.allclose(K,np.eye(2)*sqrt(float(t['success_ideal'])))
    assert abs(.5*float(t['EB_weight_upper'])+float(s['process_fidelity'])-1)<1e-8
    prob=np.array([[.5,0],[.5*(1-p),.5*p]])
    independent=np.outer(prob.sum(1),prob.sum(0))
    m=prob>0
    info=np.sum(prob[m]*np.log2(prob[m]/independent[m]))
    assert abs(info-float(t['I_first_flag_bits_ideal']))<1e-8
print('6 photon markers and filter success probabilities checked')
