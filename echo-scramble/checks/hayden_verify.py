"""Independent NumPy verification of all computed columns. Run from module root."""
from pathlib import Path
import csv
import itertools
import numpy as np

def read(loc, case):
    with Path(f'{loc}/hayden_{case}.csv').open() as file:
        return list(csv.reader(file))[1:]

def check(actual, expected):
    np.testing.assert_allclose(np.asarray(actual, float), expected, atol=5.01e-8, rtol=0)

def neg(d,f):
    return max((d+1)*f/2-1,0)

def rows(case, n):
    result = read('results',case)
    assert len(result) == n
    return result

raw=read('data','sweep')
sweep=rows('sweep',10)
assert len(raw)==10
for r,t in zip(raw,sweep):
    assert r[0]==t[0]
    x,p,f,n=map(float,r[1:])
    success=(2+n/p)/6
    check(t[1:], [x,p,f,n,success*p,success,success-2/3,neg(2,success),1/(3*success-1)**2])

pairs=rows('pairs',4)
for row in pairs:
    subset=[r for r in read('data','pairs') if r[0]==row[0]]
    assert [r[1] for r in subset]=='Z0 Z1 Y0 Y1 X0 X1'.split()
    p,pl,ph,f,fl,fh=np.array([r[2:] for r in subset],float).T
    assert np.all((pl<p)&(p<ph)&(fl<f)&(f<fh))
    # Exhaust all 2^12 corners (Java uses only 2^6 success weights).
    corners=np.array(list(itertools.product(*zip(pl,ph))))
    fidelities=np.array(list(itertools.product(*zip(fl,fh))))
    vals=(corners/corners.sum(1)[:,None])@fidelities.T
    fw=np.average(f,weights=p)
    bases=np.average(f.reshape(3,2),weights=p.reshape(3,2),axis=1)
    check(row[1:], [p.mean(),f.mean(),fw,fw-2/3,vals.min(),vals.max(),neg(2,fw),neg(2,vals.min()),*bases])
    if row[0]=='U34':
        assert abs(fw-float(sweep[4][6]))<.0002
        assert abs(p.mean()-float(sweep[4][2]))<.0001
    if row[0]=='C34':
        assert vals.max()<2/3
    else:
        assert vals.min()>2/3

# Generate bases from the discrete Fourier transform and phase permutations.
w=np.exp(2j*np.pi/3)
z=np.eye(3)
x=np.fft.fft(z)/np.sqrt(3)
v=np.array([[1,w,1],[w,1,1],[1,1,w]])/np.sqrt(3)
states=np.vstack([z,x,v,v.conj()])
rho=np.einsum('ki,kj->kij',states,states.conj())
check(rho.sum(axis=0).real,4*z)
# 2-design moment in transposed first tensor factor.
omega=z.flatten()
moment=sum(np.kron(s.T,s) for s in rho)
np.testing.assert_allclose(moment,np.eye(9)+np.outer(omega,omega),atol=1e-12)
data=read('data','qutrit')
for k,row in enumerate(rows('qutrit',2)):
    f=np.array([r[1+k] for r in data],float)
    matrix=np.einsum('k,kij->ij',f,rho)/4
    eig,vec=np.linalg.eigh(matrix)
    for i in [0,2]:
        p=abs(states.conj() @ vec[:,i])**2
        check(np.average(f,weights=p),eig[i])
    groups=f.reshape(4,3)
    check(row[1:],[f.mean(),groups.min(1).mean(),eig[0],eig[2],groups.max(1).mean(),eig[0]-.5,neg(3,eig[0])])
    if k==0: assert eig[0]>.5
    else: assert eig[2]<.5
print('OK: 10 sweeps, 4 x 4096 corners, 12-state second moment, 2 Hermitian spectra.')
