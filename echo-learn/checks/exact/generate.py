"""Generate mask, check gate convention and schedule a joint probability calculation."""
from pathlib import Path
import numpy as np

def unitary(theta):
    # Two qubits in order |q_i q_(i+1)>.
    def rz(x): return np.diag(np.exp(1j*x*np.array([-0.5,0.5])))
    def ry(x):
        c,s=np.cos(x/2),np.sin(x/2)
        return np.array([[c,-s],[s,c]])
    a,b,c,d,e,f=theta
    eye=np.eye(2)
    eye4=np.eye(4)
    cx=eye4[[0,1,3,2]]
    xc=eye4[[0,3,2,1]]
    pre=np.kron(rz(a),rz(b))
    post=np.kron(rz(e),rz(f))
    out=(post @ np.kron(rz(-np.pi/2),eye) @ xc @ np.kron(eye,ry(2*d-np.pi/2))
         @ cx @ np.kron(rz(2*c-np.pi/2),ry(np.pi/2-2*d)) @ xc @ np.kron(eye,rz(np.pi/2)) @ pre)
    z=np.exp(1j*(c-np.pi/4))
    w=-1j*z*np.cos(2*d)
    v=z*np.sin(2*d)
    compressed=post@np.array([[z.conjugate(),0,0,0],[0,w,v,0],[0,v,w,0],[0,0,0,z.conjugate()]])@pre
    assert np.allclose(compressed,out,atol=3e-15,rtol=0)
    return compressed

def circuit(seed=10):
    rng=np.random.RandomState(seed)
    mask=rng.binomial(1,0.1,17*18).reshape(17,18)
    gates={}
    for layer in range(18):
        for j in range(layer%2,17,2):
            gates[layer,j]=unitary(4*np.pi*rng.rand(6))
    return mask,gates

if __name__=='__main__':
    mask,gates=circuit()
    assert mask.sum()==20
    with Path('circuit.txt').open('w') as f:
        live=0
        groups=[]
        for t in range(16,-1,-1):
            bits=[i for i,x in enumerate(mask[t]) if x]
            live |= sum(1<<i for i in bits)
            kept=[]
            for i in range(t%2,17,2):
                if live & (3<<i):
                    live |= 3<<i
                    kept.append(i)
            groups.append((t,kept,bits))
        for t,kept,bits in reversed(groups):
            print(t,kept,bits)
            print(len(kept), len(bits), *bits,file=f)
            for i in kept:
                u=gates[t,i]
                print(i, *u.ravel()[[0,5,6,9,10,15]].view(float).tolist(),file=f)
