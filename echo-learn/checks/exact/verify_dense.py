"""Cross-check sparse state propagation against full 2^18 states, no pruning."""
import numpy as np
from generate import circuit
from compare import load

def recompute(q, output, mask, gates, mode):
    labels=np.arange(1<<18, dtype=np.uint32)
    count=sum((labels>>j)&1 for j in range(18))
    x=(count==q).astype(float)
    x/=x.sum()
    if mode=='q': x=np.sqrt(x).astype(complex)
    # Big-endian convention for state coordinates in this independent test.
    used=0
    for t in range(18):
        for j in range(t%2,17,2):
            u=gates[t,j]
            if mode=='dephased': u=abs(u)**2
            if mode=='sep':
                u=np.eye(4)
                u[1:3,1:3]=.5
            x=(u@x.reshape(1<<j,4,-1)).reshape(-1)
        if t==17: break
        for j in np.flatnonzero(mask[t]):
            a=x.reshape(1<<int(j),2,-1)
            a[:,1-((output>>used)&1),:]=0.
            used+=1
    assert used==20
    return (abs(x)**2).sum() if mode=='q' else x.sum()

if __name__=='__main__':
    mask,gates=circuit()
    for mode in ('q','dephased','sep'):
        for q in (9,10):
            p=load(mode,q)
            keys=[0,0xfffff,0x58b37,0xaac91,int(p.argmax()),int(p.argmin())]
            diff=[abs(recompute(q,k,mask,gates,mode)/p[k]-1) for k in keys]
            print(mode,q,'max relative discrepancy',max(diff))
            assert max(diff)<1e-10
