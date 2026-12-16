"""Independent NumPy simulation of Fig. 7 and Fig. 13 and checks of the reported tables."""
import csv
import numpy as np
from pathlib import Path
def rows(name):return list(csv.DictReader(Path(name+'.csv').open()))
def check(a,b):np.testing.assert_allclose(a,b,atol=2e-8,rtol=0)
def simulator(perth,psi):
    n=6 if perth else 7
    x=np.zeros([2]*n,dtype=complex)
    x[(slice(None),1,0,0,1)+((0,) if perth else (0,0))]=psi
    X=np.array([[0,1],[1,0]])
    H=np.array([[1,1],[1,-1]])/np.sqrt(2)
    Y=np.array([[0,-1j],[1j,0]])
    def gate(a,u):
        x[:]=np.moveaxis(np.tensordot(u,x,axes=(1,a)),0,a)
    def cx(a,b):
        j=[slice(None)]*n
        j[a]=1
        x[tuple(j)]=np.flip(x[tuple(j)],axis=b-1)
    def u(a,b,c):
        for t in range(2):
            for k,l in [(a,b),(b,c),(c,a)]:
                j=[slice(None)]*n
                j[k]=j[l]=1
                x[tuple(j)]*=-1
            if not t:
                for k in a,b,c:gate(k,H)
    gate(2,H);cx(2,3);gate(5,H)
    if not perth:cx(5,6)
    u(0,1,2);u(3,4,5)
    if not perth:
        cx(2,3);gate(2,H)
        return np.array([[np.sum(abs(x[:,p,t&1,t>>1,p,:,out])**2) for out in range(2)] for p in range(2) for t in range(4)])
    # Fig. 13 measures q4 mid-circuit, then uses it again, so condition on each retained value.
    out=[]
    for p in range(2):
        prev=x.copy()
        x[:,1-p]=0;x[:,:,:,:,1-p]=0
        gate(2,Y);u(2,4,5);gate(5,Y)
        out.append([np.sum(abs(x[:,:,:,:,1,t])**2) for t in range(2)])
        x[:]=prev
    return np.array(out)
if not __debug__:raise RuntimeError("Run with checks enabled")
ref=rows('results/coherent_ideal')
for device in (False,True):
    for b,v in enumerate([[1,0],[0,1]]):
        sel=[r for r in ref if r['input']==str(b) and (r['device']=='Perth')==device]
        check(simulator(device,v),[[float(r['p0_joint']),float(r['p1_joint'])] for r in sel])
def data(device):
    hist=np.zeros((2,16 if device else 32),dtype=int)
    for r in rows('data/coherent_ibm'):
        if (r['device']=='Perth')==device:hist[int(r['input']),int(r['outcome'],2)]=int(r['count'])
    return tuple((np.repeat(np.arange(hist.shape[1]),h)) for h in hist)
n,p=data(False),data(True)
mah=[]
for r in rows('results/coherent_ibm'):
    rule=r['rule'];m=0;nc=0
    for b in [[0],[1],[0,1]][int(r['input']) if r['input']!='both' else 2]:
        x=(p if rule=='P_Grover' else n)[b]
        if rule=='P_Grover': pred=x//8
        else:
            if rule=='N_Bell00':x=x[(x&6)==0]
            if rule=='N_q3zero':x=x[(x&4)==0]
            pred=(x//16)^(((x//4)%2) if rule=='N_xor' else 0)
        m+=len(pred);nc+=(pred==b).sum()
    tot=40000 if r['input']=='both' else 20000
    check([float(v) for v in list(r.values())[2:]],[tot,m,nc,m/tot,nc/m,nc/tot])
for r in rows('results/coherent_patterns'):
    i=int(r['outcome'],2);a,b=[(x==i).sum() for x in n]
    check([a,b,int(b>a),abs(b-a)],list(map(int,list(r.values())[1:])))
for i,x in enumerate(n):
    z=(x//16);d=((z^((x//4)%2))==i).astype(int)-(z==i)
    mah.append(d)
for r,dd in zip(rows('results/coherent_paired'),[mah[:1],mah[1:],mah]):
    d=np.concatenate(dd);se=np.sqrt(sum(len(a)*a.var(ddof=1) for a in dd))/len(d)
    check(list(map(float,list(r.values())[1:])),[len(d),(d==1).sum(),(d==-1).sum(),d.mean(),se,d.mean()-1.96*se,d.mean()+1.96*se])
rho={}
for r in rows('results/coherent_classical'):
    x,y,z=map(float,[r['x'],r['y'],r['z']])
    u=np.array([[1+z,x-1j*y],[x+1j*y,1-z]])/2
    lo=np.linalg.eigvalsh(u)[0];assert lo>=0
    check([lo,1-2*lo],[float(r['min_eigenvalue']),float(r['bloch_norm'])])
    rho[int(r['measured_z']),int(r['flag'])]=u
cases={'Z+':np.array([1,0]),'Y+':np.array([1,1j])/np.sqrt(2),'Z-':np.array([0,1])}
for r in rows('data/coherent_ion'):
    psi=cases[r['input']];flags=[1] if r['selection']=='Bell' else [0,1]
    model=sum(abs(psi[z])**2 * rho[z,h]/len(flags) for h in flags for z in range(2))
    check(psi.conj()@model@psi,float(r['fidelity']))
a=np.array([[float(r[k]) for k in ['fidelity','bar_lo','bar_hi']]for r in rows('data/coherent_ion')]).reshape(2,3,3)
y=np.column_stack((a[0,:,0],a[1,:,0],a[1,:,0]-a[0,:,0],a[1,:,1]-a[0,:,2],a[1,:,2]-a[0,:,1]))
check(np.vstack((y,y.mean(axis=0))),[[float(x) for x in list(r.values())[1:]]for r in rows('results/coherent_ion')])
print('Coherent: IBM simulations and post-selection, matched deltas, ion instrument checked')
