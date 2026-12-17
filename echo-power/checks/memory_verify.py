"""Rebuild short-lag prediction, native-rate alias model and optional raw checks."""
import csv,struct,sys
from pathlib import Path
import numpy as np

def read(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
def close(x,y,eps=1e-8):
    np.testing.assert_allclose(x,y,rtol=0,atol=eps)
def short():
    group={}
    with open('data/lags.bin','rb') as b:
        assert b.read(4)==b'QZ26'
        for r in read('data/records'):
            n=int(r['n'])
            assert struct.unpack('>iddd',b.read(28))[0]==n
            x=np.frombuffer(b.read(1276),dtype='>i4')/1e9
            u=group.setdefault((r['file'],r['prep'],r['split']),np.zeros((3,127)))
            u[0,63:]+=n*x[:64];u[0,:63]+=n*x[1:64][::-1]
            u[1,63:]+=n*x[64:128];u[1,:63]+=n*x[65:128][::-1]
            u[2,63:]+=n*x[128:192];u[2,:63]+=n*x[192:255][::-1]
        assert not b.read(1)
    def get(u,d):
        t=np.arange(-63,64)
        z=u/(u[0,63]+u[1,63])
        coef=(z*(abs(t)<=d))@np.exp(2j*np.pi*np.outer(t,np.arange(8,30))/64)
        return coef[2],abs(coef[2])/np.sqrt((coef[0]*coef[1]).real)
    tab=read('results/short')
    assert len(tab)==70
    for r in tab:
        k=(r['file'],r['prep'])
        p,ref=get(group[k+('test',)],63)
        q,pred=get(group[k+('pick',)],int(r['max_lag_ns'])//40)
        expected=np.linalg.norm(q-p)/np.linalg.norm(p)
        close([expected,ref[15],pred[15],np.argmax(ref)+8,max(ref)],
              [float(r[key]) for key in ['relative_error','rho_23_test','rho_23_pred','peak_k','peak_rho']])
    print('Short-lag transfer OK',len(tab))

def coef(m):
    return np.hypot(m[:,2],m[:,3])/np.sqrt(m[:,0]*m[:,1])
def check_native(folder):
    d=read('data/native')
    a={method:np.array([[float(r[k]) for k in ['i','q','re','im']] for r in d if r['method']==method]) for method in ['native','pair','even','odd']}
    observed=read('results/fold')
    assert len(observed)==33
    n=a['native']
    r=n[64:31:-1]*[1,1,1,-1]
    b=np.arange(33)
    H=abs((1+np.exp(2j*np.pi*b/128))/4)**2
    pred=H[:,None]*n[:33]+(.25-H)[:,None]*r
    close(a['even']+a['odd'],.5*(n[:33]+r),3e-10)
    for key,x in [('native',n[:33]),('folded',r),('pair',a['pair']),('even',a['even']),('odd',a['odd']),('predicted',pred)]:
        close(coef(x),[float(i[key]) for i in observed])
    if folder:
        import h5py
        # Independent transform of native 20 ns coefficients, then obtain polyphase components.
        sums={k:np.zeros_like(v) for k,v in a.items()}
        total=0
        with h5py.File(Path(folder)/'0.0171.h5') as src:
            for axis in 'XYZ':
                for t in range(32,51,2):
                    g=src['prep_g/meas_'+axis+'/t_'+str(t)]
                    size=len(g['final_ro_results'])
                    ns=np.rint(g['time_axis_binned'][:]*1e9)
                    ix=np.flatnonzero((ns>=t*100-2880)&(ns<t*100-320))
                    y=np.stack([g[q+'_binned'][size//3:2*size//3,ix[0]:ix[-1]+1] for q in 'IQ'])
                    y-=y.mean(1,keepdims=True)
                    vals=np.fft.fft(y,axis=2)
                    even=(vals[:,:,:33]+vals[:,:,64:97])/2
                    odd=(vals[:,:,:33]-vals[:,:,64:97])*np.exp(2j*np.pi*b/128)/2
                    total+=y.shape[1]
                    for name,z in [('native',vals[:,:,:65]),('even',even),('odd',odd),('pair',(even+odd)/2)]:
                        i,q=z
                        c=np.sum(i*q.conj(),axis=0)
                        sums[name]+=np.column_stack(((abs(i)**2).sum(0),(abs(q)**2).sum(0),c.real,c.imag))*y.shape[1]/np.sum(y*y)
        assert total==23600
        for k,u in sums.items():close(u/total,a[k],2e-10)
    print('Native folding OK',bool(folder))
if __name__=='__main__':
    short()
    check_native(sys.argv[1] if len(sys.argv)>1 else None)
