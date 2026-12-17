"""Direct HDF5 checks of all lags, spectra, window contrasts and injections.
Run OPENBLAS_NUM_THREADS=1 python checks/raw_diagnostics_verify.py DIR from echo-power.
No imported moments or fitted coefficients are used.
"""
import sys
from pathlib import Path

import h5py
import numpy as np
from raw_power_verify import SEARCH, MAIN, CONTROL, BINS, signs, read

FS = np.array([3.125, 5., 5.078125, 9.25, 10.15625, 10.9375])
AMPLITUDE = np.array([0, .0025, .005, .0075, .01, .0125, .015, .0175, .02,
                      .025, .03, .04, .05])
hann = (1 - np.cos(2*np.pi*np.arange(64)/63)) / 2
hann /= np.sqrt(np.mean(hann**2))
W = np.exp(-2j*np.pi*.04*np.outer(np.arange(64), np.r_[FS-1/2.56,FS,FS+1/2.56]))
LAG = np.arange(64)


def load(g, t):
    ns = np.rint(g['time_axis_binned'][:] * 1e9).astype(int)
    ix = np.flatnonzero((ns >= t-2880) & (ns < t-320))
    assert len(ix) in (64,128)
    assert np.array_equal(ns[ix], np.arange(t-2880,t-320,2560//len(ix)))
    n = len(g['final_ro_results'])
    stop = 2*n//3
    x = np.stack([g[key][:stop,ix[0]:ix[-1]+1] for key in ('I_binned','Q_binned')])
    return np.split(x.reshape(2,stop,64,-1).mean(axis=-1), [n//3], axis=1)


def measures(x, rng, test, primary):
    x = x - x.mean(axis=1,keepdims=True)
    n = x.shape[1]
    norm = np.sum(x**2)
    # With 128-point zero padding, IFFT of cross products gives linear lag sums.
    padded = np.fft.rfft(x, n=128, axis=2)
    i, q = padded
    auto = np.sum(abs(padded)**2,axis=1)/norm
    cross = np.sum(i.conj()*q,axis=0)/norm
    lag = np.fft.irfft(np.vstack((auto,cross,cross.conj())),axis=1)[:, :64]
    # Standard DFT uses the opposite cross convention relative to lag I[t] Q[t+d].
    h = np.fft.rfft(x*hann,axis=2)
    spec = np.vstack((auto[:,::2],cross[::2].real,-cross[::2].imag,
                      np.sum(abs(h)**2,axis=(0,1))/norm))
    win = None
    if test:
        values=[]
        for a in (x,x*hann):
            left,middle,right = np.split(np.sum(abs(a@W)**2,axis=(0,1)),3)
            values.append(2*middle/(left+right)-1)
        win = np.stack(values)
    phase = rng.random(n)*2*np.pi
    injected = None
    if primary:
        # At exactly 16 cycles, a real unit cosine has DFT coefficient 32 exp(i phi).
        # Normalize the perturbation by the combined observed sample variance.
        phasor = np.exp(1j*phase)*np.sqrt(32*norm/(n-1))
        phasor -= np.mean(phasor)
        changed = i[:,32,None] + phasor[:,None]*AMPLITUDE
        power = np.tile(auto[:,::2].sum(axis=0),(len(AMPLITUDE),1))
        power[:,16] = np.sum(abs(changed)**2,axis=0)/norm + auto[1,32]
        injected = 2*power[:,BINS]/(power[:,BINS-1]+power[:,BINS+1])-1
    return lag,spec,win,injected


def trials(folder):
    rng = np.random.Generator(np.random.PCG64(260172))
    for mode in sorted(MAIN) + sorted(CONTROL):
        step,end = (100,5000) if mode in SEARCH[1:] else (200,8000)
        times = range(3200,end+1,200)
        with h5py.File(folder / (mode+'.h5')) as f:
            for prep in (['g'] if mode in MAIN else ['+Y','-Y']):
                n = np.zeros((2,len(times)),int)
                spec = np.zeros((2,5,33))
                lag = np.zeros((2,4,64))
                windows = np.zeros((len(times),2,len(FS)))
                inj = np.zeros((2,len(times),len(AMPLITUDE),len(BINS)))
                for j,t in enumerate(times):
                    for axis in 'XYZ':
                        g=f[f'prep_{prep}/meas_{axis}/t_{t//step}']
                        for s,x in enumerate(load(g,t)):
                            a,b,c,d=measures(x,rng,s,prep=='g')
                            count=x.shape[1]
                            n[s,j]+=count
                            lag[s]+=count*a
                            spec[s]+=count*b
                            if s: windows[j]+=count*c
                            if prep=='g': inj[s,j]+=count*d
                yield mode,prep,n,spec,lag,windows,inj


def duration(n,s):
    v=s.sum(axis=0)/n.sum()
    k=len(n)
    se=np.linalg.norm(s-n[:,None,None]*v,axis=0)*np.sqrt(k/(k-1))/n.sum()
    return v,se


def verify(folder):
    def index(table,fields,cols,length):
        records=read(table)
        out={tuple(c(r[k]) for k,c in zip(fields,cols)):r for r in records}
        assert len(records)==len(out)==length
        return out

    cols=[str,str,str,int]
    spectrum=index('spectrum',['file','prep','split','k'],cols,660)
    acf=index('acf',['file','prep','split','lag_ns'],cols,1280)
    windows=index('windows',['file','prep','f_mhz'],[str,str,float],60)
    inject=index('injection',['file','rms_fraction'],[str,float],78)
    data={}
    errors={name:0. for name in ('spectrum','acf','windows','injection')}

    def check(name,r,n,labels,values):
        assert int(r['n'])==n
        err=np.max(abs(np.array([float(r[k]) for k in labels.split()])-values))
        assert np.isfinite(err)
        errors[name]=max(errors[name],err)

    for mode,prep,n,spec,lag,win,inj in trials(folder):
        for part,split in enumerate(('pick','test')):
            count=n[part].sum()
            i,q,re,im,h=spec[part]/count
            coh=np.hypot(re,im)/np.sqrt(i*q)
            for k,entry in enumerate(zip(i,q,re,im,coh,h)):
                row=spectrum[mode,prep,split,k]
                assert abs(float(row['f_mhz'])-k/2.56)<1e-9
                check('spectrum',row,count,'i q re im coherency hann',entry)
            i,q,iq,qi=lag[part]/count*64/(64-LAG)
            scale=np.sqrt(i[0]*q[0])
            for j,entry in enumerate(zip(i+q,i/i[0],q/q[0],iq/scale,qi/scale)):
                check('acf',acf[mode,prep,split,40*j],count,'auto i_lag q_lag iq qi',entry)
        v,se=duration(n[1],win)
        for f,entry in zip(FS,zip(v[0],se[0],v[1],se[1])):
            check('windows',windows[mode,prep,f],n[1].sum(),'rect rect_se hann hann_se',entry)
        if prep=='g':
            data[mode]=n,inj

    # Re-run the maximin selection separately for each perturbation.
    train=np.stack([duration(data[f][0][0],data[f][1][0])[0] for f in SEARCH])
    chosen=train.min(axis=0).argmax(axis=1)
    for mode,(counts,inj) in data.items():
        n=counts[1]
        s=inj[1,:,np.arange(len(AMPLITUDE)),chosen].T
        point,se=duration(n,s[:,None,:])
        hits=(signs(len(n))@s>=s.sum(axis=0)-1e-10).sum(axis=0)
        for j,a in enumerate(AMPLITUDE):
            row=inject[mode,a]
            k=BINS[chosen[j]]
            assert int(row['k'])==k and abs(float(row['f_mhz'])-k/2.56)<1e-9
            assert int(row['hits'])==hits[j] and float(row['p'])==(hits[j]+1)/20000
            check('injection',row,n.sum(),'contrast se',(point[0,j],se[0,j]))
    for key,err in errors.items():
        print('Maximum difference:',key,err)
        assert err < (1e-7 if key=='acf' else 1e-8)
    print('Verified 660 spectra, 1280 lag rows, 60 windows, 78 injection results including p')


if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:
        raise SystemExit('python checks/raw_diagnostics_verify.py <HDF5 folder>')
    verify(Path(sys.argv[1]))
