"""Compact lag sums from individual QNL records, unfiltered binned channels."""
import csv, hashlib, struct, sys
sys.dont_write_bytecode=True
from pathlib import Path
import h5py
import numpy as np
from download import sources
from controls_download import sources as controls

def lag(m):
    return np.array([m.trace(offset=d) for d in range(64)])
def moments(x,rng):
    n=len(x)
    x=x-x.mean(axis=0)
    gram=(x.T@x)/(n-1)
    ii,qq,iq=gram[:64,:64],gram[64:,64:],gram[:64,64:]
    energy=(ii+qq).trace()
    assert energy>0
    h=np.hanning(64)
    h*=np.sqrt(64/(h@h))
    # Both signs of lag encode the complex cross spectrum. Forward lag = I earlier.
    vals=np.r_[lag(ii),lag(qq),lag(iq),lag(iq.T)[1:],lag((ii+qq)*np.outer(h,h))]/energy
    # Calibrated injection on the exact k=16 Fourier bin, random phase per shot.
    # For I += a * unit, the power at k=16 changes by a*lin + a^2*quad.
    phi=rng.uniform(0,2*np.pi,n)
    unit=np.sqrt(energy/32)*np.cos(phi[:,None]+(np.pi/2)*np.arange(64))
    unit-=unit.mean(axis=0)
    v=np.exp(-.5j*np.pi*np.arange(64))
    b=unit@v
    lin=2*np.vdot(x[:,:64]@v,b).real/(energy*(n-1))
    quad=np.vdot(b,b).real/(energy*(n-1))
    assert len(vals)==319 and np.max(np.abs(vals))<2
    return energy/64,lin,quad,np.rint(vals*1e9).astype('>i4')

def extract(folder):
    rng=np.random.Generator(np.random.PCG64(260172))
    with open('data/records.csv','w',newline='') as meta,open('data/lags.bin','wb') as buf:
        out=csv.writer(meta,lineterminator='\n')
        out.writerow('file,prep,axis,t_ns,split,n,n_group'.split(','))
        buf.write(b'QZ26')
        for file,_,size,digest in sorted(sources)+sorted(controls):
            path=folder/(file+'.h5')
            with path.open('rb') as b:
                assert path.stat().st_size==size and hashlib.file_digest(b,'sha256').hexdigest()==digest
            step,end=(100,5000) if file in ('0.0103','0.0171') else (200,8000)
            dt=20 if file=='0.0171' else 40
            with h5py.File(path) as src:
                for prep in (['+Y','-Y'] if file in ('0.0000','0.0029') else ['g']):
                    for t in range(3200,end+1,200):
                        for axis in 'XYZ':
                            g=src[f'prep_{prep}/meas_{axis}/t_{t//step}']
                            n=len(g['final_ro_results'])
                            time=g['time_axis_binned'][:]*1e9
                            i,j=np.searchsorted(time,[t-2880-.01,t-320-.01])
                            assert np.max(abs(time[i:j]-np.arange(t-2880,t-320,dt)))<.01
                            assert abs(float(g['dt_binned'][()])*1e9-dt)<.01
                            k=n//3;stop=2*n//3
                            x=np.hstack([g[q+'_binned'][:stop,i:j].reshape(stop,64,40//dt).mean(-1) for q in 'IQ'])
                            for split,u in [('pick',x[:k]),('test',x[k:])]:
                                assert len(u)>400
                                e,lin,quad,vals=moments(u,rng)
                                out.writerow([file,prep,axis,t,split,len(u),n])
                                buf.write(struct.pack('>iddd',len(u),e,lin,quad))
                                buf.write(vals.tobytes())
            print('Lag sums OK',file,flush=True)
if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:raise SystemExit('python checks/power_import.py path-to-h5')
    extract(Path(sys.argv[1]))
