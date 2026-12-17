"""Compact quadratic statistics for the secondary final-third test only."""
import csv, hashlib, struct, sys
sys.dont_write_bytecode=True
from pathlib import Path
import h5py
import numpy as np
from download import sources
from controls_download import sources as controls

def lags(m):
    return [m.trace(offset=j) for j in range(len(m))]

def extract(folder):
    with open('data/late_groups.csv','w',newline='') as a,open('data/late.bin','wb') as b:
        tab=csv.writer(a,lineterminator='\n')
        tab.writerow('file,prep,t_ns,axis,n'.split(','))
        b.write(b'QZEL')
        for mode,_,size,digest in sorted(sources)+sorted(controls):
            path=folder/(mode+'.h5')
            with path.open('rb') as raw:
                assert path.stat().st_size==size and hashlib.file_digest(raw,'sha256').hexdigest()==digest
            step,end=(100,5000) if mode in ('0.0103','0.0171') else (200,8000)
            dt=20 if mode=='0.0171' else 40
            with h5py.File(path) as h:
                for t in range(3200,end+1,200):
                    for prep in (['+Y','-Y'] if mode in ['0.0000','0.0029'] else ['g']):
                        for axis in 'XYZ':
                            g=h[f'prep_{prep}/meas_{axis}/t_{t//step}']
                            nt=len(g['final_ro_results'])
                            first=2*nt//3;n=nt-first
                            times=g['time_axis_binned'][:]*1e9
                            i,j=np.searchsorted(times,[t-2880-.01,t-320-.01])
                            assert np.max(abs(times[i:j]-np.arange(t-2880,t-320,dt)))<.01
                            m=np.zeros((64,64))
                            for q in 'IQ':
                                x=g[q+'_binned'][first:,i:j].reshape(n,64,-1).mean(-1)
                                x-=x.mean(axis=0)
                                m+=x.T@x
                            m/=np.trace(m)
                            # Right minus left absolute time index in the cross term is 40+j.
                            mid=(m[:24,:24]+m[40:,40:])/2
                            cross=[m[:24,40:].trace(offset=j) for j in range(-23,24)]
                            vals=np.asarray(lags(m)+lags(mid)+cross)
                            assert len(vals)==135 and np.max(abs(vals))<=1.01
                            tab.writerow([mode,prep,t,axis,n])
                            b.write(struct.pack('>i',n))
                            b.write(np.rint(vals*1e9).astype('>i4').tobytes())
            print('Final third',mode,flush=True)

if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:raise SystemExit('python checks/late_import.py path-to-h5')
    extract(Path(sys.argv[1]))
