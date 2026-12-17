"""Rebuild outcome moments, independent of the held-out answers.

Use OPENBLAS_NUM_THREADS=1 python checks/outcome_import.py <folder of six HDF5>.
The fixed search candidate and previously estimated Rabi rates are external inputs.
"""
import csv
from hashlib import file_digest
from pathlib import Path
import sys

import h5py
import numpy as np
sys.dont_write_bytecode = True
from download import sources

if not __debug__ or len(sys.argv)!=2:
    raise SystemExit("Usage: python checks/outcome_import.py directory")
folder=Path(sys.argv[1])
out=Path("data")
with (out/"outcome_params.csv").open() as f:
    params={r["file"]:(float(r["rabi_mhz"]),float(r["candidate_mhz"])) for r in csv.DictReader(f)}
assert set(params)=={name for name,_,_,_ in sources}

def bases(fr,candidate):
    t=.04*np.arange(64)
    w=2*np.pi*fr*t
    z=(t-1.26)/1.28
    r=np.column_stack([np.ones(64),np.sin(w),np.cos(w)])
    q,R=np.linalg.qr(np.column_stack([r,z[:,None]*r]))
    # Sign convention independent of the QR backend.
    q*=np.sign(np.diag(R))
    freq=np.array([3.125,9.25,candidate,fr])
    kernel=np.exp(-2j*np.pi*np.outer(t,freq))/8
    return q,kernel

def group_moments(group,ns,q,kernel):
    axis=group["time_axis_binned"][:]*1e9
    dt=round(float(group["dt_binned"][()])*1e9)
    assert dt in (20,40)
    i,j=np.searchsorted(axis,[ns-2880-.01,ns-320-.01])
    assert np.max(abs(axis[i:j]-np.arange(ns-2880,ns-320,dt)))<.01
    y=group["final_ro_results"][:].ravel().astype(float)
    n=len(y)
    a,b=n//3,2*n//3
    assert np.isin(y,[0,1]).all() and a>=300
    # Exclude the middle third entirely from both centering and outcome regression.
    idx=np.r_[0:a,b:n]
    y=y[idx]
    wrong=np.r_[np.roll(y[:a],a//2),np.roll(y[a:],(n-b)//2)]
    sig=[]
    for ch in ["I","Q"]:
        x=group[ch+"_binned"][:,i:j][idx].astype(float).reshape(len(y),64,-1).mean(2)
        sig.append(x-x[:a].mean(0))
    u,v=sig
    U,V=u@kernel,v@kernel
    C=U*V.conj()
    powers=np.stack([abs(U)**2,abs(V)**2,C.real,C.imag],axis=2).reshape(len(y),16)
    variance=(u*u+v*v).mean(1)
    x=np.column_stack([u@q,v@q,powers,variance,y,wrong])
    x-=x[:a].mean(0)
    return (a,b-a,n-b),x[:a].T@x[:a],x[a:].T@x[a:]

def emit(f,m,sd):
    # Dimensionless moments. A separate common training scale per design column.
    z=np.rint((m/np.outer(sd,sd))[np.triu_indices(31)]*1e8)
    assert np.all(np.isfinite(z)) and np.max(np.abs(z))<2**31
    f.write(z.astype(">i4").tobytes())

with (out/"outcome_groups.csv").open("w",newline="") as meta,(out/"outcome.bin").open("wb") as f:
    rows=csv.writer(meta,lineterminator="\n")
    rows.writerow(["file","axis","duration_ns","n_train","n_skipped","n_test"])
    f.write(b"OP26")
    for name,_,size,digest in sorted(sources):
        path=folder/(name+".h5")
        with path.open("rb") as src:
            assert path.stat().st_size==size and file_digest(src,"sha256").hexdigest()==digest
        q,kernel=bases(*params[name])
        step,end=(100,5000) if name in ("0.0103","0.0171") else (200,8000)
        with h5py.File(path) as h:
            for axis in "XYZ":
                pool=h["prep_g/meas_"+axis]
                train=np.zeros((31,31))
                held=[]
                for ns in range(3200,end+1,200):
                    counts,tr,te=group_moments(pool["t_"+str(ns//step)],ns,q,kernel)
                    rows.writerow([name,axis,ns,*counts])
                    train+=tr
                    held.append(te)
                # Normalize the 29 predictors to unit pooled training norm.
                sd=np.sqrt(np.diag(train))
                sd[29:]=1
                assert np.min(sd)>0
                # Responses receive the fixed divisor 128 to fit in the same encoding.
                sd[29:]=128
                emit(f,train,sd)
                for m in held:emit(f,m,sd)
        print(name,"outcome input ready",flush=True)
