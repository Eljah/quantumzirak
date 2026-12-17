"""Run: OPENBLAS_NUM_THREADS=1 python checks/outcome_verify.py [folder of HDF5].

With files, recompute predictions directly by SVD on rows and real trigonometric
coordinates. Without files, verify the compact matrices and blocked flips.
"""
from pathlib import Path
import numpy as np
import csv
import sys

def rows(path):
    with open(path,encoding="utf-8",newline="") as stream:
        return list(csv.DictReader(stream))

def flips(n):
    x=260172^0x5deece66d
    def signs():
        nonlocal x
        while True:
            x=(0x5deece66d*x+11)%(1<<48)
            yield (x>>47)*2-1
    return np.fromiter(signs(),count=19999*n,dtype=float).reshape(-1,n)

MODELS={"clock320":range(12,16),"previous":range(16,20),"candidate":range(20,24),
        "rabi":range(24,28),"broadband":[28]}
def columns():
    for key,b in MODELS.items():
        yield key,list(range(12))+list(b)

def offline_axis(mats):
    # Responses here are divided by 128. Work in those units until the last step.
    tr=mats[0]
    res={}
    for key,cols in [("base",list(range(12))),*columns()]:
        coef=np.linalg.lstsq(tr[np.ix_(cols,cols)],tr[cols,29:],rcond=None)[0]
        e=np.eye(31)[:,29:]
        e[cols]=-coef
        res[key]=np.diagonal(e.T@mats[1:]@e,axis1=1,axis2=2)*128**2
    return res

def raw_axis(h,m,axis,times,fr,candidate):
    t=.04*np.arange(64)
    a=2*np.pi*fr*t
    base=np.stack([np.ones(64),np.cos(a),np.sin(a)])
    W=np.vstack([base,base*t])
    aux=np.outer(2*np.pi*np.array([3.125,9.25,candidate,fr]),t)
    ca=np.cos(aux).T/8
    sa=np.sin(aux).T/8
    train=[]
    test=[]
    for dur in times:
        rate=100 if m in ["0.0103","0.0171"] else 200
        g=h[f"prep_g/meas_{axis}/t_{dur//rate}"]
        lag=dur-np.rint(g["time_axis_binned"][:]*1e9)
        idx=np.where((lag>320)&(lag<=2880))[0]
        assert np.array_equal(lag[idx][::len(idx)//64],np.arange(2880,320,-40))
        y=g["final_ro_results"][:].ravel().astype(float)
        n=len(y);k=n//3;last=2*n//3
        def channel(lbl):
            all_v=g[lbl+"_binned"][:,idx[0]:idx[-1]+1].astype(float)
            v=all_v.reshape(n,64,-1).mean(2)
            return v-v[:k].mean(0)
        I,Q=channel("I"),channel("Q")
        ic,is_,qc,qs=I@ca,I@sa,Q@ca,Q@sa
        terms=np.stack([ic**2+is_**2,qc**2+qs**2,ic*qc+is_*qs,ic*qs-is_*qc],2)
        broad=np.sum(I**2+Q**2,1)
        bad=np.zeros(n)
        for v,w in [(0,k),(last,n)]:
            bad[v:w]=y[v:w][(np.arange(w-v)-(w-v)//2)%(w-v)]
        x=np.column_stack([I@W.T,Q@W.T,terms.reshape(n,16),broad,y,bad])
        x-=x[:k].mean(0)
        train.append(x[:k]);test.append(x[last:])
    fit=np.vstack(train)
    res={}
    for name,col in [("base",list(range(12))),*columns()]:
        Z=fit[:,col]
        norm=np.linalg.norm(Z,axis=0)
        coef=np.linalg.lstsq(Z/norm,fit[:,29:],rcond=None)[0]/norm[:,None]
        res[name]=np.array([np.sum((q[:,29:]-q[:,col]@coef)**2,0) for q in test])
    return res

def main(folder):
    params=rows("data/outcome_params.csv")
    raw=Path("data/outcome.bin").read_bytes()
    assert raw[:4]==b"OP26"
    tri=np.frombuffer(raw[4:],dtype=">i4").reshape(-1,496)/1e8
    mat=np.empty((len(tri),31,31))
    index=np.triu_indices(31)
    mat[:,index[0],index[1]]=mat[:,index[1],index[0]]=tri
    at=0
    counts=rows("data/outcome_groups.csv")
    table=rows("results/outcome.csv")
    details=rows("results/outcome_groups.csv")
    totals=rows("results/outcome_summary.csv")
    assert len(table)==60 and len(details)==1800 and len(totals)==10
    sign={k:flips(k) for k in (10,25)}
    maxerr=0;maxgaindiff=0;maxdiffhits=0
    for rec in params:
        m=rec["file"];fr=float(rec["rabi_mhz"]);candidate=float(rec["candidate_mhz"])
        if folder:
            import h5py
            h=h5py.File(folder/(m+'.h5'))
        raw_axes=[];axes=[]
        nums=[]
        for axis in "XYZ":
            group=[r for r in counts if r['file']==m and r['axis']==axis]
            times=[int(r["duration_ns"]) for r in group]
            k=len(group)
            nums.append(np.array([int(r["n_test"]) for r in group]))
            z=offline_axis(mat[at:at+k+1]);at+=k+1
            if folder:
                direct=raw_axis(h,m,axis,times,fr,candidate);raw_axes.append(direct)
                for key in z:
                    for i in (0,1):
                        maxerr=max(maxerr,np.max(abs(direct[key][:,i]-z[key][:,i])/nums[-1]))
                assert maxerr<5e-7
            for key in MODELS:
                d=[r for r in details if (r["file"],r["axis"],r["model"])==(m,axis,key)]
                assert [int(r["t_ns"]) for r in d]==times
                np.testing.assert_array_equal([int(r["n"]) for r in d],nums[-1])
                for col,name in [("base_sse","base"),("full_sse",key)]:
                    np.testing.assert_allclose([float(r[col]) for r in d],z[name][:,0],atol=2e-8,rtol=0)
            axes.append(z)
        if folder:h.close()
        n=np.sum(nums,0);N=n.sum()
        for r in [r for r in table if r["file"]==m]:
            i=["bit","shift"].index(r["target"])
            b,f=[sum(a[key][:,i] for a in axes) for key in ("base",r["model"])]
            gain=b-f;g=gain.sum()/N
            se=np.linalg.norm(gain-n*g)*np.sqrt(k/(k-1))/N
            hits=int((sign[k]@gain>=gain.sum()-1e-10).sum())
            assert int(r["n"])==N and int(r["hits"])==hits and float(r["p_one"])==(hits+1)/20000
            if folder:
                rawgain=sum((a["base"][:,i]-a[r["model"]][:,i]) for a in raw_axes)
                rawhits=int((sign[k]@rawgain>=rawgain.sum()-1e-10).sum())
                maxdiffhits=max(maxdiffhits,abs(hits-rawhits))
                maxgaindiff=max(maxgaindiff,abs(g-rawgain.sum()/N))
            np.testing.assert_allclose([b.sum()/N,f.sum()/N,g,se],
                    [float(r[col]) for col in ["base_mse","full_mse","gain","se"]],rtol=0,atol=1e-11)
    assert len(mat)==at
    for t in totals:
        group=[r for r in table if r["target"]==t["target"] and r["model"]==t["model"]]
        n=np.array([int(r["n"]) for r in group])
        assert int(t["n"])==n.sum()
        for field in ("base_mse","full_mse","gain"):
            assert abs(np.average([float(r[field]) for r in group],weights=n)-float(t[field]))<1.2e-12
        assert int(t["positive_modes"])==sum(float(r["gain"])>0 for r in group)
        p=max(float(r["p_one"]) for r in group)
        assert float(t["max_p"])==p
        if t['adjusted_p']:assert abs(min(1,p*len({3.125,9.25,candidate}))-float(t['adjusted_p']))<1e-11
    print("Outcome: 60 comparisons, 1800 per-group rows, 10 summaries verified.")
    if folder:assert maxgaindiff<1e-9 and maxdiffhits==0
    if folder:print("Max absolute difference in group MSE vs direct SVD",maxerr,"file gain",maxgaindiff,"flip count",maxdiffhits)
if __name__=="__main__":
    main(Path(sys.argv[1]) if len(sys.argv)>1 else None)
