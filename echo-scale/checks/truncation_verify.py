"""Independent validation of S18 thresholds. Run from the module with NumPy and SciPy."""
import csv
from pathlib import Path
import hashlib

import numpy as np
from scipy.optimize import linprog

if not __debug__:
    raise RuntimeError("Checks require assertions")
source=Path("data/truncation_s18.csv")
assert hashlib.sha256(source.read_bytes()).hexdigest()=="632d109e11fd022d62e4f2193fe49e1623c22df8410fab0c9d47869b9c5597dc"
B=[0,11,23,35,47,59,69]
C=[16,32,64,128,256]
def rows(path):
    with path.open() as fp:
        return list(csv.DictReader(fp))
def results(name):
    return rows(Path("results/truncation_"+name+".csv"))
def close(x,y):
    assert abs(float(x)-float(y))<2e-7,(x,y)
data={}
dy=[]
for row in rows(source):
    top,bot,y=map(float,(row["axis_top"],row["axis_bottom"],row["y"]))
    val=(bot-y)/(bot-top)
    close(val,row["zeta"])
    data[row["rho"],int(row["bits"]),row["chi"]]=50+25*float(row["zeta"])
    dy.append(6.25/(bot-top))
assert len(data)==168
e=max(dy)
for r in results("gaps"):
    rho,m,k=r["rho"],int(r["bits"]),int(r["chi"])
    get=lambda n,chi:data[rho,n,str(chi)]
    ref=get(m,"exact"); a=get(m,k);h=get(min(m,35),k)
    close(ref,r["reference_pct"]);close(a,r["mps_pct"]);close(h,r["cap35_pct"])
    close(min(m,35),r["cap35_bits"])
    close(ref-a,r["gap_pp"]);close(ref-h,r["cap35_gap_pp"])
    close(ref-a-get(0,"exact")+get(0,k),r["anchored_gap_pp"])
    close(get(69,"exact")-a,r["fixed69_gap_pp"])
    if k<256:close(get(m,2*k)-a,r["change_to_next_chi_pp"])
    else:assert r["change_to_next_chi_pp"]=="NA"
    close(h-a,r["cap_gain_pp"])
    # Both markers vary. The cap uses the identical marker when m<=35.
    for sign,key in [(-1,"low"),(1,"high")]:
        close(h-a+(m>35)*sign*2*e,r["cap_gain_"+key+"_pp"])
        close(ref-a+sign*2*e,r["raw_gap_"+key+"_pp"])
        close(ref-h+sign*2*e,r["cap35_gap_"+key+"_pp"])
assert len(results("gaps"))==120
bins={}
for r in results("thresholds"):
    rho,mode,m,t=r["rho"],r["rule"],int(r["bits"]),float(r["tol_pp"])
    use=m if mode!="cap35" else min(m,35)
    ref=data[rho,69 if mode=="fixed69" else m,"exact"]
    gap=np.array([ref-data[rho,use,str(k)] for k in C])
    delta=2*e
    if mode=="anchored":
        gap+=np.array([data[rho,0,str(k)]-data[rho,0,"exact"] for k in C])
        delta=4*e
        assert r["coin_within_tolerance"]=="NA"
    else:assert r["coin_within_tolerance"]==str(ref<=50+t).lower()
    close(min(gap),r["best_gap_pp"]);close(use,r["used_bits"])
    for key,u in [("min",t),("adverse",t-delta),("favorable",t+delta)]:
        ok=np.flatnonzero(gap<=u)
        assert r["chi_"+key]==(str(C[ok[0]]) if len(ok) else "NA")
    assert r["passes_then_fails"]==str(bool(np.any(np.diff((gap<=t).astype(int))<0))).lower()
    j=np.flatnonzero(gap<=t)
    bins.setdefault((rho,mode,t),{})[m]=int(j[0]) if len(j) else 5
assert len(bins)==96 and len(results("thresholds"))==576
for r in results("models"):
    series=bins[r["rho"],r["rule"],float(r["tol_pp"])]
    k=np.array([series[m] for m in B[1:]])
    x=np.array(B[1:]) if r["law"]=="exp2" else np.log2(B[1:])
    A=np.column_stack([np.ones(len(x)),x])
    aa=np.concatenate([-A[k>0],A[k<5]])
    bb=np.concatenate([-3-k[k>0],4+k[k<5]])
    strict=np.r_[np.ones((k>0).sum()),np.zeros((k<5).sum())]
    # Feasibility of open lower endpoints by maximizing the common positive slack.
    opt=linprog([0,0,-1],np.column_stack([aa,strict]),bb,
                bounds=[(None,None),(0,None),(0,1)],method="highs")
    valid=bool(opt.success and -opt.fun>1e-8)
    assert str(valid).lower()==r["compatible"]
    close(sum(k==0),r["left_censored"]);close(sum(k==5),r["right_censored"])
    assert r["constant_ok"]==str(len(set(k))==1).lower()
    if not valid:
        assert r["witness_alpha"]==r["witness_slope"]==r["slope_inf"]==r["slope_sup"]=="NA"
        continue
    for sign,name in [(1,"slope_inf"),(-1,"slope_sup")]:
        ext=linprog([0,sign],aa,bb,bounds=[(None,None),(0,None)],method="highs")
        if ext.status==3:assert r[name]=="inf"
        else:
            assert ext.success
            close(sign*ext.fun,r[name])
    pred=np.maximum(0,A @ np.array([float(r["witness_alpha"]),float(r["witness_slope"])]))
    idx=np.searchsorted(np.arange(4,9),pred,side="left")
    assert np.array_equal(idx,k),(r,idx,k)
assert len(results("models"))==192
print("S18: 120 MPS points, 576 thresholds, 192 interval feasibility tests checked with SciPy")

