"""Exact two-detector moments of the d7 Willow SI1000 detector error models.

Run from the module directory. No shot records are loaded. NumPy, SciPy, Stim 1.16.
"""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import csv
import gzip
import hashlib
import urllib.request
from concurrent.futures import ProcessPoolExecutor
import math

import numpy as np
import scipy.sparse as sp
import stim

REV = "79ea4cbbc278047c9ce5d4d74d79a0f38aa28c7c"
BASE = "https://huggingface.co/datasets/ShayManor/willow-surface-code-detection-events/resolve/"
LAGS = (1, 2, 4, 8, 16)

def read(cache, relpath, sha):
    path = cache / Path(relpath).name
    if not path.exists():
        with urllib.request.urlopen(BASE + REV + "/" + relpath, timeout=120) as f:
            data = f.read()
        assert hashlib.sha256(data).hexdigest() == sha
        path.write_bytes(data)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == sha
    return path

def incidence(dem):
    # A row represents ONE independent fault. Do not split components at ^.
    targets, offsets, logs = [], [0], []
    for row in dem.flattened():
        if row.type != "error":
            assert row.type in ("detector", "logical_observable")
            continue
        p, = row.args_copy()
        assert 0 < p < .5
        ds = Counter(d.val for d in row.targets_copy() if d.is_relative_detector_id())
        targets.extend(k for k, count in ds.items() if count % 2)
        offsets.append(len(targets))
        logs.append(math.log1p(-2*p))
    assert len(logs) == dem.num_errors
    incidence = sp.csr_matrix((np.ones(len(targets)), targets, offsets),
                              shape=(len(logs), dem.num_detectors))
    return incidence, np.array(logs)

def moments(dem):
    f, logs = incidence(dem)
    log_common = (f.T @ sp.diags(logs) @ f).tocsr()
    # E[(-1)^D] for each detector.
    signs = np.exp(log_common.diagonal())
    p = .5*(1-signs)
    # Covariance stored only where a shared fault exists.
    cov = log_common.copy()
    cov.data = np.expm1(-2*cov.data) / 4
    cov = (sp.diags(signs) @ cov @ sp.diags(signs)).tocsr()
    assert np.allclose(cov.diagonal(), p*(1-p), atol=1e-14, rtol=0)
    return p, cov

def geometry(dem, rounds):
    coords = dem.get_detector_coordinates()
    ids = np.arange(24,48*rounds-24).reshape(rounds-1,48)
    assert len(coords) == dem.num_detectors == 48*rounds
    xy = np.array([coords[i][:2] for i in ids[0]], int)
    assert len(set(map(tuple,xy))) == 48
    for t, indices in enumerate(ids, 1):
        for i, (x,y) in zip(indices, xy):
            assert coords[i] == [x,y,t,x,y,t-1]
    d2 = ((xy[:,None] - xy[None,:])**2).sum(axis=2)
    return ids, d2

def support(ids, d2, cov):
    inside = ids.ravel()
    co = sp.triu(cov[inside,:][:,inside], k=1).tocoo()
    dsq = d2[co.row % 48,co.col % 48]
    dt = np.abs(co.row // 48 - co.col // 48)
    assert (co.data > 0).all()
    return [co.nnz,int(dsq.max()),int(dt.max()),int(np.sum(dsq>=64))]

def contrast(ids, d2, cov):
    groups = {"nearest":d2==2,"2to4":(4<=d2)&(d2<16),"4to6":(16<=d2)&(d2<36),
              "6to8":(36<=d2)&(d2<64),"far":64<=d2}
    assert sum(np.triu(mask,1).sum() for mask in groups.values()) == 1128
    rows = []
    for label, mask in groups.items():
        i,j = np.where(np.triu(mask,1))
        a,b = ids[:,i], ids[:,j]
        c = cov[a,b].toarray()
        for k in LAGS:
            same = (c[:-k].mean()+c[k:].mean())/2
            shifted = (cov[a[:-k],b[k:]].mean()+cov[b[:-k],a[k:]].mean())/2
            rows.append([label,len(i),k,*[f"{v:.12f}" for v in (same,shifted,same-shifted)]])
    return rows

def analyse(args):
    b,r,dm,st = args
    dem = stim.DetectorErrorModel(gzip.decompress(dm.read_bytes()).decode())
    circuit = stim.Circuit.from_file(st)
    rebuilt = circuit.detector_error_model(decompose_errors=False)
    assert dem.get_detector_coordinates() == rebuilt.get_detector_coordinates()
    ids,d2 = geometry(dem,r)
    p,cov = moments(dem)
    p2,cov2 = moments(rebuilt)
    diff = (cov - cov2).tocsr()
    diff.setdiag(0)
    inside = ids.ravel()
    diff = diff[inside,:][:,inside]
    audit = [b,r,dem.num_errors,rebuilt.num_errors,*support(ids,d2,cov),*support(ids,d2,cov2),
             f"{np.abs(p[inside]-p2[inside]).max():.12f}",f"{np.abs(diff.data).max(initial=0):.12f}"]
    same_support = (cov.astype(bool) != cov2.astype(bool)).tocsr()[inside,:][:,inside].nnz
    audit += [same_support//2]
    result = []
    for label,c in [('shipped',cov),('rebuilt',cov2)]:
        result += [[b,r,label,*row] for row in contrast(ids,d2,c)]
    print(audit,result[0],flush=True)
    return audit,result

def write(fname, header, rows):
    with Path("data",fname+".csv").open("w",newline="",encoding="utf8") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)

def main():
    ap = ArgumentParser()
    ap.add_argument("cache",type=Path,help="Directory for the 24 source files")
    ap.add_argument("--jobs",type=int,default=1)
    args = ap.parse_args()
    args.cache.mkdir(parents=True,exist_ok=True)
    with open("data/model_sources.csv",encoding="utf8") as f:
        paths = {x["path"]:read(args.cache,x["path"],x["sha256"]) for x in csv.DictReader(f)}
    queue = []
    for b in "XZ":
        for r in (150,170,190,210,230,250):
            stem = f"d7_at_q6_7__{b}__r{r}"
            queue.append((b,r,paths["dems/"+stem+".si1000.dem.gz"],paths["circuits/"+stem+".si1000_noisy.stim"]))
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        rows = list(pool.map(analyse,queue))
    header = "basis rounds faults_shipped faults_rebuilt"
    for model in ["shipped","rebuilt"]:
        header += " " + " ".join(model+"_"+k for k in ("pairs","max_d2","max_lag","far_pairs"))
    write("model_support",header+" max_p_diff max_cov_diff support_symmetric_difference",[s for s,_ in rows])
    write("model_contrast","basis rounds model group pairs lag same_cov lag_cov D",[v for _,rr in rows for v in rr])

if __name__ == "__main__":
    main()
