"""Check using error-bar midpoints independently of the curve vertices. No downloads."""
from pathlib import Path
from csv import DictReader
from math import isclose, sqrt, fsum, exp, log, dist


def read(name, n, root="results"):
    with Path(root, "bench_" + name + ".csv").open() as f:
        rows = list(DictReader(f))
    assert len(rows) == n
    return rows


def close(a, b, tolerance=2e-8):
    assert isclose(float(a), float(b), abs_tol=tolerance, rel_tol=0), (a,b,tolerance)


f8 = read("fig8",120,"data")
f2 = read("fig2",16,"data")
models = read("models",6,"data")
point = read("points",80)
summary = read("summary",8)
grid = read("grid",16)
limits = read("limits",7)
bar, marker, radius = {}, {}, {}
for row in f8:
    key = (row["edition"], row["L"], row["decoder"], float(row["p"]))
    assert key not in bar
    y = float(row["y"])
    top, bottom = float(row["y_top"]),float(row["y_bottom"])
    a,b = float(row["y_06"]),float(row["y_10"])

    def pct(z):
        return 60 + 40*(a-z)/(a-b)

    bar[key] = min(100,pct((top+bottom)/2))
    marker[key] = min(100,pct(y))
    radius[key] = (pct(top)-pct(bottom))/2
    close(bar[key],marker[key],.001)
    if key[0]=="prx":
        close(marker[key], marker[("arxiv",*key[1:])], .001)

refs = {}
rms = {}
for row in summary:
    edition, L, net = [row[k] for k in ("edition", "L", "method")]
    keys = [(edition,L,net,j/10) for j in range(1,11)]
    ref = [(edition,L,"PostBQP",k[3]) for k in keys]
    post = [marker[k] for k in ref]
    network = [marker[k] for k in keys]
    gaps = [a-b for a,b in zip(post,network)]
    sse = fsum(g*g for g in gaps)
    mid_rmse = dist([bar[k] for k in ref],[bar[k] for k in keys])/sqrt(10)
    close(mid_rmse, row["rmse_pp"], .002)
    close(dist(post,network)/sqrt(10),row["rmse_pp"])
    close(row["first3_share_pct"],100*dist(post[:3],network[:3])**2/sse)
    close(row["first3_bound_pp"],dist(post[:3],network[:3])/sqrt(10))
    close(row["rest_bound_pp"],dist(post[3:],network[3:])/sqrt(10))
    close(row["peak_p"],keys[max(range(10),key=lambda i: abs(gaps[i]))][3])
    mins, maxs = [], []
    for i,(u,v) in enumerate(zip(ref,keys)):
        left1,right1 = marker[u]-radius[u],min(100,marker[u]+radius[u])
        left2,right2 = marker[v]-radius[v],min(100,marker[v]+radius[v])
        mins.append(max(left1-right2,left2-right1,0))
        maxs.append(max(abs(left1-right2),abs(left2-right1)))
        refs[v] = post[i],network[i],gaps[i],100*gaps[i]**2/sse,abs(gaps[i])/sqrt(10),dist(post[:i]+post[i+1:],network[:i]+network[i+1:])/3,radius[u],radius[v]
    close(row["bar_min_pp"],dist(mins,[0]*10)/sqrt(10))
    close(row["bar_max_pp"],dist(maxs,[0]*10)/sqrt(10))
    if net=="RNN":
        rms[edition,L] = sqrt(sse/10)
        if L=="18" and edition=="arxiv":
            norm = dist(post[:3],network[:3])
for row in point:
    key = (row["edition"],row["L"],row["method"],float(row["p"]))
    for a,b in zip(list(row.values())[4:], refs.pop(key), strict=True):
        close(a,b)
assert not refs
for r,m in zip(grid,f2,strict=True):
    assert (r["edition"],r["L"],r["hidden"],r["S"]) == (m["edition"],m["L"],m["hidden"],m["budget"])
    y,y4,y3=map(float,list(m.values())[4:])
    mse=exp((log(.0001)*(y3-y)+log(.001)*(y-y4))/(y3-y4))
    close(r["fig2_rmse_pp"],100*sqrt(mse))
    close(r["fig8_rnn_rmse_pp"],rms[r["edition"],r["L"]])
    close(r["difference_pp"],rms[r["edition"],r["L"]]-100*sqrt(mse))
for i,r in enumerate(limits):
    target=1
    if r["model"]!="target":
        c=models[i]
        assert (c["model"],c["hidden"])==(r["model"],r["hidden"])
        target=100*sqrt(float(c["A"])*exp(-float(c["p"])*log(float(r["S"])/2500))+float(c["c"]))
    close(target,r["rmse_pp"])
    close(float(r["single_max_pp"])**2/10,target**2)
    close(float(r["first3_rms_max_pp"])**2*3/10,target**2)
    close((float(r["first3_ratio_max"])*norm)**2/10,target**2)
print("Bench verified: 120 Fig. 8 points, 80 differences, 8 summaries, 16 Fig. 2b comparisons and 7 thresholds.")
