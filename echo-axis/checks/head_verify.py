"""Independent SVD solution and refits with each direction removed. Run from module root."""
import csv
import numpy as np

def rows(path):
    with open(path,encoding="ascii") as f:
        return list(csv.DictReader(f))

table=rows("data/head_vectors.csv")
assert len(table)==182
x=np.radians([float(r["beta_deg"]) for r in table[:14]])
ys={k:np.array([float(r["difference_nT"]) for r in table if r["series"]==k])
    for k in {r["series"] for r in table}}
assert len(ys)==13
ys["Rabi_mean"]=np.mean([ys["Rabi_"+p+k] for p in "ac" for k in "123"],axis=0)
ys["Ramsey_residual_minus_Rabi_residual"]=ys["Ramsey"]-ys["Rabi_mean"]
for p in "ac":
    values=np.stack([ys["Rabi_"+p+k] for k in "123"])
    for j in range(3):
        ys["contrast_"+p+str(j+1)]=1.5*(values[j]-values.mean(axis=0))
    assert np.allclose(sum(ys["contrast_"+p+k] for k in "123"),0)

trace=rows("results/head_predictions.csv")
stats=rows("results/head_fits.csv")
assert len(trace)==14*len(ys) and len(stats)==4*len(ys)+7
C=[np.cos(j*x) for j in range(5)]
S=[np.sin(j*x) for j in range(5)]
bases={"cos1":[C[0],C[1]], "cos1_and_h2":[C[0],C[1],C[2],S[2]],
       "h1_h2":[C[0],C[1],S[1],C[2],S[2]], "h1_h2_h3":[C[0],C[1],S[1],C[2],S[2],C[3],S[3]]}
seen=set()
for row in stats:
    key,model,weight=row["series"],row["background"],row["weights"]
    assert (key,model,weight) not in seen
    seen.add((key,model,weight))
    y=ys[key]
    scale=(1/np.array([float(r["halfbar_nT"]) for r in table if r["series"]==key])
           if weight=="inverse_bar_squared" else np.ones(14))
    pred=[]
    for extra in ([],[C[4],S[4]]):
        design=np.column_stack(bases[model]+extra)
        A=design*scale[:,None]
        b=y*scale
        pars=np.linalg.lstsq(A,b,rcond=None)[0]
        coef=np.array([np.linalg.lstsq(np.delete(A,i,axis=0),np.delete(b,i),rcond=None)[0] for i in range(14)])
        pred.append(np.sum(design*coef,axis=1))
    gain=np.linalg.norm(np.linalg.pinv(A)[-2:]*scale,ord=2)
    delta=np.linalg.norm(coef[:,-2:]-pars[-2:],axis=1).max()
    s=np.linalg.norm(y-design@pars)/np.sqrt(len(y)-len(pars))
    result=[*pars[-2:],np.linalg.norm(pars[-2:]),*[np.sqrt(np.mean((y-p)**2)) for p in pred],delta,gain,s]
    np.testing.assert_allclose(list(map(float,list(row.values())[3:])),result,rtol=1e-8,atol=2e-9)
    if model=="cos1" and weight=="unit":
        points=np.array([list(map(float,list(r.values())[1:])) for r in trace if r["series"]==key])
        np.testing.assert_allclose(points,np.column_stack((np.degrees(x),y,*pred)),rtol=0,atol=2e-9)
print("Heading: 91 pairs of fits, 2548 explicit leave-one-angle-out refits, 294 predictions checked.")
