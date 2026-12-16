"""Compare three decoders under the same coherent joint distribution."""
import csv
import numpy as np
from generate import circuit

def load(name,q):
    arr=np.fromfile(f"{name}{q}.bin",dtype="<f8")
    assert len(arr)==1<<20 and arr.min()>0 and abs(arr.sum()-1)<1e-12
    return arr/arr.sum()

def marginal(a,k): return a.reshape(-1,1<<k).sum(axis=0)

def accuracy(a,b,dec):
    return (a*(1-dec)+b*dec).sum()/2

def decision(a,b):
    return (np.sign(np.where(abs(a-b)<=1.e-12*(a+b),0,b-a))+1)/2

def mutual_information(a,b):
    return (a*np.log2(2*a/(a+b))+b*np.log2(2*b/(a+b))).sum()/2

def compare():
    dist=[[load(m,q) for q in (9,10)] for m in ('q','dephased','sep')]
    positions=[(-1,-1),*map(tuple,np.argwhere(circuit()[0]))]
    best=.5
    with open("prefix.csv","w",newline="") as out:
        w=csv.writer(out,lineterminator="\n")
        w.writerow(["bits","layer","qubit","bayes","dephased_on_q","sep_on_q",
                    "bayes_dephased","bayes_sep","mutual_bits","dephased_loss_pp","sep_loss_pp",
                    "dephased_disagreement","sep_disagreement"])
        for k,(layer,qubit) in enumerate(positions):
            (a,b),(c,d),(e,f)=[[marginal(x,k) for x in m] for m in dist]
            qm,dp,sep=decision(a,b),decision(c,d),decision(e,f)
            qq,qd,qs=accuracy(a,b,qm),accuracy(a,b,dp),accuracy(a,b,sep)
            assert abs(qq-(.5+abs(a-b).sum()/4))<1e-12
            assert qq+1e-12>=max(best,qd,qs)
            best=qq
            vals=[qq,qd,qs,accuracy(c,d,dp),accuracy(e,f,sep),mutual_information(a,b),
                    100*(qq-qd),100*(qq-qs),((a+b)*abs(qm-dp)).sum()/2,((a+b)*abs(qm-sep)).sum()/2]
            w.writerow([k,layer,qubit,*[f"{v:.12f}" if abs(v)>5e-13 else "0.000000000000" for v in vals]])
if __name__=="__main__": compare()
