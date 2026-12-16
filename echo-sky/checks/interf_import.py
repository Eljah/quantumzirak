"""Build sufficient statistics from public ring-laser observations and LIGO Table 3.
Run in echo-sky with optional cache folder. Uses curl, PyMuPDF and NumPy."""
import gzip, csv, hashlib, io, os, subprocess, sys, zipfile
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np

STATIC="https://static-content.springer.com/esm/art%3A10.1038%2Fs41566-023-01286-x/MediaObjects/"
SOURCES={
    'ring.tsv':('https://www.erdrotation.de/ringlaserdata.tsv','e64c2b6d801b2b038e7093f82c39b22ca9a1160a8ed06c702e03f02e8e5aab8e'),
    '41566_2023_1286_MOESM4_ESM.txt':(STATIC+'41566_2023_1286_MOESM4_ESM.txt','d30c7fbe8afbabe489969c0ff0f8f779867c04e8e9bb3ea98d86f5719dc503cd'),
    '41566_2023_1286_MOESM5_ESM.zip':(STATIC+'41566_2023_1286_MOESM5_ESM.zip','6fcefa0bcbaff1e29b3462efde24544681f5998eb0477c4e4c336a2ad5b827cd'),
    'ligo.pdf':('https://inspirehep.net/files/8f8b879cf1bb0bf955d9a324395a45f8','6a43d5e0199194d68b3386bf7b19ea9c67d1e66d60a45c630d73e022df6b3a6d')
}
FREQ=dict(K1=1.00273790935,S1=1.,P1=0.99726209065,S2=2.,K2=2.0054758187,M2=28.9841042/15,O1=13.9430356/15,N2=28.4397295/15)
def source_files(root):
    root.mkdir(parents=True,exist_ok=True)
    out=[]
    for name,(url,sha) in SOURCES.items():
        p=root/name
        if not p.exists():
            subprocess.run(["curl","-fsSL","--retry","3",url,"-o",str(p)],check=True)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==sha,p
        out.append(p)
    return out

def csv_out(key,header,rows):
    with open("data/interf_"+key+".csv","w",newline="") as fh:
        w=csv.writer(fh,lineterminator="\n")
        w.writerow(header.split(","))
        for row in rows:
            w.writerow([format(float(f),".15g") if isinstance(f,(np.floating,float)) else f for f in row])

def inputs(paths):
    old=np.loadtxt(paths[0],delimiter='\t')
    lod=np.genfromtxt(paths[1],delimiter='\t',skip_header=1,usecols=(0,1,2))
    rot=np.loadtxt(io.BytesIO(zipfile.ZipFile(paths[2]).read('Figure_3a.txt')),skiprows=1)
    assert old.shape==(6982,8) and rot.shape==(952,5) and lod.shape==(1027,3)
    assert np.isnan(lod[:,1]).sum()==8
    lod=lod[np.isfinite(lod).all(axis=1)]
    s=1/np.tan(np.deg2rad(49.145))
    return {
        'G06': (old[:,0],dict(obs=old[:,1]*1e9,opp=old[:,5]*1e9*s,
                     tilt=old[:,2]*1e9*s,body=old[:,4]*1e9*s)),
        'G22': (rot[:,0],dict(obs=rot[:,4],model=rot[:,3],
                     obs_hz=rot[:,2]*1e6,model_hz=rot[:,1]*1e6)),
        'LOD': (lod[:,0],dict(obs=lod[:,1]*1000,c04=lod[:,2]*1000)),
    }

def ligo(path):
    import fitz
    doc=fitz.open(path)
    words=doc[4].get_text("words")
    result=[]
    for j,label in enumerate(('O1','P1','S1','K1','N2','M2','S2','K2')):
        y=577+8.72*j
        row=sorted([w for w in words if 345<w[0]<510 and abs(w[1]-y)<4])
        assert ''.join(w[4] for w in row if w[0]<380)==label
        val,sign,ex,psd,mul,exp=[w[4] for w in row if w[0]>380]
        assert sign==mul=='×' and ex=='10−5' and exp in ('1010','1011')
        result.append([label,FREQ[label],float(val)*1.e-5,float(psd)*10**int(exp[2:])])
    csv_out('ligo','line,cycles_per_day,observed_Hz,peak_PSD',result)

def main():
    paths=source_files(Path(sys.argv[1] if len(sys.argv)>1 else 'ring-cache'))
    ligo(paths[3])
    gram=[];rhs=[];metadata=[];audit=[]
    for name,(t,series) in inputs(paths).items():
        assert (np.diff(t)>0).all()
        time=t-np.floor(t.min())
        y=np.column_stack(list(series.values()))
        assert np.isfinite(y).all()
        if name=='G22':
            for key in ['obs','model']:
                u=series[key+'_hz'];v=series[key]
                a,b=np.polyfit(u,v,1)
                audit.append([key,a,b,np.std(v-a*u-b)])
        x=np.column_stack([g(2*np.pi*f*time) for f in FREQ.values() for g in (np.cos,np.sin)])
        overlap=abs(np.mean(np.exp(2j*np.pi*(FREQ['K1']-1)*time)))
        metadata.append([name,len(t),min(t),max(t),max(t)-min(t),overlap])
        for bw in [7,0]:
            # Weekly groups anchored at the initial epoch. Assign by nominal slot
            # to avoid moving a boundary due to 1 minute of timestamp jitter.
            block=np.arange(len(t))//(7*(48 if name=='G06' else 8)) if bw else np.zeros(len(t),int)
            for b in np.unique(block):
                ind=block==b
                tb=time[ind]
                q,_=np.linalg.qr(np.column_stack([np.ones(len(tb)),tb-tb.mean()]))
                X=x[ind]-q@(q.T@x[ind]);Y=y[ind]-q@(q.T@y[ind])
                g=X.T@X;v=X.T@Y
                for j in range(len(g)):
                    gram.append([name,bw,b,ind.sum(),j,*g[j,:j+1],*(['']*(len(g)-j-1))])
                for j,key in enumerate(series):
                    rhs.append([name,bw,b,key,*v[:,j]])
    hdr=','.join(p+'_'+u for p in FREQ for u in ['cos','sin'])
    csv_out('meta','archive,n,mjd0,mjd1,span_days,overlap',metadata)
    csv_out('gram','archive,days,block,n,column,'+hdr,gram)
    raw=Path('data/interf_gram.csv')
    with raw.with_suffix('.csv.gz').open('wb') as out:
        with gzip.GzipFile(filename='',fileobj=out,mode='wb',mtime=0) as g:
            g.write(raw.read_bytes())
    raw.unlink()
    csv_out('rhs','archive,days,block,channel,'+hdr,rhs)
    csv_out('units','channel,ratio,offset,sd',audit)

if __name__=='__main__': main()
