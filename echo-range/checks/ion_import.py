"""Rebuild the within-shot sufficient statistics. See ION.md; NumPy required."""
from pathlib import Path
from collections import Counter
import csv, re, zipfile, hashlib, json, itertools, io, sys, urllib.request
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SOURCE='https://codeload.github.com/Quantinuum/quantinuum-hardware-specifications/zip/59e68bb55bd616694dc8fa37a435e2a68fe1cb6b'
def load():
    buf = (Path(sys.argv[1]).read_bytes() if len(sys.argv)>1 else
           urllib.request.urlopen(SOURCE, timeout=180).read())
    ordered = {}
    with zipfile.ZipFile(io.BytesIO(buf)) as z, (ROOT/'data/ion_manifest.csv').open() as f:
        for row in csv.DictReader(f):
            path=row['path']
            name,=[v for v in z.namelist() if v.endswith('/data/'+path)]
            blob=z.read(name)
            stamp=hashlib.sha1(b'blob '+str(len(blob)).encode()+b'\0'+blob).hexdigest()
            assert stamp==row['git_blob']
            obj=json.loads(blob)
            if 'raw_data' not in obj: continue
            for label,code in obj['qasm'].items():
                m=int(label.split('(')[1].split(',')[0])
                if not m: continue
                raw=obj['raw_data'][label.replace(':','').split(' [')[0]]
                q=int('even' in label) # the OTHER parity, now measured repeatedly
                machine,date=path.split('/')[:2]
                n=len(obj['survival'])//2
                targets=list(range(q,2*n,2))
                shots=obj['shots']
                gates=lambda op:Counter(map(int,re.findall(op+r' q\[(\d+)\];',code)))
                flip=gates(r'rx\([^)]*\)')
                reset=gates('reset')
                assert set(flip[j] for j in targets) in ({0},{m+1})
                assert set(reset[j] for j in targets) in ({0},{m})
                kind='flip' if flip[q] else ('reset' if reset[q] else 'plain')
                entries=[tuple(map(int,w)) for w in re.findall(r'measure q\[(\d+)\] -> c(\d+)_extra_(\d+)\[(\d+)\];',code)]
                assert len(entries)==n*m
                lengths=[]
                matrices=[]
                for j in targets:
                    names=sorted([a for a in raw if a.startswith(f'c{j}_extra_')],key=lambda a:int(a.split('_')[-1]))
                    widths=[len(raw[a][0]) for a in names]
                    assert sum(widths)==m and (not lengths or lengths==widths)
                    lengths=widths
                    matrices.append(np.hstack([np.frombuffer(''.join(raw[a]).encode(),np.uint8).reshape(shots,-1)[:,::-1]-48 for a in names]))
                # Every register bit is written in round order. Retain only internal edges.
                assert entries==[(j,j,w,b) for w,width in enumerate(lengths) for b in range(width) for j in targets]
                if kind=='flip':
                    for j in targets:
                        ordered_ops=[v.split(' ')[0] for v in code.splitlines()
                                     if v.startswith((f'rx(1.0*pi) q[{j}];',f'measure q[{j}] -> c{j}_extra_'))]
                        assert ordered_ops==['rx(1.0*pi)']+['measure','rx(1.0*pi)']*m
                data=np.array(matrices,dtype='i2')
                assert data.shape==(n,shots,m) and np.isin(data,[0,1]).all() and shots%50==0
                edges=np.where(np.diff(np.repeat(np.arange(len(lengths)),lengths))==0)[0]
                key=machine,date,m,q
                assert key not in ordered
                ordered[key]=True
                # Match against the previously extracted terminal masks using the same row numbers.
                terminal=np.array([int(w,2) for w in raw['c']],dtype='i8')
                masks=sum(((terminal>>(1-q+2*j))&1)<<j for j in range(n))
                assert term[machine,date,m,1-q]==' '.join(f'{i}:{x}' for i,x in enumerate(masks) if x)
                yield machine,date,kind,m,q,shots,n,data,edges
    assert len(ordered)==90

def pair_sum(x):
    return np.stack([(x[i]*x[j]).sum(axis=(-1,-2)) for i,j in itertools.combinations(range(len(x)),2)],axis=-1)

def blocks(row):
    machine,date,kind,m,q,shots,n,data,edges=row
    # Products of two differences remove shot means and can be recomputed under swaps.
    pairs=n*(n-1)//2
    x=data.reshape(n,-1,50,m)
    diff=x[...,edges+1]-x[...,edges]
    cnt=pair_sum(x).sum(-1)
    endpoints=(pair_sum(x[...,edges])+pair_sum(x[...,edges+1])).sum(-1)
    direct=pair_sum(diff).sum(-1)
    for step in [1,25]:
        def weights(a):
            b=a.reshape(n,shots//50,-1,2,step,a.shape[-1])
            return pair_sum((b[:,:,:,0]-b[:,:,:,1]).reshape(n,-1,25,a.shape[-1]))
        same=weights(x)
        delta=weights(diff)
        for k in range(shots//50):
            yield (machine,date,kind,m,q,n,step,k,50*pairs*m,50*pairs*len(edges),cnt[k],endpoints[k],direct[k],
                   ' '.join(map(str,same[k])),' '.join(map(str,delta[k])))

with (ROOT/'data/ion_masks.csv').open() as f:
    term={(r['machine'],r['date'],int(r['rounds']),int(r['parity'])):r['nonzero_shot_mask'] for r in csv.DictReader(f)}
rows=[v for z in load() for v in blocks(z)]
with (ROOT/'data/ion_blocks.csv').open('w',newline='') as f:
    out=csv.writer(f,lineterminator='\n')
    out.writerow('machine date kind rounds parity n step block trials edges count11 ends11 same_gradient w_level w_gradient'.split())
    out.writerows(rows)
print('Wrote',len(rows),'aggregated rows.')
