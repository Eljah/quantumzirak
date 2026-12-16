"""Run from echo-range with a cache directory. Fetch missing files, validate and pack the 48 interior checks."""
import csv, hashlib, subprocess, sys
from pathlib import Path
import numpy as np
import pyarrow.parquet as pq
import stim

root = Path(sys.argv[1]).resolve()
root.mkdir(exist_ok=True, parents=True)
rev = '79ea4cbbc278047c9ce5d4d74d79a0f38aa28c7c'
url = "https://huggingface.co/datasets/ShayManor/willow-surface-code-detection-events/resolve/"
manifest = Path("data/near_files.csv")
known = {r['file']:r['sha256'] for r in csv.DictReader(manifest.open())} if manifest.exists() else {}
rows = []
def get(name):
    f = root/Path(name).name
    if not f.exists():
        temp = f.with_suffix(f.suffix+'.tmp')
        for ref in (rev,'main'):
            rc=subprocess.run(['curl','-fsSL','--retry','2',url+ref+'/'+name,'-o',str(temp)]).returncode
            if rc==0:
                temp.replace(f)
                break
    h = hashlib.sha256(f.read_bytes()).hexdigest()
    if name in known:
        assert h==known[name],name
    rows.append((name,h,f.stat().st_size))
    return f

def write(name, header, values):
    path=Path("data/"+name+".csv")
    with path.open('w',newline='') as fh:
        w=csv.writer(fh,lineterminator='\n')
        w.writerow(header.split(','))
        w.writerows(values)

reference=None
for basis in 'XZ':
    for R in range(250,29,-20):
        stem=f'd7_at_q6_7__{basis}__r{R:03d}'
        circuit=stim.Circuit.from_file(get('circuits/'+stem+'.stim'))
        coords=np.array([v[:3] for v in circuit.get_detector_coordinates().values()])
        assert len(coords)==48*R and (coords==coords.astype(int)).all()
        pos = coords[24:72,:2].astype(int)
        assert len(set(map(tuple,pos)))==48
        assert (coords[:24,2]==0).all() and (coords[-24:,2]==R).all()
        interior=coords[24:-24].reshape(R-1,48,3)
        assert (interior[:,:,:2]==pos).all() and (interior[:,:,2]==np.arange(1,R)[:,None]).all()
        # Confirm that each parity uses two successive measurements on the same physical check.
        qubits = circuit.get_final_qubit_coordinates()
        m=[]; count=0
        for op in circuit.flattened():
            if op.name=='M':
                m.extend(t.value for t in op.targets_copy())
            elif op.name=='DETECTOR':
                if 24<=count<48*R-24:
                    rec=[t.value for t in op.targets_copy()]
                    col=(count-24)%48
                    assert sorted(rec)==[col-96,col-48]
                    assert m[rec[0]]==m[rec[1]] and (pos[col]==qubits[m[rec[0]]]).all()
                count+=1
        assert count==R*48
        if reference is None:
            reference=pos
            write('near_positions','column,x,y',[(j,*p) for j,p in enumerate(pos)])
        else:
            assert np.array_equal(pos,reference)
        pqfile=pq.ParquetFile(get('data/'+stem+'.parquet'))
        offset=0
        with (root/f'{basis}{R}.bits').open('wb') as out:
            for batch in pqfile.iter_batches(batch_size=500):
                n=batch.num_rows
                assert np.array_equal(batch['shot'].to_numpy(),np.arange(offset,offset+n))
                for k,v in [('basis',basis),('rounds',R),('orientation','q6_7'),('distance',7)]:
                    assert batch[k].unique().to_pylist()==[v]
                x=batch['detectors']
                assert not x.null_count and not x.values.null_count
                assert (np.diff(x.offsets.to_numpy())==48*R).all()
                packed=np.packbits(x.flatten().to_numpy(zero_copy_only=False).reshape(n,48*R)[:,24:-24],
                                   axis=1,bitorder='little')
                packed.tofile(out)
                offset+=n
        assert offset==50000
        print(stem,offset,flush=True)
write('near_files','file,sha256,bytes',rows)
