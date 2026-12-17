"""Dreissen et al. 2022, source data columns 27-29. See SELECTION.md for provenance."""
import csv, hashlib, sys, zipfile
from pathlib import Path

def main(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='c46f0c6f05048bf0d400c352c4f1d8186ebd6f6dfdb9f12fc589731b6e4136f6'
    with zipfile.ZipFile(path) as z:
        files=sorted(p for p in z.namelist() if '/raw_data/' in p and p.endswith('.txt') and p.split('/')[-2]>='20220127')
        assert len(files)==77
        raw={}
        for p in files:
            series=p.split('/')[-2]+'-'+p[-6:-4]
            rows=z.read(p).decode('latin1').splitlines()
            names=next(r for r in rows if r.startswith('#UTC')).split('\t')
            assert [a.strip(' /') for a in names[26:29]]==['det_num_hot','det_num_no_exc','det_num_quench']
            for r in rows:
                if not r.strip() or r.startswith('#'): continue
                c=r.split()
                assert len(c)==29 and c[0] not in raw
                raw[c[0]]=[c[0],c[24],c[25],series,c[2]],c[26:29]
    with open('data/ion_runs.csv',newline='') as f: ion=list(csv.reader(f))[1:]
    assert len(ion)==len(raw)==11998
    with open('data/selection.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['unix_s','det_num_hot','det_num_no_exc','det_num_quench'])
        for r in ion:
            old,cols=raw.pop(r[0])
            assert old==r
            w.writerow([r[0]]+cols)
    assert not raw
    print('Selection: 77 headers and 11998 runs match')
if __name__=='__main__': main(Path(sys.argv[1]))
