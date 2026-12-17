"""Auxiliary E3 and field columns. Input: original Dreissen et al. Source Data ZIP (2022)."""
from pathlib import Path
import csv,hashlib,sys,zipfile

def read(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='c46f0c6f05048bf0d400c352c4f1d8186ebd6f6dfdb9f12fc589731b6e4136f6'
    found={}
    with zipfile.ZipFile(path) as src:
        for key in src.namelist():
            if '/raw_data/' not in key or not key.endswith('.txt'):continue
            date=key.split('/')[-2]
            if date<'20220127':continue
            for line in src.read(key).decode('latin1').splitlines():
                if not line.strip() or line.startswith('#'):continue
                a=line.split()
                assert len(a)==29
                t=a[0]
                assert t not in found
                found[t]=[a[0],a[24],a[25],date+'-'+key[-6:-4],a[2]],a[9],a[16:24]
    ion=list(csv.reader(open('data/ion_runs.csv')))[1:]
    assert len(ion)==len(found)==11998
    with open('data/servo_aux.csv','w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['unix_s','field','p1','n1','p2','n2','p3','n3','p4','n4'])
        for row in ion:
            meta,field,points=found[row[0]]
            assert meta==row
            out.writerow([row[0],field,*points])
    print('Matched',len(ion),'rows to ion_runs.csv')

if __name__=='__main__':read(Path(sys.argv[1]))
