"""Extract three count/time columns from Dreissen et al. 2022, Source Data, CC BY 4.0 article."""
import csv,hashlib,sys,zipfile
from pathlib import Path

DOI='10.1038/s41467-022-34818-0'
SHA='c46f0c6f05048bf0d400c352c4f1d8186ebd6f6dfdb9f12fc589731b6e4136f6'
def main(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    rows=[]
    with zipfile.ZipFile(path) as archive:
        files=sorted(n for n in archive.namelist() if '/raw_data/' in n and n.endswith('.txt') and n.split('/')[-2]>='20220127')
        assert len(files)==77
        for name in files:
            date,number=name.split('/')[-2],name[-6:-4]
            assert not (date=='20220221' and number=='01')
            for line in archive.read(name).decode('latin1').splitlines():
                if not line.strip() or line.startswith('#'): continue
                cols=line.split()
                assert len(cols)==29
                t,r,b,n=[int(cols[k]) for k in (0,2,24,25)]
                assert 0<=b<=n and (date!='20220202' or r>=31)
                # Keep empty runs to make the original record count auditable.
                rows.append((t,b,n,date+'-'+number,r))
    rows.sort()
    assert len({r[0] for r in rows})==len(rows)==11998 and sum(r[2]>0 for r in rows)==11840
    assert sum(r[2] for r in rows)==341141 and sum(r[1] for r in rows)==143013
    with Path('data/ion_runs.csv').open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['unix_s','bright','valid','source','run'])
        out.writerows(rows)
    print('Ion source:',len(files),'files,',len(rows),'runs')
if __name__=='__main__': main(Path(sys.argv[1]))
