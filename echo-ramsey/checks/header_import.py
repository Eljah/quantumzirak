"""Dreissen et al. (2022), Source Data. Verify every row and export header fields plus timing summaries."""
from pathlib import Path
from statistics import median
from decimal import Decimal
import csv,hashlib,re,sys,zipfile

def extract(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='c46f0c6f05048bf0d400c352c4f1d8186ebd6f6dfdb9f12fc589731b6e4136f6'
    with open('data/ion_runs.csv',newline='') as f:
        runs=list(csv.reader(f))[1:]
    rows=[]
    orig=[]
    with zipfile.ZipFile(path) as z:
        for name in sorted(z.namelist()):
            if '/raw_data/' not in name or not name.endswith('.txt') or name.split('/')[-2]<'20220127': continue
            source=name.split('/')[-2]+'-'+name[-6:-4]
            txt=z.read(name).decode('latin1')
            def get(k,unit):
                found=re.findall(r'^#'+k+r' \(\): ([0-9.]+) '+unit+r'[ \r]*$',txt,re.M)
                assert len(found)==1
                return found[0]
            lines=[v.split() for v in txt.splitlines() if v.strip() and not v.startswith('#')]
            deltas=[]
            for i,r in enumerate(lines):
                assert len(r)==29
                orig.append([r[0],r[24],r[25],source,r[2]])
                if i:
                    prev=lines[i-1]
                    assert int(r[2])>int(prev[2])
                    if int(r[2])!=1+int(prev[2]):continue
                    elapsed=Decimal(r[1])-Decimal(prev[1])
                    assert elapsed>0 and abs(elapsed-int(r[0])+int(prev[0]))<1
                    deltas.append(elapsed)
            rows.append([source,get("n_rep",""),get("pulse_time_rfLLI","us"),get("t_RFwait","us"),get("t_RFtotal","us"),
                         len(deltas),min(deltas),median(deltas)])
    assert sorted(orig)==runs
    assert len(rows)==len(set(r[0] for r in rows))==77 and any(r[0]=='20220203_01-01' for r in rows)
    with open('data/header.csv','w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['source','n_rep','pi_us','wait_us','t_RFtotal_us','consecutive_intervals','rel_min_s','rel_median_s'])
        out.writerows(rows)
    print("RF metadata: 77 headers and",len(orig),"records checked")

if __name__=='__main__': extract(Path(sys.argv[1]))
