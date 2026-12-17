"""Dreissen et al., 2022. Aggregate all files started 21 to 27 Jan. No use in sidereal fit."""
import csv, hashlib, re, statistics, sys, zipfile
from collections import defaultdict
from fractions import Fraction
from decimal import Decimal
from pathlib import Path

path = Path(sys.argv[1])
assert hashlib.sha256(path.read_bytes()).hexdigest() == 'c46f0c6f05048bf0d400c352c4f1d8186ebd6f6dfdb9f12fc589731b6e4136f6'
with zipfile.ZipFile(path) as z, open('data/pilot.csv', 'w', newline='') as out:
    writer = csv.writer(out,lineterminator='\n')
    writer.writerow(['series','n_rep','pi_us','wait_us','rf_total_us','Ut1_V','Uec1_V','pulse4672_us',
                     'dt_median_s','nominal','e3_bin40','rows','bright','valid','e3_times_valid'])
    files=sorted(k for k in z.namelist() if '/raw_data/' in k and k.endswith('.txt')
                 and '20220121'<=k.split('/')[-2]<='20220127')
    assert len(files)==7
    for name in files:
        series=name.split('/')[-2]+'-'+name[-6:-4]
        body=z.read(name).decode('latin1').splitlines()
        def get(key):
            item,=[line for line in body if line.startswith('#'+key+' (')]
            return item.rsplit(': ',1)[1].split()[0]
        meta=[series]+[get(x) for x in ('n_rep','pulse_time_rfLLI','t_RFwait','t_RFtotal','Ut1','Uec1','pulse_time_4672')]
        rows=[line.split() for line in body if line.strip() and not line.startswith('#')]
        dt=[Decimal(y[1])-Decimal(x[1]) for x,y in zip(rows,rows[1:]) if int(y[2])-int(x[2])==1]
        M=50 if series=='20220127-03' else 20
        meta+=[statistics.median(dt),M]
        groups=defaultdict(lambda:[0,0,0,Fraction()])
        for row in rows:
            assert len(row)==29 and sum(map(int,row[25:29]))==M
            bright,n=map(int,row[24:26])
            assert 0<=bright<=n
            key=-1
            e3=Fraction()
            if min(map(int,row[17:24:2]))>0:
                ps=[]
                for k in range(16,24,2):
                    size=int(row[k+1])
                    count=Decimal(row[k])*size
                    assert abs(count-round(count))<Decimal('1e-6')
                    ps.append(Fraction(round(count),size))
                e3=1-sum(ps)/4
                assert 0<=e3<=1
                key=int(40*e3)
            g=groups[key]
            g[0]+=1
            g[1]+=bright
            g[2]+=n
            g[3]+=e3*n
        for key,(n,b,v,e) in sorted(groups.items()):
            writer.writerow(meta+[key,n,b,v,format(float(e),'.10f')])
        print(series,len(rows),'records',len(groups),'bins')
