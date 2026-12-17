"""Optional import of five Bruker records from the Warwick archive. From module root."""
import csv, gzip, hashlib, re, sys, zipfile, subprocess
from pathlib import Path
zpath=Path(sys.argv[1])
if not zpath.is_file():
    zpath.parent.mkdir(exist_ok=True,parents=True)
    subprocess.run(['curl','-fsSL','https://ndownloader.figshare.com/files/68672383','-o',str(zpath)],check=True)
assert hashlib.sha256(zpath.read_bytes()).hexdigest()=='3db6ddd687803a9d39ab886106ca16ce15be3a2f0545dafe809ea4589f71b42e'
Path('data').mkdir(exist_ok=True)
with zipfile.ZipFile(zpath) as z, open('data/war_acq.csv','w',newline='') as meta, open('data/war_fid.bin.gz','wb') as raw, gzip.GzipFile('',mode='wb',fileobj=raw,mtime=0) as fid:
    w=csv.writer(meta,lineterminator='\n')
    w.writerow(['id','title','NS','points','sw_Hz','skip','rotor_Hz','MASR','sha256'])
    for i in range(1,6):
        base='WRAP/Figure 7/%d/'%i
        f=z.read(base+'fid')
        s=z.read(base+'acqus').decode('latin1')
        title=z.read(base+'pdata/1/title').decode('latin1').strip()
        assert 'MAS 60 KHZ' in title.upper() and len(f)==4096*16
        cnst=re.search(r'##\$CNST= \(0..63\)(.*?)(?=##)',s,re.S)[1].split()
        def value(k):return re.search(r'##\$'+k+'= (.+)',s)[1].strip()
        assert [value(k) for k in ('BYTORDA','DTYPA','TD','SW_h','GRPDLY','NUC1','O1')]==['0','2','8192','500000','68','<35Cl>','0']
        assert cnst[31]=='60000' and b'cnst31 : spinning frequency' in z.read(base+'pulseprogram')
        w.writerow([i,title,value('NS'),4096,value('SW_h'),value('GRPDLY'),cnst[31],value('MASR'),hashlib.sha256(f).hexdigest()])
        fid.write(f)
