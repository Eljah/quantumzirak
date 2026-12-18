"""Time overlaps only. GWOSC catalogs are not independent and may be revised."""
import sys, csv, subprocess, json, hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

names=['GWTC','GWTC-1-confident','GWTC-1-marginal','GWTC-2','GWTC-2.1-confident',
       'GWTC-2.1-marginal','GWTC-2.1-auxiliary','GWTC-3-confident','GWTC-3-marginal',
       'GWTC-4.0','GWTC-4.1','IAS-O3a','O3_IMBH_marginal','O3_Discovery_Papers']
with open('data/files.csv') as f:
    gps=sorted({int(r['gps']) for r in csv.DictReader(f)})
assert len(gps)==30
dest=Path(sys.argv[1])
dest.mkdir(parents=True,exist_ok=True)

def events(name):
    url='https://gwosc.org/eventapi/json/'+name+'/'
    file=dest/(name+'.json')
    if not file.is_file():
        subprocess.run(['curl','-fsSL','--retry','2','--max-time','60','-o',str(file),url],check=True)
    payload=file.read_bytes()
    cat=json.loads(payload)['events']
    assert cat
    times=sorted((float(event['GPS']),k) for k,event in cat.items())
    hits=[f'{s}:{k}@{t}' for s in gps for t,k in times if s<=t<s+4096]
    gap=min(max(s-t,t-s-4096,0) for s in gps for t,k in times)
    return [name,len(cat),len(hits),'|'.join(hits),round(gap,3),url,hashlib.sha256(payload).hexdigest()]

w=csv.writer(sys.stdout,lineterminator='\n')
w.writerow(['catalog','events','hits','matches','nearest_seconds','url','sha256'])
with ThreadPoolExecutor(3) as pool:
    w.writerows(pool.map(events,names))
