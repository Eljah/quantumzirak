"""Fetch BIPM link comparison files, preserve printed time stamps and both channels. Run inside echo-sky."""
import csv, gzip, hashlib, io, re, subprocess, sys, time
import concurrent.futures as F
from decimal import Decimal
from pathlib import Path
base="https://webtai.bipm.org/ftp/pub/tai/timelinks/lkc/"
root=Path(sys.argv[1]); root.mkdir(parents=True,exist_ok=True)
data=Path('data'); data.mkdir(exist_ok=True)
mf=data/'link_sources.csv'
alt=data/'link_other_sources.csv'
secondary={(r['route'],r['issue']):r for r in csv.DictReader(alt.open())} if alt.exists() else {}
old={(r['route'],r['issue']):r for r in csv.DictReader(mf.open())} if mf.exists() else {}
def fetch(url,name):
    p=root/name
    if p.exists():return p.read_bytes()
    for i in range(2):
        r=subprocess.run(['curl','-fLsS','--max-time','25',url],capture_output=True)
        if r.returncode==0:
            p.write_bytes(r.stdout)
            return r.stdout
        if i==0:time.sleep(0.35)
    return None
def work(arg,other=False):
    route,issue=arg
    sub=issue+'/'+route+'/dlk/'
    key=route+'_'+issue+'_'
    if old:
        r=old[route,issue]
        files=r['variants'].split('|') if r['variants'] else []
    else:
        page=fetch(base+sub,key+'list')
        if page is None:
            return [route,issue,'missing_index','','',0],[]
        files=sorted(set(re.findall(r'href="([A-Za-z0-9_.~-]+[.]t3ta5)"',page.decode('latin1'))))
    if not files:return [route,issue,old.get((route,issue),{}).get('file','missing'),'','',0],[]
    name=files[-1] if other else files[0]
    raw=fetch(base+sub+name,key+name)
    if not raw:
        return [route,issue,'download_failed','|'.join(files),'',0],[]
    h=hashlib.sha256(raw).hexdigest()
    ref=secondary if other else old
    if ref:assert ref[route,issue]['sha256']==h
    rows=[]
    for line in raw.decode('latin1').splitlines():
        q=line.strip().split()
        if not q:continue
        if not q[0].isdigit():
            if rows:break
            continue
        if len(q)<8 or not re.fullmatch(r'[56]\d{4}\.\d+',q[1]):
            if rows:break
            continue
        assert int(q[0])==len(rows)+1,(name,issue,q)
        tm=int(Decimal(q[1])*10000)
        assert tm==Decimal(q[1])*10000
        a,b,d,j1,j2,last=[int(Decimal(x)*1000) for x in q[2:8]]
        assert abs(a-b-d)<=2 and abs(a+j1-b-j2-last)<=2,(issue,name,q)
        rows.append([route,issue,tm,a,b,j1,j2,last])
    assert int(re.findall(rb'SD=\s+(\d+) ',raw)[-1])==len(rows)>0
    return [route,issue,name,'|'.join(files),h,len(rows)],rows
args=[(r,f'{y:02d}{m:02d}') for y in range(20,26) for m in range(1,13) for r in ('opptb','nplptb','nistptb')]
with F.ThreadPoolExecutor(4) as pool:
    futures=[pool.submit(work,x) for x in args]
    for i,f in enumerate(F.as_completed(futures)):
        if f.exception():print(f.exception(),flush=True)
        if (i+1)%18==0:print(i+1,flush=True)
    result=[f.result() for f in futures]
assert not any(r[0][2]=='download_failed' for r in result),[r[0] for r in result if r[0][2]=='download_failed']
pairs=[arg for arg,(meta,_) in zip(args,result) if '|' in meta[3]]
assert len(pairs)==20
with F.ThreadPoolExecutor(4) as pool:
    others=list(pool.map(lambda a:work(a,True),pairs))
for target,output,subset in [(mf,'link_data.csv.gz',result),(alt,'link_other_data.csv.gz',others)]:
    assert not any(x[2]=='download_failed' for x,_ in subset)
    with target.open('w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow('route issue file variants sha256 rows'.split())
        for x,_ in subset:w.writerow(x)
    with gzip.GzipFile(filename='',mode='wb',fileobj=open(data/output,'wb'),mtime=0) as gz:
        with io.TextIOWrapper(gz,encoding='utf8',newline='') as out:
            w=csv.writer(out,lineterminator='\n')
            w.writerow('route issue mjd_1e4 tw_ps ppp_ps jump_tw_ps jump_ppp_ps delta_ps'.split())
            for _,rows in subset:w.writerows(rows)
    print('Observations',sum(len(v) for _,v in subset))
