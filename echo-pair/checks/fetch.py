"""Get GWOSC HDF5 via OSDF mirrors, verify each file against GWOSC MD5."""
import hashlib, csv, sys, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
MIRRORS=['lond-osdf-xcache01.es.net','amst-osdf-xcache01.es.net','osdf1.amst.nrp.internet2.edu',
         'amst-fiona.nationalresearchplatform.org','mghpcc-cache.nationalresearchplatform.org',
         'origin.ligo.caltech.edu']
def verified(file,md5):
    with file.open('rb') as f:
        return hashlib.file_digest(f,'md5').hexdigest()==md5
def fetch(task):
    i,row=task
    url=row['url']
    run=row['run']
    suffix='/'.join([row['site'],Path(url).parent.name,Path(url).name])
    path='/gwdata/'+run+('/O4a_4KHZ_R1/STRAIN_HDF/' if run=='O4a' else '/strain.4k/hdf.v1/')+suffix
    dest=root/Path(url).name
    if dest.exists():
        if not verified(dest,row['md5']): raise ValueError(dest)
        return
    sources=['https://'+m+':8443'+path for m in MIRRORS[i%6:]+MIRRORS[:i%6]]
    sources.insert(2,url)
    sources.append('https://osdf-director.osg-htc.org'+path)
    with TemporaryDirectory(dir=root) as tmp:
        p=Path(tmp)/'file'
        for u in sources:
            r=subprocess.run(['curl','-fsSL','--max-time','420','-o',str(p),u])
            if r.returncode==0 and verified(p,row['md5']):
                p.replace(dest)
                print(i,'OK',u,flush=True)
                return
            print(i,'retry',u,flush=True)
    raise IOError(dest)
if __name__=='__main__':
    root=Path(sys.argv[1])
    root.mkdir(exist_ok=True,parents=True)
    with open('data/files.csv') as f,ThreadPoolExecutor(int(sys.argv[2]) if len(sys.argv)>2 else 3) as pool:
        list(pool.map(fetch,enumerate(csv.DictReader(f))))
