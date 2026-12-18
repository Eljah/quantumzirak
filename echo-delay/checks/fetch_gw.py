"""Fetch all 42 GWOSC O3a R1 HDF5 files. Honor the pinned checksums."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
import hashlib,subprocess,csv,sys

def download(row):
    url=row['url']
    name=Path(url).name
    path=folder/name
    algorithm='sha256' if 'sha256' in row else 'md5'
    expected=row[algorithm]
    def ok(p):
        if not p.is_file():return False
        with p.open('rb') as stream:return hashlib.file_digest(stream,algorithm).hexdigest()==expected
    if path.exists():
        if not ok(path): raise ValueError(f'Wrong cached file {path}')
        return
    archive='gwdata/O3a/strain.4k/hdf.v1/'+row['site']+'/'+Path(url).parent.name+'/'+name
    sources=[url,'https://osdf-director.osg-htc.org/'+archive,'https://origin.ligo.caltech.edu:8443/'+archive]
    with TemporaryDirectory(dir=folder) as temp:
        part=Path(temp)/'body'
        for source in sources:
            r=subprocess.run(['curl','--location','--fail','--show-error','--silent',
                        '--max-time','600','--output',str(part),source])
            if r.returncode==0 and ok(part):
                part.replace(path)
                print('Verified',name,flush=True)
                return
    raise ValueError(f'Could not verify {name}')

if __name__=='__main__':
    folder=Path(sys.argv[1])
    folder.mkdir(exist_ok=True,parents=True)
    for name in ('files','recheck','repeat'):
        with open('data/'+name+'.csv') as f,ThreadPoolExecutor(3) as pool:
            list(pool.map(download,csv.DictReader(f)))
