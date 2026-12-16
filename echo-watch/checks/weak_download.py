"""Optional public Berkeley data downloads, ~2.4 GB for the main pair.
Usage: python checks/weak_download.py target
The third archive and its original traces are handled by recheck_fetch.py.
"""
from pathlib import Path
from urllib.request import Request,urlopen
import hashlib,time,sys
sources=[
 ("qnl.h5","1qtR0soER1ulitRRB7ipDeghi2CuKOLVk",940563912,"12ed593dc613826883c019739b63be020efac6dcfcf5d8b5cc808fe5ac905a51"),
 ("qnl20.h5","1Zi4nKzfzFYbdBvMcNCTromgCV1BRLj9G",1471962968,"b1cf537ff11a7223642d8b4cf9c4ec66164f4a831daeec8f757cd55a1ba5cb92")]
root=Path(sys.argv[1]);root.mkdir(parents=True,exist_ok=True)
for name,key,n,expected in sources:
    dst=root/name
    url='https://drive.usercontent.google.com/download?id='+key+'&export=download&confirm=t'
    if not dst.exists():
        tmp=dst.with_suffix('.part')
        chunk=32*1024**2
        with tmp.open('wb') as f:
            for start in range(0,n,chunk):
                end=min(start+chunk,n)-1
                for attempt in range(5):
                    try:
                        req=Request(url,headers={'Range':f'bytes={start}-{end}'})
                        with urlopen(req,timeout=120) as r:
                            if r.status!=206 or r.headers.get('Content-Range')!=f'bytes {start}-{end}/{n}':
                                raise ValueError('unexpected range, try the direct file link in WEAK.md')
                            x=r.read()
                            if len(x)!=end-start+1: raise IOError('incomplete chunk')
                        break
                    except Exception:
                        if attempt==4: raise
                        time.sleep(2**attempt)
                f.write(x)
                print(name,end+1,n,flush=True)
    src=dst if dst.exists() else tmp
    with src.open('rb') as f:
        md=hashlib.sha256()
        for buf in iter(lambda:f.read(1024*1024),b''):md.update(buf)
    if md.hexdigest()!=expected:raise ValueError('unexpected hash '+str(src))
    if src!=dst:src.rename(dst)
    print('OK',name)
