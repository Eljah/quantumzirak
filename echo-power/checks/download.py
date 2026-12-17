from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import time,hashlib,sys,urllib.request
sources=[
 ("0.0014","1qtR0soER1ulitRRB7ipDeghi2CuKOLVk",940563912,"12ed593dc613826883c019739b63be020efac6dcfcf5d8b5cc808fe5ac905a51"),
 ("0.0171","1Zi4nKzfzFYbdBvMcNCTromgCV1BRLj9G",1471962968,"b1cf537ff11a7223642d8b4cf9c4ec66164f4a831daeec8f757cd55a1ba5cb92"),
 ("0.0103","11mLqJvBHLyPPusfg2Lsn9aarPPYK-iKv",1101001976,"02269249f88bf8f0bb7e27cc697b542f1067bfe2c9e2ef86cf042bd0beff4573")]
sources+=[
 ("0.0034","1HPd3Vn-GKQdbIjiEvCTa9VUoAaChfOyD",940203112,"e087e1fbefea468cc3bbe0635885dc4dad8cdcc4fb3d0e41b65c3e11803441d0"),
 ("0.0055","1lviIjr-5I0Hf5ZAvaQjiY2fwpo_iHRcF",939669472,"3489004a60a4863fd4947c6b8dcec14b40eb8cd1690c1fbcbb0afaf56cfa0333"),
 ("0.0075","11IaAtM-wjSuiVdUtoycdFMfrg1E7TRj5",942030352,"e158f8b0d73cfa0703ea1e696860ef3e0f770ab6a40bdccbba8c48ebe440dab3"),
]

def get(folder,source):
    name,key,size,expected=source
    out=folder/(name+'.h5')
    def pull(a):
        b=min(a+32*1024*1024,size)-1
        part=folder/(name+'.'+str(a))
        if part.exists() and part.stat().st_size==b-a+1:return part
        url='https://drive.usercontent.google.com/download?id='+key+'&export=download&confirm=t'
        for i in range(5):
            try:
                with urllib.request.urlopen(urllib.request.Request(url,headers={'Range':f'bytes={a}-{b}'}),timeout=80) as r:
                    if r.status!=206 or r.headers['Content-Range']!=f'bytes {a}-{b}/{size}':raise ValueError("Range mismatch")
                    data=r.read()
                    if len(data)!=b-a+1:raise ValueError("Truncated")
                    part.write_bytes(data)
                print(name,b+1,flush=True)
                return part
            except Exception as e:
                print(a,e,flush=True)
                if i==4:raise
                time.sleep(1+i)
    if not out.exists():
        with ThreadPoolExecutor(5) as pool:
            parts=list(pool.map(pull,range(0,size,32*1024**2)))
        with (folder/(name+'.part')).open('wb') as f:
            for x in parts:f.write(x.read_bytes())
        (folder/(name+'.part')).replace(out)
        for x in parts:x.unlink()
    with out.open('rb') as f:
        h=hashlib.sha256()
        for block in iter(lambda:f.read(1<<20),b''):h.update(block)
        if h.hexdigest()!=expected:raise ValueError('SHA-256 mismatch '+str(out))
    print('verified',name,flush=True)
if __name__=='__main__':
    folder=Path(sys.argv[1])
    folder.mkdir(parents=True,exist_ok=True)
    for source in sources:get(folder,source)
