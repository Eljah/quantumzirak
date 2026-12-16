import hashlib, urllib.request, concurrent.futures as cf
U='https://drive.usercontent.google.com/download?id=18UAI6Ydf6dyllbuowoPIXels_y2o7aCw&export=download&confirm=t'
OFFSET=3203052256
TOTAL=3364299509
def get(a):
 b=min(TOTAL,a+24*1024**2)-1
 for i in range(4):
  try:
   with urllib.request.urlopen(urllib.request.Request(U,headers={'Range':f'bytes={a}-{b}'}),timeout=80) as r:
    if r.status!=206 or r.headers['Content-Range']!=f'bytes {a}-{b}/{TOTAL}':raise ValueError("Range mismatch")
    data=r.read()
    if len(data)!=b-a+1:raise ValueError("Truncated")
    return data
  except Exception:
   if i==3:raise
if __name__=='__main__':
 with cf.ThreadPoolExecutor(4) as p,open('QNL1.bin','wb') as f:
  for x in p.map(get,range(OFFSET,TOTAL,24*1024**2)):
   f.write(x);print(f.tell(),flush=True)
 with open('QNL1.bin','rb') as f:
  digest=hashlib.sha256(f.read()).hexdigest()
  if digest!='96512bd7d19a631b6c8f65317275244cb04fd4fa57f0955b27ffbb3f9275f494':raise ValueError("SHA-256 mismatch")
  print(digest)
