"""Extract only fixed literal records from two SHA-256-pinned public tables.

Usage from the module: python checks/cats_extract.py target/cats
Optional directory of both downloaded files. Missing ones are downloaded.
pickletools.genops scans opcodes as data. No pickle object is ever loaded.
"""
import csv
import hashlib
import math
from pathlib import Path
import pickletools
import struct
import sys
from urllib.request import urlopen

import numpy as np

if not __debug__:
    raise RuntimeError("Enable Python assertions")
ROOT = "https://raw.githubusercontent.com/ajavadia/big-cats/f9860101c8fc1f3f60c94dc114502279491de9d8/"
CACHE = Path(sys.argv[1] if len(sys.argv)>1 else 'target/cats')
CACHE.mkdir(parents=True, exist_ok=True)

def fetch(name, digest):
    dest = CACHE/Path(name).name
    if dest.exists():
        raw = dest.read_bytes()
    else:
        with urlopen(ROOT + name, timeout=90) as f:
            raw = f.read()
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("wrong SHA-256: "+name)
    if not dest.exists():
        dest.write_bytes(raw)
    return [(opcode.name, arg) for opcode,arg,pos in pickletools.genops(raw)]

def output(name, header, rows):
    with open("data/cats_"+name+".csv","w",newline="") as f:
        c=csv.writer(f, lineterminator="\n")
        c.writerow(header.split(","))
        c.writerows(rows)

p=fetch("data_population/250526_ibm_kingston_ghz100_depth19_coverage52.pkl",
        "201f1e4b02af71114b5c33dd0bf225ec20d2518007b35918ff6ed5d4db0937a1")
assert p[7][1]=="ibm_kingston" and p[155][1]==40000
assert all(o=="NEWFALSE" for o,_ in p[161:164])
assert p[191:193]==[('BINGET',15),('BINFLOAT',1.0)]
assert p[321][1]=='probs' and p[326]==('BINGET',15) and p[72510]==('BINGET',16)
v=[x for x in p[330:72509] if x[0] not in ('FRAME','SETITEMS','MARK','MEMOIZE')]
assert len(v)==48060 and all(k=='SHORT_BINUNICODE' and len(b)==100 and not set(b)-set('01') for k,b in v[::2])
assert all(o=='BINFLOAT' for o,_ in v[1::2])
strings=[s for _,s in v[::2]]
assert len(set(strings))==len(strings)
probs=np.array([f for _,f in v[1::2]])
w=np.rint(probs*40000).astype('int64')
assert w.sum()==40000 and np.max(abs(w-probs*40000))<1e-8 and w.min()>0
bits=(np.frombuffer(''.join(strings).encode(),'u1').reshape(-1,100)-48).astype('int64')
weights=np.bincount(bits.sum(axis=1),weights=w,minlength=101).astype('int64')
assert (weights[0]+weights[-1])/40000==p[206][1]
output('weight','hamming,count',enumerate(weights))
m=(bits.T*w)@bits
def tuples():
    for i in range(100):
        for j in range(i+1,100):
            d=m[i,j];b=m[j,j]-d;c=m[i,i]-d
            yield i,j,40000-b-c-d,b,c,d
output('pairs','left,right,n00,n01,n10,n11',tuples())
# Derived Hamming strings and integer multiplicities, sorted in lexical order.
# Apache-2.0 source and attribution in JOINT.md.
import gzip
with open("data/cats_strings.txt.gz","wb") as f:
    with gzip.GzipFile(fileobj=f,filename='',mode='wb',mtime=0) as z:
        for b,count in sorted(zip(strings,w)):
            z.write(f"{b} {count}\n".encode("ascii"))
del p
p=fetch("data_parity/250525_ibm_kingston_ghz100_depth19_coverage52_twirls30.pkl",
        "58fab2f8b29dbd6dcec60a16e2c7c2726dce42f76adc01113cd78a13b6fcb6df")
assert p[7][1]=='alt_kingston' and p[89][1]==10000
assert p[27][1]=='angles' and p[82][0]=='BINBYTES'
angles=struct.unpack('<202d',p[82][1])
assert max(abs(a-2*math.pi*i/202) for i,a in enumerate(angles))<1e-13
assert p[610][1]=='main_expvals' and p[197883][1]=='main_psrs'
for start,end in ((615,49912),(197888,204764)):
    assert [o for o,_ in p[start:start+3]]==['NEWFALSE','NEWFALSE','TUPLE2']
    assert [o for o,_ in p[end:end+3]]==['NEWFALSE','NEWTRUE','TUPLE2']
    assert sum(o=='APPENDS' for o,_ in p[start:end])==203
assert [x for k,x in p[197888:204764] if k=='BINFLOAT']==[1.0]*6060
par=np.array([struct.unpack('<d',x)[0] for k,x in p[615:49912] if k=='SHORT_BINBYTES']).reshape(202,30)
plus=np.rint((1+par)*5000).astype('int64')
assert np.max(abs(par-(plus/5000-1)))<1e-12
output('plus','phase_index,'+','.join('mask_'+str(i) for i in range(30)),([i,*row] for i,row in enumerate(plus)))
print("population",w.sum(),"distinct",len(w),"parity",plus.size*10000,"C",2*abs(np.fft.fft(par.mean(axis=1))[100])/202)
