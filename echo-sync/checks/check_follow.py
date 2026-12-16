"""Standalone verification using named HDF5 datasets (requires h5py, NumPy).
From echo-sync: python checks/check_follow.py target/follow
Pass a directory with the six NIST files named HH_MM.h5. Never use -O.
"""
import sys, csv
from pathlib import Path
import numpy as np
import h5py
assert __debug__
if not __debug__ or len(sys.argv) != 2: raise SystemExit(__doc__)
B=4096
with open('data/follow_groups.csv') as fh:
    check={(r['file'],int(r['group'])):r for r in csv.DictReader(fh)}
for item in csv.DictReader(open("data/layout.csv")):
    name=item['id']
    with h5py.File(Path(sys.argv[1])/(name+'.h5')) as f:
        x,y=f['alice'],f['bob']
        assert len(x['settings'])==len(y['settings'])==int(item['nA'])
        blocks=len(x['settings'])//B
        ok=np.ones(blocks, bool)
        for node in (x,y):
            if 'badSyncInfo' in node:
                raw=list(node['badSyncInfo'][0]//B)
                if len(raw)%2: raw.insert(0,raw[0])
                for i,j in zip(raw[::2],raw[1::2]): ok[max(0,i-1):j+2]=False
        for g in range((blocks+255)//256):
            start,stop=256*g,min(blocks,256*g+256)
            mask=ok[start:stop]
            a,b=(node['settings'][B*start:B*stop].reshape(-1,B) for node in (x,y))
            valid=mask & ((a==1)|(a==2)).all(1) & ((b==1)|(b==2)).all(1)
            a,b=a[valid],b[valid]
            u,v=(np.count_nonzero(t==2,axis=1) for t in (a,b))
            stats=[len(mask),sum(~mask),sum(mask&~valid),sum(valid),a.size,u.sum(),v.sum(),np.count_nonzero(a==b),(u*v+(B-u)*(B-v)).sum()]
            record=check.pop((name,g))
            assert stats==list(map(int,list(record.values())[2:])),(name,g)
    print(name, 'all statistics verified')
assert not check
