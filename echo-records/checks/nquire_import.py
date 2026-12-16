"""Run from the echo-records directory. Optional --fetch gets the published summary."""
import csv, hashlib, json, sys
from pathlib import Path
from urllib.request import urlopen
f=Path('data/nquire_ibm.json')
url='https://raw.githubusercontent.com/liukeLyu/ghz-entanglement-depth/3ec5f42b7c7ce1c829a2f36655c18714834a5017/paper/data/nquire_ibm.json'
src=urlopen(url, timeout=60).read() if '--fetch' in sys.argv else f.read_bytes()
if hashlib.sha256(src).hexdigest()!='7deb7cf68e9658e868e8518db9f655a3d1c020c477514132f7695f3526714e91':
    raise ValueError('different input')
if '--fetch' in sys.argv: f.write_bytes(src)
with open('data/nquire.csv','w',newline='') as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow(['run','N','shots_per_setting','C','sigma_C','weight_counts'])
    for r in json.loads(src)['runs']:
        for z in r['sizes']:
            w.writerow([r['run'],z['N'],z['shots'],z['C'],z['sigma_C'],' '.join(map(str,z['counts_w']))])
