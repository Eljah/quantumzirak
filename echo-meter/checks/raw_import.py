"""Read the pin in memory. A rebuilt ZIP may change, so verify Git blob hashes per JSON."""
import argparse, hashlib, io, csv, re, json, zipfile
from collections import Counter
from pathlib import Path
from urllib.request import urlopen, Request

ROOT=Path(__file__).resolve().parents[1]
SHA='59e68bb55bd616694dc8fa37a435e2a68fe1cb6b'
SOURCE='https://codeload.github.com/Quantinuum/quantinuum-hardware-specifications/zip/'+SHA
LIGHT='https://dataverse.harvard.edu/api/access/datafile/7100034'
def write(name, header, rows):
    with (ROOT/'data'/('raw_'+name+'.csv')).open('w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)

def read(url,local):
    return local.read_bytes() if local else urlopen(Request(url, headers={"User-Agent":"QuantumZirak/1.0 (public replication data)"}),timeout=120).read()

def parse(s,path):
    grid=s['survival'];n=len(grid);shots=s['shots']
    for k,z in sorted(s.get('qasm',{}).items()):
        if ':' in k:
            key=k.replace(':','').split(' [')[0]
            m=int(key.split('(')[1].split(',')[0])
            y=s['raw_data'][key]['c']
            start=1 if 'odd' in key else 0
        else:
            m=int(re.search(r'(\d+)',k)[1])
            y=s['raw data'][k]
            start=int('right' in k or path.startswith('H1-2/'))
        assert len(y)==shots and all(len(row)>=n for row in y)
        active=range(start,n,2)
        targets=range(1-start,n,2)
        expected=s['expected_output']
        if ':' in k:
            assert m in s['sequence_info']
            # Known inconsistent metadata. Both QASM and survival specify zero here.
            tag = '1' if path.startswith('H2-1/2023_03_10/') and start==0 else '0'
            assert all(expected[k.split(' [')[0]][str(j)]==tag for j in active)
        else:
            assert all(m in s['sequence_info'][str(j)] and expected[str(j)][str(m)]=='0' for j in active)
        # A single pi pulse on either side of a block of other-ion measurements.
        assert set(re.findall(r'^r[xyz]\((.*?)\)',z,flags=re.M))<={'pi','1.0*pi'}
        flips=Counter(map(int,re.findall(r'rx\(.*?\) q\[(\d+)\];',z)))
        assert all(flips[j]==2 for j in active)
        assert all(row.split('(')[0].split()[0] in
                   ('OPENQASM','barrier','creg','id','if','include','measure','qreg','reset','rx','sleep')
                   or row.startswith('order') for row in z.splitlines() if row.strip())
        assert all(row=='if (c==1) ZZ q[0], q[1];' for row in z.splitlines() if row.startswith('if'))
        measures=Counter(map(int,re.findall(r'measure q\[(\d+)\] -> (?:c\d+_extra|cr)',z)))
        resets=Counter(map(int,re.findall(r'reset q\[(\d+)\]',z)))
        assert measures==Counter({j:m for j in targets})
        assert not resets or resets==measures
        if m:
            assert ('MCMR' in k)==bool(resets)
        # String is little endian with q[0] on the right.
        masks=[sum(int(row[-1-j])<<b for b,j in enumerate(active)) for row in y]
        failures=[sum((w>>b)&1 for w in masks) for b in range(n//2)]
        db=[shots-grid[str(j)][str(m)] for j in active]
        assert db==failures
        encoded=' '.join(f'{a}:{v}' for a,v in enumerate(masks) if v)
        yield (*path.split('/')[:2],'MCMR' if 'MCMR' in k else 'MCM',m,start,shots,n//2,' '.join(map(str,db)),encoded)

p=argparse.ArgumentParser()
p.add_argument('--zip',type=Path)
p.add_argument('--tab',type=Path)
a=p.parse_args()
rows=[];files=[]
with zipfile.ZipFile(io.BytesIO(read(SOURCE,a.zip))) as z:
    for f in sorted(z.namelist()):
        if not f.endswith(('/Measurement_crosstalk.json','/MCMR_crosstalk.json')):continue
        raw=z.read(f); path=f.split('/data/')[1]
        block=list(parse(json.loads(raw),path))
        sha=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
        files.append([path,sha,len(block),sum(r[5] for r in block),sum(r[5]*r[6] for r in block)])
        rows+=block
assert len(files)==15 and sum(r[2]==0 for r in files)==1
manifest=ROOT/'data/raw_manifest.csv'
if manifest.exists():
    with manifest.open() as stream:
        refs=list(csv.reader(stream))[1:]
    assert [r[:2] for r in files]==[r[:2] for r in refs]
write('manifest','path git_blob settings shots spectator_bits',files)
write('masks','machine date protocol rounds parity shots spectators archive_errors nonzero_shot_mask',rows)
print(len(rows),sum(r[5] for r in rows),sum(r[5]*r[6] for r in rows))
raw=read(LIGHT,a.tab)
assert hashlib.sha256(raw).hexdigest()=='cae0e7ec35ed953bc60a0a658a912af472ecf5b1e795515515cea102aea6b5c5'
light=[]
for r in csv.DictReader(io.StringIO(raw.decode()),delimiter='\t'):
    for tag,col in [('pulse','Fig2e_raw'),('continuous','Fig2d_399on')]:
        if r[col+'_x']: light.append((tag,*[r[col+'_'+j] for j in ('x','y','yerr')]))
assert len(light)==8
write('light','light cliffords estimate yerr',light)
