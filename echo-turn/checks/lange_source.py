"""Optional audit of table I. Usage: python checks/lange_source.py path/to/lange.pdf"""
import hashlib, re, csv, subprocess, sys
from pathlib import Path
src=Path(sys.argv[1])
if not src.exists():
    src.parent.mkdir(exist_ok=True,parents=True)
    subprocess.run(['curl','-fsSL','https://arxiv.org/pdf/2005.14687','-o',src],check=True)
assert hashlib.sha256(src.read_bytes()).hexdigest()=='9f80761bfaeb7bf698025a88593bcf9c80954c9bceae3e118eb66942d9001ec5'
s=subprocess.check_output(['pdftotext','-f','4','-l','4','-layout',src,'-']).decode().replace('−','-')
with open('data/lange_table.csv') as f:rows=list(csv.reader(f))[1:]
assert len(rows)==3 and '78.7(2)' in s
for axis,*x in rows:
    found=[re.findall(r'(-?\d+\.\d\d)\((\d+)\)',line) for line in s.splitlines() if re.search(axis+r'\s+-?\d',line)]
    cols,=[v for v in found if len(v)==4]
    assert [a for v,se in (cols[0],cols[1],cols[3]) for a in (float(v),int(se)/100)] == list(map(float,x))
print('Yb+ table I, three rows checked against the preprint.')
