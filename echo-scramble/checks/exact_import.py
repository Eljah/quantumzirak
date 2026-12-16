"""Extract the 50 16-qubit H2 mirror programs. Run in the module root.
Usage: python checks/exact_import.py path/to/H2.zip [path/to/masks.csv]
"""
import sys,gzip,hashlib,csv,json,re
from pathlib import Path
from zipfile import ZipFile
if not __debug__: raise ValueError('Checks disabled')
archive=Path(sys.argv[1])
assert hashlib.sha256(archive.read_bytes()).hexdigest()=='885712241154878714b64bd56e6b32b1933394a2a93d26a4a5c421813b3a154f'
reference=None
if len(sys.argv)>2:
    with open(sys.argv[2]) as f:
        reference={int(r['circuit']):r['xor_masks_hex'] for r in csv.DictReader(f)
                   if r['group']=='N_scan_depth12' and r['qubits']=='16' and r['depth']=='12'}
    assert len(reference)==50
def pack(bit):
    assert len(bit)==16 and set(bit)<={0,1}
    return sum(b<<i for i,b in enumerate(bit))
with ZipFile(archive) as z,open('data/exact_circuits.txt.gz','wb') as dest,gzip.GzipFile(filename='',fileobj=dest,mode='wb',mtime=0) as out:
    key='b108bb9555ad01520f6543c10aee4e477f218fa4'
    assert z.comment.decode()==key
    for i in range(1,51):
        path=f'random-circuit-sampling-{key}/{{}}/N_scan_depth12/N16_d12_MB/N16_d12_r{i}_MB'
        qasm=z.read(path.format('circuits')+'.qasm').decode()
        base=path.format('results')
        ideal=pack(json.loads(z.read(base+'_ideal_bitstring.json')))
        counts=json.loads(z.read(base+'_counts.json'))
        masks=[]
        for bits,num in counts.items():
            assert re.fullmatch(r'\([01](, [01]){15}\)',bits) and num>0
            masks+=[ideal^pack(list(map(int,bits[1:-1].split(', '))))]*num
        assert len(masks)==20
        text=' '.join(format(x,'x') for x in sorted(masks))
        if reference is not None:assert text==reference[i]
        out.write(f'{i} {ideal} {text}\n'.encode())
        ops=[line for line in qasm.splitlines() if '(' in line]
        assert len(ops)==352 and len([line for line in qasm.splitlines() if line.startswith('measure')])==16
        for q in range(16):assert f'measure q[{q}] -> c[{q}];' in qasm
        for line in ops:
            x=re.fullmatch(r'U1q\(([^,*]+)\*pi,([^*]+)\*pi\) q\[(\d+)\];',line)
            y=re.fullmatch(r'RZZ\(0\.5\*pi\) q\[(\d+)\],q\[(\d+)\];',line)
            h=re.fullmatch(r'rz\(([^*]+)\*pi\) q\[(\d+)\];',line)
            if x:out.write(f'U {x[3]} {x[1]} {x[2]}\n'.encode())
            elif y:out.write(f'ZZ {y[1]} {y[2]}\n'.encode())
            elif h:out.write(f'Z {h[2]} {h[1]}\n'.encode())
            else:raise ValueError(line)
print('50 programs, 1000 outcomes, 17600 gates')
