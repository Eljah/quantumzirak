"""Extract H2 mirror rotations and verify group, wiring and angle consistency.
Run from echo-scramble with python checks/h2_import.py /path/to/H2.zip
"""
from pathlib import Path
import csv,sys,zipfile,re,math,gzip,struct,hashlib,collections
if not __debug__: raise ValueError('do not skip checks')
def lines(name):
    with open(name) as f:return list(csv.reader(f))[1:]
groups=collections.defaultdict(list)
gates=re.compile(r'U1q\(([-.0-9eE+]+)\*pi,([-.0-9eE+]+)\*pi\) q\[(\d+)\];')
pair=re.compile(r'RZZ\(0\.5\*pi\) q\[(\d+)\],q\[(\d+)\];')
short={}
first=[['series','n','d','id','initial_mixing','u1q_angles_pi']]
def mix(a,b):
    x,y=math.cos(math.pi*b),math.sin(math.pi*b)
    c,s=math.cos(math.pi*a),math.sin(math.pi*a)
    vals=[c+x*x*(1-c),c+y*y*(1-c),c]+2*[x*y*(1-c),s*x,s*y]
    return -math.log2((1+sum(v**4 for v in vals))/4)
with zipfile.ZipFile(sys.argv[1]) as z:
    commit='b108bb9555ad01520f6543c10aee4e477f218fa4'
    assert z.comment.decode()==commit
    for g,q,d,h,masks in lines('data/masks.csv'):
        n,t,k=int(q),int(d),int(h)
        path=f'random-circuit-sampling-{commit}/circuits/{g}/N{q}_d{d}_MB/N{q}_d{d}_r{h}_MB.qasm'
        raw=z.read(path)
        s=raw.decode()
        wire=pair.findall(s)
        assert len(wire)==n*t//2 and s.count('RZZ(')==len(wire)
        blocks=s.split('RZZ(')
        rot=[gates.findall(o) for o in blocks if 'U1q(' in o]
        assert len(rot)==t+1 and all(len(b)==n*(1+(i==t//2)) for i,b in enumerate(rot))
        assert s.count('U1q(')==n*(t+2)
        assert [len(gates.findall(b)) for b in blocks]==[0 if j%(n//2) else n*(1+(j==n*t//4)) for j in range(len(blocks))]
        flat=[(float(a),float(b),int(j)) for r in rot for a,b,j in r]
        assert all(j==i%n for i,(_,_,j) in enumerate(flat))
        p=[]
        for j in range(t):
            a=[-1]*n
            for r,b in wire[j*(n//2):(j+1)*(n//2)]:
                u,v=int(r),int(b);assert u!=v and a[u]==a[v]==-1
                a[u]=v;a[v]=u
            assert min(a)>=0
            p.append(bytes(a))
        assert p==p[::-1]
        if n in [40,56] and t==12:
            if g.startswith('N_scan'):
                ps,prev,source=short[n,h]
                assert p==ps
                if n==56:
                    assert masks==prev and raw==source
                    continue
                assert raw!=source
            else:short[n,h]=(p,masks,raw)
        for j in range(n):
            assert abs(math.sin(math.pi*flat[j][0])**2-math.sin(math.pi*flat[-n+j][0])**2)<1.e-10
        # Input polar angles; RZZ backwards partner table; U1q after each RZZ.
        # The first backwards U1q preserves the uniform local Pauli ensemble.
        start=flat[(t//2+1)*n:(t//2+2)*n]
        first.append([g,n,t,k,math.fsum(mix(a,b) for a,b,_ in start),' '.join(str(v) for a,b,_ in start for v in (a,b))])
        polar=[a for a,b,j in flat[:n]]
        turns=[c for a,b,j in flat[(t//2+2)*n:] for c in (a,b)]
        assert len(turns)==n*t
        record=struct.pack('>i',k)+struct.pack('>'+str(n)+'d',*polar)+b''.join(p[t//2:])+struct.pack('>'+str(len(turns))+'d',*turns)
        groups[g,n,t].append((k,record))
assert len(groups)==20
for (g,n,t),values in groups.items():
    assert sorted(k for k,_ in values)==list(range(1,51))
    with open(f'data/path_{g}_{n}_{t}.bin.gz','wb') as f:
        with gzip.GzipFile(fileobj=f,filename='',mode='wb',mtime=0) as out:
            for k,rec in sorted(values):out.write(rec)
print('verified',len(groups),'groups of 50; 50 duplicates removed')

with open('data/path_first.csv','w',newline='') as out:
    csv.writer(out,lineterminator='\n').writerows(first)
