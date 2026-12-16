"""No graph routines. Enumerate all charge-conserving histories at L=2,4."""
import csv, math
from pathlib import Path


def read(name):
    with Path('results/crossing_' + name + '.csv').open() as f:
        yield from csv.DictReader(f)


def histories(L,Q):
    # The first layer can end with any configuration of weight Q.
    h = {z for z in range(1 << L) if z.bit_count()==Q}
    for t in range(1,L-1):
        new = set()
        for rec in h:
            states = {rec >> ((t-1)*L)}
            for j in range(t%2,L-1,2):
                states |= {x ^ (3<<j) for x in states if (x>>j)&3 in (1,2)}
            new |= {rec + (x<<(t*L)) for x in states}
        h = new
    return h


def brute(L):
    a,b = [histories(L,L//2+r) for r in (0,1)]
    m = L*(L-1)
    # A universal decoder exists iff the two projected sets of records are disjoint.
    cert = {s for s in range(1<<m) if {x&s for x in a}.isdisjoint(x&s for x in b)}
    # A left-to-right path contains L horizontal crossings exactly if all steps
    # are positive. Independently check whether simply adding some L bits works.
    add = [s for s in cert if s.bit_count()==L and all((x&s).bit_count()==L//2
           for x in a) and all((x&s).bit_count()==L//2+1 for x in b)]
    layers = [((1<<L)-1)<<(t*L) for t in range(L-1)]
    counts = [[0]*4 for _ in range(m+1)]
    for mask in range(1<<m):
        for j,v in enumerate((1,mask in cert,any(mask&s==s for s in add),
                              any(mask&s==s for s in layers))):
            counts[mask.bit_count()][j] += v
    return [[L,k,*values] for k,values in enumerate(counts)]


assert [list(map(int,r.values())) for r in read('exact')] == brute(2)+brute(4)
g=list(read('grid'))
q=list(read('quantiles'))
assert len(g)==315 and len(q)==63
names=['signed','forward','layer']
for r in g:
    L,n,p=int(r['L']),int(r['n']),float(r['p'])
    assert float(r['signed'])>=float(r['forward'])>=float(r['layer'])
    theory=sum((-1)**(k-1)*math.comb(L-1,k)*p**(L*k) for k in range(1,L)) if p<.7 else 1-(1-p**L)**(L-1)
    assert math.isclose(theory,float(r['layer_theory']),rel_tol=1e-10,abs_tol=1e-13)
    for name in names:
        t=int(r[name+'_n'])/n
        assert t==float(r[name])
        for end in ('_lo','_hi'):
            x=float(r[name+end])
            # Score interval boundaries solve (t-x)^2 = z^2 x(1-x)/n.
            z=1.959963984540054
            assert abs((t-x)**2-z*z*x*(1-x)/n)<1.1e-9
for r in q:
    target=float(r['quantile'])
    x=float(r['p'])
    assert float(r['p_lo'])<=x<=float(r['p_hi'])
    L=int(r['L'])
    p=float(r['layer_theory_p'])
    assert abs(1-(1-p**L)**(L-1)-target)<1e-6
    for row in g:
        if int(row['L'])==L:
            assert (float(row['p'])>=x)==(float(row[r['rule']])>=target)
print("Verified 4100 small masks via histories, 315 grid points and 63 quantiles.")
