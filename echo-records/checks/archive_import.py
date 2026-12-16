"""Run from the root of the module with python checks/archive_import.py target/zhu.pdf."""
import csv, sys, hashlib
from pathlib import Path
import fitz

source=Path(sys.argv[1])
if not __debug__ or hashlib.sha256(source.read_bytes()).hexdigest()!='a73362547d70bc85e188d9a90f880f7d23419544e4a6d60799feb5317e94c891':
    raise ValueError('use arXiv:2504.00781v2 without python -O')
doc=fitz.open(source)
ds=doc[4].get_drawings()
assert len(ds)==832
def R(i):return ds[i]['rect']
def cx(i):return (R(i).x0+R(i).x1)/2
def cy(i):return (R(i).y0+R(i).y1)/2
def extract(first, zero, one, width=3.348):
    scale=cy(zero)-cy(one)
    assert abs(cy(zero+2)-(cy(zero)+cy(one))/2)<.001
    for j in range(11):
        i=first+j
        bar=i-33
        # The three independent vector elements are marker, vertical bar, paired caps.
        assert ds[i]['type']=='fs' and len(ds[i]['items'])==8 and abs(R(i).width-width)<.002
        assert abs(cx(i)-cx(first)-j*(cx(first+10)-cx(first))/10)<.001
        assert abs(cx(i)-cx(bar))<.001 and R(bar).width<.001
        assert abs(cy(i)-cy(bar))<.001
        assert abs(cy(i-11)-R(bar).y0)<.001 and abs(cy(i-22)-R(bar).y1)<.001
        y=(cy(zero)-cy(i))/scale
        sd=.5*R(bar).height/scale
        assert -.01<=y<=1
        yield y,sd,cx(i),cy(i)
with open('data/archive_zhu.csv','w', newline='') as out:
    wr=csv.writer(out,lineterminator='\n')
    wr.writerow(['m','theta_tenths_pi','chi','sd_chi','discord','sd_discord','x_pt','chi_y_pt','discord_y_pt'])
    for m,(c,d) in enumerate(zip([361,419,477,535],[634,695,756,817]),1):
        for j,(a,b) in enumerate(zip(extract(c,305,311), extract(d,555,561))):
            assert abs(a[2]-b[2])<.001
            wr.writerow([m,j,*['%.7f'%v for v in (*a[:2],*b[:2],*a[2:],b[3])]])
ds=doc[5].get_drawings()
assert len(ds)==176
with open('data/archive_local.csv','w', newline='') as out:
    wr=csv.writer(out,lineterminator='\n')
    wr.writerow(['theta_tenths_pi','observable','sd_observable','mi2','sd_mi2','x_pt','obs_y_pt','mi_y_pt'])
    for j,(a,b) in enumerate(zip(extract(79,16,22,3.445),extract(163,90,96,3.445))):
        assert abs(a[2]-b[2])<.001
        wr.writerow([j,*['%.7f'%v for v in (*a[:2],*b[:2],*a[2:],b[3])]])
