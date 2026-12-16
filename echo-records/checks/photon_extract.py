"""Run in module: python checks/photon_extract.py chen.pdf ciampini.pdf
Only PyMuPDF is needed. No experimental density matrix is reconstructed here.
"""
import fitz,sys,hashlib,csv,itertools
from pathlib import Path
if not __debug__ or len(sys.argv)!=3:raise SystemExit(__doc__)
for file,digest in zip(sys.argv[1:],['ccb57bcd8977e83f66b154e493ce14d9fba09c866657df51ec02a2a7eb04fc43',
                                    '37bea8fcbc48756fd7b5ca93c5a30a1cce4e24f7772e02803d20e07dbd38c07f']):
    assert hashlib.sha256(Path(file).read_bytes()).hexdigest()==digest,file
doc=fitz.open(sys.argv[1])
# The three fidelity estimates and both local coherence estimates are manual
# transcriptions from p.4 of Chen and p.3 of Ciampini, respectively.
Path('data/photon_summary.csv').write_bytes(b"""state,strong_records,F,sd_F,purity,sd_purity,C_local,sd_C
A,5,0.859,0.002,0.777,0.004,0.001,0.004
B,3,0.703,0.004,0.692,0.006,0.020,0.006
Star,3,0.910,0.007,,,,
""")
d=doc[2].get_drawings()
keys=[''.join(a) for k in range(1,6) for a in itertools.combinations('23456',k)]
def r(i):return d[i]['rect']
qmi={}
with open('data/photon_fragments.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['state','fragment','qmi_bits','whisker_low','whisker_high','bar_top_pt','zero_y_pt','tick_1p6_y_pt'])
    for state,first,tick in [('A',285,481),('B',2,198)]:
        z=r(tick).y0;top=r(tick+4).y0
        def h(y):return (z-y)*1.6/(z-top)
        assert max(abs(h(r(tick+k).y0)-k*.4) for k in range(5))<.002
        for j,key in enumerate(keys):
            bar=r(first+j);cap=first+32+j*4
            assert abs(bar.y1-z)<1e-3 and 4.9<bar.width<5.3
            assert abs((r(cap).x0+r(cap).x1-bar.x0-bar.x1)/2)<.15
            val,lo,hi=map(h,[bar.y0,r(cap+2).y0,r(cap).y0])
            assert lo<val<hi and abs(val-(lo+hi)/2)<.002
            qmi[state,key]=val
            w.writerow([state,key]+['%.7f'%x for x in [val,lo,hi,bar.y0,z,top]])
d=doc[3].get_drawings()
with open('data/photon_paths.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['state','panel','order','count','fragment','qmi_bits','holevo_bits','discord_bits'])
    for panel,order,first in zip('abcd',['23456','23456','56234','25364'],[25,86,141,196]):
        z=r(first-5).y0;top=r(first-1).y0
        state='A' if panel=='a' else 'B'
        def h(y):return (z-y)*1.6/(z-top)
        assert max(abs(h(r(first-5+k).y0)-k*.4) for k in range(5))<.002
        cols=[]
        for col in [first,first+7,first+14]:
            lines=d[col]['items'];assert len(lines)==5
            y=[h(segment[2].y) for segment in lines]
            for j,k in enumerate(y):
                dot=r(col+2+j)
                assert 2.8<dot.width<3.1 and abs(h((dot.y0+dot.y1)/2)-k)<.004
            cols.append(y)
        for j,v in enumerate(zip(*cols),1):
            key=''.join(sorted(order[:j]))
            assert abs(qmi[state,key]-v[0])<.006,(key,v[0],qmi[state,key])
            assert abs(v[0]-v[1]-v[2])<.006
            w.writerow([state,panel,order,j,key]+['%.7f'%x for x in v])
