"""Extract vector markers of Govia et al. C1/C2, arXiv:2207.04836v2."""
import csv,fitz,hashlib,re,sys
import numpy as np
from pathlib import Path
path=Path(sys.argv[1])
assert hashlib.sha256(path.read_bytes()).hexdigest()=='22a222746954531a50f91a5823c3310be33d0576684de747c73b3c4e8b4adfd4'
doc=fitz.open(path)
rows=[]
for conf,p in enumerate(list(doc)[-2:],1):
    v=p.get_drawings()
    box=[j for j,q in enumerate(v) if q['type']=='f' and 115<q['rect'].width<135 and 95<q['rect'].height<105]
    assert len(box)==15
    text=p.get_text().split('Figure C')[0]
    sections=re.split(r'\n0\n25\n50\n75\n100\n125\n150\n',text)[1:]
    assert len(sections)==15
    for b,(begin,sec) in enumerate(zip(box,sections)):
        seq=v[begin+1:(box+[len(v)])[b+1]]
        xt=[z['rect'].x0 for z in seq if z['type']=='s' and z['rect'].height>95 and z['rect'].width==0 and .68<z['color'][0]<.70]
        yt=[z['rect'].y0 for z in seq if z['type']=='s' and z['rect'].width>115 and z['rect'].height==0 and .68<z['color'][0]<.70]
        labels=list(map(float,re.findall(r'^(?:0|1)\.\d+$',sec,flags=re.M)))
        assert len(xt)==7 and len(yt)==len(labels)>=3,(b,xt,yt,labels)
        fx=np.polyfit(xt,np.arange(7)*25,1)
        fy=np.polyfit(yt,labels,1)
        assert np.max(abs(np.polyval(fy,yt)-labels))<1e-6
        leg=re.findall(r'^([AC])(\d+) ([0-9.e+-]+)\(([0-9.e+-]+)\)',sec,flags=re.M)
        assert leg[0][0]=='A' and len(leg) in (3,4)
        stars=[z for z in seq if z['type']=='fs' and len(z['items'])==10 and 3.7<z['rect'].width<4.1]
        assert len(stars)==len(leg)*16,(conf,b,len(stars),leg)
        for ix,(role,qubit,epc,se) in enumerate(leg):
            points=stars[ix*15:(ix+1)*15]
            assert all(z['color']==stars[-len(leg)+ix]['color'] for z in points)
            for s in points:
                xy=np.array([list(line[1]) for line in s['items']]).mean(axis=0)
                n=np.polyval(fx,xy[0])
                prob=np.polyval(fy,xy[1])
                assert abs(round(n)-n)<.001 and .4<prob<1.001,(n,prob)
                rows.append([conf,leg[0][1],role,qubit,['read','idle','repeat'][b%3],round(n),'%.10f'%prob,epc,se])
print(len(rows),sorted(set(r[5]for r in rows)))
assert len(rows)==1530 and len({tuple(x[:6])for x in rows})==1530
z=np.array([float(r[6])for r in rows])*40960
print('distances to 40960 grid',np.quantile(abs(z-np.round(z)),[0,.5,.95,1]))
with open('data/ibm.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('config,ancilla,role,qubit,mode,N,p0,reported_epc,reported_sigma'.split(','))
    w.writerows(rows)
