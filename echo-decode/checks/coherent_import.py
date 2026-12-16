"""python checks/coherent_import.py folder_with_both_pdfs"""
import sys,hashlib,csv
from pathlib import Path
import fitz
if not __debug__: raise RuntimeError("Run with checks enabled")
def load(name,sha):
    p=Path(sys.argv[1])/(name+'.pdf')
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    return fitz.open(p)
def write(name,rows):
    with open('data/coherent_'+name+'.csv','w',newline='') as f:
        csv.writer(f,lineterminator='\n').writerows(rows)

li=load('2307.01454','8bbc33558d3064f1947b04dff00bb7ded6e145d812ffed4459bb20cf62619c47')
table=[['device','figure','input','outcome','count']]
for page,fig,digits in [(27,9,5),(28,11,5),(31,15,4)]:
    nums=[((x+z)/2,y,t) for x,y,z,w,t,*_ in li[page].get_text('words') if t.isdigit()]
    expected=['0100','0111','1100','1111']*2 if digits==4 else [
        f'{o}{p}{b:02b}{p}' for p in range(2) for o in range(2) for b in range(4)]
    states=sorted((x,y,s) for x,y,s in nums if len(s)==digits and set(s)<={'0','1'} and (digits==5 or s in expected))
    assert [s for x,y,s in states]==expected
    for i,(x,y,s) in enumerate(states):
        counts=[int(t) for a,b,t in nums if abs(a-x)<0.35 and b<y and 3<=len(t)<=4]
        assert len(counts)==1 and 100<=counts[0]<=2500
        table.append(['Perth' if digits==4 else 'Nairobi',fig,i//4 if digits==4 else (fig-9)//2,s,counts[0]])
write('ibm',table)

ions=load('1806.02807','36838690f74d58bd52dffe62a80e83a43480c692c0de79ec28de2a685c25578f')
draw=ions[4].get_drawings()
zero,unit=(draw[k]['rect'].y0 for k in [509,510])
assert all(draw[k]['rect'].width>212 for k in [509,510])
def f(k): return (zero-draw[k]['rect'].y0)/(zero-unit)
table=[['blocks','selection','input','fidelity','bar_lo','bar_hi']]
for t,start in enumerate([594,613]):
    for i,name in enumerate(['Z+','Y+','Z-']):
        j=start+i
        bar=draw[j]['rect']
        assert abs(bar.y1-zero)<0.002 and 13<bar.width<14
        for k in (j+12,j+15):
            u=draw[k]['rect']
            assert abs(u.x0+u.x1-bar.x0-bar.x1)<0.01 and 5<u.width<7
        a,b,c=f(j),f(j+12),f(j+15)
        assert 0<b<a<c<1
        table.append([2+t,'Bell' if t else 'all',name,*('%.9f'%z for z in (a,b,c))])
write('ion',table)

