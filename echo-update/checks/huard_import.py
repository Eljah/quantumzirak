"""Usage, from module folder: python checks/huard_import.py Campagne0815.pdf s41467-018-04372-9.pdf"""
import csv
from pathlib import Path
from hashlib import sha256
import sys
import fitz

def page(src,hash0,j):
    assert sha256(Path(src).read_bytes()).hexdigest()==hash0
    doc=fitz.open(stream=Path(src).read_bytes(),filetype='pdf')
    return doc[j].get_drawings()

rows=[]
def add(name,axis,imin,m,f,r,h,b,err):
    center=(m.x0+m.x1-2*f.x0)/f.width-1
    a=1-(m.y0+m.y1-2*f.y0)/f.height
    j=round((center+1)/h-.5)
    x=(j+.5)*h-1
    assert abs(x-center)<.003
    assert -1<=a<=1
    if b is not None:
        assert abs(a-b)<.005
    rows.append([name,axis,j,imin,f'{x:.3f}',f'{h:.3f}',f'{a:.7f}',f'{b:.7f}' if b is not None else '', f'{err:.7f}' if err is not None else ''])

s=page(sys.argv[1],'e95c800c39a5c4183d920f2f4e67b15259aab6d38058b86e8c5560528cd91c91',2)
def rgb(c):
    return ''.join(f'{round(a*255):02X}' for a in c) if c else ''
for name,lo,hi in [('C15x',8,260),('C15e',393,709)]:
    f=s[hi]['rect']
    for axis,color in zip('xyz',['B84545','26AAE1','1DB34B']):
        marks=[j for j in range(lo,hi) if rgb(s[j]['fill'])==color and len(s[j]['items'])==8]
        bars=[j for j in range(lo,hi) if rgb(s[j]['color'])==color and s[j]['rect'].width<.005]
        assert len(marks)==len(bars)
        for j,k in zip(marks,bars):
            m=s[j]['rect']
            r=s[k]['rect']
            assert abs((m.x0+m.x1)/2-r.x0)<.12
            b=1-(r.y0+r.y1-2*f.y0)/f.height
            add(name,axis,j,m,f,r,.04,b,r.height/f.height)

s=page(sys.argv[2],'fc21a3ab99396adc4054eafe3977526dccab60305ef7800eee227b67d31a5d6f',3)
for axis,first,stop,edge in [('x',622,711,980),('y',423,467,598),('z',25,118,399)]:
    f=s[edge]['rect']
    assert abs(f.width-124.945)<.002 and abs(f.height-77.22)<.002
    for j in range(first,stop):
        m=s[j]['rect']
        assert s[j]['type']=='f' and len(s[j]['items'])==8 and 1.12<m.width<1.13
        result=[q['rect'] for q in s[stop:edge] if q['type']=='f'
                and 1.23<q['rect'].width<1.26 and abs(q['rect'].x0+q['rect'].x1-m.x0-m.x1)<.4]
        assert len(result)==1,(j,result)
        r=result[0]
        b=1-(r.y0+r.y1-2*f.y0)/f.height
        e=r.height/f.height
        clipped=r.y0<=f.y0 or r.y1>=f.y1
        add('F18',axis,j,m,f,r,.02,None if clipped else b,None if clipped else e)

assert len(rows)==368==len({tuple(r[:3]) for r in rows})
with open('data/huard.csv','w',newline='') as stream:
    out=csv.writer(stream,lineterminator='\n')
    out.writerow(['series','axis','bin','path','prediction','bin_width','marker','mean','halfbar'])
    out.writerows(rows)
print('Huard: 142 + 226 markers,',sum(bool(r[-1]) for r in rows),'unclipped bars')
