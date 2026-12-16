"""PyMuPDF. Run from module: python checks/ions_extract.py /path/to/1009.6126.pdf"""
import csv, hashlib, re, sys
from pathlib import Path
import fitz

pdf = Path(sys.argv[1])
if not __debug__ or hashlib.sha256(pdf.read_bytes()).hexdigest() != '8cdef3b8fed94c976fabdfb58ee97075519ac54c81e75b603e3aa04e5e967213':
    raise ValueError("Expected arXiv:1009.6126v2, checks enabled")
doc = fitz.open(pdf)
d = doc[3].get_drawings()
assert len(d)==129

def save(name,header,rows):
    with open('data/ions_'+name+'.csv','w',encoding='utf-8',newline='') as f:
        f.write(header+'\n')
        csv.writer(f,lineterminator='\n').writerows(rows)

def point(i,seg):
    kind,a,b=seg
    assert kind=='l' and abs(a.x-b.x)<.002 and a.y>b.y
    x=a.x
    y=(a.y+b.y)/2
    marks=[m['rect'] for m in d if m['type']=='fs' and m['color']==d[i]['color']
           and abs((m['rect'].x0+m['rect'].x1)/2-x)<.002]
    assert len(marks)==1 and abs((marks[0].y0+marks[0].y1)/2-y)<.002
    return x,y,(a.y-b.y)/2

x0,x4=d[79]['rect'].x0,d[83]['rect'].x0
y0,y1=d[84]['rect'].y0,d[89]['rect'].y0
a=[]
for i,n in enumerate([1,2,3,4,6]):
    for s in d[i]['items']:
        x,y,e=point(i,s)
        t=4*(x-x0)/(x4-x0)
        assert abs(t-round(t,2))<.00005
        a.append([n,'%0.2f'%abs(round(t,2)),'%0.6f'%((y0-y)/(y0-y1)),'%0.6f'%(e/(y0-y1))])
assert len(a)==64
save('decay','ions,ms,coherence,bar_halfwidth',sorted(a))

x1,x8=d[111]['rect'].x0,d[118]['rect'].x0
y0,y80=d[119]['rect'].y0,d[127]['rect'].y0
b=[]
for i,n in enumerate([1,2,3,4,6,8],92):
    x,y,e=point(i,d[i]['items'][0])
    assert abs((x-x1)*7/(x8-x1)+1-n)<.0005
    b.append([n,'%0.6f'%((y0-y)*80/(y0-y80)),'%0.6f'%(e*80/(y0-y80))])
save('ratio','ions,epsilon_ratio,bar_halfwidth',b)

lines=doc[1].get_text().splitlines()
ns=lines.index('Number of ions')+1
table=[]
for j in range(9):
    row=[lines[ns+j]]
    for col in ['Populations, %','Coherence, %','Fidelity, %']:
        token=lines[lines.index(col)+1+j]
        value,error=re.fullmatch(r'(\d+\.\d+)\((\d+)\)',token).groups()
        row.extend(['%.4f'%(float(value)/100),'%.4f'%(int(error)*10**(-2-len(value.split('.')[1])))])
    table.append(row)
save('table','ions,P,P_sd,C,C_sd,F,F_sd',table)
s=doc[2].get_text()
u=re.search(r'coherence time\s+of (\d+)\((\d+)\) ms',s)
v=re.search(r'qubit of ([0-9.]+) s',s)
assert '00001111' in s and '11110000' in s
save('code','ions,protected_ms,protected_bar_ms,lifetime_ms',[[8,*u.groups(),round(1000*float(v[1]))]])
