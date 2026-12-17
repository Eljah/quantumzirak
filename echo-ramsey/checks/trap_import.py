"""Import from the unmodified source archive of Dreissen et al., Nature Communications (2022)."""
import csv,hashlib,sys,zipfile
from pathlib import Path

archive=Path(sys.argv[1])
assert hashlib.sha256(archive.read_bytes()).hexdigest()=='c46f0c6f05048bf0d400c352c4f1d8186ebd6f6dfdb9f12fc589731b6e4136f6'
headers=[]
rows=[]
labels=['Ut endseg 1','Ut1','Ut2','Ut3','Utc1','Uec1','B field H1','B field H2','B field V']
with zipfile.ZipFile(archive) as z:
    names=sorted(k for k in z.namelist() if '/raw_data/' in k and k.endswith('.txt') and k.split('/')[-2]>='20220127')
    for k in names:
        source=k.split('/')[-2]+'-'+k[-6:-4]
        lines=z.read(k).decode('latin1').splitlines()
        settings={l.split(' (')[0][1:]:l.rsplit(': ',1)[1].strip().split() for l in lines if l.startswith(('#Ut','#Ue','#B field'))}
        assert len(settings)==43
        assert [settings[a][1] for a in labels]==['V']*6+['G']*3
        headers.append([source,*[settings[label][0] for label in labels]])
        for line in lines:
            if not line.strip() or line.startswith('#'):continue
            a=line.split()
            assert len(a)==29
            rows.append([a[0],a[24],a[25],source,a[2],a[3],a[9]])
rows.sort()
assert [r[:5] for r in rows]==list(csv.reader(open('data/ion_runs.csv')))[1:]
assert len(names)==77 and len(rows)==11998
def write(path,head,data):
    with open('data/trap_'+path+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head)
        w.writerows(data)
write('headers',['source','end1_V','Ut1_V','Ut2_V','Ut3_V','Utc1_V','Uec1_V','H1_G','H2_G','V_G'],headers)
write('rf',['unix_s','drive_MHz','field_G'],[(r[0],r[5],r[6]) for r in rows])
print('Trap: aligned 11998 rows and 77 headers')
