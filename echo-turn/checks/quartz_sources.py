"""Optional audit of the tabulated values. Call from the module directory with a cache folder."""
from pathlib import Path
import subprocess,hashlib,re,csv,sys
root=Path(sys.argv[1]); root.mkdir(exist_ok=True,parents=True)
def doc(number,expected):
    p=root/(number+'.pdf')
    if not p.exists():
        subprocess.run(['curl','-fsSL','https://arxiv.org/pdf/'+number,'-o',p],check=True)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==expected, ('edition changed',number)
    return subprocess.check_output(['pdftotext','-layout',p,'-']).decode().replace('−','-')
def rows(code):
    with open('data/quartz_'+code+'.csv') as f:
        return list(csv.DictReader(f))
tok=doc('1310.1952','82a4f5b25cf43a6e36ff17a10f81378c844abd76ef6ea6412455058d4baa2749')
p=doc('1102.0081','24fe831ceda8f642591752a9e387c17bace022acbc4cd4fbdaef307a527b2379')
review=doc('0801.0287','2fde66d227d1cbc5524baf23d5925d2ca30522a371d092387901ac7566273827')
h=doc('1006.1376','6d5f46b16fbefcb5b4324b8c5deee7a020f2e633d4b40b0fe8eff7765e1120f9')
assert '121.82' in h
entries=re.findall(r'([CS])([13])([0-3])\s+(-?[0-9.]+)\s*±\s*([0-9.]+)',tok)
t=rows('tokyo')
order=[t[j] for i in range(14) for j in (i,14+i)]
assert len(entries)==len(order)==28
for (b,m,k,a,e),r in zip(entries,order):
    assert (b,m,k)==(r['turn_basis'],r['turn'],r['sidereal'])
    assert (float(a),float(e))==(float(r['value_1e-15']),float(r['sigma_1e-15']))
for i,r in enumerate(rows('perth')):
    x=float(r['value_1e33']); se=float(r['sigma_1e33'])
    power=[33,32,33,32][i]; scale=10**(33-power)
    pattern=r'\(%d\s*±\s*%d\)\s*×\s*10%d\s*GeV'%(round(x*scale),round(se*scale),power)
    assert re.search(pattern,p) and re.search(pattern,review),pattern
assert re.search(r'Im.{0,14}444\s+\(-10\s*±\s*28\)',review)
for i in (0,2):
    a,b=rows('perth')[i:i+2]
    terms=[a['C_gain_1e-52']+' Re',b['C_gain_1e-52']+' Im',b['S_gain_1e-52']+' Im',a['S_gain_1e-52']+' Re']
    assert re.search('.{1,135}?'.join(map(re.escape,terms)),p.replace('\n',' '))
print('Four source editions, 28 optical amplitudes, 4 microwave estimates and two conversion rows checked.')
