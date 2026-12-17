"""Match Fig. 5.12 of Yeh (2024) to two tables from echo-sidere, preserving source UTC."""
import csv
from hashlib import sha256
from pathlib import Path
import sys
import fitz
import numpy as np

def table(path, checksum):
    assert sha256(path.read_bytes()).hexdigest() == checksum
    with path.open(newline='') as f:
        return list(csv.DictReader(f))

pdf = Path(sys.argv[1])
assert sha256(pdf.read_bytes()).hexdigest() == 'e329f4748aac3437f7ed3b765a685955db29ff1a4f3f09ac7e0b1c963569ed32'
root = Path(sys.argv[2]) if len(sys.argv)>2 else Path('../echo-sidere/data')
ion = table(root/'ion_runs.csv','7712e251df087faf017dd0623b209d204b4c9df6fdf12706187e9dc54d5712f2')
aux = table(root/'servo_aux.csv','e8599a79b7fcb283d8caded74eb0089e79a22df466415c336376c0f80ae68778')
assert len(ion)==len(aux)==11998
assert all(r['unix_s']==s['unix_s'] for r,s in zip(ion,aux))
t,b,n = np.array([[r['unix_s'],r['bright'],r['valid']] for r in ion],int).T
assert np.diff(t).min()==88
pr = np.divide(b,n,out=np.full(len(n),np.nan),where=n>0)
e3 = np.array([1-sum(float(v['p'+str(j)]) for j in range(1,5))/4
               if all(int(v['n'+str(j)])>0 for j in range(1,5)) else np.nan for v in aux])

doc = fitz.open(pdf)
page = doc[62]
assert '5.12.' in page.get_text()
draw = page.get_drawings()

def panel(base):
    # Grid marks at 7600..8400 hours, y=0,0.2,...,1.
    xref = [draw[base+i]['rect'].x0 for i in range(5)]
    yref = [draw[11079+base]['rect'].y0]+[draw[base+i]['rect'].y0 for i in range(5,10)]
    xt = np.polyfit(xref,np.arange(7600,8600,200),1)
    yt = np.polyfit(yref,np.arange(0,1.1,.2),1)
    marks = draw[base+10:base+11078]
    assert all(r['type']=='f' and len(r['items'])==8 and .7<r['rect'].width<.8 for r in marks)
    x,y = np.array([[(q['rect'].x0+q['rect'].x1)/2,
                     (q['rect'].y0+q['rect'].y1)/2] for q in marks]).T
    return np.polyval(xt,x)*3600, np.polyval(yt,y)

sx,sy = panel(0)
px,py = panel(11203)
assert len(sx)==len(px)==11068 and np.diff(px).min()>0

# Relative alignment only. Use the nearest half hour from the first pair as a coarse offset.
anchor = round((t[0]-px[0])/1800)*1800

def match(window,epsilon):
    choices = []
    for u,s,r in zip(px,sy,py):
        l,h = t.searchsorted([u+anchor-window,u+anchor+window])
        j = np.flatnonzero((abs(pr[l:h]-r)<epsilon)&(abs(e3[l:h]-s)<epsilon))+l
        choices.append(j)
    # Earliest and latest possible order-preserving assignments. Equality proves uniqueness.
    first,last = [],[]
    for js in choices:
        first.append(min(js[js>(first[-1] if first else -1)]))
    for js in reversed(choices):
        last.append(max(js[js<(last[-1] if last else len(t))]))
    assert first==last[::-1]
    print('Window',window,'s, tol',epsilon,':',sum(len(j)>1 for j in choices),
          'pairs ambiguous before ordering, none after')
    return np.array(first)

selected = match(600,5e-5)
assert np.array_equal(selected,match(100,3e-5))
assert np.array_equal(selected,match(3600,1e-4))
assert np.max(abs(sx+anchor-t[selected]))<100

# Cross-check: a common translation of the x axis alone reproduces every index.
shift = np.rint(np.median(t[selected]-px))
assert np.max(abs(px+shift-t[selected]))<39 and np.diff(t).min()>2*39
print('Horizontal shift',int(shift),'s. Maximum residuals in p and E3:',
      np.max(abs(py-pr[selected])),np.max(abs(sy-e3[selected])))
shown = np.zeros(len(t),int)
shown[selected]=1

with Path('data/servo.csv').open('w',newline='') as f:
    rows = csv.writer(f,lineterminator='\n')
    rows.writerow(['unix_s','bright','valid','nominal','e3','plotted'])
    for i,r in enumerate(ion):
        if not n[i]:
            assert not shown[i]
            continue
        if 1644026496<=t[i]<=1644065224:
            assert r['source']=='20220204-05' and 103<=int(r['run'])<=309
        rows.writerow([t[i],b[i],n[i],20 if r['source']=='20220127-02' else 50,
                       '' if np.isnan(e3[i]) else f'{e3[i]:.8f}',shown[i]])
print('Figure matches',shown.sum(),'of',sum(n>0),'nonempty rows')
