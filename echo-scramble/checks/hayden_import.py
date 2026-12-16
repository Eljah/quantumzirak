"""Import figure geometry from the two arXiv v2 PDFs. PyMuPDF 1.26.6."""
import csv, hashlib, io, pathlib, sys
import fitz

root = pathlib.Path(sys.argv[1])
def pdf(name, digest):
    raw = (root / (name+'.pdf')).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == digest
    return fitz.open(stream=raw, filetype="pdf")

def save(name, cols, rows):
    out = io.StringIO()
    writer = csv.writer(out,lineterminator='\n')
    writer.writerow(cols.split())
    for row in rows:
        writer.writerow([f'{x:.7f}' if isinstance(x,float) else x for x in row])
    pathlib.Path(f'data/hayden_{name}.csv').write_text(out.getvalue())

ion = pdf('1806.02807','36838690f74d58bd52dffe62a80e83a43480c692c0de79ec28de2a685c25578f')
trit = pdf('2003.03307','498cd20a36246b9f5b41d3ad0fc29f312a5e872a35f8c2f885dfa929bf9c71cc')
a = ion[3].get_drawings()
def dot(b, j, axis, x):
    v = a[b+j]
    r = v['rect']
    t = a[axis]['rect']
    assert v['type']=='f' and len(v['items'])==4 and abs(r.width-4.909)<.01
    assert abs((r.x0+r.x1)/2-t.x0-125.183*x)<.01
    y = (r.y0+r.y1)/2
    if axis==354: # panel d explicitly labels 0.50 and 1
        return 1-.5*(y-t.y0)/(a[355]['rect'].y0-t.y0)
    return (t.y1-y)/t.height
rows=[]
for kind in ['scramble','mismatch']:
    for k in range(5):
        j,x = (4-k,k/4) if kind=='scramble' else (6+k,k/5)
        rows.append([kind,x,dot(299,j,275,x),dot(367,j,354,x),dot(239,j,230,x)])
save('sweep','circuit parameter P F_mean N',rows)

a = ion[4].get_drawings()
def bar(b,axis,i,k):
    r = a[b+i]['rect']
    t = a[axis]['rect']
    assert abs(r.y1-t.y1)<.01 and 3.8<r.width<3.9
    whisker = 46+20*i+k if axis==225 else 292+12*i+k
    lo,hi = (a[whisker+j]['rect'] for j in [0,4])
    assert abs(lo.y0-r.y0)<.01 and abs(hi.y1-r.y0)<.01
    return [(t.y1-y)/t.height for y in (r.y0,lo.y1,hi.y0)]
rows=[]
for k,(label,b,c) in enumerate([('U34',8,254),('U25',16,262),('U16',24,270),('C34',39,285)]):
    for i,state in enumerate('Z0 Z1 Y0 Y1 X0 X1'.split()):
        rows.append([label,state,*bar(c,420,i,k),*bar(b,225,i,k)])
save('pairs','route state P P_low P_high F F_low F_high',rows)

a = trit[9].get_drawings()
def height(i):
    bottom, half = (a[j]['rect'].y0 for j in (116,113))
    r = a[i]['rect']
    assert abs(r.y1-bottom)<.01 and a[i]['items'][0][0]=='re'
    return .5*r.height/(bottom-half)
rows=[[i+1,height(5+i),height(17+i)] for i in range(12)]
for i in [1,2]:
    assert abs(sum(r[i] for r in rows)/12-height(28+i))<.00001
save('qutrit','psi F_scramble F_identity',rows)
