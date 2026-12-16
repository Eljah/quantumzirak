"""Read the midpoint and half-height of each plotted vertical error bar, not the theory lines."""
import csv, hashlib, math, sys
from pathlib import Path
import fitz

base=Path(sys.argv[1])
def pdf(stem,sha,index):
    raw=(base/(stem+'.pdf')).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==sha, stem
    return [o['rect'] for o in fitz.open(stream=raw,filetype="pdf")[index].get_drawings()]
def x(r):return (r.x0+r.x1)/2
def y(r):return (r.y0+r.y1)/2
def extract(fig,tag,j,n,mark,step,x0,dx,y0,dy,phase0,step_angle):
    for i in range(n):
        b=fig[j+i];m=fig[mark+step*i]
        assert abs(x(b)-x(m))<.01 and abs(y(b)-y(m))<.01
        assert abs(x(b)-(x0+i*dx))<.01 and b.width<.01 and b.height>0
        v=(y0-y(b))/dy
        assert 0<=v<=1
        yield [tag,i,j+i,phase0+i*step_angle,v,b.height/(2*dy)]
def save(name,fields,rows):
    with Path("data/atom_"+name+".csv").open("w") as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(fields.split(','))
        for row in rows:
            w.writerow([f'{v:.11f}' if isinstance(v,float) else v for v in row])
rows=[]
D=pdf("2305.19119","1615ba17fa542fd05eb95f47860860b14ad1edd421e3af155aa8a3fc0b1b78da",3)
for j,tag in enumerate(('yb_read','yb_ancilla','yb_hidden','yb_idle')):
    rows.extend(extract(D,tag,91+12*j,11,139+11*j,1,x(D[22]),.2*math.pi*(x(D[34])-x(D[22]))/6,y(D[50]),y(D[50])-y(D[70]),0,.2*math.pi))
D=pdf("2606.24869","9f73ecdbeb509b72bd95e3cba8bb2c44a0fd1b72638459c75cceba40bd328800",2)
for j,tag in enumerate(('lee_idle','lee_strong','lee_weak')):
    rows.extend(extract(D,tag,154+10*j,9,183+9*j,1,x(D[143]),(x(D[147])-x(D[143]))/8,y(D[148]),y(D[148])-y(D[152]),-math.pi,math.pi/4))
D=pdf("2205.14138","ac6f013e7f2379ee95824c2cc48cc4a178a7551a7046fe418d3cd4b0e315946d",3)
dy=(y(D[15])-y(D[25]))/.6
for j,tag in enumerate(('deist_idle','deist_fluor','deist_trans')):
    rows.extend(extract(D,tag,37+11*j,11,[73,84,106][j],[1,2,1][j],x(D[2]),(x(D[8])-x(D[2]))/10,y(D[20])+.5*dy,dy,0,.4*math.pi))
assert len(rows)==104
save('ramsey','series,index,pdf_path,phi_rad,probability,half_bar',rows)
dr=[]
for i in range(9):
    b=D[205+i];m=D[217+2*i if i<4 else 225+i-4]
    assert abs(x(b)-x(m))<.01 and abs(y(b)-y(m))<.01
    um=25+25*(x(b)-x(D[169]))/(x(D[172])-x(D[169]))
    dy=y(D[180])-y(D[188])
    dr.append(['fluor' if i<4 else 'trans',205+i,um,(y(D[180])-y(b))/dy,b.height/(2*dy)])
save('distance','mode,pdf_path,distance_um,ratio,half_bar',dr)
S=pdf('2305.19119','1615ba17fa542fd05eb95f47860860b14ad1edd421e3af155aa8a3fc0b1b78da',10)
sites=[]
boxes=[(j,r) for j,r in enumerate(S) if j<1600 and 21.002<r.width<21.004 and 20.866<r.height<20.869 and r.x0<290 and r.x0>140]
assert len(boxes)==70
for k,(index,rect) in enumerate(boxes):
    t,s=divmod(k,7)
    if (t+s)%2:continue
    end=boxes[k+1][0]
    marks=[(i,S[i]) for i in range(index+1,end) if 1.11<S[i].width<1.15 and 1.11<S[i].height<1.15]
    assert len(marks)==11 or ((t,s)==(3,1) and len(marks)==10)
    for ix,m in marks:
        j=round(10*(x(m)-rect.x0)/rect.width)
        assert abs(x(m)-rect.x0-j*rect.width/10)<.01
        sites.append([t,s,j,ix,j*.2*math.pi,(rect.y1-y(m))/rect.height])
assert len(sites)==384
save('sites','row,col,index,pdf_path,phi_rad,probability',sites)
