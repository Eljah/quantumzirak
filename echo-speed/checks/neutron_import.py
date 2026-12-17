"""Extract vector error bars and ticks from npj Quantum Information 6, 23 (2020).
Usage from echo-speed: python checks/neutron_import.py path/to/s41534-020-0254-8.pdf
"""
import fitz, numpy as np, hashlib,sys
from pathlib import Path
f=Path(sys.argv[1])
assert hashlib.sha256(f.read_bytes()).hexdigest()=='a538e073c02e6efaa3088d1fc5e4b4982cd02f8e4ffb0bac293a7b1b1284e222'
pdf=fitz.open(f)
r=[p['rect'] for p in pdf[2].get_drawings()]
s=[p['rect'] for p in pdf[3].get_drawings()]
def line(z,i,last,step):
    # y ticks run from high to low numerical values
    y=[z[j].y0 for j in i]
    c=np.polyfit(y,last-step*np.arange(len(i)),1)
    assert max(abs(np.polyval(c,y)-(last-step*np.arange(len(i)))))<.003*step
    return c
def hor(z,i,last,step):
    x=[z[j].x0 for j in i]
    c=np.polyfit(x,last-step*np.arange(len(i)),1)
    assert max(abs(np.polyval(c,x)-(last-step*np.arange(len(i)))))<.003*step
    return c
def read(z,j,x,y):
    a=z[j]
    assert a.width<.02 and a.height>.2
    for c,lim in zip([z[j+1],z[j+2]],[a.y1,a.y0]):
        assert abs(c.y0-lim)<.05 and c.width>.6
    return np.polyval(x,a.x0),np.polyval(y,(a.y0+a.y1)/2),-a.height*y[0]/2
out=['mirror,f_kHz,shifter_deg,counts_20s,bar_counts,object_id']
for k,(p,b) in enumerate(zip([182,373,563,758,1010,1202,1394,1586],[158,348,539,729,984,1176,1368,1560])):
    m=k//4
    xi=[p-x for x in ([12,8,6,4,2] if k!=3 else [16,11,8,5,2])]
    x=hor(r,xi,36.5,.5)
    y=line(r,[b]+list(range(b+4,b+12+2*m,2)),1000 if m else 2000,200 if m else 500)
    for j in range(p+96,p-1,-3):
        a,v,e=read(r,j,x,y)
        out.append(f'{m},{2.5+5*(k%4):.1f},{a:.7f},{v:.5f},{e:.5f},{j}')
Path('data/neutron_counts.csv').write_text('\n'.join(out)+'\n')
out=['mirror,f_kHz,phase_rad,phase_bar_rad,contrast,contrast_bar,phase_id,contrast_id']
for m,(p,b) in enumerate([(2025,1997),(1951,1923)]):
    y=line(r,[b]+list(range(b+4,b+16,2)),1.2,.2)
    x=hor(r,[p-u for u in [12,8,6,4,2]],20,5)
    yc=line(s,[0,4,6,8,10],.8,.2)
    xc=hor(s,[12,16,18,20,22],20,5)
    for k in range(9):
        j=p+3*(8-k)
        j2=24+36*m+3*(8-k)
        f,v,e=read(r,j,x,y)
        f2,c,a=read(s,j2,xc,yc)
        assert max(abs(f-2.5*k),abs(f2-2.5*k))<.01
        out.append(f'{m},{2.5*k:.1f},{v:.8f},{e:.8f},{c:.8f},{a:.8f},{j},{j2}')
Path('data/neutron_summary.csv').write_text('\n'.join(out)+'\n')
print('Danner: 264 count markers, 18 phases and 18 contrasts extracted')
