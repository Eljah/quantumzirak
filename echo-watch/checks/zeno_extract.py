"""Extract numeric points and vertical bar half-lengths from Harrington et al.
    python checks/zeno_extract.py target/zeno.pdf data/zeno.csv
Tested on CPython 3.12 with PyMuPDF 1.26.6. No plot images are redistributed.
"""
import csv, hashlib, sys
from pathlib import Path
import fitz

if len(sys.argv) != 3 or not __debug__:
    raise SystemExit(__doc__)
p = Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest() == 'dec50d53fc8e062d13bf9b0190009d3e586f02c59c2a37b333d3f2df345c494a'
doc = fitz.open(p)
rows = {}

def linear(points, values):
    xp, yp = sum(points)/len(points), sum(values)/len(values)
    scale = sum((x-xp)*(y-yp) for x,y in zip(points,values))/sum((x-xp)**2 for x in points)
    return lambda x: yp+scale*(x-xp)

def panel(protocol, figure, pg, curves, xaxis, yaxis, ticks, fractional=False):
    d = doc[pg-1].get_drawings()
    def axis(i, c): return d[i]['items'][0][1][c]
    xlabel = [-4,-2,0,2,4] if pg != 8 else [4,2,0,-2,-4]
    to_x = linear([axis(i,0) for i in range(xaxis,xaxis+5)],xlabel)
    to_y = linear([axis(i,1) for i in range(yaxis,yaxis+len(ticks))],ticks)
    # The slight page rotation affects both the horizontal ticks and data in 3d.
    tilt = -0.000304 if pg==4 else 0
    residual = max(abs(to_y(axis(yaxis+i,1))-t) for i,t in enumerate(ticks))
    assert residual < (0.002 if fractional else 0.01)
    print(figure,'max ordinate tick residual',round(residual,6))
    for rate, idx in enumerate(curves, 1 if fractional else 0):
        items = d[idx]['items']
        # In Fig. 8 the very first line segment enters from a clipped point
        # without a full error bar. Only 37 paired bars are used.
        count = 37 if pg == 8 else 41
        assert len(items)==4*count-1+(pg==8)
        for k in range(count):
            tag, tip, bottom=items[3*k]
            middle=items[-1-k][2] if k<count-1 else items[-1-k+1][1]
            assert tag=='l' and abs(tip.x-bottom.x)<.01
            assert abs(tip.x-middle.x)<.01 and abs((tip.y+bottom.y)/2-middle.y)<.008
            detune = to_x(middle.x)
            x = round(8*detune)/8
            assert abs(detune-x)<0.014
            level = to_y(middle.y-tilt*(middle.x-axis(yaxis,0)))
            err = abs(to_y(tip.y)-to_y(bottom.y))/2
            key = (protocol,x)
            r = rows.setdefault(key, {})
            r[('F' if fractional else 'T')+str(rate)]=(level,err)
            assert err>0
panel('energy','6a',6,[68,66,67],61,53,[16,14,12,10,8,6,4,2])
panel('energy','2c',2,[166,165],160,154,[2,1.5,1,.5,0],True)
panel('random','6b',6,[52,51,50],45,41,[20,15,10,5])
panel('random','3d',4,[80,81],75,69,[1.5,1,.5,0,-.5],True)
# Tick 2 us in 8b sits on the bottom frame and is visibly displaced.
panel('fixed','8b',8,[38,39,40],33,25,[16,14,12,10,8,6,4])
panel('fixed','8c',8,[23,24],18,13,[3,2,1,0],True)
assert len(rows)==119
with open(sys.argv[2],'w',newline='') as output:
    writer=csv.writer(output,lineterminator='\n')
    writer.writerow('protocol,detuning_MHz,T0_us,eT0_us,T1_us,eT1_us,T2_us,eT2_us,F1,eF1,F2,eF2'.split(','))
    for (pro,x),r in sorted(rows.items()):
        writer.writerow([pro,'%.3f'%x]+['%.6f'%val for key in ('T0','T1','T2','F1','F2') for val in r[key]])
# Fig 8a separate spectroscopy provides the spacing of two dominant peaks.
d = doc[7].get_drawings()
x_mhz = linear([d[i]['items'][0][1].x for i in range(5,11)], [5105,5104,5103,5102,5101,5100])
with open(Path(sys.argv[2]).with_name('zeno_peaks.csv'),'w',newline='') as output:
    writer=csv.writer(output,lineterminator='\n')
    writer.writerow(['trace','peak_MHz'])
    for label,idx,lo,hi in [('reference',11,5100,5105),('lower',12,5100,5102.2),('upper',12,5102.2,5105)]:
        items=d[idx]['items']
        points=[items[0][1]]+[a[2] for a in items]
        peak=min((pt for pt in points if lo<x_mhz(pt.x)<hi), key=lambda pt:pt.y)
        writer.writerow([label,'%.6f'%x_mhz(peak.x)])
