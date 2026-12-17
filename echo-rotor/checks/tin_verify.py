import csv
import numpy as np
with open('data/tin_pixels.csv') as f:v=list(csv.DictReader(f))
def line(k):
    x,y=np.array([(float(r['index']),float(r['x_pixel'])) for r in v if r['threshold']==k]).T
    p=np.polyfit(x,y,1)
    return p[0],np.mean((y-np.polyval(p,x))**2)**.5
with open('results/tin_comb.csv') as f:rows=list(csv.DictReader(f))
assert len(rows)==3
for r in rows:
    step,err=line(r['threshold'])
    ppm=step*250/line('0')[0]
    assert abs(float(r['estimate_Hz'])-ppm*149.162528)<.001 and abs(float(r['rms_pixels'])-err)<1e-8
print('SnO: checked 16 successive line positions at three thresholds.')
