"""Read coordinates from the first published spectrum in the MRSimulator SnO example."""
import csv,sys,subprocess,hashlib
from pathlib import Path
import numpy as np
from PIL import Image
f=Path(sys.argv[1])
if not f.exists():
    f.parent.mkdir(parents=True,exist_ok=True)
    url='https://mrsimulator.readthedocs.io/en/stable/_images/sphx_glr_plot_5_119Sn_sideband_001.png'
    subprocess.run(['curl','-fsSL',url,'-o',str(f)],check=True)
assert hashlib.sha256(f.read_bytes()).hexdigest()=='c1863f26fc2430ec4998eee79973f95c9389468885f2069c544d8af562883e73'
a=np.asarray(Image.open(f))
assert a.shape==(300,425)
ticks=np.flatnonzero(a[30]==176)
assert len(ticks)==7
with open('data/tin_pixels.csv','w',newline='') as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow(['type','threshold','index','x_pixel'])
    for j,col in enumerate(ticks):w.writerow(['tick',0,j-4,col])
    for threshold in [150,160,165]:
        h=np.max(np.where(a[18:232,:]<threshold,np.arange(212,-2,-1)[:,None],0),axis=0)
        peaks=[i for i in range(101,373) if h[i]>12 and h[i]>h[i-1] and h[i]>=h[i+1]]
        assert len(peaks)==16
        for i,x in enumerate(peaks):w.writerow(['peak',threshold,i,x])
