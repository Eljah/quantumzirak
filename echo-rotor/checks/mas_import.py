"""From the module root: python checks/mas_import.py /path/to/cache. Full frequency-domain spectra from Harvard Dataverse."""
import sys, csv, subprocess, hashlib, gzip, io
from pathlib import Path
import numpy as np

def get(r,root):
    dst=root/r['file_id']
    if not dst.exists():
        subprocess.run(['curl','-fLsS','--retry','2','https://dataverse.harvard.edu/api/access/datafile/'+dst.name,'-o',str(dst)],check=True)
    data=dst.read_bytes()
    assert hashlib.sha256(data).hexdigest()==r['sha256'], ('edition changed',dst)
    assert data.startswith(b'ppm scale;intensity')
    x,y=np.fromstring(data.split(b'\n',1)[1].replace(b'"',b'').replace(b';',b' '),dtype=float,sep=' ').reshape(-1,2).T
    assert len(x)==524288 and np.all(np.diff(x)<=0) and np.isfinite(y).all()
    return x,y

def build(root):
    root.mkdir(exist_ok=True,parents=True)
    with open('data/mas_sources.csv') as source, open('data/mas_peaks.csv','w') as peaks, open('data/mas_windows.csv.gz','wb') as dst, gzip.GzipFile(filename='',mode='wb',fileobj=dst,mtime=0) as gz, io.TextIOWrapper(gz,encoding='ascii',newline='') as output:
        profile=csv.writer(output,lineterminator='\n')
        profile.writerow('kHz,scale,h_Hz,n,offset_Hz,left,mid,right'.split(','))
        anchor=csv.writer(peaks,lineterminator='\n')
        anchor.writerow('kHz,n_points,center_ppm,minus2_ppm,plus2_ppm'.split(','))
        for row in csv.DictReader(source):
            speed=int(row['speed_kHz'])
            ppm,y=get(row,root)
            center=ppm[y.argmax()]
            x=(ppm-center)*500.87
            minus,plus=[ppm[np.where(abs(x-n*speed*1000)<10,y,-np.inf).argmax()] for n in [-2,2]]
            anchor.writerow([speed,len(y),center,minus,plus])
            # Equal weights per printed row. Repeated ppm labels are distinct rows.
            def sample(target,h):
                lo,hi=np.searchsorted(-x,[-target-h,-target+h])
                assert hi>lo
                return f'{y[lo:hi].mean():.12f}'
            for scale,f in [('nominal',1000*speed),('pair',(plus-minus)*500.87/4)]:
                for h in [2,4,8]:
                    for order in [0,-2,2,-3,3,-4,4]:
                        for t in (range(-800,801,40) if order else [0]):
                            profile.writerow([speed,scale,h,order,t]+[sample(f*order+t+j*h,h) for j in (-3,0,3)])
            print(speed,len(ppm),center)
if __name__=='__main__':build(Path(sys.argv[1]))
