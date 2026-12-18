"""Convert the GWOSC O3a 4 kHz HDF5 data into per-window log powers.
Run from echo-common. Pass raw directory as the sole argument.
"""
from pathlib import Path
import csv, hashlib, sys
import numpy as np
import h5py

SITES = ('H1','L1','V1')
STARTS = [1238175744,1238179840,1238302720,1238331392,1238396928,1238401024]
DQ = {'DATA','CBC_CAT1','CBC_CAT2','BURST_CAT1','BURST_CAT2'}
INJ = {'NO_CBC_HW_INJ','NO_BURST_HW_INJ','NO_DETCHAR_HW_INJ','NO_STOCH_HW_INJ'}
URLS = Path('checks/urls.txt').read_text().splitlines()

def mask(group,key,required):
    names = list(group[key+'Shortnames'][:].astype(str))
    bits = sum(1 << names.index(s) for s in required)
    return (group[key+'mask'][:] & bits)==bits

def extract(file,site,gps):
    with h5py.File(file,'r') as f:
        meta=f['meta']
        assert meta['GPSstart'][()]==gps and meta['Detector'][()].decode()==site
        assert meta['Duration'][()]==4096
        h=f['strain/Strain']
        assert h.shape==(4096**2,) and h.attrs['Xstart']==gps and h.attrs['Xspacing']==1/4096
        ok = mask(f['quality/simple'],'DQ',DQ) & mask(f['quality/injections'],'Inj',INJ)
        cw = ~mask(f['quality/injections'],'Inj',{'NO_CW_HW_INJ'})
        assert ok.shape==(4096,)
        x=h[:].reshape(4096,4096)
        ok &= np.isfinite(x).all(axis=1)
        valid = ok.reshape(128,32).all(1)
        valid[[0,-1]]=False
        stats=[meta['UTCstart'][()].decode(),int(ok.sum()),int(cw.sum()),int(valid.sum())]
    win = .5-.5*np.cos((2*np.pi/512)*np.arange(512))
    band=np.zeros((128,3,256),dtype='>f4')
    for block in np.flatnonzero(valid):
        rows=x[32*block:32*(block+1)].reshape(256,512)
        powers=abs(np.fft.rfft(rows*win,axis=1))**2
        for k,first in enumerate((1024,256,1024)):
            bins=np.arange(first//8,first//8+48)
            if k==2:  # descriptive check excluding O3 CW signals 7 and 4
                bins=bins[(abs(8*bins-1220.435)>16) & (abs(8*bins-1390.807)>16)]
            logs=np.log(powers[:,bins]).mean(1)
            assert np.isfinite(logs).all()
            band[block,k,:]=logs-np.median(logs)
    return valid,stats,band

def main(folder):
    with open('data/files.csv','w',newline='') as f, open('data/levels.bin','wb') as out:
        table=csv.writer(f,lineterminator='\n')
        table.writerow(['gps','site','start_utc','seconds_ok','seconds_cw_flagged','blocks_ok','common_blocks','sha256','url'])
        for i,gps in enumerate(STARTS):
            urls=URLS[i*3:i*3+3]
            files=[folder/Path(url).name for url in urls]
            if not all(file.is_file() for file in files):
                raise ValueError(f'Missing file for {gps}')
            items=[extract(file,site,gps) for file,site in zip(files,SITES)]
            use = np.logical_and.reduce([t[0] for t in items])
            print(gps, 'valid blocks',use.sum(),flush=True)
            for site,file,url,(_,stats,_) in zip(SITES,files,urls,items):
                table.writerow([gps,site,*stats,int(use.sum()),hashlib.sha256(file.read_bytes()).hexdigest(),url])
            for j in np.flatnonzero(use):
                out.write(int(gps+32*j).to_bytes(4,'big'))
                for _,_,power in items:
                    out.write(power[j].tobytes())

if __name__=='__main__':
    main(Path(sys.argv[1]))
