"""Read public auxiliaries via OSDF. Outputs contain no strain or calibrated field estimates."""
import argparse, csv, hashlib, json, subprocess, tempfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlparse
import lal, lalframe as lf
import numpy as np

DIRECTOR = "https://osdf-director.osg-htc.org/api/v1.0/director/object"
SOURCES = [DIRECTOR] + ['https://'+host+':8443' for host in (
    'lond-osdf-xcache01.es.net','amst-osdf-xcache01.es.net','amst-fiona.nationalresearchplatform.org',
    'mghpcc-cache.nationalresearchplatform.org','origin.ligo.caltech.edu','osdf1.amst.nrp.internet2.edu'
)]
OUTPUT = ['mag8_50','mag128_512','mains59_61','mains_peak_hz','mains1024_1408']
MAG = {'H1':'H1:PEM-VAULT_MAG_1030X195Y_COIL_{}_DQ', 'L1':'L1:PEM-EY_VAULT_MAG_LEMI_{}_DQ'}

def sha(file):
    with file.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def series(fr, name, gps, fs):
    code = lf.FrFileQueryChanType(fr,name,0)
    func = {lal.S_TYPE_CODE:lf.FrFileReadREAL4TimeSeries, lal.D_TYPE_CODE:lf.FrFileReadREAL8TimeSeries, lal.I4_TYPE_CODE:lf.FrFileReadINT4TimeSeries}[code]
    ts = func(fr,name,0)
    assert ts.epoch == lal.LIGOTimeGPS(gps) and ts.deltaT == 1/fs
    a = ts.data.data.astype(float).reshape(2,32*fs)
    assert np.isfinite(a).all()
    return a[:,fs:-fs]

def band(x, fs, ranges):
    n = x.shape[1]
    w = np.hanning(n)
    spec = 2 * abs(np.fft.rfft((x-x.mean(1,keepdims=True))*w))**2 / (n * np.sum(w*w))
    freq = np.fft.rfftfreq(n,1/fs)
    out = {}
    for k,low,high in ranges:
        target = (freq>=low)&(freq<high)
        if k.startswith('mag'):
            target &= abs(freq-60*np.round(freq/60)) > 2
        out[k] = spec[:,target].sum(axis=1)
        if k=='mains59_61':
            out['mains_peak_hz'] = freq[target][np.argmax(spec[:,target],axis=1)]
    return out

def metrics(path,row):
    gps = int(row['frame_gps'])
    site = row['site']
    o3 = row['month'] < '2021'
    fr = lf.FrFileOpenURL(str(path))
    assert lf.FrFileQueryNFrame(fr)==1 and lf.FrFileQueryDt(fr,0)==64
    assert lf.FrFileQueryGTime(lal.LIGOTimeGPS(),fr,0)==lal.LIGOTimeGPS(gps)
    fs = 1024 if o3 else 8192
    x = series(fr,site+':PEM-EY_MAINSMON_EBAY_1_DQ',gps,fs)
    mains = [('mains59_61',59,61)]
    if not o3:
        mains.append(('mains1024_1408',1024,1408))
    values = band(x,fs,mains)
    if o3:
        for axis in 'XY':
            z = series(fr,MAG[site].format(axis),gps,4096)
            for k,v in band(z,4096,[('mag8_50',8,50),('mag128_512',128,512)]).items():
                values[k] = values.get(k,0) + v
    return [{k:format(float(v[i] if k=='mains_peak_hz' else np.sqrt(v[i])),'.10g') for k,v in values.items()} for i in range(2)]

def fetch(job):
    row,cache,tmp,known = job
    url = row['osdf']
    name = Path(url).name
    item = cache / (name+'.json')
    if not item.exists():
        with tempfile.TemporaryDirectory(dir=tmp) as dirname:
            path = Path(dirname)/name
            for host in SOURCES:
                try:
                    subprocess.run(['curl','-fsSL','--connect-timeout','15','--max-time','180','-o',str(path),host+urlparse(url).path],check=True)
                    digest = sha(path)
                    if url in known:
                        assert digest==known[url]
                    result = dict(row,sha256=digest,bytes=path.stat().st_size,metrics=metrics(path,row))
                    item.write_text(json.dumps(result))
                    print('ok',name,digest[:10],flush=True)
                    break
                except Exception as exc:
                    print('retry',name,str(exc),flush=True)
    if not item.exists():
        return dict(row,sha256='',bytes='',metrics=[])
    result = json.loads(item.read_text())
    assert all(result[k]==v for k,v in row.items())
    if url in known:
        assert result['sha256']==known[url]
    return result

def save(rows,out):
    fields = ['month','file_gps','rank','frame_gps','site','osdf','bytes','sha256']
    with (out/'inventory.csv').open('w',newline='') as manifest, (out/'monitor.csv').open('w',newline='') as monitor:
        inv = csv.DictWriter(manifest,fields,extrasaction='ignore',lineterminator='\n')
        obs = csv.DictWriter(monitor,['month','file_gps','frame_gps','gps','site',*OUTPUT],extrasaction='ignore',lineterminator='\n')
        inv.writeheader()
        obs.writeheader()
        for r in sorted(rows,key=lambda x:(x['frame_gps'],x['site'])):
            inv.writerow(r)
            for i,v in enumerate(r['metrics']):
                obs.writerow(dict(r,gps=int(r['frame_gps'])+32*i,**v))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--tmp',type=Path,default=None)
    ap.add_argument('--out',type=Path,default=Path('recreated'))
    ap.add_argument('--jobs',type=int,default=4)
    ap.add_argument('--ranks',type=int,default=4)
    a=ap.parse_args()
    a.out.mkdir(exist_ok=True,parents=True)
    cache = a.out/'cache'
    cache.mkdir(exist_ok=True)
    known = {}
    if Path('inventory.csv').exists():
        with open('inventory.csv') as f:
            known = {r['osdf']:r['sha256'] for r in csv.DictReader(f) if r['sha256']}
    with open('frames.csv') as f:
        frames = [r for r in csv.DictReader(f) if int(r['rank'])<=a.ranks]
    rows=[]
    with ThreadPoolExecutor(a.jobs) as pool:
        for rank in range(1,a.ranks+1):
            jobs=[(r,cache,a.tmp,known) for r in frames if int(r['rank'])==rank]
            rows.extend(pool.map(fetch,jobs))
            save(rows,a.out)
    missing = [r['osdf'] for r in rows if not r['sha256']]
    if missing:
        raise RuntimeError(f'{len(missing)} frames missing. Re-run with the same --out to retry them.')

if __name__=='__main__':
    main()
