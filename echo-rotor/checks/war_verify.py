"""From the module root, verify all five 35Cl FIDs, signal windows and tail windows."""
import numpy as np
import csv,gzip,hashlib

def rows(p):
    with open(p+'.csv',encoding='utf8') as f:return list(csv.DictReader(f))
def close(a,b):
    if np.isnan(b):assert a=='NA'
    else:assert abs(float(a)-b)<2e-9,(a,b)
def fft(x,n,sw,lb=0):
    f=np.fft.fftfreq(n,d=1/sw)
    return f,abs(np.fft.fft(x*np.exp(-np.pi*lb*np.arange(len(x))/sw),n))**2
def mean(f,p,l,h):
    mask=(f>=l)&(f<h)
    assert mask.sum()
    return np.mean(p[mask])

x=np.frombuffer(gzip.open('data/war_fid.bin.gz','rb').read(),'<c16').reshape(5,4096)
bands=rows('results/war_bands')
assert len(bands)==540
expected={}
for i,(v,rec,edge) in enumerate(zip(x,rows('data/war_acq'),rows('results/war_edge')),1):
    assert i==int(rec['id'])==int(edge['id'])
    assert hashlib.sha256(v.tobytes()).hexdigest()==rec['sha256']
    sw=int(rec['sw_Hz']);s=int(rec['rotor_Hz'])
    f,p=fft(v[2048:],2048,sw)
    ref=mean(abs(f),p,120000,200000)
    for l in [230,240,245]:
        h=240 if l==230 else 250
        close(edge['noise%d_%d'%(l,h)],mean(abs(f),p,l*1000,h*1000)/ref)
    for lb in [0,300,1000]:
        f,p=fft(v[int(rec['skip']):],4096,sw,lb)
        peak=f[np.argmax(np.where(abs(f)<25000,p,0))]
        if lb==0:close(edge['peak_Hz'],peak)
        for r in bands:
            if int(r['id'])!=i or int(r['lb_Hz'])!=lb:continue
            w=int(r['half_Hz']);m=int(r['order'])
            c=peak if r['anchor']=='peak' else 0
            u=c+s*m
            a=sw/2-abs(u)
            close(r['margin_Hz'],a);close(r['center_Hz'],u)
            val=mean(f,p,u-w,u+w) if a>=w else np.nan
            close(r['power_relative'],val/mean(f,p,c-w,c+w))
            ratio=2*val/(mean(f,p,u-3*w,u-w)+mean(f,p,u+w,u+3*w)) if a>=3*w else np.nan
            close(r['contrast'],ratio)
            key=(lb,r['anchor'],w,abs(m))
            group=expected.setdefault(key,[])
            if np.isfinite(ratio):group.append(ratio)
for r in rows('results/war_summary'):
    key=(int(r['lb_Hz']),r['anchor'],int(r['half_Hz']),int(r['abs_order']))
    g=expected.pop(key)
    assert int(r['available'])==len(g)
    for p,fn in [('median_ratio',np.median),('max_ratio',np.max)]:close(r[p],fn(g) if g else np.nan)
assert not expected
print('Warwick: FFT, edge power, 540 windows and 60 summaries from 5 raw FIDs verified.')
