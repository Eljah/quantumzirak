"""Read a fixed SHA-256 verified byte span without deserializing any objects.
python checks/fine_prepare.py target/QNL1.bin target/qnl.h5
"""
import hashlib, numpy as np,h5py,struct,sys,re
from pathlib import Path

if not __debug__ or len(sys.argv)!=3: raise SystemExit(__doc__)
p,h=map(Path,sys.argv[1:])
def sha(path):
    digest=hashlib.sha256()
    with path.open('rb') as stream:
        while chunk:=stream.read(1<<20): digest.update(chunk)
    return digest.hexdigest()
assert sha(h)=='12ed593dc613826883c019739b63be020efac6dcfcf5d8b5cc808fe5ac905a51'
assert sha(p)=='96512bd7d19a631b6c8f65317275244cb04fd4fa57f0955b27ffbb3f9275f494'
with h5py.File(h,'r') as f:
    group=f['prep_g/meas_Z/t_40']
    y=np.stack([group[k][:] for k in ['I_binned','Q_binned']],axis=1)
    labels=group['final_ro_results'][:]
x=p.read_bytes()
assert len(x)==161247253 and x.startswith(b'X\x04\x00\x00\x00t_40r')
starts=list(re.finditer(rb'X[\x05-\x08]\x00\x00\x00rep_(\d{1,4})r',x))
assert len(starts)==2373
z=np.empty((len(starts),2,8040),np.float32)
for i,r in enumerate(starts):
    assert int(r.group(1))==i
    pos=r.start()
    data=x.index(b'B'+struct.pack('<I',8040*8),pos,pos+240)+5
    assert b'G'+struct.pack('>d',1e-9) in x[pos:data]
    assert b'K\x01K\x02M'+struct.pack('<H',8040) in x[pos:data]
    label=x.index(b'j3\x01\x00\x00K',pos,pos+125)+6
    assert x[label]==labels[i]
    z[i]=np.frombuffer(x,'<f4',16080,data).reshape(2,-1)
assert np.isfinite(z).all()
# Fit one IQ rotation on the first 200 rows and check the remaining ones.
obs=y.transpose(0,2,1)
bins=z.reshape(len(z),2,201,40).mean(-1,dtype=np.float64).transpose(0,2,1)
a,b=[u[:200].reshape(-1,2) for u in (bins,obs)]
dot=np.sum(a*b)
cross=np.sum(a[:,0]*b[:,1]-a[:,1]*b[:,0])
rot=np.array([[dot,cross],[-cross,dot]])/np.hypot(dot,cross)
diff=bins[200:]@rot-obs[200:]
rms=np.sqrt(np.mean(diff**2));err=np.abs(diff).max()
print("Label matches",len(z),"rotation",rot,"RMS",rms,"max",err)
assert err<.0001
# Aggregate across rows, retaining no row-specific voltages or labels.
with open('data/fine_profiles.csv','w',newline='') as out:
    out.write('dt_ns,variance_left,variance_right,joint_variance_series_from_800ns\n')
    for dt in [1,2,4,5,10,20,40]:
        n=3200//dt
        v=z[:,:,800:4000+dt].reshape(len(z),2,n+1,dt)
        moments=np.zeros(n)
        left=right=0.0
        for channel in range(2):
            grouped=v[:,channel].mean(-1,dtype=np.float64)
            power=grouped.var(axis=0)
            left+=power[:-1].mean()
            right+=power[1:].mean()
            moments+=np.diff(grouped,axis=1).var(axis=0)
        amp=np.abs(np.fft.rfft(moments/moments.mean()-1))*2/n
        amp[-1]*=.5
        k=4+np.argmax(amp[4:41])
        print("bin",dt,"peak k",k,"MHz",k/3.2,"amplitude",amp[k])
        out.write(('%d,%.12g,%.12g'%(dt,left,right))+','+' '.join('%.11g'%a for a in moments)+'\n')
