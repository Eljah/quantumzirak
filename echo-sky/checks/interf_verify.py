"""From echo-sky. With no arguments, verify all saved block fits and derived estimates.
With a cache path, also refit against the original epochs by direct least squares."""
import os,sys,gzip,csv
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
from collections import defaultdict
import numpy as np

lines=['K1','S1','P1','S2','K2','M2','O1','N2']
tags={'solo':1,'dual':2,'joint':7,'extended':8}
def table(fn):
    with open('results/interf_'+fn+'.csv') as f:
        return list(csv.DictReader(f))
def eq(x,y):
    np.testing.assert_allclose(x,y,atol=1e-7,rtol=1e-8)
g=defaultdict(lambda:np.zeros((16,16)))
y=defaultdict(dict)
with gzip.open('data/interf_gram.csv.gz','rt') as f:
    for r in list(csv.reader(f))[1:]:
        m=g[tuple(r[:3])]
        i=int(r[4])
        m[i,:i+1]=m[:i+1,i]=list(map(float,r[5:i+6]))
with open('data/interf_rhs.csv') as f:
    for r in list(csv.reader(f))[1:]:
        y[tuple(r[:3])][r[3]]=np.array(r[4:],dtype=float)
for (archive,bw,block),a in y.items():
    a['res']=a['obs']-a[{'G06':'opp','G22':'model','LOD':'c04'}[archive]]
    if archive=='G22':a['res_hz']=a['obs_hz']-a['model_hz']
saved={}
coeff={}
for row in table('fits'):
    archive,bw,method,name,line=[row[k] for k in ['archive','days','model','channel','line']]
    k=archive,bw,method,name
    n=2*tags[method]
    if k not in saved:
        ids=[r for r in g if r[:2]==k[:2]]
        z=np.array([g[r][:n,:n] for r in ids]);u=np.array([y[r][name][:n] for r in ids])
        G=z.sum(axis=0);h=u.sum(axis=0)
        beta=np.linalg.lstsq(G,h,rcond=None)[0]
        drops=np.array([np.linalg.solve(G-G0,h-b0) for G0,b0 in zip(z,u)]) if bw!='0' else None
        saved[k]=beta,drops
    beta,drops=saved[k]
    j=2*lines.index(line)
    b=beta[j:j+2]
    coeff[k+(line,)]=b
    eq(b,[float(row[x]) for x in ['cos','sin']])
    eq(np.linalg.norm(b),float(row['amplitude']))
    if drops is not None:
        z=drops[:,j:j+2]
        amps=np.linalg.norm(z,axis=1)
        se=np.sqrt((len(z)-1)*np.var(z,axis=0).sum())
        eq([amps.min(),amps.max(),se],[float(row[t]) for t in ['omit_min','omit_max','jackknife_vector_se']])
for row in table('control'):
    key=(row['archive'],row['days'],row['model'])
    a,b=[coeff[key+(n,row['line'])] for n in ('obs',row['channel'])]
    eq(np.linalg.norm(a-b)/np.linalg.norm(a),float(row['relative_residual']))
    eq(np.angle(complex(*a)/complex(*b)),float(row['phase_difference_rad']))
for r in table('sampling'):
    n=2*tags[r['model']]
    V=sum(mat for key,mat in g.items() if key[:2]==(r['archive'],r['days']))
    z=np.linalg.inv(V[:n,:n])
    s=np.linalg.svd((z@V[:n,2:4])[:2],compute_uv=False)
    eq(s,[float(r['solar_to_K1_max']),float(r['solar_to_K1_min'])])
    eq(np.sqrt(np.trace(z[:2,:2])/np.trace(np.linalg.inv(V[:2,:2]))),float(r['standard_error_factor_K1']))
with open('data/interf_ligo.csv') as f:
    t={v['line']:v for v in csv.DictReader(f)}
for r in table('ligo'):
    line=r['line'];ref=t[line]
    df=(86400*float(ref['observed_Hz'])-float(ref['cycles_per_day']))/(86400*2.4e-8)
    eq(df,float(r['offset_in_resolution']))
    eq(float(ref['peak_PSD'])/float(t['S'+line[1]]['peak_PSD']),float(r['psd_over_same_solar']))
print('Wettzell:',len(coeff),'quadrature pairs, leave-block-out and solar transfer checked. LIGO: 8 lines checked.')
if len(sys.argv)>1:
    from interf_import import inputs, source_files, FREQ
    for name,(t,a) in inputs(source_files(Path(sys.argv[1]))).items():
        # Explicit drift columns and a direct SVD on observations instead of block sums and Cholesky.
        obs=np.column_stack(list(a.values()))
        u=t-np.floor(t.min())
        x=np.column_stack([fn(2*np.pi*z*u) for z in FREQ.values() for fn in (np.cos,np.sin)])
        for bw in ['7','0']:
            blocks=np.arange(len(t))//(336 if name=='G06' else 56) if bw=='7' else np.zeros(len(t),dtype=int)
            Z=np.eye(blocks.max()+1)[blocks]
            for tag,n in tags.items():
                A=np.column_stack([x[:,:2*n],Z,Z*u[:,None]])
                b=np.linalg.lstsq(A,obs,rcond=None)[0][:2*n,:]
                for i,col in enumerate(a):
                    eq(saved[name,bw,tag,col][0],b[:,i])
        print(name,len(t),'raw observations verified')

