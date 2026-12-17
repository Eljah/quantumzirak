"""Reproduce the Minev contrasts via SVD and unitary bounds via density-matrix eigenvalues."""
import csv, numpy as np

def read(name,source="results"):
    with open(source+"/minev_"+name+".csv") as f:
        return list(csv.DictReader(f))

def verify(r,k,y,tol=1e-8):
    np.testing.assert_allclose([float(r[s]) for s in k.split()],y,rtol=0,atol=tol)

def rms(y):
    return np.linalg.norm(y)/np.sqrt(y.size)

time=read("time","data")
phase=read("phase","data")
bounds=read("bounds")
contrast=read("contrast")
cross=read("cross")
assert [len(a) for a in (time,phase,bounds,contrast,cross)]==[59,124,59,6,2]
controls=[]
for mode in ["on","off"]:
    selected=[r for r in time if r["drive"]==mode]
    t,x,y,z,g,p=np.array([list(r.values())[1:] for r in selected],float).T
    assert np.allclose(np.diff(t),.26) and min(t)>0 and max(t)<9
    rho=np.array([[(1-z)/2,(x+1j*y)/2],[(x-1j*y)/2,(1+z)/2]]).transpose(2,0,1)
    eig=np.linalg.eigvalsh(rho)
    assert np.all(eig>=0)
    unit=eig[:,1]
    diag=rho.diagonal(axis1=1,axis2=2).real.max(1)
    stress=np.minimum(1,.97*np.minimum(1,diag+.015)+.06)
    c=np.hypot(x,y)
    def cmin(r,m):
        return np.sqrt(np.maximum(0,np.maximum(0,2*r-1)**2-m**2))
    for a,row in zip([r for r in bounds if r["drive"]==mode],np.c_[t,p,diag,unit,p-diag,c,cmin(p,z),
                                                      stress,p-stress,cmin((p-.06)/.97,np.minimum(1,np.abs(z)+.03))],strict=True):
        verify(a,"t_us pg diag_ceiling unitary_ceiling excess c_obs c_required stress_ceiling stress_excess stress_c_required",row)

    idx=np.flatnonzero(np.signbit(z[:-1])!=np.signbit(z[1:]))
    assert len(idx)==1
    sl=slice(idx[0],idx[0]+2)
    u=np.interp(0,z[sl],t[sl])
    c0=np.hypot(np.interp(u,t,x),np.interp(u,t,y))
    scans=[]
    for timing in ["mid","random"]:
        a,b,d=np.array([list(r.values())[3:] for r in phase if r["drive"]==mode and r["timing"]==timing],float).T
        if timing=="mid":
            rms_pred=rms((b-d)/(b+d)-c0*np.sin(a))
        else:
            controls.append(np.c_[b,d][np.argsort(b)])
        design=np.c_[np.ones(len(a)),np.sin(a),np.cos(a)]
        response=np.c_[(b-d)/(b+d),b-d,b+d]
        beta=np.linalg.lstsq(design,response,rcond=None)[0]
        omit=np.stack([np.linalg.lstsq(np.delete(design,k,axis=0),np.delete(response,k,axis=0),rcond=None)[0][1:] for k in range(len(a))])
        scans.append((beta,omit))
        if timing=="mid":
            e0=response-response.mean(0)
            e1=response-design@beta
    np.testing.assert_allclose(controls[0],controls[-1],rtol=0,atol=3e-6)
    (p0,d0),(p1,d1)=scans
    diff=np.linalg.norm(d0[:,None]-d1[None],axis=2)
    for i,key in enumerate(("normalized","difference","sum")):
        r=next(v for v in contrast if v["drive"]==mode and v["channel"]==key)
        aa=np.linalg.norm(p0[1:,i]);bb=np.linalg.norm(p1[1:,i])
        verify(r,"mid_offset mid_sin mid_cos mid_A random_offset random_sin random_cos random_A diff_A unregistered_floor omit_floor omit_ceil rmse_const rmse_harm",
          [*p0[:,i],aa,*p1[:,i],bb,np.linalg.norm(p0[1:,i]-p1[1:,i]),abs(aa-bb),diff[:,:,i].min(),diff[:,:,i].max(),rms(e0[:,i]),rms(e1[:,i])])
    r=next(v for v in cross if v["drive"]==mode)
    verify(r,"n_times n_over_diag n_over_stress t_nearest_us t_zero_us c_interp rmse_predicted_sine rmse_unitary rmse_diag_violation max_abs_open_check",
       [len(t),sum(p>diag),sum(p>stress),t[np.argmin(abs(z))],u,c0,rms_pred,rms(p-unit),rms(np.maximum(0,p-diag)),np.max(np.abs(g-rho[:,0,0]))])
    print(mode, 'Unitary reference exceeded:',sum(p>unit),'max positive excess',np.maximum(0,p-unit).max())
print("Minev: 59 times, 124 phase markers, six contrasts, 961 deletion pairs per contrast, shared control verified")
