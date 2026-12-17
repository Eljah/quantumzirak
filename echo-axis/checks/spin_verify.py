"""Independent weighted SVD, vector rotation and laboratory-frame Bloch check."""
import csv
import numpy as np
from scipy.integrate import solve_ivp

def read(name):
    with open("results/spin_"+name+".csv", encoding="ascii") as stream:
        return list(csv.DictReader(stream))

def eq(actual, expected, atol=3e-9, rtol=4e-8):
    np.testing.assert_allclose(actual, expected, atol=atol, rtol=rtol)

f,z0,n,step,width,k0=np.loadtxt("data/spin_setup.csv",delimiter=",",skiprows=1)
j=np.arange(int(n))
s=np.array([[1.],[-1.]])
tau=2*np.pi
ks=[1,2,3,5,6,7]
cols=["c3","s3","c4","s4"]
def setup(k,z):
    x=(z-f)*np.sqrt(2)
    amp=np.hypot(x,z)
    B=np.array([x,0.,z])/amp
    field=np.column_stack((np.full(2,x),np.zeros(2),z-s[:,0]*f))
    h=np.linalg.norm(field,axis=1)[:,None]
    direction=field/h
    v=np.cross(B,[0.,1.,0.])
    c=(direction@B)[:,None]
    times=step*1e-6*j*(1+s*k/64)
    E=tau*h*times
    # Rodrigues formula with initial magnetization along y.
    state=np.cos(E)[:,:,None]*[0.,1.,0.]+np.sin(E)[:,:,None]*np.cross(direction,[0.,1.,0.])[:,None,:]
    return B,v,direction,c,times,E,state,h

B,v,direction,c,t,E,m,h=setup(k0,z0)
axes=np.array([list(map(float,row.values())) for row in read("axes")])
eq(axes[:,4],np.rad2deg(np.arccos(B[2])))
eq(axes[:,5],h[:,0])
eq(axes[:,6],np.rad2deg(np.arccos(direction[:,2])))
eq(axes[:,7],c[:,0])
eq(axes[:,8],(3*direction[:,2]**2-1)/2)
tr=np.array([list(map(float,row.values())) for row in read("trace")])
eq(tr[:,1:3],t.T*1e6)
res=np.angle((m[:,:,1]+1j*(m@v))*np.exp(-1j*E))
eq(tr[:,4:6],res.T*1e6)
eq(tr[:,6],(res[0]-res[1])*5e5)

def harmonics(q,t):
    a=tau*q*t
    return (np.exp(1j*a)-1)/(1j*tau*q)
def tangent(v,c,t,E,m,h,z):
    # Vector response via integration of torque in the interaction frame.
    D=np.column_stack((np.full(2,np.sqrt(2)*(z-f)),np.zeros(2),z-s[:,0]*f))/h
    A=np.array([np.sqrt(2)*(z-f),0.,z])
    A=A/np.linalg.norm(A)
    orth=A-c*D
    cross=np.cross(D,A)
    rot=np.cross(D,[0.,1.,0.])
    rows=[]
    for order in range(1,5):
        q=order*s*f
        base=harmonics(q,t)
        L,R=harmonics(q-h,t),harmonics(q+h,t)
        inside=(c*D)[:,None,:]*base[:,:,None]+orth[:,None,:]*((L+R)/2)[:,:,None]-cross[:,None,:]*((R-L)/(2j))[:,:,None]
        initial=np.cross(inside,[0.,1.,0.])
        par=(initial*D[:,None,:]).sum(axis=2)[:,:,None]*D[:,None,:]
        final=tau*(par+np.cos(E)[:,:,None]*(initial-par)+np.sin(E)[:,:,None]*np.cross(D[:,None,:],initial))
        rows.extend([final.real,final.imag])
    return np.array(rows)

def solve(k,z,method,gain=0,shift=0,derivs=False):
    B,v,D,c,t,E,m,h=setup(k,z)
    scale=(1+gain)/(c if method=="calibrated" else 1.)
    signal=m[:,:,1]+1j*scale*(m@v)
    phases=np.angle(signal*np.exp(-1j*E))
    half=(phases[0]-phases[1])/2
    w=2/np.sqrt(np.exp(tau*width*t).sum(axis=0))
    X=[j*0+1,j]
    for order in range(1,5):
        X.extend(tau*np.array([harmonics(order*f,t[0]).real,harmonics(order*f,t[0]).imag]))
    if method=="templates":
        X.extend(np.sin(2*E+2*tau*shift*t))
    mat=np.array(X).T*w[:,None]
    assert np.linalg.matrix_rank(mat)==mat.shape[1]
    R=np.linalg.pinv(mat)[6:10]
    sd=np.linalg.svd(R,compute_uv=False)[0]/1000
    b=R@(half*w)
    if derivs:
        dm=tangent(v,c,t,E,m,h,z)
        dp=((dm[:,:,:,1]+1j*scale*(dm@v))/signal).imag
        return ((dp[:,0]-dp[:,1])*.5*w)@R.T
    return sd,b,np.max(np.abs(half))*1e6

bias=read("bias")
assert len(bias)==42
for row in bias:
    sd,b,peak=solve(int(row["k"]),z0,row["method"],float(row["gain_error"]),float(row["template_shift_Hz"]))
    eq(sd,float(row["sd_Hz_per_mrad"]))
    eq(b,[float(row[key+"_Hz"]) for key in cols])
    eq(np.linalg.norm(b),float(row["norm_Hz"]))
    eq(peak,float(row["peak_urad"]))
transfer=read("transfer")
assert len(transfer)==144
for k in ks:
    for method in ["calibrated","templates","raw"]:
        values=solve(k,z0,method,derivs=True)
        ref=[[float(row[key+"_per_Hz"]) for key in cols] for row in transfer if int(row["k"])==k and row["method"]==method]
        eq(values,ref)
scan=read("scan")
assert len(scan)==201
for row in scan:
    sd=[solve(k,float(row["z_Hz"]),"templates")[0] for k in ks]
    eq(sd,[float(row["k"+str(k)]) for k in ks])
    eq(min(sd),float(row["best_sd_Hz_per_mrad"]))
    assert ks[np.argmin(sd)]==int(row["best_k"])

# Direct independent integration of the three-component laboratory spin and
# all eight first derivatives. No rotating-frame approximation in the ODE.
B,v,D,c,t,E,m,h=setup(k0,z0)
dm=tangent(v,c,t,E,m,h,z0)
for i,sign in enumerate((1,-1)):
    amp=np.hypot(z0,np.sqrt(2)*(z0-f))
    def ode(u,state):
        az=tau*sign*f*u
        b=np.array([B[0]*np.cos(az),B[0]*np.sin(az),B[2]])
        q=state.reshape(9,3)
        d=tau*amp*np.cross(b,q)
        p=np.arange(1,5)*az
        drive=np.stack((np.cos(p),np.sin(p)),axis=1).reshape(-1)
        d[1:]+=tau*drive[:,None]*np.cross(b,q[0])
        return d.ravel()
    start=np.zeros(27)
    start[1]=1
    ticks=t[i,1:4]
    sol=solve_ivp(ode,(0.,ticks[-1]),start,t_eval=ticks,method="DOP853",rtol=2e-11,atol=2e-14)
    assert sol.success
    for ix,time in enumerate(ticks):
        az=tau*sign*f*time
        C,S=np.cos(az),np.sin(az)
        U=np.array([[C,-S,0.],[S,C,0.],[0.,0.,1.]])
        computed=sol.y[:,ix].reshape(9,3)@U
        eq(computed[0],m[i,ix+1],atol=8e-9,rtol=1e-9)
        eq(computed[1:],dm[:,i,ix+1],atol=3e-11,rtol=1e-8)
print("129Xe validated: 5 tables, 1206 candidate fits, 144 transfer rows, laboratory Bloch ODE in both directions.")

