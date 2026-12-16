"""Check the Java output with a second computation from imported points. No network."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import entr

if not __debug__: raise ValueError('Checks disabled')
z=np.loadtxt('data/archive_zhu.csv',skiprows=1,delimiter=',').reshape(4,11,-1)
l=np.loadtxt('data/archive_local.csv',skiprows=1,delimiter=',')
mi=z[:,:,2]+z[:,:,4]
high=z[:,:,3]+z[:,:,5]
low=np.abs(z[:,:,3]-z[:,:,5])
assert np.all(low[1] <= l[:,4]) and np.all(l[:,4]<=high[1])
assert np.max(abs(mi[1]-l[:,3]))<3e-6
# Derive the finite-sample extremum by projecting a unit vector away from the constant mode.
a=np.eye(5)-np.ones((5,5))/5
weight=np.linalg.norm(a[0])*np.sqrt(4)
floors=np.maximum(mi-2e-4-weight*(high+2e-4),0.)
profile=np.loadtxt('results/archive_profile.csv',skiprows=1,delimiter=',').reshape(11,4,-1)
np.testing.assert_allclose(profile[:,:,4],mi.T,atol=1e-7)
np.testing.assert_allclose(profile[:,:,8],floors.T,atol=1e-8)
b=np.loadtxt('results/archive_bounds.csv',skiprows=1,delimiter=',',usecols=(2,3,4,5,6,7)).reshape(11,4,-1)
pop=np.maximum(mi[3]-2e-4-np.linalg.norm(a[0])*np.sqrt(5)*(high[3]+2e-4),0.)
levels=np.array([mi[3],floors[3],pop,np.maximum(0,floors[3]-.1)]).T
np.testing.assert_allclose(b[:,:,0],levels,atol=1e-8)
np.testing.assert_allclose(b[:,:,1],1-levels,atol=1e-8)
np.testing.assert_allclose(b[:,:,2],np.maximum(0,levels-1),atol=1e-8)
np.testing.assert_allclose(np.log2(b[:,:,3])+2,levels,atol=5e-8)
np.testing.assert_allclose(2-b[:,:,4],levels,atol=1e-8)
for i,p in zip(levels.flat,b[:,:,5].flat):
    target=1 if i<=1 else brentq(lambda x: (entr(x)+entr(1-x))/np.log(2)-(i-1),.5,1)
    assert abs(target-p)<1e-8
# For an ideal four-record state, losing any record destroys the off-diagonal block.
for gamma in [0.,.2,.5,.9,1.]:
    rho=np.zeros((32,32));rho[0,0]=rho[-1,-1]=.5;rho[-1,0]=rho[0,-1]=gamma*.5
    sf3=np.trace(rho.reshape(16,2,16,2),axis1=1,axis2=3)
    assert np.count_nonzero(sf3)==2
    # Exact Bell overlap after coherent decoding for this particular family.
    overlap=(rho[0,0]+rho[-1,-1]+rho[0,-1]+rho[-1,0])/2
    entropy=np.sum(entr(np.linalg.eigvalsh(rho)))/np.log(2)
    assert overlap>=2**(-entropy)-1e-12
print('max discrepancy between figures',np.max(abs(mi[1]-l[:,3])))
print('m=4 at pi/2',b[5]);print('OK')
