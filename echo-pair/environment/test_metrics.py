"""Deterministic checks of the auxiliary signal units and the rank convention."""
import numpy as np
from measure import band
from summary import ranks
np.testing.assert_array_equal(ranks([3,3,1,5]),[2.5,2.5,1.,4.])
for fs in [1024,4096,8192]:
    x = np.arange(30*fs)/fs
    sig = (10+7*np.sin(2*np.pi*60*x)+3*np.sin(2*np.pi*25*x))[None,:]
    b = band(sig,fs,[('mains59_61',59,61),('mag8_50',8,50)])
    np.testing.assert_allclose(b['mains_peak_hz'],60.)
    np.testing.assert_allclose(b['mains59_61'],49/2,rtol=1e-9)
    np.testing.assert_allclose(b['mag8_50'],9/2,rtol=1e-9)
    if fs>1024:
        sig = (9*np.sin(2*np.pi*240*x)+4*np.cos(2*np.pi*280*x))[None,:]
        b = band(sig,fs,[('mag128_512',128,512)])
        np.testing.assert_allclose(b['mag128_512'],8.,rtol=1e-9)
    if fs>4096:
        sig = (5*np.cos(2*np.pi*1200*x))[None,:]
        b = band(sig,fs,[('mains1024_1408',1024,1408)])
        np.testing.assert_allclose(b['mains1024_1408'],12.5,rtol=1e-9)
print('OK')
