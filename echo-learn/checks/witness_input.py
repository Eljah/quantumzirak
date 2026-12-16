"""First two layers only. Angles are from the same generator as the training records."""
from pathlib import Path
import csv
import numpy as np
rng=np.random.RandomState(10)
mask=rng.binomial(1,.1,306).reshape(17,18)
assert np.flatnonzero(mask[:2]).tolist()==[11,18,32]
with Path('data/gates.csv').open('w') as h:
    w=csv.writer(h,lineterminator='\n')
    w.writerow('layer,first,a,b,c,d,e,f'.split(','))
    for layer in range(2):
        for i in range(layer%2,17,2):
            w.writerow([layer,i,*(4*np.pi*rng.rand(6))])
