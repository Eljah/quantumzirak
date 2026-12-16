"""Independent d=5, k=3 recount from raw Willow data for DIAGONAL-PLAN.md.

Run python checks/direction_verify.py PATH_TO_RAW. Use --raw-only to skip Java output.
Requires NumPy, scipy, stim and pyarrow.
"""
import argparse
import csv
import os
from pathlib import Path

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
import pyarrow.parquet as pq
from scipy import stats
import stim

PATCHES = ('q4_7', 'q6_5', 'q6_9', 'q8_7')


def groups(circuit):
    coords = circuit.get_detector_coordinates()
    xyz = np.array([coords[i][:3] for i in range(circuit.num_detectors)])
    assert xyz.shape == (6000,3)
    assert np.all(xyz[:12, 2] == 0) and np.all(xyz[-12:, 2] == 250)
    inner = xyz[12:-12].reshape(249,24,3)
    assert np.all(inner[:,:,2] == np.arange(1,250)[:,None])
    xy = inner[0,:,:2]
    assert np.all(inner[:,:,:2] == xy)
    index = {tuple(point):i for i,point in enumerate(xy)}
    assert len(index) == 24
    assert set(index).issubset(set(map(tuple,circuit.get_final_qubit_coordinates().values())))
    # Only a positive first displacement. Each unordered pair appears once.
    return [[(i,index[x+3,y+dy]) for (x,y),i in index.items() if (x+3,y+dy) in index]
            for dy in (-3,3)]


def recount(folder, patch, basis):
    stem = folder / f'd5_at_{patch}__{basis}__r250'
    along, across = groups(stim.Circuit.from_file(stem.with_suffix('.stim')))
    assert along and across
    tab = pq.ParquetFile(stem.with_suffix('.parquet'))
    current = 0
    sums = np.zeros((24,24),dtype=np.int64)
    for batch in tab.iter_batches(batch_size=500, use_threads=False):
        assert batch.num_rows % 2 == 0
        assert np.array_equal(batch.column('shot').to_numpy(), np.arange(current,current+batch.num_rows))
        current += batch.num_rows
        for name,val in [('basis',basis),('distance',5),('orientation',patch),('rounds',250)]:
            assert np.all(batch.column(name).to_numpy(zero_copy_only=False)==val)
        a = batch.column('detectors')
        assert a.null_count==0 and np.all(np.diff(a.offsets.to_numpy())==6000)
        bits = a.flatten()
        assert bits.null_count == 0
        data = bits.to_numpy(zero_copy_only=False).reshape(batch.num_rows,6000)
        inner = np.array(data[:,12:-12], dtype=np.float32, order='C').reshape(batch.num_rows,249,24)
        contrast = np.diff(inner[::2] - inner[1::2],axis=1).reshape(-1,24)
        # Gram entries are exact in float32 since each integer product is <=4 in magnitude.
        assert contrast.shape[0]*4 < 2**24
        sums += (contrast.T @ contrast).astype(np.int64)
    assert current==50000
    rates = [1e6 * sum(sums[i,j] for i,j in pairs) / (4*(current//2)*248*len(pairs))
             for pairs in (along,across)]
    return (len(along),len(across),*rates,rates[0]-rates[1])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('folder',type=Path)
    parser.add_argument('--raw-only',action='store_true')
    args = parser.parse_args()
    data = {}
    for patch in PATCHES:
        for basis in 'XZ':
            data[patch,basis] = recount(args.folder,patch,basis)
            print(patch,basis,*data[patch,basis],flush=True)
    deltas = np.array([np.mean([data[p,b][-1] for b in 'XZ']) for p in PATCHES])
    mean = np.mean(deltas)
    ci = stats.t.interval(.95,df=3,loc=mean,scale=stats.sem(deltas))
    print('Patch contrasts in ppm',*deltas,flush=True)
    print('Equal patch mean and 95% interval',mean,*ci,flush=True)
    if args.raw_only:
        return
    with open('results/direction.csv',encoding='utf8') as fh:
        for row in csv.DictReader(fh):
            if int(row['d'])!=5 or int(row['k'])!=3:
                continue
            assert int(row['rounds'])==250
            key = row['patch'],row['basis']
            vals = data.pop(key)
            for i,name in enumerate(['n_sum','n_diff','along_ppm','across_ppm','delta_ppm']):
                assert abs(float(row[name])-vals[i])<1e-7, (key,name,row[name],vals[i])
    assert not data
    print('Verified 8 d=5 comparisons at k=3.')


if __name__=='__main__':
    main()
