"""Exploratory alignment diagnostics, after inspection of the monthly summaries."""
from collections import defaultdict
import csv, sys
from pathlib import Path
import numpy as np
from summary import audit, ranks

def rho(x,y):
    a,b=ranks(x),ranks(y)
    assert np.ptp(a)>0 and np.ptp(b)>0
    z=float(np.corrcoef(a,b)[0,1])
    return 0.0 if abs(z)<1.e-14 else z

def diagnostics(folder):
    data,visits=audit(folder)
    collected=defaultdict(list)
    fields=['rho','rho_diff','rho_H_earlier','rho_H_later']
    with (folder/'profiles.csv').open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['group','month','file_gps','channel',*fields])
        for month,files in sorted(visits.items()):
            group='April' if month=='2019-04' else 'new_O3' if month<'2021' else 'O4a'
            for start,times in sorted(files.items()):
                assert times==list(range(int(start)+64,int(start)+320,32))
                for var in ['mag8_50','mag128_512','mains59_61','mains1024_1408']:
                    if not data[times[0],'H1'][var]:
                        continue
                    x,y = np.array([[float(data[t,s][var]) for t in times] for s in ('H1','L1')])
                    stats=[rho(x,y),rho(np.diff(x),np.diff(y)),rho(x[:-1],y[1:]),rho(x[1:],y[:-1])]
                    collected[group,var].append(stats)
                    out.writerow([group,month,start,var,*[f'{v:.8f}' for v in stats]])
    with (folder/'alignment.csv').open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['group','channel','n_files','positive_rho',*['mean_'+s for s in fields]])
        for (group,k),stats in sorted(collected.items()):
            a=np.array(stats)
            out.writerow([group,k,len(a),np.count_nonzero(a[:,0]>0),*[f'{v:.8f}' for v in a.mean(0)]])

if __name__=='__main__':
    diagnostics(Path(sys.argv[1] if len(sys.argv)>1 else '.'))
