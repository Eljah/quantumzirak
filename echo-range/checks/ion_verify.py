"""Independent exact endpoint distributions and sign-flip bounds from the stored inputs."""
import csv, itertools, math
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.special import logsumexp

ROOT=Path(__file__).resolve().parents[1]
def load(key,data=False):
    with (ROOT/('data' if data else 'results')/f'ion_{key}.csv').open() as f:
        return list(csv.DictReader(f))

def endpoint():
    samples=[]
    for r in load('masks', True):
        b=np.zeros(int(r['shots']),dtype=int)
        for term in r['nonzero_shot_mask'].split():
            t,a=map(int,term.split(':'));b[t]=a
        X=(b[:,None]>>np.arange(int(r['spectators'])))&1
        assert (X.sum(0)==np.fromstring(r['archive_errors'],sep=' ',dtype=int)).all()
        keys=['zero'] if int(r['rounds'])==0 else ['positive',r['machine'],r['machine']+'_'+r['date']]
        samples.append((keys,X))
    for r in load('terminal'):
        step=int(r['lag']); off=int(r['offset'])
        both=0; diff=0; ns=0
        hist=np.zeros(6,dtype=int)
        for keys,X in samples:
            if r['group'] not in keys:continue
            M=2*step*((len(X)-off)//(2*step))
            ns+=M
            x=X[off:off+M]
            d=np.diff(x.reshape(-1,2,step,x.shape[-1]),axis=1).reshape(-1,x.shape[-1])
            both+=np.triu(x.T@x,1).sum()
            diff+=np.triu(d.T@d,1).sum()
            hist+=np.bincount((d*d).sum(-1),minlength=6)
        assert (ns,both,both-diff)==tuple(int(r[k]) for k in ('shots','same','cross'))
        p=[1.];pos=0
        for h,n in enumerate(hist[2:],start=2):
            assert n==int(r[f'discord{h}'])
            d=[math.comb(j,2)+math.comb(h-j,2)-j*(h-j) for j in range(h+1)]
            a=np.bincount(np.array(d)-min(d),weights=[math.comb(h,j)/2**h for j in range(h+1)])
            for _ in range(n):p=np.convolve(p,a)
            pos+=n*min(d)
        assert abs(sum(p[diff-pos:])-float(r['p_exact']))<1e-10

def rounds():
    grp=defaultdict(list)
    for r in load('blocks',True):
        grp[r['machine']+'_'+r['date'],r['step']].append(r)
    assert len(grp)==24 and sum(len(v)*50 for (k,s),v in grp.items() if s=='1')==82800
    assert sum(int(v['trials']) for (k,s),rs in grp.items() if s=='1' for v in rs)==219400000
    assert len(load('rounds'))==48
    for r in load('rounds')+load('coarse'):
        ed=r['measure']=='edge'; mult=int(r.get('rows_per_block',50))//50
        rows=grp[r['series'],r['step']]
        width=int(rows[0]['n'])
        key='w_gradient' if ed else 'w_level'
        scores=np.array([np.fromstring(a[key],dtype=int,sep=' ') for a in rows])
        assert scores.sum()==int(r['score'])
        if 'ppm' in r:
            den=sum(int(a['edges'] if ed else a['trials']) for a in rows)*(2 if ed else 1)
            assert abs(scores.sum()*1e6/den-float(r['ppm']))<1e-8
            assert int(r['same'])==int(r['joint11'])-int(r['shift11'])
            assert int(r['same'])-int(r['cross'])==int(r['score'])
            if r['kind']=='flip':
                sel=lambda a: all(a[k]==r[k] for k in ['series','step','measure'])
                pp=[int(a['score']) for a in load('pairs') if sel(a)]
                assert (pp==scores.sum(0)).all()
                for h in load('parity'):
                    if sel(h):
                        selected=[a['parity']==h['target_parity'] for a in rows]
                        assert scores[selected].sum()==int(h['score'])
        signs=np.array(list(itertools.product([-1,1],repeat=width)))
        i,j=np.triu_indices(width,k=1)
        g=scores.reshape(-1,mult,scores.shape[-1]).sum(1)@(signs[:,i]*signs[:,j]).T
        assert abs(g.var(1).sum()-int(r['null_variance']))<1e-5
        x=float(r['lambda'])
        tail=math.exp(sum(logsumexp(x*g,axis=1)-width*math.log(2))-x*int(r['score']))
        assert math.isclose(tail,float(r['p_upper']),rel_tol=1e-8)
        assert math.isclose(min(1,48*tail),float(r['p_upper_48']),rel_tol=1e-8)
endpoint()
rounds()
print('Quantinuum: terminal exact tails, 48 trajectory comparisons, pair and parity tables, 20 coarsening scenarios verified.')
