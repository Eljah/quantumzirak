"""Independent NumPy checks of H2 regression and randomization moments.
Run from echo-scramble with python checks/verify_tests.py.
"""
from collections import defaultdict
import csv
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

EXTRA = ('N_scan_depth12', 40, 12)
MATCH = ('N40_verification', 40, 12)


def read(path):
    with open(path, newline='') as f:
        for r in csv.DictReader(f):
            yield (r['series'],int(r['n']),int(r['d'])), int(r['id'])-1, r


FEATURES = ['spread','mixing','cost']
OUTCOMES = ['failure_pp','bit_error_pp']


def table(name):
    with open('results/path_'+name+'.csv', newline='') as f:
        return list(csv.DictReader(f))


def check(row, fields, values):
    np.testing.assert_allclose([float(row[f]) for f in fields.split()], values,
                               atol=3e-8, rtol=0, err_msg=str(row))


def validation():
    with open('results/exact_circuits.csv', newline='') as f:
        exact = {int(r['circuit'])-1:r for r in csv.DictReader(f)}
    walk = {i:r for (_,n,_),i,r in read('results/path_scores.csv') if n==16}
    assert set(exact)==set(walk)==set(range(50))
    rows = {r['quantity']:r for r in table('validation')}
    for key,field,target in [('flips','flips','exact_weight'), ('return','success','exact_return')]:
        x = np.array([float(walk[i][field]) for i in range(50)])
        y = np.array([float(exact[i][target]) for i in range(50)])
        check(rows[key],'walk exact correlation rmse max_difference',
              [x.mean(),y.mean(),np.corrcoef(x,y)[0,1],np.sqrt(np.mean((x-y)**2)),max(abs(x-y))])


def design():
    cost = {(n,d,i):float(r['cost_log2']) for (_,n,d),i,r in read('data/cost.csv')}
    assert len(cost)==950
    x = defaultdict(lambda: np.full((50,3),np.nan))
    y = defaultdict(lambda: np.full((50,2),np.nan))
    split = defaultdict(lambda: np.full((50,2),np.nan))
    for group,i,r in read('results/path_scores.csv'):
        _,n,d = group
        h = int(r['shots'])
        x[group][i] = [float(r['weight']),float(r['mixing']),cost[n,d,i]]
        y[group][i] = [100*int(r['bad'])/h,100*int(r['errors'])/(n*h)]
        split[group][i] = [float(r['weight_A']),float(r['weight_B'])]
    assert len(x)==20 and np.array_equal(x[MATCH][:,2],x[EXTRA][:,2])
    groups = sorted(set(x)-{EXTRA})
    yield ('main', groups, *(np.stack([a[g] for g in groups]) for a in (x,y,split)))
    dx = (x[EXTRA]-x[MATCH])[:,:2]
    dy = y[EXTRA]-y[MATCH]
    same = table('same40')
    assert sorted(int(r['id']) for r in same)==list(range(1,51))
    for r in same:
        i = int(r['id'])-1
        check(r,'delta_spread delta_mixing delta_failure_pp delta_bit_error_pp',
              np.r_[dx[i],dy[i]])
    yield 'paired', [('paired',40,12)], dx[None], dy[None], (split[EXTRA]-split[MATCH])[None]


def fit(x, y):
    """Exact joint randomization covariance under within-group permutation."""
    g,n,k = x.shape
    x = (x-x.mean(1,keepdims=True))/x.std(1,keepdims=True,ddof=1)
    a = np.concatenate([np.ones((g,n,1)),x],axis=2)
    assert np.all(np.linalg.matrix_rank(a)==k+1)
    # Slope operator excludes the intercept. A permutation acts on both
    # responses together. For one group its slope covariance is
    # (B B^T) tensor sampleCov(Y) since B annihilates constants.
    b = np.linalg.pinv(a)[:,1:,:]
    assert np.max(abs(b.sum(2))) < 1e-12
    beta = (b@y).mean(0)
    cov = sum(np.kron(bi@bi.T,np.cov(yi.T)) for bi,yi in zip(b,y))/g**2
    sd = np.sqrt(cov.diagonal().reshape(beta.shape))
    # HC3 via deleting one observation at a time, keeping the original
    # units and standardization. Compare the 1.96-SE intervals in Java.
    changes = []
    for j in range(n):
        keep = np.arange(n)!=j
        sub = np.linalg.pinv(a[:,keep])[:,1:,:] @ y[:,keep]
        changes.append(sub-b@y)
    hc3 = np.linalg.norm(changes,axis=(0,1))/g
    return beta, sd, b, cov, hc3


def permute(y,b,beta,sd,cov,rng,reps=19999):
    """A separate permutation sample for the joint two-sided max statistic."""
    n = y.shape[1]
    z = np.empty((reps,*beta.shape))
    for lo in range(0,reps,500):
        batch = z[lo:lo+500]
        batch.fill(0)
        for bi,yi in zip(b,y):
            order = rng.permuted(np.broadcast_to(np.arange(n),(len(batch),n)),axis=1)
            batch += bi@yi[order]
        batch /= len(y)*sd
    exact = cov/np.outer(sd.ravel(),sd.ravel())
    assert np.max(abs(np.cov(z.reshape(reps,-1).T)-exact)) < 0.06
    threshold = abs(beta/sd)
    null = abs(z)
    raw = (1+(null>=threshold).sum(0))/(1+reps)
    adjusted = (1+(null.max((1,2),keepdims=True)>=threshold).sum(0))/(1+reps)
    return raw, adjusted


def summarize(row,values):
    # Columns are circuit contributions to event counts, observed sum,
    # centered donor expectation, and three conditional reference sums.
    count,obs,donor,*expected = values.T
    h = count.sum()
    diffs = obs - np.array(expected)
    residuals = diffs - count * (diffs.sum(1)/h)[:,None]
    se = residuals.std(1,ddof=1)*np.sqrt(len(count))/h
    flat,zz,one = np.sum(expected,axis=1)/h
    check(row,'circuits with_hits hits hit_mean baseline contrast donor_null '
              'ZZ one_Pauli se_flat se_ZZ se_one',
          [len(count),np.count_nonzero(count),h,obs.sum()/h,flat,
           obs.sum()/h-flat,donor.sum()/h,zz,one,*se])


def check_p(r,raw,adjusted):
    assert int(r['draws'])>=19999 and 0<float(r['p'])<=float(r['max_p'])<=1
    for p,field in ((raw,'p'),(adjusted,'max_p')):
        q = float(r[field])
        tol = 6*np.sqrt(q*(1-q)*(1/20000+1/(1+int(r['draws']))))+0.0005
        assert abs(p-q)<tol, (r,field,p,q)


def control_scores(g,angles,edges,masks):
    """Aggregate observed hits against all possible donors under each wiring."""
    n = g[1]
    i,j = np.triu_indices(n,k=1)
    pair_masks = (1<<i)|(1<<j)
    values = np.zeros((50,50,4))
    totals = np.zeros(2)
    for r in range(50):
        errors = masks[(*g,r)]
        hits = (errors[:,None]==pair_masks).sum(0)
        assert hits.sum()==len(errors)
        match = np.isin(pair_masks,(1<<edges[r,:,0])|(1<<edges[r,:,1]))
        assert match.sum()==n//2
        for k,selected in enumerate((match,~match)):
            count = hits[selected]
            if not count.any():
                continue
            totals[k] += count.sum()
            a,b = angles[:,i[selected]],angles[:,j[selected]]
            # Orthogonalize 1 and a+b, then remove both components of a*b.
            prod,add = a*b,a+b
            centered = prod-prod.mean(1,keepdims=True)
            unit = add-add.mean(1,keepdims=True)
            unit /= np.linalg.norm(unit,axis=1,keepdims=True)
            resid = centered-(centered*unit).sum(1,keepdims=True)*unit
            # Also solve least squares directly on the observed assignment.
            x = np.column_stack((np.ones(len(count)),add[r]))
            coeff = np.linalg.lstsq(x,prod[r],rcond=None)[0]
            assert np.max(abs(resid[r]-(prod[r]-x@coeff)))<1e-10
            values[r,:,k] = np.einsum('ij,j->i',centered,count)
            values[r,:,k+2] = np.einsum('ij,j->i',resid,count)
    return values,totals


def controls(blocks):
    names = ['edge','other','edge_residual','other_residual',
             'difference','difference_residual']
    rows = table('controls')
    assert len(rows)==6 and {r['kind'] for r in rows}==set(names)
    data,counts = zip(*blocks)
    total = np.sum(counts,axis=0)
    assert np.array_equal(total,[667,701])
    m = np.stack(data)/np.tile(total,2)
    m = np.concatenate((m,m[...,::2]-m[...,1::2]),axis=3)
    observed = np.trace(m,axis1=1,axis2=2).sum(0)
    mean = m.sum((0,1,2))/50
    centered = m-m.mean(1,keepdims=True)
    centered -= centered.mean(2,keepdims=True)
    sd = np.sqrt((centered**2).sum((0,1,2))/49)
    # Use one donor permutation per group shared by all six controls.
    rng = np.random.default_rng(630729)
    samples = np.zeros((19999,6))
    for group in m:
        for start in range(0,len(samples),1000):
            batch = samples[start:start+1000]
            ix = rng.permuted(np.broadcast_to(np.arange(50),(len(batch),50)),axis=1)
            batch += group[np.arange(50),ix].sum(1)
    # The Java max statistic uses its simulated SD. Keep that scale fixed
    # to isolate resampling error. Validate both simulated SDs analytically.
    scale = np.array([float(next(r for r in rows if r['kind']==name)['mc_sd'])
                      for name in names])
    scores = abs(samples-mean)/scale
    z = abs(observed-mean)/scale
    raw = (1+(scores>=z).sum(0))/20000
    adjusted = (1+(scores.max(1,keepdims=True)>=z).sum(0))/20000
    assert np.max(abs(samples.std(0,ddof=1)/sd-1))<0.04
    for r in rows:
        k = names.index(r['kind'])
        check(r,'observed donor_null',[observed[k],mean[k]])
        assert abs(float(r['mc_sd'])/sd[k]-1)<0.04
        check_p(r,raw[k],adjusted[k])
    print('Six controls OK, exact null SD',sd,'independent max p',adjusted)


def verify_single(values):
    """Independent expected contrasts conditional on the total per circuit."""
    names = ['flat','last_Z','last_ZZ','pre_RZZ_Pauli']
    per_circuit = {(g,i):r for g,i,r in read('results/path_single_circuits.csv')}
    counts,observed,expected = [],[],[]
    for g,angles,edges,singles in values:
        for i,(a,pairs) in enumerate(zip(angles,edges)):
            partner = np.empty(len(a),dtype=int)
            u,v = pairs.T
            partner[u],partner[v] = v,u
            b = a[partner]
            hits = singles[(*g,i)]
            count = hits.sum()
            features = np.stack((a-b,a+b-(a+b).mean()),axis=1)
            obs = hits@features
            check(per_circuit.pop((g,i)),'singles sum_hit_minus_partner sum_pair_minus_baseline',
                  [count,*obs])
            # For one observed flip at i: X/Y on i, Z on i, X/Y on j,
            # and Z on j (zero). The six equiprobable Paulis precede RZZ.
            pauli = ((2-a)*(1-b) + a + a*b)/6
            weights = np.stack([np.ones_like(a),a,a*(1-b),pauli])
            weights /= weights.sum(1,keepdims=True)
            counts.append(count)
            observed.append(obs)
            expected.append(count*(weights@features))
    assert not per_circuit and len(counts)==1000 and sum(counts)==1989
    h = np.array(counts)
    obs = np.array(observed)
    pred = np.array(expected)
    n = h.sum()
    diff,pair = obs.sum(0)/n
    rows = table('single')
    assert len(rows)==4 and {r['model'] for r in rows}==set(names)
    for r in rows:
        k = names.index(r['model'])
        d,p = pred[:,k].sum(0)/n
        err = obs-pred[:,k]
        resid = err - h[:,None]*err.sum(0)/n
        sd,sp = resid.std(0,ddof=1)*np.sqrt(len(h))/n
        check(r,'events circuits_with_hits diff expected_diff se_diff pair expected_pair se_pair',
              [n,np.count_nonzero(h),diff,d,sd,pair,p,sp])
    swap, = table('single_swap')
    draws = int(swap['draws'])
    assert draws>=19999
    check(swap,'observed p',[diff,(1+int(swap['extreme']))/(1+draws)])
    # Rademacher tail bound for independent random signs on whole circuits.
    bound = 2*np.exp(-0.5*obs[:,0].sum()**2/(obs[:,0]@obs[:,0]))
    assert draws*bound < 1e-3 and int(swap['extreme'])==0
    print('One-bit check OK:',n,'events, four models; sign-test bound %.3g'%bound)


def local():
    """Compute exact local null means and variances without random draws."""
    rows = defaultdict(lambda: defaultdict(list))
    for g,i,r in read('results/path_pairs.csv'):
        rows[g][i].append(r)
    assert len(rows)==20
    groups = table('local_groups')
    assert len(groups)==21
    detail = {(r['series'],int(r['n']),int(r['d'])):r for r in groups}
    pieces = []
    blocks = []
    masks = {}
    singles = {}
    single_data = []
    with open('data/masks.csv',newline='') as f:
        for r in csv.DictReader(f):
            key = (r['group'],int(r['qubits']),int(r['depth']),int(r['circuit'])-1)
            values = [int(v,16) for v in r['xor_masks_hex'].split()]
            masks[key] = np.array([v for v in values if v.bit_count()==2],dtype=np.int64)
            singles[key] = np.array([values.count(1<<j) for j in range(key[1])])
    within_var = cross_var = 0.
    for g,rr in sorted(rows.items()):
        _,n,d = g
        m = n//2
        assert set(rr)==set(range(50))
        angles = np.full((50,n),np.nan)
        edges = np.empty((50,m,2),dtype=int)
        hits = np.empty((50,m))
        for i,records in rr.items():
            assert len(records)==m
            for t,r in enumerate(records):
                u,v = int(r['first']),int(r['second'])
                angles[i,u],angles[i,v] = float(r['sin2_first']),float(r['sin2_second'])
                edges[i,t] = u,v
                hits[i,t] = int(r['pair_hits'])
        assert np.isfinite(angles).all()
        blocks.append(control_scores(g,angles,edges,masks))
        single_data.append((g,angles,edges,singles))
        # Scores for all assignments (recipient wiring, donor angles, edge).
        s = (angles[:,edges[:,:,0]] * angles[:,edges[:,:,1]]).transpose(1,0,2)
        original = s[np.arange(50),np.arange(50)]
        count = hits.sum(1)
        sine_a, sine_b = (angles[np.arange(50)[:,None],edges[:,:,k]] for k in range(2))
        # Before RZZ, X and Y at one site can also flip its partner.
        # Sum both directions. Any common multiplicative factor cancels.
        one = (2-sine_a)*sine_b + (2-sine_b)*sine_a
        zz_avg = count*np.average(original,axis=1,weights=original)
        one_avg = count*np.average(original,axis=1,weights=one)
        within_var += np.sum(((hits-hits.mean(1,keepdims=True))**2).sum(1)
                             * original.var(1,ddof=1))
        # For a random permutation pi, T=sum_i M[i,pi(i)].
        # E[T]=sum(M)/n, Var[T]=||H M H||_F^2/(n-1), H=I-11'/n.
        matrix = np.einsum('it,ijt->ij',hits,s-s.mean(2,keepdims=True))
        values = np.column_stack((count,(hits*original).sum(1),matrix.mean(1),
                                  count*original.mean(1),zz_avg,one_avg))
        summarize(detail.pop(g),values)
        pieces.append(values)
        center = np.eye(50)-1/50
        cross_var += np.linalg.norm(center@matrix@center)**2/49
    all_values = np.vstack(pieces)
    summarize(detail.pop(('all',0,0)),all_values)
    total,obs,donor,flat,_,_ = all_values.sum(0)
    assert total==667 and not detail
    contrasts = (obs-flat)/total
    tests = {r['shuffle']:r for r in table('local')}
    for key,mean,var in [('edges',0.,within_var),('angles',donor/total,cross_var)]:
        r = tests.pop(key)
        sd = np.sqrt(var)/total
        draws = int(r['draws'])
        assert draws>=19999 and 0<=int(r['extreme'])<=draws
        check(r,'events observed center p',[total,contrasts,mean,(1+int(r['extreme']))/(1+draws)])
        assert abs(float(r['mc_mean'])-mean)<6*sd/np.sqrt(draws)
        assert abs(float(r['mc_sd'])-sd)<0.04*sd
        print(key,'exact null mean %.10f, SD %.10f; local summaries OK'%(mean,sd))
    assert not tests
    controls(blocks)
    verify_single(single_data)


def regressions():
    rng = np.random.default_rng(241216)
    details = table('groups')
    models = table('models')
    assert len(details)==118 and len(models)==10
    info = {(r['series'],int(r['n']),int(r['d']),r['feature'],r['outcome']):r
            for r in details}
    summary = {(r['design'],r['feature'],r['outcome']):r for r in models}
    for name,groups,x,y,split in design():
        beta,sd,b,cov,hc3 = fit(x,y)
        raw,adj = permute(y,b,beta,sd,cov,rng)
        for j,k in np.ndindex(beta.shape):
            key = FEATURES[j],OUTCOMES[k]
            for i,g in enumerate(groups):
                row = info.pop((*g,*key))
                xi,yi = x[i,:,j],y[i,:,k]
                check(row,'x_mean x_sd y_mean y_sd beta null_sd split_r',
                      [xi.mean(),xi.std(ddof=1),yi.mean(),yi.std(ddof=1),b[i,j]@yi,
                       np.linalg.norm(b[i,j])*yi.std(ddof=1),np.corrcoef(split[i].T)[0,1]])
            row = summary.pop((name,*key))
            mu,se = beta[j,k],sd[j,k]
            check(row,'groups beta null_sd z hc3_low hc3_high',
                  [len(groups),mu,se,mu/se,mu-1.96*hc3[j,k],mu+1.96*hc3[j,k]])
            check_p(row,raw[j,k],adj[j,k])
        print(name,'slopes (pp), null covariance, HC3, joint permutation check OK')
    assert not info and not summary


if __name__=='__main__':
    validation()
    regressions()
    local()
