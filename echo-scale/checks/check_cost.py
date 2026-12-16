"""Independent checks of adaptive Willow rules and growth fits. Run inside echo-scale."""
import csv
import itertools
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import re
import numpy as np

if not __debug__:
    raise RuntimeError('Checks require Python without -O')

N = 100_000


def read(path):
    with Path(path).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def policy():
    # Each key indexes [split, D bin, (successful standard, successful correlated, total)].
    bins = defaultdict(lambda: np.zeros((2, 5, 3), dtype=np.int64))
    changed = defaultdict(lambda: np.zeros(5, dtype=np.int64))
    seen = set()
    for row in read('data/willow_cells.csv'):
        key = row['key']
        split = ('train', 'test').index(row['split'])
        i, j = int(row['d_bin']), int(row['h_bin'])
        assert (key, split, i, j) not in seen
        seen.add((key, split, i, j))
        n, s, c, r, b = (int(row[k]) for k in
                         ('n', 'std_success', 'corr_success', 'rescued', 'spoiled'))
        assert 0 <= i < 5 and 0 <= j < 5
        assert c-s == r-b and 0 <= c-r == s-b and max(s, c) <= n
        bins[key][split, i] += (s, c, n)
        if split == 1:
            changed[key][i] += r+b
    assert len(bins) == 32
    result = {}
    for key, (fit, test) in bins.items():
        sf, cf, nf = map(int, fit.sum(axis=0))
        st, ct, nt = map(int, test.sum(axis=0))
        assert nf == nt == N
        gain = Q(cf - sf, nf)
        ranking = defaultdict(list)
        for j, (s, c, n) in enumerate(fit.tolist()):
            ranking[(c - s + 500 * gain) / (n + 500)].append(j)
        for q in (0, 10, 25, 50, 75, 100):
            n0 = 0
            probs = [None] * 5
            for score, js in sorted(ranking.items(), reverse=True):
                n1 = sum(int(fit[j, 2]) for j in js)
                if n1 == 0:
                    p = Q(int(N*q//100 > n0))
                else:
                    p = min(Q(1), max(Q(0), Q(N*q//100-n0, n1)))
                for j in js:
                    probs[j] = p
                n0 += n1
            assert n0 == N
            def dot(x):
                return sum(w * int(z) for w, z in zip(probs, x))
            assert dot(fit[:, 2]) == N*q//100
            train_mix = sf + dot(fit[:, 1] - fit[:, 0])
            if cf - train_mix <= 750:
                break
        test_mix = st + dot(test[:, 1] - test[:, 0])
        # Optional sensitivity. Conditional on selected probabilities, treat
        # each held-out row as independent, averaging over routing coins.
        mean_gap = (ct-test_mix) / N
        squares = sum((1-p)**2 * int(m) for p,m in zip(probs, changed[key]))
        se = 100 * np.sqrt(float((squares - N*mean_gap**2) / (N*(N-1))))
        result[key] = {
            'se_pp': se, 'fit': fit, 'test': test,
            'quota': q, 'probs': np.array(probs, dtype=float),
            'train_gap': float((cf - train_mix)/1000),
            'test_share': float(dot(test[:, 2])/1000),
            'standard': st/1000, 'corr': ct/1000,
            'mix': float(test_mix/1000),
            'test_gap': float((ct - test_mix)/1000),
            'goal': int(ct - test_mix <= 1000),
            'train_standard': sf/1000, 'train_corr': cf/1000,
            'train_mix': float(train_mix/1000)
        }
    return result


METHODS = ('MWPM', 'Corr', 'Mix')
AXES = ('detectors', 'cycles')
MODELS = ('power', 'exp', 'linear', 'origin')


def replay_quality(timing_path):
    # Only read saved counts and timings. Do not invoke any decoder.
    validated = policy()
    cuts = defaultdict(set)
    for r in read('data/willow_cuts.csv'):
        cuts[r['key']].add(int(r['detectors']))
    assert set(cuts) == set(validated)
    times = defaultdict(dict)
    wall = defaultdict(list)
    slots = set()
    features = defaultdict(set)
    for row in read(timing_path):
        key = row['key']
        method = row['method']
        i, j = int(row['trial']), int(row['slot'])
        assert method in METHODS and 1 <= i <= 5 and 1 <= j <= 3
        assert (key, i, j) not in slots
        slots.add((key, i, j))
        assert int(row['quota_pct']) == validated[key]['quota']
        assert int(row['mismatches']) == 0
        assert int(row['sample']) == 2048
        assert cuts[key] == {int(row['detectors'])}
        assert 0 <= int(row['corr_in_mix']) <= 2048
        assert int(row['cpu_ns']) > 0
        features[key].add((int(row['edges']), int(row['corr_in_mix']), int(row['total_clicks'])))
        assert i not in times[key, method]
        times[key, method][i] = int(row['cpu_ns']) / 2048_000
        wall[key, method].append(int(row['wall_ns']) / 2048_000)
    assert len(slots) == 480
    values = {}
    for key, v in validated.items():
        assert len(features[key]) == 1
        t, rv, ro, basis = re.fullmatch(r't([23])rv([12])_ro([1-8])_(XX|ZZ)', key).groups()
        assert int(t) == int(rv)+1
        obs = dict(stratum='t'+t+'_'+basis,
                   cycles=1+(int(rv)+1)*(2*int(ro)+1), detectors=next(iter(cuts[key])),
                   quota_pct=v['quota'], route_pct=v['test_share'],
                   MWPM_pct=v['standard'], Corr_pct=v['corr'], Mix_pct=v['mix'],
                   gap_pp=v['test_gap'], goal=v['goal'])
        for m in METHODS:
            assert len(times[key,m]) == 5
            obs[m+'_us'] = np.median(list(times[key,m].values()))
        values[key] = obs
    seen = set()
    for row in read('results/cost_policy.csv'):
        key, j = row['key'], int(row['d_bin'])
        assert (key,j) not in seen and 0<=j<5
        seen.add((key,j))
        v = validated[key]
        close(row, 'quota_pct', v['quota'])
        close(row, 'probability', v['probs'][j])
        close(row, 'series_gap_se_pp', v['se_pp'])
        for split, label in (('fit', 'train'), ('test', 'test')):
            a,b,n = v[split][j]
            close(row, label+'_n', n)
            close(row, label+'_gain', b - a)
    assert len(seen)==160
    seen = set()
    for row in read('results/cost_timing.csv'):
        key, method = row['key'], row['method']
        assert (key,method) not in seen
        seen.add((key,method))
        edges,selected,clicks = next(iter(features[key]))
        close(row, 'detectors', values[key]['detectors'])
        close(row, 'edges', edges)
        close(row, 'sample', 2048)
        close(row, 'corr_in_mix', selected)
        close(row, 'mean_clicks', clicks/2048)
        fields = ('min_us','q1_us','median_us','q3_us','max_us')
        for col, val in zip(fields, sorted(times[key,method].values())):
            close(row, col, val)
        close(row, 'wall_median_us', np.median(wall[key,method]))
    assert seen == set(times)
    return values


def fit(x, y, model, train=6, test=2):
    # SVD least squares independently of the JVM's implementation.
    log_y = model in ('exp', 'power')
    X = np.log(x) if model == 'power' else x.copy()
    Y = np.log(y) if log_y else y.copy()
    features = np.column_stack((np.ones_like(X), X)) if model != 'origin' else X[:,None]
    coeff, _, rank, _ = np.linalg.lstsq(features[:train], Y[:train], rcond=None)
    assert rank == features.shape[1]
    if not test:
        def predict(l):
            value = coeff[-1]*(np.log(l) if model=='power' else l)
            if rank==2:
                value += coeff[0]
            return np.exp(value) if log_y else value
        return (coeff[0] if rank==2 else 0.0, coeff[-1],
                predict(2*x[0])/predict(x[0]), predict(x[-1])/predict(x[-1]/2))
    predicted = features[train:train+test] @ coeff
    if log_y:
        predicted = np.exp(predicted)
    assert len(predicted) == test and np.min(predicted) > 0
    true = y[train:train+test]
    mae = np.mean(np.abs(np.log(predicted / true)))
    return (0.0 if model=='origin' else coeff[0], coeff[-1], mae, predicted)


def growth(values):
    strata = sorted({v['stratum'] for v in values.values()})
    assert len(strata) == 4
    all_models = {}
    for group, method, axis, model in itertools.product(strata, METHODS, AXES, MODELS):
        ordered = sorted((v for v in values.values() if v['stratum']==group), key=lambda r:r[axis])
        assert len(ordered) == 8
        x = np.array([v[axis] for v in ordered], dtype=float)
        y = np.array([v[method+'_us'] for v in ordered], dtype=float)
        assert np.all(np.diff(x)>0) and np.min(y)>0
        a, b, err, pred = fit(x, y, model)
        rolling = np.mean([fit(x, y, model, size, 1)[2] for size in range(4, 8)])
        full = fit(x, y, model, 8, 0)
        all_models[group, method, axis, model] = dict(intercept=a, slope=b, mae_log=err,
                                                       rolling=rolling, full=full, x=x, y=y)
    return all_models


def close(row, key, value):
    np.testing.assert_allclose(float(row[key]), value, rtol=1e-8, atol=5.2e-8,
                               err_msg=f'{row} column {key}')


def sensitivity(values):
    # Compare the timing models across trial numbers without pooling
    # measurements of the same circuit as independent experiments.
    trials = defaultdict(dict)
    for row in read('data/time_willow.csv'):
        trials[int(row['trial'])][row['key'], row['method']] = int(row['cpu_ns'])/2048000
    errors = defaultdict(list)
    for trial, times in sorted(trials.items()):
        subset = {k:{**v, **{m+'_us': times[k,m] for m in METHODS}} for k,v in values.items()}
        models = growth(subset)
        for item in itertools.product(METHODS, AXES, MODELS):
            scores = [v['mae_log'] for k,v in models.items() if k[1:] == item]
            errors[item].append(np.mean(scores))
    for (method, axis, model), vals in errors.items():
        if axis != 'detectors' or model not in ('power','exp'):
            continue
        print(method, model, 'MAE log, individual trial range: %.7f to %.7f' % (min(vals), max(vals)))


    return errors


def validate_tables(values, models, errors):
    seen = set()
    for row in read('results/cost_predict.csv'):
        key = tuple(row[k] for k in ('stratum', 'method', 'axis', 'model'))
        entry = models[key]
        actual = values[row['key']]
        assert key[0] == actual['stratum']
        n = int(row['train_n'])
        x = actual[key[2]]
        j, = np.flatnonzero(entry['x']==x)
        assert 4 <= n <= 7 and (j==n or (n==6 and j==7))
        marker = key,n,j
        assert marker not in seen
        seen.add(marker)
        close(row, 'x', x)
        close(row, 'measured_us', entry['y'][j])
        pred = fit(entry['x'],entry['y'],key[3],n,j-n+1)[3][-1]
        close(row, 'predicted_us', pred)
        close(row, 'absolute_log_error', abs(np.log(pred / entry['y'][j])))
    assert len(seen)==480
    seen = set()
    for row in read('results/cost_full.csv'):
        key = tuple(row[k] for k in ('stratum','method','axis','model'))
        assert key not in seen
        seen.add(key)
        fields = ('intercept', 'slope', 'factor_doubling_min', 'factor_doubling_halfmax')
        for f,z in zip(fields,models[key]['full']):
            close(row, f, z)
        close(row, 'rolling_mae_log', models[key]['rolling'])
    assert seen == set(models)
    seen = set()
    for row in read('results/cost_summary.csv'):
        key = tuple(row[k] for k in ('method','axis','model'))
        assert key not in seen
        seen.add(key)
        group = [v for k,v in models.items() if k[1:]==key]
        mae = np.mean([v['mae_log'] for v in group])
        close(row, 'strata', 4)
        close(row, 'mae_log', mae)
        close(row, 'error_factor', np.exp(mae))
        close(row, 'rolling_mae_log', np.mean([v['rolling'] for v in group]))
        close(row, 'mean_full_slope', np.mean([v['full'][1] for v in group]))
        close(row, 'min_repeat_mae', min(errors[key]))
        close(row, 'max_repeat_mae', max(errors[key]))
    assert seen == set(errors)
    print('Checked 480 out-of-sample predictions, 96 full fits and 24 summaries.')


def main():
    values = replay_quality('data/time_willow.csv')
    seen = set()
    for row in read('results/cost_quality.csv'):
        key = row['key']
        assert key not in seen
        seen.add(key)
        for field, wanted in values[key].items():
            if field == 'stratum':
                assert row[field] == wanted
            else:
                close(row, field, wanted)
    assert seen == set(values)
    for key,v in policy().items():
        if not v['goal']:
            print(key, 'gap %.8f pp, approximate conditional SE %.8f pp assuming independent shots'
                   % (v['test_gap'], v['se_pp']))
    print('Mix quality and 96 CPU medians checked for', len(seen), 'circuits.')
    models = growth(values)
    seen = set()
    for row in read('results/cost_models.csv'):
        key = tuple(row[k] for k in ('stratum', 'method', 'axis', 'model'))
        assert key not in seen
        seen.add(key)
        assert (int(row['train_n']), int(row['test_n'])) == (6, 2)
        for field in ('intercept', 'slope', 'mae_log'):
            close(row, field, models[key][field])
    assert seen == set(models)
    print('SVD regression checks passed for', len(models), 'model fits.')
    for method in METHODS:
        print(method, 'mean absolute log errors by detector count:')
        for model in MODELS:
            entries = [v for k,v in models.items() if k[1:] == (method, 'detectors', model)]
            print(model, '6 to last two: %.8f' % np.mean([v['mae_log'] for v in entries]),
                  'rolling: %.8f' % np.mean([v['rolling'] for v in entries]))

    validate_tables(values, models, sensitivity(values))


if __name__ == '__main__':
    main()
