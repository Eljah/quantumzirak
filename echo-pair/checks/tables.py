"""Cross-check reported means, sign, sample splits and monitor matching, no network."""
from pathlib import Path
import csv
import numpy as np
from scipy.stats import spearmanr,t,rankdata

def rows(file):
    with open(file) as f: return list(csv.DictReader(f))

def match(result,number):
    np.testing.assert_allclose(float(result),number,rtol=0,atol=1e-12)

blocks=rows('data/blocks.csv')
april=rows('data/april_blocks.csv')
assert len({b['file_gps'] for b in blocks})==30
assert len({b['gps'] for b in blocks+april})==len(blocks)+909
assert sum(int(r['used']) for r in rows('data/quality.csv'))==len(blocks)
assert all(int(r['hits'])==0 for r in rows('data/catalogs.csv'))
source={r['gps']:r['start_utc'][:10] for r in rows('data/files.csv')}
assert len(set(source.values()))==30
for r in rows('results/groups.csv')+rows('results/dates.csv')+rows('results/omit.csv'):
    def includes(b):
        m=r['name']
        return {'primary':True,'control':b['run']!='O3a','run':b['run']==m,'month':b['month']==m,
                'date':source[b['file_gps']]==m,'omit':b['month']!=m}[r['group']]
    group=[b for b in blocks if includes(b)]
    assert int(r['blocks'])==len(group) and int(r['seconds'])==30*len(group)
    for key in 'lag zero reverse narrow low high cw'.split():
        match(r[key],np.mean([float(b[key]) for b in group]))
    files={b['file_gps'] for b in group}
    assert len(files)==int(r['days'])
    if len(files)>1:
        leave=[np.mean([float(b['lag']) for b in group if b['file_gps']!=f]) for f in sorted(files)]
        se=np.std(leave)*np.sqrt(len(files)-1)
        match(r['day_jackknife_se'],se)
        if r['name']=='all':
            print('Days interval (approx.)',t.interval(.95,len(files)-1,loc=float(r['lag']),scale=se))
for r in rows('results/tests.csv'):
    assert int(r['draws'])==99999 and len(blocks)==int(r['blocks'])
    match(r['p'],(int(r['hits'])+1)/100000)
    key=r['statistic'].split('_minus_')
    match(r['observed'],np.mean([float(b['lag'])-(float(b[key[1]]) if len(key)>1 else 0) for b in blocks]))
if Path('timing/duotone.csv').exists():
    daily={r['name']:int(r['blocks']) for r in rows('results/dates.csv')}
    assert daily=={r['label']:int(r['blocks']) for r in rows('timing/duotone.csv') if r['group']=='date'}
d={(r['gps'],r['site']):r for r in rows('environment/monitor.csv')}
records=rows('results/monitor_files.csv')
for r in records:
    points=[b for b in blocks+april if b['file_gps']==r['file_gps'] and
            all(d.get((b['gps'],s),{}).get(r['channel']) for s in ['H1','L1'])]
    assert len(points)==int(r['blocks'])>=4
    y=[float(b['lag']) for b in points]
    match(r['subset_lag'],np.mean(y))
    levels=[]
    for site,k in [('H1','rho_h'),('L1','rho_l')]:
        x=[float(d[b['gps'],site][r['channel']]) for b in points]
        match(r[k],spearmanr(x,y).statistic)
        levels.append(rankdata(x))
    match(r['joint'],spearmanr(y,levels[0]+levels[1]).statistic)
    match(r['h_l'],spearmanr(*levels).statistic)
for r in rows('results/monitors.csv'):
    sub=[s for s in records if (r['group'],r['channel'])==(s['group'],s['channel'])]
    assert len(sub)==int(r['files'])
    n=[int(s['blocks']) for s in sub]
    assert sum(n)==int(r['blocks'])
    for k in ('rho_h','rho_l','joint','h_l'): match(r['mean_'+k],np.mean([float(s[k]) for s in sub]))
    match(r['subset_lag'],np.average([float(s['subset_lag']) for s in sub],weights=n))
print('OK',len(blocks),'new blocks,',len(april),'separate April blocks,',len(records),'monitor comparisons')
