"""Independent aggregate checks using Python's standard library."""
import csv,math,statistics
from pathlib import Path
from math import sqrt,isclose

def load(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
def chk(x,y,tol=2e-8):
    assert isclose(float(x),float(y),abs_tol=tol,rel_tol=0), (x,y)
def key(r):
    return (int(round(float(r['p'])*10)),r['decoder'],int(r['train']))
acc={key(r):r for r in load('results/accuracy')}
for r in load('data/scores'):
    k=int(r['tenths'])
    row=acc[k,r['method'],int(r['train'])]
    mu=[float(r['mean'+str(i)]) for i in range(2)]
    m2=[float(r['m2_'+str(i)]) for i in range(2)]
    gap=100*(mu[0] if k==1 else statistics.mean(mu))
    chk(row['gap_pp'],gap)
    chk(row['conditional_pct'],float(row['bayes_pct'])-gap)
    chk(row['hit_pct'],float(r['empirical'])*100)
    if k!=1:
        chk(row['se_gap_pp'],50*sqrt(max(0,sum(v-a*a for a,v in zip(mu,m2)))/63999))
for k in range(1,6):
    assert float(acc[k,'optimal',0]['gap_pp'])==0
    if k==1:
        last=load('data/prefix')[-1]
        for m,col in [('optimal','bayes'),('erase','dephased_on_q'),('sep','sep_on_q')]:
            chk(acc[k,m,0]['conditional_pct'],100*float(last[col]))
    else:
        audit=[r for r in load('data/phase_audit') if float(r['p'])==k/10]
        chk(acc[k,'optimal',0]['hit_pct'],sum(float(r['correct']) for r in audit)/1280)
        chk(acc[k,'optimal',0]['bayes_pct'],sum(float(r['mean_max_posterior']) for r in audit)*50)
        cert=next(r for r in load('results/cut_adaptive') if r['sector_or_both']=='both' and r['p_pct']==str(10*k))
        chk(acc[k,'cut_only',0]['conditional_pct'],50+50*float(cert['certified_rate']))
for r in load('results/paired'):
    k=round(float(r['p'])*10)
    before=acc[k,r['before'],int(r['n_before'])]
    after=acc[k,r['after'],int(r['n_after'])]
    chk(r['gain_pp'],float(after['conditional_pct'])-float(before['conditional_pct']))
    if r['after']==r['before']+'_cut':assert float(r['gain_pp'])>=-1.e-10
for r in load('results/combined'):
    n=int(r['n'])
    losses=[]
    for k in range(1,5):
        m=r['rule']
        if k==1:m=m.removesuffix('_cut')
        if k==4 and m.startswith('lstm'):m='linear_cut'
        losses.append(float(acc[k,m,n]['gap_pp']))
    chk(r['rms10_pp'],math.hypot(*losses)/sqrt(10))
for r in load('results/extrapolation'):
    z=next(g for g in load('results/combined') if g['rule']==r['rule'] and g['n']==r['example_count'])
    chk(r['actual_pp'],z['rms10_pp'])
    pred=100*sqrt(float(r['c'])+float(r['A'])*(int(r['example_count'])/4000)**(-float(r['p'])))
    chk(r['forecast_pp'],pred)
for r in load('results/training'):
    k=round(float(r['p'])*10)
    base="data/lstm_%d_%s_%s_%s"%(k,r['n'],r['h'],r['seed'])
    epochs=load(base)
    assert max(epochs,key=lambda e:int(e['val_correct']))['epoch']==r['best_epoch']
    chk(r['ones'],sum(b.bit_count() for b in Path(base+'.bits').read_bytes()))
print('Verified',len(acc),'scores, paired differences, combined losses, fits and training logs.')
