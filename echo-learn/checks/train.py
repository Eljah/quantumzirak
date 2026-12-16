"""Independent LSTM test with a disjoint stopping sample. Run from echo-learn."""
import argparse, copy, csv, time
from pathlib import Path
import numpy as np
import torch
from torch import nn

parser=argparse.ArgumentParser()
parser.add_argument('base',type=Path)
parser.add_argument('n',type=int)
parser.add_argument('h',type=int)
parser.add_argument('seed',type=int)
parser.add_argument('threads',type=int)
parser.add_argument('epochs',type=int)
parser.add_argument('--rate',type=int,default=1)
parser.add_argument('--batch',type=int,default=512)
parser.add_argument('--patience',type=int,default=5)
parser.add_argument('--drop',type=float,default=0.)
parser.add_argument('--fp32',action='store_true')
a=parser.parse_args()
start=time.time()
torch.manual_seed(a.seed)
torch.set_num_threads(a.threads)
rng=np.random.default_rng(a.seed)
rate=a.rate/10.
mask=np.random.RandomState(10).binomial(1,rate,306)
locations=torch.tensor(np.flatnonzero(mask))
shifts=torch.arange(len(locations))%64
which=torch.arange(len(locations))//64
def inputs(ix):
    flat=torch.zeros((len(ix),306))
    flat[:,locations]=((((ix[:,None] if ix.ndim==1 else ix[:,which])>>shifts)&1)*2-1).float()
    return flat.reshape(-1,17,18).transpose(0,1).contiguous()
def draw(probs,n,r):
    return np.searchsorted(probs.cumsum(),r.random(n))
def balanced(x):
    return (torch.tensor(np.concatenate(x).astype('int64')),
            torch.tensor(np.repeat(np.arange(2),len(x[0])),dtype=torch.float))
v=16000
if a.rate==1:
    p0,p1=[np.fromfile(a.base/f'q{q}.bin','<f8') for q in (9,10)]
    assert abs(p0.sum()-1)<1e-10 and abs(p1.sum()-1)<1e-10
    train=balanced([draw(p,a.n//2,np.random.default_rng(a.seed+500*j)) for j,p in enumerate((p0,p1))])
    val=balanced([draw(p,v//2,np.random.default_rng(a.seed+999+j)) for j,p in enumerate((p0,p1))])
else:
    records=[np.fromfile(a.base/f's{q}.bin','<u8').reshape(-1,(len(locations)+63)//64) for q in (9,10)]
    assert all(len(s)>=(a.n+v)//2 for s in records)
    train=balanced([s[:a.n//2] for s in records])
    val=balanced([s[-v//2:] for s in records])

class Decode(nn.Module):
    def __init__(self):
        super().__init__()
        self.rnn=nn.LSTM(18,a.h)
        self.out=nn.Linear(a.h,1)
        with torch.no_grad():
            self.rnn.bias_ih_l0.zero_()
            self.rnn.bias_hh_l0.zero_()
            self.rnn.bias_ih_l0[a.h:2*a.h].fill_(1)
    def forward(self,x):
        if self.training and a.drop:
            x=x*nn.functional.dropout(torch.ones_like(x[0]),a.drop)
        return self.out(self.rnn(x)[0][-1]).flatten().float()
net=Decode()
opt=torch.optim.Adam(net.parameters(),lr=.001)
bce=nn.BCEWithLogitsLoss()
bs=a.batch
def score(ix):
    net.eval()
    with torch.no_grad(), torch.autocast('cpu',dtype=torch.bfloat16,enabled=not a.fp32):
        return torch.cat([net(inputs(z)) for z in ix.split(bs)]).numpy()
name=f'lstm_{a.rate}_{a.n}_{a.h}_{a.seed}'
print(name, 'start', time.time()-start,flush=True)
best=-1
path=Path('data')/name
with path.with_suffix('.csv').open('w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('tenths,n,h,seed,threads,max_epochs,batch,drop,bf16,epoch,bce,val_correct,val_size'.split(','))
    for ep in range(1,a.epochs+1):
        net.train()
        total=0.
        for ix in torch.randperm(a.n).split(bs):
            x,y=inputs(train[0][ix]), train[1][ix]
            opt.zero_grad(set_to_none=True)
            with torch.autocast('cpu',dtype=torch.bfloat16,enabled=not a.fp32):
                loss=bce(net(x),y)
            loss.backward()
            opt.step()
            total+=loss.item()*len(ix)
        ok=int(((score(val[0])>=0)==val[1].numpy()).sum())
        w.writerow([a.rate,a.n,a.h,a.seed,a.threads,a.epochs,bs,a.drop,int(not a.fp32),ep,total/a.n,ok,v])
        f.flush()
        print(ep, round(total/a.n,6),ok/v,round(time.time()-start,2),flush=True)
        if ok>best:
            best,epoch,params=ok,ep,copy.deepcopy(net.state_dict())
            torch.save(params,a.base/(name+'.pt'))
        if ep-epoch>=a.patience: break

net.load_state_dict(params)
if a.rate==1:
    support=np.flatnonzero((p0+p1)>0)
    predicted=np.zeros(len(p0),bool)
    predicted[support]=score(torch.tensor(support))>=0
    np.packbits(predicted,bitorder='little').tofile(path.with_suffix('.bits'))
    acc=.5*np.where(predicted,p1,p0).sum()
    print('Best',epoch,'Exact accuracy',acc,'Regret',.5*np.maximum(p0,p1).sum()-acc,'seconds',time.time()-start,flush=True)
else:
    with open(a.base/'eval.csv') as source:
        arr=[int(r['record']) for r in csv.DictReader(source)]
    words=np.array([[(x>>(64*j))%(2**64) for j in range((len(locations)+63)//64)] for x in arr],dtype='<u8')
    yhat=score(torch.tensor(words.view('<i8')))>=0
    np.packbits(yhat,bitorder='little').tofile(path.with_suffix('.bits'))
    print('Best',epoch,'seconds',time.time()-start,flush=True)
