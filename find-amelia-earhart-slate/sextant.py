"""Check empirical group-to-group sensitivity by exact weighted enumeration.

For each inbound sample reuse a flight plan over all eleven observed
series and their reflected errors. Normalize per chart/forecast/ship
only after summing those weighted flights. No Gaussian resampling.
"""
import time,argparse
import numpy as np
from morning import ROOT,SHOT,FORECASTS,pathpop
from sight import which,fly,plan,summarize,Chart,FIELDS
from weems import errors


def batch(n=12,first=0):
    t0=time.monotonic()
    folder=ROOT/'enumerate'
    folder.mkdir(parents=True,exist_ok=True)
    m=Chart()
    obs=errors().mean(1)
    # Grid for changing only a zero-mean Gaussian sight law on exactly
    # the same inbound approaches and common gamma-leg draws.
    widths=np.arange(3,22,1.)
    for i in range(first,first+n):
        for k in FORECASTS:
            for j in (0,1):
                file=folder/f'{i}_{k}_{j}.npz'
                if file.exists():continue
                x,f=pathpop(73409+i*100,k,j,cache=False)
                seed=30038+i*1231+j
                rnd=np.random.default_rng(seed+17).normal(size=len(x))
                dt=plan(len(x),seed+601)
                def sums(e):
                    t,mask=which(x,e)
                    mask&=f[:,0]>=0
                    g=f[mask,0]
                    u=x[mask]
                    y=fly(u,t[mask],g,dt[mask],j,k)
                    return summarize(y,u[:,9:11],g,np.broadcast_to(e,len(x))[mask],m)[0]
                z=np.stack([sums(e) for seq in (SHOT,obs) for a in [1,-1] for e in seq*a]).reshape(2,2,11,2,-1)
                gaussian=np.stack([sums(rnd*u) for u in widths])
                tmp=file.with_suffix('.part.npz')
                np.savez(tmp,means=z,gaussian=gaussian,widths=widths)
                tmp.replace(file)
                print('seed',i,k,j,'elapsed',round(time.monotonic()-t0,1),flush=True)


def review(n=12):
    raw=[];g=[]
    for i in range(n):
        for k in FORECASTS:
            for j in (0,1):
                with np.load(ROOT/'enumerate'/f'{i}_{k}_{j}.npz') as f:
                    raw.append(f['means'])
                    g.append(f['gaussian'])
                    widths=f['widths']
    a=np.stack(raw).reshape(n,10,2,2,11,2,-1)
    sims=np.stack(g).reshape(n,10,len(widths),2,-1)
    def means(x):
        return (100*x[...,2:6]/x[...,FIELDS.index('ctr'),None]).mean((1,2))
    for i,name in enumerate(['printed','recalculated']):
        for j in [0,1,2]:
            t=a[:,:,i,:2 if j==2 else 1] if j!=1 else a[:,:,i,1:2]
            z=t.sum((2,3))
            f=means(z)
            print(name,('signed','reverse','symmetric')[j],'NW E Baker I',np.round(f.mean(0),4),
                  'south vs NW wins',int(sum(f[:,2]>f[:,0])))
            dropped=np.stack([means(z-t[:,:,:,u].sum(2)).mean(0) for u in range(11)])
            print('drop-one min/max',np.round([dropped.min(0),dropped.max(0)],3).tolist(),
                  'NW leads',sum(dropped[:,0]>dropped[:,2]),'Baker leads all',
                  sum(dropped.argmax(1)==2))
    for i,v in enumerate(widths):
        f=means(sims[:,:,i])
        print('Gaussian',v,'NW E Baker I',np.round(f.mean(0),3),
              'NW-Baker',round((f[:,0]-f[:,2]).mean(),3),'seed SD',
              round(np.std(f[:,0]-f[:,2],ddof=1),3))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--review',action='store_true')
    args=p.parse_args()
    if not args.review:batch(args.count,args.first)
    if args.first==0:review(args.count)
