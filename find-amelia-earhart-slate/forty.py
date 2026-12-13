"""Test the actual forty ranked 10 NM squares in Olive R284."""
from pathlib import Path
import argparse
import csv,time
import numpy as np
from repeat import src,ROOT
from sample import Archive,by_group
from replay import STATS,evaluate
from windage import offset
from sea import ROT
from compare import save

CACHE=ROOT/'forty'
DELAYS=(0,.5,1.,2.,4.)
RATES=(0,1,3)
CASES=[(d,r) for d in DELAYS for r in RATES]


def table40():
    rows=list(csv.DictReader(src('where_consolidated.csv').open()))
    data=np.array([[float(r[k])+5 for k in ('along_from','across_from')] for r in rows])
    weights=np.array([float(r['share']) for r in rows])
    assert len(data)==40
    return data,weights


def positions(center,n=20):
    u=10*((np.arange(n)+.5)/n-.5)
    return center+np.stack(np.meshgrid(u,u),axis=-1).reshape(-1,2)@ROT


def sample(z,xy,hours=393,radius=90):
    union=np.unique(np.concatenate([z.select(c,radius,hours) for c in xy]))
    local=np.linalg.norm(z.xyz[union][None,:,:]-xy[:,None,:],axis=-1)<=radius
    return union,local


def perform(n=20,full=True):
    t=time.perf_counter()
    sb,w=table40()
    xy=sb@ROT
    z=Archive()
    ix,local=sample(z,xy)
    ids=z.ids[ix]; yrs=z.year[ix]
    paths=z.paths(ix)
    print(len(ix),'starts,',len(np.unique(ids)),'IDs,',len(np.unique(yrs)),'years',flush=True)
    CACHE.mkdir(exist_ok=True,parents=True)
    np.savez(CACHE/'sample.npz',ix=ix,ids=ids,yrs=yrs,local=local,sb=sb)
    for j,center in enumerate(xy):
        print('rank',j+1,'s,b',*sb[j],int(local[j].sum()),'at',round(time.perf_counter()-t,1),'s',flush=True)
        g=positions(center,n)
        path=CACHE/f'rank{j+1}_n{n}.npz'
        if not path.exists():
            a=[]
            edge=[]
            for delay,rate in (CASES if full else [(0,0)]):
                p,m=offset(paths,center,.01*rate,delay=delay)
                a.append(evaluate(p,g,delay=delay))
                edge.append(m)
            if full:
                np.savez_compressed(path,data=np.array(a).astype(np.float32),edge=edge)
            else:
                print('quick, % by 24h 48h 7d all',np.round(by_group(a[0],ids).mean(0)[[1,3,5,9]]*100,2))
    print('runtime s',round(time.perf_counter()-t,1))


def summarize(n=20):
    m=np.load(CACHE/'sample.npz')
    ids=m['ids']; yrs=m['yrs']
    sb,w=table40()
    assert np.array_equal(m['sb'],sb)
    rows=[]
    for j,(s,b) in enumerate(sb):
        with np.load(CACHE/f'rank{j+1}_n{n}.npz') as a:
            x=np.swapaxes(a['data'],0,1)
            for use_local in [False,True]:
                u=m['local'][j] if use_local else np.ones_like(ids,bool)
                vals=by_group(x[u],ids[u])
                means=vals.mean(0)
                for i,(d,r) in enumerate(CASES):
                    rows.append(dict(rank=j+1,s=s,b=b,original=w[j],local=int(use_local),
                                starts=int(u.sum()),buoys=len(vals),years=len(np.unique(yrs[u])),
                                delay=d,wind=r,paired_edge_percent=a['edge'][i],
                                **dict(zip(STATS,100*means[i]))))
    save(rows,f'forty_n{n}.csv')
    print('rank s b local IDs, paired 24h /48h /7d /all % at 0 delay no wind, then 24h/48h paired ranges, local 24h range')
    for j in range(40):
        a=[r for r in rows if r['rank']==j+1 and not r['local']]
        q=[r for r in rows if r['rank']==j+1 and r['local']]
        def span(a,k):
            y=[r[k] for r in a]
            return '%.1f-%.1f'%(min(y),max(y))
        print(j+1,*sb[j],q[0]['buoys'],*(round(a[0][k],2) for k in ('24h','48h','7d','union')),
              span(a,'24h'),span(a,'48h'),span(q,'24h'))
    print('largest % clamped at edge',max(r['paired_edge_percent'] for r in rows))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--grid',type=int,default=20)
    p.add_argument('--quick',action='store_true')
    cfg=p.parse_args()
    perform(cfg.grid,not cfg.quick)
    if not cfg.quick:summarize(cfg.grid)
