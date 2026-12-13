"""Spatiotemporal opportunity grids for model-specific hypothetical releases.

Each output layer stores one average over paths for every origin at a
half-hour release knot. Keep the same paired archive as in forty.py.
"""
from pathlib import Path
import argparse,time
import numpy as np
from sea import ROT,END
from replay import records,ship_dist,flight_hits
from sample import Archive,weights
from forty import table40,sample,positions
from windage import offset

AREA=(-130,150,-60,60) # half-open s and b, 337 and 067
RATE=(0,1,3)
DELAYS=np.arange(0.,7.01,.5)
TESTS=('24h','48h','7d','end','24h_3','24h_10','48h_3','48h_10','48h_nights')
ROOT=Path('sources/exposure')


def file(s,b,n):
    return ROOT/f's{s}_b{b}_n{n}.npz'


def centres(only=False):
    sb,_=table40()
    lead=[tuple(map(int,x)) for x in sb]
    if only:return lead
    a,c,l,h=AREA
    return lead+[(s,b) for s in range(a+5,c,10) for b in range(l+5,h,10)
                  if (s,b) not in lead]


def summary(paths,grid,delay,wt,batch=240):
    r=records(delay)
    out=np.zeros((len(TESTS),len(grid)))
    for lo in range(0,len(paths),batch):
        v=paths[lo:lo+batch]
        w=wt[lo:lo+batch]
        d=ship_dist(v,grid,r)
        d24=d[:,0,:2].min(1)
        d48=d[:,0,:4].min(1)
        d7=d[:,0,:6].min(1)
        d16=d[:,0].min(1)
        a=flight_hits(v,grid,delay)
        hits=[d24<=49,d48<=49,d7<=49,(d16<=49)|a,d24<=9,d24<=100,
              d48<=9,d48<=100,d[:,:,:4].min((1,2))<=49]
        for j,h in enumerate(hits):out[j]+=np.einsum('i,ij->j',w,h)
    assert np.all(np.diff(out[:4],axis=0)>-1e-7) and out.max()<=1+1e-7
    return out


def generate(n=10,limit=None,only=False):
    ROOT.mkdir(exist_ok=True,parents=True)
    z=Archive()
    ix,_=sample(z,table40()[0]@ROT)
    p=z.paths(ix)
    wt=weights(z.ids[ix])
    assert len(ix)==1195 and len(np.unique(z.ids[ix]))==35
    started=time.perf_counter()
    targets=centres(only)[:limit]
    for j,(s,b) in enumerate(targets):
        path=file(s,b,n)
        if path.exists():continue
        center=np.array([s,b])@ROT
        g=positions(center,n)
        a=np.zeros((len(RATE),len(DELAYS),len(TESTS),n,n),np.float32)
        edge=np.zeros(a.shape[:2])
        for ir,rate in enumerate(RATE):
            for it,d in enumerate(DELAYS):
                paths,m=offset(p,center,.01*rate,delay=d)
                a[ir,it]=summary(paths,g,d,wt).reshape(len(TESTS),n,n)
                edge[ir,it]=m
        temp=path.with_suffix('.part.npz')
        np.savez_compressed(temp,fractions=a,edge=edge)
        temp.replace(path)
        print('grid',n,'tile',j+1,len(targets),(s,b),'elapsed',round(time.perf_counter()-started,1),
              'mean early',np.round(a[0,0,:2].mean((1,2)),4),flush=True)


def layers(n=10,only=False,rate=0,test='24h'):
    a,c,l,h=AREA
    values=np.full((len(DELAYS),(h-l)*n//10,(c-a)*n//10),np.nan,dtype='f')
    i=RATE.index(rate); j=TESTS.index(test)
    for s,b in centres(only):
        y=(b-5-l)*n//10; x=(s-5-a)*n//10
        with np.load(file(s,b,n)) as f:
            values[:,y:y+n,x:x+n]=f['fractions'][i,:,j]
    return values


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--only40',action='store_true')
    p.add_argument('--grid',type=int,default=10)
    p.add_argument('--limit',type=int)
    cfg=p.parse_args()
    generate(cfg.grid,cfg.limit,cfg.only40)
