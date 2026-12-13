"""Combine each simulated flight's endpoint and release time with the search.

Binning the airborne data once also allows the reach model to be replaced
without running the flights again. No assumption that debris was present.
"""
import argparse
from pathlib import Path
import numpy as np
from exposure import AREA,DELAYS,RATE,TESTS,centres,file,ROOT,ROT
from gap import GAP,STEP
from repeat import RUNS,FIRST
from dependence import BASE
from released import flights


def bins(kind,count,n=10):
    s0,s1,b0,b1=AREA
    shape=(len(DELAYS),(b1-b0)*n//10,(s1-s0)*n//10)
    a=np.zeros(shape)
    total=0.
    for sb,t,w in flights(kind,count):
        total+=w.sum()
        ok=(sb[:,0]>=s0)&(sb[:,1]>=b0)&(sb[:,0]<s1)&(sb[:,1]<b1)
        x,y=np.floor((sb[ok]-[s0,b0])*n/10).astype(int).T
        z=t[ok]*2
        assert z.min()>=0 and z.max()<len(DELAYS)-1
        i=np.floor(z).astype(int)
        np.add.at(a,(i,y,x),w[ok]*(1+i-z))
        np.add.at(a,(i+1,y,x),w[ok]*(z-i))
    print(kind,count,'grid',n,'covered input mass %',round(100*a.sum()/total,5))
    return a/total


def compile_hits(a,n,only=False):
    # For every block, convolve its time-dependent density with the
    # precomputed reach fractions. No interpolation across cells.
    out=np.zeros((len(RATE),len(TESTS),*a.shape[1:]),dtype=float)
    selected=np.zeros(a.shape[1:],bool)
    for s,b in centres(only):
        y=(b-5-AREA[2])*n//10; x=(s-5-AREA[0])*n//10
        q=a[:,y:y+n,x:x+n]
        f=np.load(file(s,b,n))['fractions']
        out[:,:,y:y+n,x:x+n]=np.einsum('tij,rtkij->rkij',q,f)
        selected[y:y+n,x:x+n]=True
    h=a.sum(0)*selected
    assert (out>=-1e-10).all() and (out<=h+1e-9).all()
    return h,out


def block(a,s,b,width=10,n=10):
    x=int(round((s-width/2-AREA[0])*n/10))
    y=int(round((b-width/2-AREA[2])*n/10))
    m=int(round(width*n/10))
    return a[...,y:y+m,x:x+m].sum((-2,-1))


def sliding(a,m):
    u=np.pad(a.cumsum(1).cumsum(0),((1,0),(1,0)))
    return u[m:,m:]-u[m:,:-m]-u[:-m,m:]+u[:-m,:-m]


def first(grid,window,n=10):
    m=window*n//10
    w=sliding(grid,m)
    y,x=np.unravel_index(w.argmax(),w.shape)
    return (AREA[0]+(x+m*.5)*10/n,AREA[2]+(y+m*.5)*10/n),w[y,x]


LOCATIONS={'A':(85,-15,10),'B':(75,-25,10),'south':(-45,-15,10),'east':(5,25,10),
           'near east':(5,15,10),'gap':(88,-12,20),'e20':(14,22,20),'s20':(-48,-20,20)}


def report(h,out,n=10,only=False):
    print('Daylight/reconstructed flight exposure, assuming a release at each endpoint')
    for k,(s,b,m) in LOCATIONS.items():
        if only and m>10:continue
        orig=block(h,s,b,m,n)
        hits=block(out,s,b,m,n)
        print(k,'original %',round(100*orig,4),
              '24 h,48 h,7 d,full % for 0/1/3% wind',(100*hits[:,:4]/orig).round(2).tolist())
    if only:return
    print('Map mass in geometric reach %, plus residual upper error pp',100*(1-h.sum()))
    for r,z in zip(RATE,out):print(r,100*z.sum((-1,-2)).round(6))
    # Upper bound on rank changes from observing no encounter: if the
    # combined chance of leaving a detectable object and seeing it given
    # reach is q, each location loses q times its exposed weight.
    for delay in ['24h','48h','7d','end']:
        j=TESTS.index(delay)
        for i in range(3):
            z=out[i,j]
            def cross(a,b):
                f=lambda x:block(x,*LOCATIONS[a])-block(x,*LOCATIONS[b])
                if abs(f(z))<1e-12:return '-'
                p=f(h)/f(z)
                return round(p,4) if 0<=p<=1 else '-'
            peaks=[first(h-q*z,20) for q in [0.,.25,.5,1.]]
            print(delay,'wind',RATE[i],'crossover gap/e20 A/south',
                  cross('gap','e20'),cross('A','south'),'best 20 at q=0,.25,.5,1',
                  [(tuple(map(int,c)),round(v*100,3)) for c,v in peaks])


def main(kind,count,n,only):
    a=bins(kind,count,n)
    h,x=compile_hits(a,n,only)
    report(h,x,n,only)
    np.savez_compressed(ROOT/f'{kind}_{count}_n{n}_only{int(only)}.npz',hist=h,exposed=x)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--model',default='olive',choices=['olive','paired','narrow','partial','forecast','high','low','heading','noon'])
    p.add_argument('--count',type=int,default=64)
    p.add_argument('--grid',type=int,default=10)
    p.add_argument('--only40',action='store_true')
    a=p.parse_args()
    main(a.model,a.count,a.grid,a.only40)
