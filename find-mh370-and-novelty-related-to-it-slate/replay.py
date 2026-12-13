"""Apply a five-day overflight screen to independent March 2014 ocean fields.
Save only small integer offsets in units of .0005 degree. No map needed to simulate.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import time

import numpy as np
import pandas as pd
from ensemble import grid,engine,WGS,D,R,on_arc,track,MODELS,NOISE

EXAMPLE=np.array([97.86,-30.5])
SOUTH=np.round(np.arange(27.5,33.501,.025),3)
NORMAL=np.arange(-30,31,10)
N=2048
SEED=136842
LAW=('low','high','wide')
HOURS=(0,6,12)
EPOCH=1/24
ZERO=np.array([96.,-30.])
UNIT=2000


def sources():
    r=np.repeat(SOUTH,len(NORMAL))
    d=np.tile(NORMAL,len(SOUTH))
    az=WGS.inv(*on_arc(r-.001).T,*on_arc(r+.001).T)[0]
    points=np.stack(WGS.fwd(*on_arc(r).T,az+90,d*1852)[:2],axis=-1)
    points=np.vstack((EXAMPLE,points))
    return points,pd.DataFrame(dict(source=np.arange(len(points)),south=np.r_[np.nan,r],
                offset_nm=np.r_[np.nan,d],lon=points[:,0],lat=points[:,1]))


def params(law,sd,n=N,seed=SEED):
    rng=np.random.default_rng(seed)
    # Two launch rings approximating published radii. Uniform random bearings.
    az=rng.uniform(0,360,n)
    radius=rng.choice([2,3],n)*1852.
    f=rng.uniform(0,3,n)
    a=rng.uniform(-20,20,n)
    if law!='wide':
        f.fill(dict(low=1.2,high=3,passive=0)[law])
        a.fill(0)
    noise=rng.standard_normal((n,25,2))*(sd/np.sqrt(2)/86.4)
    return az,radius,f,a,noise


def integrate(p,key,draw,order=2,hours=3,launch=EPOCH,shift=.5):
    m,dep,sd,law=key
    az,r,f,a,noise=draw
    q=np.stack(WGS.fwd(np.full_like(r,p[0]),np.full_like(r,p[1]),az,r)[:2],axis=-1)
    # 20 blocks of 8 steps (or 16, etc.) to midnight on March 28.
    q=track(q,launch,20.,m,dep,f,a,order=order,hours=hours,shift=shift,noise=noise[:,:20],group=int(24/hours))
    t=20.
    out=[]
    for j in range(5):
        row=[]
        for u in (0,.25,.5,1.):
            stop=20.+j+u
            if j==4 and u==1:break
            if stop>t:
                q=track(q,t,stop,m,dep,f,a,order=order,hours=hours,shift=shift,noise=noise[:,20+j:21+j],group=int(24/hours))
                t=stop
            if u<1:row.append(q)
        out.append(row)
    return np.array(out)


def filename(key):
    m,d,sd,law=key
    return D/f'replay_{m}_{d}_{sd:g}_{law}_{N}_{SEED}.npy'


def cases():
    return product(MODELS,(0,15),NOISE,LAW)


def run(key,threads):
    points,labels=sources()
    file=filename(key)
    shape=(len(points),5,len(HOURS),N,2)
    if file.exists():
        assert np.load(file,mmap_mode='r').shape==shape
        return
    grid(*key[:2])
    draw=params(key[3],key[2])
    tmp=file.with_suffix('.temp')
    out=np.lib.format.open_memmap(tmp,mode='w+',shape=shape,dtype='<i2')
    def compute(j):
        q=integrate(points[j],key,draw)
        b=np.rint((q-ZERO)*UNIT)
        if not (np.isfinite(b).all() and np.abs(b).max()<=32767):
            raise ValueError((key,j,'integration or storage domain exceeded'))
        out[j]=b
    with ThreadPoolExecutor(threads) as pool:
        list(pool.map(compute,range(len(points))))
    out.flush()
    del out
    tmp.replace(file)


def restore(a):
    return ZERO+a.astype(float)/UNIT


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--threads',type=int,default=3)
    a=parser.parse_args()
    engine()
    grid('wind')
    _,labels=sources()
    labels.to_csv(R/'replay_sites.csv',index=False,float_format='%.7f')
    start=time.monotonic()
    for key in cases():
        run(key,a.threads)
        print(key,round(time.monotonic()-start,1),'elapsed',flush=True)
