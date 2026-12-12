"""Conditional spread of a field. This is not a posterior or a calibrated detection model.

Each draw represents one simulated floating object. Save only its two locations.
Use common random numbers at all candidate sites and in both ocean products.
"""
import sys
import argparse
from concurrent.futures import ThreadPoolExecutor
import time
import pandas as pd
import numpy as np
from pair_fields import *

LAT=np.round(np.arange(27,33.001,.025),3)
OFF=np.array([-20,-10,0,10,20])
BEHAVIORS=('low','high','mixed','wide')
NOISE=(2.2224,9.26)


def launch_grid():
    # Track toward the southwest. Right of course is northwest.
    center=on_arc(LAT)
    az=WGS.inv(*on_arc(LAT-.001).T,*on_arc(LAT+.001).T)[0]
    x,y,b,r=np.broadcast_arrays(center[:,None,0],center[:,None,1],az[:,None]+90,OFF[None,:])
    return np.stack(WGS.fwd(x,y,b,r*1852)[:2],axis=-1).reshape(-1,2)


def parameters(n,sd,kind,seed):
    rng=np.random.default_rng(seed)
    # Individual launches within 500 m of a common centre.
    alpha=rng.uniform(0,360,n)
    r=500*np.sqrt(rng.random(n))
    f=rng.uniform(1.2 if kind=='mixed' else 0,3,n)
    angle=rng.uniform(-20,20,n)
    if kind in ('low','high'):
        f.fill(1.2 if kind=='low' else 3.)
        angle.fill(0)
    noise=rng.standard_normal((n,22,2))*(sd/np.sqrt(2)/86.4)
    return alpha,r,f,angle,noise


def path(key):
    m,dep,sd,kind,n,seed=key
    return D/f'ens_{m}_{dep}_{sd:g}_{kind}_{n}_{seed}.npy'


def simulate(key,stop,p,threads=3,order=2):
    m,dep,sd,kind,n,seed=key
    file=path(key)
    if file.exists():
        z=np.load(file,mmap_mode='r')
        assert z.shape==(len(p),n,2,2)
        return
    grid(m,dep)
    engine()
    alpha,r,f,angle,noise=parameters(n,sd,kind,seed)
    tmp=file.with_suffix('.temp')
    result=np.lib.format.open_memmap(tmp,mode='w+',dtype='f4',shape=(len(p),n,2,2))
    def work(j):
        x,y=p[j]
        init=np.stack(WGS.fwd(np.full(n,x),np.full(n,y),alpha,r)[:2],axis=-1)
        z=track(init,T0,stop[0],m,dep,f,angle,order=order,noise=noise,group=8)
        z2=track(z,stop[0],stop[1],m,dep,f,angle,order=order,noise=noise[:,-1:],group=8)
        result[j,:,0]=z
        result[j,:,1]=z2
        if not np.isfinite(result[j]).all():
            raise ValueError(('invalid trajectory',key,j))
    with ThreadPoolExecutor(threads) as pool:
        list(pool.map(work,range(len(p))))
    result.flush()
    del result
    tmp.replace(file)


def keys(n,seed):
    for kind,sd,d,m in product(('mixed','low','high','wide'),NOISE,(15,0),MODELS):
        yield m,d,sd,kind,n,seed


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--n',type=int,default=4096)
    parser.add_argument('--threads',type=int,default=3)
    parser.add_argument('--seed',type=int,default=22791)
    parser.add_argument('--kinds',nargs='+',default=BEHAVIORS)
    args=parser.parse_args()
    p=launch_grid()
    start=time.monotonic()
    grid('wind')
    stop=targets()[1]
    print(len(p),'origins',stop,flush=True)
    for key in keys(args.n,args.seed):
        if key[3] in args.kinds:
            simulate(key,stop,p,args.threads)
            print(key,round(time.monotonic()-start,1),'elapsed',flush=True)
