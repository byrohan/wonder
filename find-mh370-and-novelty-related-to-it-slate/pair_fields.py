"""Transport a sampled common-origin disk and comparison strip to two dated targets."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import time

import numpy as np
from scipy.interpolate import CubicSpline
from drift import *
from footprints import records

WIND=np.array([(0,0)]+list(product(sorted([1.2]+[i/4 for i in range(1,13)]),[-20,-10,0,10,20])))
MODELS=('glob','g12')
DEPTHS=(0,15)
CENTER=on_arc(29.7)
RADIUS=15*1.852
IDS=(5832,5853)


def targets():
    p=records().set_index('photo').loc[list(IDS)]
    return p[['lon','lat']].to_numpy(),p.day.to_numpy()


def disk(step):
    xy=np.arange(-int(RADIUS/step),int(RADIUS/step)+1)*step
    xy=np.stack(np.meshgrid(xy,xy),axis=-1).reshape(-1,2)
    r=np.linalg.norm(xy,axis=1)
    keep=r<=RADIUS
    bearing=np.degrees(np.arctan2(xy[:,0],xy[:,1]))[keep]
    v=WGS.fwd(np.full_like(bearing,CENTER[0]),np.full_like(bearing,CENTER[1]),bearing,r[keep]*1000)
    return np.stack(v[:2],axis=1)


def belt(step):
    s=np.arange(27,33.001,.001)
    a=on_arc(s)
    along=np.r_[0,np.cumsum(distance(a[1:],a[:-1]))]
    grid=np.arange(0,along[-1],step)
    c=CubicSpline(along,a)
    pts=c(grid)
    tangent=WGS.inv(*c(grid-.02).T,*c(grid+.02).T)[0]
    offsets=np.arange(-int(46.3/step),int(46.3/step)+1)*step
    u,v,az,r=np.broadcast_arrays(pts[:,0,None],pts[:,1,None],tangent[:,None]+90,offsets[None,:])
    return np.stack(WGS.fwd(u,v,az,r*1e3)[:2],axis=-1).reshape(-1,2)


def generate(area,step,shift=.5,hours=3.,limit=3):
    p=disk(step) if area=='disk' else belt(step)
    target,stop=targets()
    print('Domain',area,len(p),CENTER,'Observations',target,stop,flush=True)
    engine()
    for m,d in product(MODELS,DEPTHS):grid(m,d,shift)
    grid('wind')
    start=time.monotonic()
    for m,d in product(MODELS,DEPTHS):
        file=D/f'cloud_{area}_{step:g}_{m}_{d}_{shift:g}_{hours:g}.npz'
        if file.exists():continue
        field=np.empty((len(p),len(WIND),2,2))
        def integrate(j):
            w,l=WIND[j]
            # Stop separately at both frame times, sharing the long leg.
            t=stop[0]
            v=track(p,T0,t,m,d,w,l,hours=hours,shift=shift)
            field[:,j,0]=v
            field[:,j,1]=track(v,t,stop[1],m,d,w,l,hours=hours,shift=shift)
        with ThreadPoolExecutor(limit) as pool:
            for n,_ in enumerate(pool.map(integrate,range(len(WIND)))):
                if n%15==0:print(m,d,n+1,round(time.monotonic()-start,1),'s',flush=True)
        print('missing velocities',np.isnan(field).sum(),flush=True)
        assert np.isfinite(field).all()
        np.savez(file,points=p,xyz=field,wind=WIND,target=target,stop=stop)


def read(area,step,shift=.5,hours=3.):
    products=[]
    for m,d in product(MODELS,DEPTHS):
        with np.load(D/f'cloud_{area}_{step:g}_{m}_{d}_{shift:g}_{hours:g}.npz') as z:
            assert np.array_equal(z['wind'],WIND)
            if products: assert np.array_equal(z['points'],p)
            p=z['points']
            products.append(z['xyz'])
            target=z['target']
    return p,np.array(products).reshape(2,2,len(p),len(WIND),2,2),target


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('area',choices=('disk','belt'))
    ap.add_argument('step',type=float)
    ap.add_argument('--shift',type=float,default=.5)
    ap.add_argument('--hours',type=float,default=3.)
    ap.add_argument('--threads',type=int,default=3)
    a=ap.parse_args()
    generate(a.area,a.step,a.shift,a.hours,a.threads)
