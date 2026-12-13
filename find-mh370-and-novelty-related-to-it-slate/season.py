"""Full set of dated Australian Maritime Safety Authority search polygons.
One bit per day. Keep paths and input data local.
"""
from concurrent.futures import ThreadPoolExecutor
import argparse
from functools import lru_cache
import time

import shapely as sh
from replay import *
from sar import merged

DAYS=tuple(sorted(merged()[0]))
assert len(DAYS)==39
REPEAT=(31,35)
SALT=43020


def setup():
    engine()
    grid('april_wind')
    for pair in merged()[0].values():
        for u in pair:sh.prepare(u)


def hit(pos,g):
    left,bot,right,top=g.bounds
    x,y=pos[...,0],pos[...,1]
    ok=(x>=left)&(x<=right)&(y>=bot)&(y<=top)
    if ok.any():ok[ok]=sh.contains_xy(g,x[ok],y[ok])
    return ok


def draw_for(key,n=N,seed=SEED):
    _,_,sd,law=key
    az,r,f,a,noise=params('passive' if law=='waves' else law,sd,n,seed)
    if law=='waves':f.fill(100.)
    rng=np.random.default_rng(SALT+seed)
    extra=rng.standard_normal((n,27,2))*(sd/np.sqrt(2)/86.4)
    return az,r,f,a,np.concatenate([noise,extra],axis=1)


def rollout(p,key,draw,when=(6,),order=2,hours=3.,shift=.5,prefix='april_',extra=None):
    """Daily forcing perturbation blocks prior to day 20 are of length
    (20 - 1/24)/20 to match the original example. After that they run
    midnight to midnight. One or multiple observation times in UTC.
    """
    m,dep,_,law=key
    if law=='waves':extra='waves'
    az,r,f,a,noise=draw
    u,v,b,dist=np.broadcast_arrays(p[:,None,0],p[:,None,1],az,r)
    xy=np.stack(WGS.fwd(u,v,b,dist)[:2],axis=-1)
    bits=np.zeros((len(when),len(p),len(r)),np.uint64)
    lost=np.zeros((len(p),len(r)),np.uint8)
    # Integrate the identical 160 nominal steps up to March 28, saving
    # March 18–27 just after step 2 of each eight-step block (06 UTC ± 30 min).
    t=EPOCH
    def advance(stop,noise):
        nonlocal t,xy
        if stop>t+1e-10:
            z=np.broadcast_to(noise,(len(p),)+noise.shape)
            xy=track(xy,t,stop,prefix+m,dep,f,a,order=order,hours=hours,shift=shift,extra=extra,
                     noise=z,group=round(24/hours))
            t=stop
    advance(EPOCH+(20-EPOCH)*.5,noise[:,:10])
    for day in range(11,53):
        j=day-1
        start=EPOCH+(20-EPOCH)*j/20 if j<20 else j
        end=EPOCH+(20-EPOCH)*(j+1)/20 if j<20 else j+1
        if day in DAYS:
            g,e=merged()[0][day]
            for k,hr in enumerate(when):
                advance(start+(end-start)*hr/24,noise[:,j:j+1])
                missing=~np.isfinite(xy[...,0]+xy[...,1])
                lost[(lost==0)&missing]=day
                z=hit(xy,g)
                bits[k,z]|=np.uint64(1) << np.uint64(day)
                if day in REPEAT:
                    only=z&~hit(xy,e)
                    bits[k,only]|=np.uint64(1) << np.uint64(53+REPEAT.index(day))
        if day<52:advance(end,noise[:,j:j+1])
    return bits,lost


def cached(key):
    m,d,sd,l=key
    return D/f'season_{m}_{d}_{sd:g}_{l}_{N}_{SEED}.npz'


def generate(key,threads):
    if cached(key).exists():return
    grid('april_'+key[0],key[1])
    p=sources()[0]
    draw=draw_for(key)
    def part(i):
        return rollout(p[i:i+16],key,draw)
    with ThreadPoolExecutor(threads) as pool:
        chunks=list(pool.map(part,range(0,len(p),16)))
    bits=np.concatenate([x[0][0] for x in chunks])
    lost=np.concatenate([x[1] for x in chunks])
    print(key,'nonfinite',np.count_nonzero(lost),'nonzero',np.count_nonzero(bits),flush=True)
    assert bits.shape==lost.shape==(len(p),N)
    tmp=cached(key).with_suffix('.tmp.npz')
    np.savez_compressed(tmp,bits=bits,lost=lost)
    tmp.replace(cached(key))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--threads',type=int,default=1)
    ap.add_argument('--model',choices=MODELS)
    args=ap.parse_args()
    setup()
    start=time.monotonic()
    for key in cases():
        if args.model and key[0]!=args.model:continue
        generate(key,args.threads)
        print(round(time.monotonic()-start,1),'elapsed',flush=True)
