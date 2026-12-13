"""Held-out transfer from three stations, with a measured surface wind proxy.

Fix the comparison squares before computing the flight maps. Integrate the
actual release dates and starts against the same ship and buoy replays.
"""
import numpy as np
import argparse,time
from functools import lru_cache
import profile_run as pr
from profile_run import (TIMES,curve,centre,OLD,CURRENT,a,H,ROT,FORECASTS,
                         Chart,opportunities,fields,fly,ITASCA,en,DIR)
from holdout import KEYS,OUT,PICKS,initial,release,LO,SHAPE
from crosswind import full,held
from seareach import generate

SQUARES={k:PICKS[k] for k in ['B26','N28','east','G','N34']}
EXTRA={'E24':(20,24),'E28':(32,28),'E18':(8,18),'E26':(16,26)}
SQUARES.update(EXTRA)
MODES=['old','quarter','half','threeQ','paired','ship','weaker','stronger','near','wide']
FRACTION=[0,.25,.5,.75,1.,1.,1.,1.,1.,1.]
ROOT=DIR/'altitude'


@lru_cache(None)
def train(low=False):
    a0=full(250)
    y=a0[:,7:9]
    x=a0[:,5:7] if low else np.c_[a0[:,5:7],a0[:,9:11]]
    coef=np.linalg.lstsq(np.column_stack((np.ones(len(x)),x)),y,rcond=None)[0]
    # Entire vector error from another, held-out station sounding. Recenter.
    validation=held(a0)['calSurface' if low else 'both']
    noise=(y-validation)@ROT.T
    noise-=noise.mean(0)
    return coef@ROT.T,noise


def scenario(x,high,idx,mode):
    lo=mode=='ship'
    scale=FRACTION[MODES.index(mode)]
    radius={'near':45,'wide':200,'old':0}.get(mode,100)
    # Alternative force-to-speed conversions are sensitivity tests.
    surface=ITASCA[:,1:].copy()
    if mode=='weaker':surface[:,1]=np.where(surface[:,1]==7,3.,6.)
    if mode=='stronger':surface[:,1]=np.where(surface[:,1]==7,10.,14.)
    coef,noise=train(lo)
    out=curve(ITASCA[:,0],coef[0]+en(surface)@coef[1:3])-centre()
    r=noise[idx]
    if not lo:r=r+high@coef[3:]
    b=scale*r+(1.-scale)*x[:,4:6]
    return np.ascontiguousarray(out*scale),np.ascontiguousarray(b),radius


def aloft(x,j,met):
    # At the hypothetical Sun sight the modeled altitude is 8,000 ft.
    # Carry both components of the path's modeled local wind to the fit.
    z=x[:,:2]@ROT/60+(OLD if j else CURRENT)
    return met.at(18.25,np.clip(z,[155.,-10.],[190.,9.]),8000.)+x[:,4:6]@ROT


def stratum(k,j,i,n,met,chart,maps,counts,hist):
    rng=np.random.default_rng(775519+i*29+j)
    for ix,f,size in initial(k,j,i,n,met):
        x=f[2];g=f[6]
        v=aloft(x,j,met)
        idx=rng.integers(len(train()[1]),size=len(x))
        for t,mode in enumerate(MODES):
            y=fly(f,scenario(x,v,idx,mode))
            sb=y[:,:2]
            gray=chart.mask(*(sb@ROT).T)
            ok,light,_,bak,quiet,miss=opportunities(y,None,g,gray)
            q=x[:,9:11]*(ok*bak*quiet*(1.-.9*light))[:,None]
            base=q/q.sum(0)
            w=q*miss[:,None]
            w/=w.sum(0)
            b=w.mean(1)
            release(hist[ix,t],sb,g,b/10,SQUARES)
            cell=np.floor((sb-LO)/2).astype(int)
            shape=np.array(SHAPE)//2
            keep=((cell>=0)&(cell<shape)).all(1)
            label=cell[keep,0]*shape[1]+cell[keep,1]
            for m,u in enumerate((b,base.mean(1))):
                maps[ix,t,m]+=np.bincount(label,weights=u[keep],minlength=np.prod(shape)).reshape(*shape)/10
            counts[ix,t]+=np.array([b@(y[:,13]>0),b@(g<62),b@(y[:,25]>0),b@v[:,0],b@v[:,1],
                            b@sb[:,0],b@sb[:,1],1./(w*w).sum(0).max()])/10
    return size


def run(first,count,n):
    root=ROOT/f'n{n}'
    root.mkdir(exist_ok=True,parents=True)
    start=time.monotonic()
    met=a.Winds();chart=Chart()
    for i in range(first,first+count):
        path=root/f'{i}.npz'
        if path.exists():continue
        maps=np.zeros((len(KEYS),len(MODES),2,*(np.array(SHAPE)//2)))
        counts=np.zeros((*maps.shape[:2],8))
        hist=np.zeros((*maps.shape[:2],len(SQUARES),10,400))
        num=0
        for k in FORECASTS:
            for j in (0,1):
                num+=stratum(k,j,i,n,met,chart,maps,counts,hist)
                print('altitude',i,k,j,num,round(time.monotonic()-start,1),flush=True)
        for t,pt in enumerate(SQUARES.values()):
            x,y=(pt-LO)//2
            h=maps[:,:,0,x-5:x+5,y-5:y+5].sum((2,3))
            np.testing.assert_allclose(h,hist[:,:,t].sum((2,3)),atol=1.e-10)
        if n==20000:
            with np.load(OUT/f'n{n}_{i}.npz') as f:
                assert int(f['num'])==num
                b=f['h'][:,:2].astype(float).reshape(len(KEYS),2,190,2,120,2).sum((3,5))
                np.testing.assert_allclose(maps[:,0],b,atol=1.e-9)
                np.testing.assert_allclose(hist[:,0,:,:,:][:,:2],f['release'][:,:2],atol=1.e-9)
        tmp=path.with_suffix('.part.npz')
        np.savez_compressed(tmp,keys=KEYS,modes=MODES,points=list(SQUARES),stats=counts,num=num,
             maps=maps.astype('f'),hist=hist.astype('f'))
        tmp.replace(path)
        print('complete',i,round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=12)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--ocean',action='store_true')
    z=p.parse_args()
    if z.ocean:generate(EXTRA,{**PICKS,**EXTRA})
    else:run(z.first,z.count,z.n)
