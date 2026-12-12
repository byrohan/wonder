"""Test whether shell temperatures can help with the location at growth onset.
Deliberately independent of transport before that date. No MH370 inference.
"""
from fleet import *
from quantify import target
import pandas as pd
from functools import lru_cache
from scipy.interpolate import interp1d
from time import monotonic
LATE=Path('cache/late')
LATE.mkdir(parents=True,exist_ok=True)
LONS=np.arange(48.,100.,.5)
LATS=np.arange(-40.,-14.,.5)
AREAS=['48_56','56_64','64_72','72_80','80_88','88_96','96_100']
NAMES=['nominal','left10','left20','left00','left15slow','downwind','highnoise','lownoise','surface10','surface20','water']
def cases():
    for year in [2014,2013,2016,2012]:
        names=NAMES if year==2014 else ['nominal','left10','left20']
        for name in names:
            for age in [154,115,193]:yield year,name,age
def launch(n,seed):
    rng=np.random.default_rng(seed)
    # Constant samples per cell and uniform area within each cell.
    i=np.arange(len(LONS)*len(LATS)*n)//n
    x=LONS[i%len(LONS)]+.5*rng.random(len(i))
    ymin=LATS[i//len(LONS)]
    v=rng.random(len(i))
    y=np.rad2deg(np.arcsin((1-v)*np.sin(np.deg2rad(ymin))+v*np.sin(np.deg2rad(ymin+.5))))
    return np.c_[x,y]
def namefile(year,name,age,n=256,seed=8752,sub=4):
    return LATE/f'{year}-{name}-{age}-{n}-{seed}-{sub}.npz'
@lru_cache(maxsize=1)
def flow(year,name,sub):
    params=MODELS[name]
    return field(read(year,params[0]),params,sub)
def simulate(year,name,age,n=256,seed=8752,threads=5,sub=4):
    dest=namefile(year,name,age,n,seed,sub)
    if dest.exists():return
    t1=monotonic()
    xy=launch(n,seed)
    pa=MODELS[name]
    fields=flow(year,name,sub)
    nt=508-age
    kernel()
    def one(k):
        r,T,_=runbatch(fields,xy[k:k+1024],seed*10**8+k,pa[4],pa[5],False,nt)
        idx=np.flatnonzero((r[:,0]==0)&(r[:,5]<405))
        return r,idx+k,T[idx,-age-1:]
    with ThreadPoolExecutor(max_workers=threads) as pool:
        o=list(pool.map(one,range(0,len(xy),1024)))
    r,ii,temps=[np.concatenate(a) for a in zip(*o)]
    end=r[ii,2:4].astype(float)
    distance=G.inv(*end.T,np.full(len(end),REUNION[0]),np.full(len(end),REUNION[1]))[2]/1e3
    keep=distance<305
    i=ii[keep]
    complete=(r[:,0]==0)
    totals=complete.reshape(-1,n).sum(axis=1)
    with dest.with_suffix('.part').open('wb') as f:
        np.savez(f,model=name,year=year,age=age,n=n,seed=seed,sub=sub,launch=xy[i].astype('f4'),idx=i,dist=distance[keep].astype('f4'),out=r[i],
                 T=temps[keep],complete=totals,launched=len(xy))
    dest.with_suffix('.part').replace(dest)
    print(dest,len(xy),complete.sum(),len(i),np.sum(distance<200),np.sum(np.isfinite(temps[keep]).all(axis=1)),round(monotonic()-t1,1),'s',flush=True)
def checks():
    p=MODELS['nominal']
    xy=launch(2,932)
    f=flow(2014,'nominal',4)
    for age in [115,154,193]:
        r,t,c=runbatch(f,xy[:128],723,p[4],p[5],True,508-age)
        assert np.isnan(c[:,:508-age]).all() and np.allclose(c[:,508-age],xy[:128])
        assert np.isnan(t[:,:193-age]).all()
        j=np.flatnonzero(r[:,0]==0)
        from scipy.interpolate import RegularGridInterpolator
        a=RegularGridInterpolator((np.arange(194),Y,X),f[1],bounds_error=False)
        q=c[j,508-age:]
        y=a((np.arange(193-age,194)[None,:],q[:,:,1],q[:,:,0]))
        err=np.nanmax(abs(y-t[j,193-age:]))
        print(age,len(j),err,flush=True)
        assert err<.001
if __name__=='__main__':
    import sys
    if 'prepare' in sys.argv:
        from experiments import prepare
        prepare(range(2012,2018))
    checks()
    if 'full' in sys.argv:
        for case in cases():simulate(*case)
    else:simulate(2014,'nominal',154,16)
