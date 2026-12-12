"""Full 508-day drift simulation with 194 daily late temperatures per nearby survivor."""
import argparse, ctypes as ct, json, subprocess, os
from concurrent.futures import ThreadPoolExecutor
from datetime import date, timedelta
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.interpolate import CubicSpline
from pyproj import Geod
from forcing import F,X,Y
from contacts import arc
from evidence import REUNION,export
G=Geod(ellps='WGS84')
STORAGE=Path('cache/fleet')
STORAGE.mkdir(exist_ok=True,parents=True)
# depth, downwind fraction, extra speed (m/s), angle left of downwind,
# random velocity standard deviation per axis (m/s), decorrelation time (days),
# along-wind and left-of-wind reference adjustments.
MODELS={
    'left10':(15,.012,.10,10,.10,2,0,0),
    'left20':(15,.012,.10,20,.10,2,0,0),
    'left00':(15,.012,.10,0,.10,2,0,0),
    'left15slow':(15,.012,.05,15,.10,2,0,0),
    'downwind':(15,.012,0,0,.10,2,0,0),
    'lownoise':(15,.012,.10,15,.05,2,0,0),
    'highnoise':(15,.012,.10,15,.15,3,0,0),
    'surface10':(0,.012,.10,10,.10,2,-.00669,-.00225),
    'surface20':(0,.012,.10,20,.10,2,-.00669,-.00225),
    'water':(0,0.,0.,0,.10,2,0,0),
    'nominal':(15,.012,.10,15,.10,2,0,0)}
CENTRES=np.arange(28.25,40,.5)
def fetch_local(var,year):
    d=[]
    for yr in [year,year+1]:
        with np.load(F/f'{var}{yr}.npz') as a:
            d.append((a['t'],a['v']))
            x,y=a['x'],a['y']
    return np.concatenate([i for i,v in d]),np.concatenate([v for i,v in d]),x,y
def read(year,depth):
    t0=np.datetime64(f'{year}-03-08T00')
    c=np.load(F/f'current{depth}_{year}.npy')
    c=np.where(c==32767,np.nan,c.astype('f4')*.001)
    assert c.shape==(515,len(Y),len(X),2)
    t,s,x,y=fetch_local('sst',year)
    k=np.searchsorted(t,t0)
    assert t[k+508]==np.datetime64(f'{year+1}-07-29T00')
    assert np.array_equal(x,X) and np.array_equal(y,Y)
    s=s[k+315:k+509].copy()
    wind=[]
    for var in ['uwnd','vwnd']:
        t,a,x,y=fetch_local(var,year)
        j=np.searchsorted(t,t0)
        w=a[j:j+508*4+1]
        assert t[j+508*4]==np.datetime64(f'{year+1}-07-29T00')
        wind.append(w)
    return c,np.stack(wind,axis=-1),x,y,s
def factors(sub):
    z=np.radians(Y)
    e2=G.es
    one=1-e2*np.sin(z)**2
    rad=G.a*np.pi/180
    return np.stack([np.sqrt(one)/(rad*np.cos(z)),one**1.5/(rad*(1-e2))],axis=1)*86400*4/sub
def interpolate_grid(w,x,y):
    # Separable linear interpolation regrids the 6 h wind onto the ocean grid.
    i=np.searchsorted(x,X)-1
    j=np.searchsorted(y,Y)-1
    assert i.min()>=0 and j.min()>=0 and i.max()+1<len(x) and j.max()+1<len(y)
    dx=((X-x[i])/(x[i+1]-x[i])).astype('f4')[None,None,:,None]
    dy=((Y-y[j])/(y[j+1]-y[j])).astype('f4')[None,:,None,None]
    a=w[:,:,i,:]*(1-dx)+w[:,:,i+1,:]*dx
    return a[:,j,:,:]*(1-dy)+a[:,j+1,:,:]*dy
def field(data,params,sub=4,centre=.5):
    depth,frac,add,angle,sd,tau,al,lt=params
    c,w,x,y,s=data
    scale=factors(sub)
    flow=np.empty((508*sub,len(Y),len(X),2),'f4')
    co,si=np.cos(np.radians(angle)),np.sin(np.radians(angle))
    for start in range(0,len(flow),32):
        sl=slice(start,min(start+32,len(flow)))
        q=(np.arange(sl.start,sl.stop)+.5)/sub
        wc=q*4
        i=np.floor(wc).astype(int)
        dx=(wc-i).astype('f4')[:,None,None,None]
        winds=interpolate_grid(w[i]*(1-dx)+w[i+1]*dx,x,y)
        u,v=winds[...,0],winds[...,1]
        r=frac+add/np.maximum(1e-6,np.sqrt(u*u+v*v))
        cc=q+2-centre
        j=cc.astype(int)
        dy=(cc-j).astype('f4')[:,None,None,None]
        z=c[j]*(1-dy)+c[j+1]*dy
        z[...,0]+=u*(co*r+al)-v*(si*r+lt)
        z[...,1]+=v*(co*r+al)+u*(si*r+lt)
        flow[sl]=z*scale.astype('f4')[None,:,None,:]
    return flow,s,scale
def origins(n,seed):
    rng=np.random.default_rng(seed)
    bands=np.repeat(np.arange(len(CENTRES)),n)
    lat=-CENTRES[bands]+rng.uniform(-.25,.25,len(bands))
    ref=arc()
    curve=CubicSpline(ref[:,1],ref[:,0])
    lon=curve(lat)
    az=G.inv(lon,lat,curve(lat+.001),lat+.001)[0]
    cross=rng.uniform(-20,20,len(lat))
    x,y,_=G.fwd(lon,lat,az-90,cross*1852)
    return np.stack([x,y],axis=1),bands,cross
@lru_cache(maxsize=1)
def kernel():
    path=STORAGE.absolute()/('fleet%d.so'%os.getpid())
    subprocess.run(['c++','-O3','-std=c++17','-shared','-fPIC','fleet.cpp','-o',str(path)],check=True)
    sim=ct.CDLL(str(path)).simulate
    path.unlink()
    d=np.ctypeslib.ndpointer('f8',flags='C_CONTIGUOUS')
    s=np.ctypeslib.ndpointer('f4',flags='C_CONTIGUOUS')
    sim.argtypes=[ct.c_int,ct.c_int,ct.c_uint64,ct.c_double,ct.c_double,s,s,d,d,s,s,ct.c_int,s,ct.c_int]
    sim.restype=None
    return sim

def runbatch(fields,launch,base,sd,tau,keep=False,startday=0):
    assert 0<=startday<=508
    f,s,k=fields
    assert f.shape[1:]==(176,288,2) and len(f)%508==0 and k.shape==(176,2) and s.shape==(194,176,288)
    assert launch.shape==(len(launch),2)
    output=np.zeros((len(launch),9),'f4')
    temp=np.full((len(launch),194),np.nan,'f4')
    cp=np.full((len(launch),509,2) if keep else (1,),np.nan,'f4')
    kernel()(len(launch),len(f)//508,base,sd,tau,f,s,k,launch,output,temp,int(keep),cp,startday)
    return output,temp,cp

def run(name,n=8192,year=2014,threads=6,seed=31003,sub=4,centre=.5):
    params=MODELS[name]
    dest=STORAGE/f'{year}-{name}-{n}-{seed}-{sub}-{centre}.npz'
    if dest.exists():
        print('already cached',dest,flush=True)
        return
    import time
    start=time.monotonic()
    xy,b,cross=origins(n,seed)
    data=read(year,params[0])
    fields=field(data,params,sub,centre)
    kernel()
    print('prepared',dest,round(time.monotonic()-start,1),'s',flush=True)
    def task(lo):
        y,t,_=runbatch(fields,xy[lo:lo+1024],seed*10**8+lo,params[4],params[5])
        sel=np.flatnonzero(np.isfinite(y[:,7]))
        return y,t[sel],sel+lo
    with ThreadPoolExecutor(max_workers=threads) as ex:
        results=list(ex.map(task,range(0,len(xy),1024)))
    out,T,indices=[np.concatenate(a) for a in zip(*results)]
    dx=out[:,2].astype(float)
    dy=out[:,3].astype(float)
    distance=G.inv(dx,dy,np.full_like(dx,REUNION[0]),np.full_like(dx,REUNION[1]))[2]/1e3
    ok=(out[:,0]==0)
    assert np.all(np.isfinite(out[ok&(distance<400),7]))
    tmp=dest.with_suffix('.part')
    with tmp.open('wb') as fp:
        np.savez(fp,year=year,name=name,n=n,seed=seed,sub=sub,centre=centre,
                 xy=xy.astype('f4'),b=b.astype('i1'),cross=cross.astype('f4'),out=out,
                 distance=distance.astype('f4'),idx=indices,T=T.astype('f4'))
    tmp.replace(dest)
    print(name,len(xy),ok.sum(),len(T),np.sum(ok&(distance<200)),np.sum(np.isfinite(T).all(axis=1)),
          round(time.monotonic()-start,1),'s',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('names',nargs='+',choices=list(MODELS))
    p.add_argument('--n',type=int,default=8192)
    p.add_argument('--seed',type=int,default=31003)
    p.add_argument('--sub',type=int,default=4)
    p.add_argument('--threads',type=int,default=6)
    p.add_argument('--year',type=int,default=2014)
    p.add_argument('--centre',type=float,default=.5)
    a=p.parse_args()
    for name in a.names:run(name,a.n,a.year,a.threads,a.seed,a.sub,a.centre)
