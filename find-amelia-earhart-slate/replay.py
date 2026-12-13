"""Intersect translated six-hour paths with continuous ship tracks and flight areas."""
from pathlib import Path
from functools import lru_cache
import ctypes as ct
import subprocess
import numpy as np
import shapely
from scipy.optimize import brentq
from sea import legs, ship, SHIPS, H, END, flights, tracks
from dusk import sky

RANGES=(3,7,10)
HORIZONS=(12,24,36,48,72,168,END)
ROOT=Path(__file__).resolve().parent


@lru_cache(None)
def kernel():
    path=Path('sources/encounter.so').resolve()
    path.parent.mkdir(exist_ok=True,parents=True)
    src=ROOT/'encounter.cpp'
    # Build from the checked-out source, never load a downloaded executable.
    subprocess.run(['c++','-std=c++17','-fPIC','-O3','-shared',str(src),'-o',str(path)],check=True)
    handle=ct.CDLL(str(path)).sweep_grid
    buf=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    dest=np.ctypeslib.ndpointer(dtype=np.float32,flags='C_CONTIGUOUS')
    handle.argtypes=[ct.c_int]*5+[ct.c_double]+[buf]*3+[dest]
    handle.restype=None
    return handle


@lru_cache(None)
def sun_cross(name,level,mode='jac'):
    p=ship(name,mode=mode if name=='ITASCA' else 'jac')
    signs=np.array([sky(H+q[1:3]/60,q[0])-level for q in p])
    times=[]
    for j in np.flatnonzero(signs[1:]*signs[:-1]<=0):
        def f(t):
            return sky(H+tracks.interp(p[:,:3],t)/60,t)-level
        times.append(brentq(f,p[j,0],p[j+1,0]))
    return np.asarray(times)


@lru_cache(None)
def records(delay=0.,hours=END,level=-.833,mode='jac',names=tuple(SHIPS)):
    """Split at every ship vertex, sunrise, sunset, duration and buoy knot."""
    out=[]
    for k in names:
        p=ship(k,mode=mode if k=='ITASCA' else 'jac')
        start=max(delay,p[0,0])
        end=min(END,delay+hours,p[-1,0])
        if start>=end:continue
        if level=='solar':
            cross=np.interp(np.arange(6,24*23,12),p[:,3],p[:,0])
        else:
            cross=sun_cross(k,level,mode)
        cuts=np.r_[cross,p[:,0],delay+np.arange(0,END+6,6),delay+np.array(HORIZONS)]
        knots=np.unique(np.r_[start,cuts[(cuts>start)&(cuts<end)],end])
        pos=tracks.interp(p[:,:3],knots)
        mid=(knots[1:]+knots[:-1])/2
        if level=='solar':
            solar=np.interp(mid,p[:,0],p[:,3])%24
            daylight=(solar>=6)&(solar<18)
        else:
            daylight=np.array([sky(H+q/60,t)>=level for q,t in zip((pos[1:]+pos[:-1])/2,mid)])
        j=np.floor((mid-delay)/6)
        ix=np.searchsorted(HORIZONS,mid-delay)+len(HORIZONS)*(~daylight)
        r=np.c_[j,(knots[:-1]-delay)/6-j,(knots[1:]-delay)/6-j,pos[:-1],pos[1:],ix,
                np.full(len(j),SHIPS.index(k)),mid]
        out.append(r)
    a=np.vstack(out)
    assert a[:,1].min()>-1.e-8 and a[:,2].max()<1+1.e-8
    assert a[:,0].min()>=0 and a[:,7].max()<2*len(HORIZONS)
    return np.ascontiguousarray(a)


def ship_dist(paths,grid,recs,cutoff=10):
    p=np.ascontiguousarray(paths,dtype=np.float64)
    g=np.ascontiguousarray(grid,dtype=np.float64)
    a=np.ascontiguousarray(recs,dtype=np.float64)
    n,m,h=p.shape
    assert h==2 and g.shape==(len(grid),2) and len(grid)>0
    assert a.shape==(len(recs),10) and (len(a)==0 or a[:,0].max()+1<m)
    out=np.empty((n,2*len(HORIZONS),len(grid)),dtype='float32')
    kernel()(n,m,len(g),len(a),out.shape[1],float(cutoff),p,g,a,out)
    return out.reshape(n,2,len(HORIZONS),len(g))


def flight_hits(paths,grid,delay=0.,phase=.5,margin=0.):
    hits=np.zeros((len(paths),len(grid)),bool)
    for lo,hi,g in flights().values():
        t=(lo+(hi-lo)*phase-delay)/6
        if not 0<=t<paths.shape[1]-1:continue
        b=int(t)
        delta=paths[:,b]+(t-b)*(paths[:,b+1]-paths[:,b])
        if margin:g=g.buffer(margin)
        lowx,lowy,highx,highy=g.bounds
        # Bounding-box prefilter before the vectorized exact point test.
        active=np.flatnonzero((delta[:,0]>=lowx-grid[:,0].max())&(delta[:,0]<=highx-grid[:,0].min())&
                              (delta[:,1]>=lowy-grid[:,1].max())&(delta[:,1]<=highy-grid[:,1].min()))
        if not len(active):continue
        shapely.prepare(g)
        q=delta[active,None,:]+grid
        hits[active] |= shapely.intersects_xy(g,q[...,0],q[...,1])
    return hits


STATS=['12h','24h','36h','48h','72h','7d','ships','flights','both','union','all_hours','r3','r10']


def evaluate(paths,grid,delay=0.,hours=END,level=-.833,phase=.5,margin=0.,mode='jac',batch=250):
    recs=records(delay,hours,level,mode)
    assert hours<=END and (paths.shape[1]-1)*6>=min(END-delay,hours)-1.e-7
    blocks=[]
    for i in range(0,len(paths),batch):
        v=paths[i:i+batch]
        d=ship_dist(v,grid,recs)
        day=d[:,0].min(1)
        by_time=np.minimum.accumulate(d[:,0],axis=1)<=49
        air=flight_hits(v,grid,delay,phase,margin) if hours>240 else np.zeros_like(day,bool)
        x=day<=49
        cols=[air,x&air,x|air,(d.min((1,2))<=49)|air,(day<=9)|air,(day<=100)|air]
        out=np.column_stack([by_time.mean(2)]+[v.mean(1) for v in cols])
        assert np.allclose(out[:,6]+out[:,7]-out[:,8],out[:,9])
        assert np.all(out[:,9]<=out[:,10]) and np.all(out[:,11]<=out[:,9]) and np.all(out[:,9]<=out[:,12])
        blocks.append(out)
    return np.vstack(blocks)
