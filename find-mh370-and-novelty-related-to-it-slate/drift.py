"""Python bindings, units and geometry for the surface experiment."""
import ctypes as ct
from functools import lru_cache
import os
from pathlib import Path
import subprocess
import tempfile
import sys

import numpy as np
from pyproj import Geod, Transformer
from scipy.interpolate import CubicSpline

from acquire import D, R, arc, sha

WGS = Geod(ellps='WGS84')
TO_KM = Transformer.from_crs(4326,'+proj=aeqd +lat_0=-29.7 +lon_0=98.57 +datum=WGS84 +units=km',always_xy=True)
ORIGIN = np.datetime64('2014-03-08T00')
T0 = 25/1440
DTYPE = ct.POINTER(ct.c_double)


def ptr(a):
    assert a.flags['C_CONTIGUOUS'] and a.dtype==np.float64
    return a.ctypes.data_as(DTYPE)


class Grid(ct.Structure):
    _fields_ = [(k,DTYPE) for k in ('t','x','y','v')]+[(k,ct.c_int) for k in ('nt','nx','ny')]

    def __init__(self,t,x,y,v):
        self.buffers=[np.ascontiguousarray(u,dtype=np.float64) for u in (t,x,y,v)]
        assert all((np.diff(a)>0).all() and len(a)>1 for a in self.buffers[:3])
        assert v.shape==(len(t),len(y),len(x),2)
        super().__init__(*(ptr(a) for a in self.buffers),len(t),len(x),len(y))


@lru_cache(None)
def grid(model,depth=0,shift=0.5):
    with np.load(D/(model+'.npz')) as z:
        raw=z['wind'] if model in ('wind','april_wind') else z['raw']
        assert sha(raw.tobytes())==(R/(model+'.sha256')).read_text().strip()
        t=(z['time']-ORIGIN)/np.timedelta64(1,'D')
        if model in ('wind','april_wind'):
            return Grid(t,z['x'],z['y'],raw)
        if model in ('waves','check_wind'):
            v=raw.astype(float)
            v[v==float(z['missing'])]=np.nan
            return Grid(t,z['x'],z['y'],v*float(z['scale']))
        assert depth in (0,15)
        j=int(np.argmin(abs(z['z']+depth)))
        v=raw[:,j].astype(float)
        v[v==float(z['missing'])]=np.nan
        v*=float(z['scale'])
        return Grid(t+shift,z['x'],z['y'],v)


@lru_cache(None)
def engine():
    tmp=tempfile.TemporaryDirectory(dir=D)
    lib=Path(tmp.name)/('flow.dylib' if sys.platform=='darwin' else 'flow.so')
    mode='-dynamiclib' if sys.platform=='darwin' else '-shared'
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-fPIC',mode,'flow.cpp','-o',str(lib)],check=True)
    run=ct.CDLL(str(lib.resolve())).march
    run._tempdir=tmp
    run.restype=None
    run.argtypes=[ct.POINTER(Grid),ct.POINTER(Grid),DTYPE,DTYPE,ct.c_int,ct.c_double,
                  ct.c_int,DTYPE,ct.c_int,ct.c_int]
    return run


def track(xy,start,stop,model,depth=15,percent=0,left=0,*,shift=.5,hours=3,order=4,noise=None,group=0,extra=None):
    """percent is added percent of wind. Positive angles are CCW from downwind."""
    xy=np.asarray(xy)
    f=np.asarray(percent)/100
    u=f*np.cos(np.radians(left))
    v=f*np.sin(np.radians(left))
    a=np.stack(np.broadcast_arrays(xy[...,0],xy[...,1],start,stop,u,v),axis=-1)
    a=np.ascontiguousarray(a,dtype=np.float64)
    assert np.isfinite(a[...,2:]).all() and order in (2,4) and hours>0
    n=a.size//6
    out=np.empty(a.shape[:-1]+(2,))
    if noise is not None:
        noise=np.ascontiguousarray(noise,dtype=np.float64)
        assert noise.shape[:-2]==a.shape[:-1] and noise.shape[-1]==2 and group>0
        b=noise.shape[-2]
        assert group*b>=np.ceil(np.max(abs(a[...,3]-a[...,2]))*24/hours-1e-10)
        p=ptr(noise)
    else:
        p,group,b=None,0,0
    if extra is None:extra='april_wind' if model.startswith('april_') else 'wind'
    engine()(ct.byref(grid(model,depth,shift)),ct.byref(grid(extra)),ptr(a),ptr(out),n,hours/24,order,p,group,b)
    return out


def distance(a,b):
    a,b=np.broadcast_arrays(np.asarray(a,float),np.asarray(b,float))
    if a.ndim==1:
        return WGS.inv(*a.tolist(),*b.tolist())[2]/1000
    return WGS.inv(a[...,0],a[...,1],b[...,0],b[...,1])[2]/1000


def km(x):
    a=np.asarray(x)
    return np.stack(TO_KM.transform(a[...,0],a[...,1]),axis=-1)


def ll(x):
    a=np.asarray(x)
    return np.stack(TO_KM.transform(a[...,0],a[...,1],direction='INVERSE'),axis=-1)


@lru_cache(None)
def spine():
    a=np.asarray(arc()['features'][0]['geometry']['coordinates'])
    a=a[(a[:,0]>80)&(a[:,1]<-10)]
    assert (np.diff(a[:,1])<0).all()
    return CubicSpline(-a[:,1],a[:,0],extrapolate=False)


def on_arc(south):
    return np.stack([spine()(south),-np.asarray(south)],axis=-1)
