"""Regional drift experiments with time-dependent two-dimensional velocity fields.

Positions are [east longitude, north latitude] in degrees. Time is hours since
2014-03-08T00:00Z. Missing values propagate rather than sliding along coasts.
"""
from datetime import date,timedelta
from functools import lru_cache
from math import ceil
import numpy as np
from scipy.ndimage import map_coordinates
from pyproj import Geod

from sources import DATA
from ocean import FIRST, LAST

BASE=date(2014,3,8)
START=19.5/60   # last log-on, approximate
IMAGE=15*24+4   # CSIRO Part III ~04Z on 23 March
GEOD=Geod(ellps="WGS84")
MODELS=("globcurrent","glorys")
CASES=("passive","w1.2","w3","waves","deep")
COEFF={"passive":(0.,0.),"w1.2":(.012,0.),"w3":(.03,0.),"waves":(0.,1.),"deep":(0.,0.)}

def displacement(p,q):
    """East, north components of shortest geodesic in km at p."""
    p,q=np.broadcast_arrays(p,q)
    az,_,s=GEOD.inv(p[...,0],p[...,1],q[...,0],q[...,1])
    a=np.deg2rad(az)
    return np.stack((np.sin(a),np.cos(a)),axis=-1)*(np.asarray(s)[...,None]/1000)

def distance(p,q):
    return np.linalg.norm(displacement(p,q),axis=-1)

def degrees_per_metre(latitude):
    """Inverse lengths of local axes, using the two WGS84 radii of curvature."""
    rad=np.deg2rad(latitude)
    e2=6.6943799901413165e-3
    denom=1-e2*np.sin(rad)**2
    invN=np.sqrt(denom)/6378137.
    return np.column_stack((invN/np.cos(rad),invN*denom/(1-e2)))*(180/np.pi)

@lru_cache(maxsize=32)
def read(product,day,ix):
    return np.load(DATA/product/f"{day}-{ix}.npy",allow_pickle=False)

class Field:
    def __init__(self,name,level=0,noon=True):
        self.name=name
        self.level=level
        axes=np.load(DATA/name/"axes.npz")
        self.x,self.y=axes["x"].astype(float),axes["y"].astype(float)
        self.scale=np.array([(len(a)-1)/(a[-1]-a[0]) for a in [self.x,self.y]])
        self.origin=np.array([self.x[0],self.y[0]])
        for v in [self.x,self.y]:
            assert np.max(abs(v-np.linspace(v[0],v[-1],len(v))))<2e-5
        self.dt=24 if name in MODELS else 6
        # The currents are daily means. Put their midpoint at 12Z by default.
        # Wind and waves are instantaneous 6-hour samples.
        self.offset=12 if noon and self.dt==24 else 0

    def data(self,ix):
        h=ix*self.dt
        day=BASE+timedelta(days=h//24)
        if day<FIRST or day>LAST:
            raise ValueError(f"{day} outside fetched interval")
        return read(self.name,day,self.level if self.dt==24 else h%24)

    def __call__(self,p,t):
        raw=(t-self.offset)/self.dt
        index=int(np.floor(raw))
        weight=raw-index
        coords=((p-self.origin)*self.scale).T[::-1]
        def sample(i):
            z=self.data(i)
            return np.column_stack([map_coordinates(v,coords,order=1,cval=np.nan,output=float) for v in z])
        a=sample(index)
        if weight>1e-12:
            a+=(sample(index+1)-a)*weight
        return a

class Velocity:
    def __init__(self,model,case,noon=True):
        self.current=Field(model,15 if case=="deep" else 0,noon)
        self.wind=Field("wind")
        self.waves=Field("stokes")
        self.windage,self.stokes=COEFF[case]

    def __call__(self,p,t):
        v=self.current(p,t)
        if self.windage:
            v+=self.windage*self.wind(p,t)
        if self.stokes:
            v+=self.stokes*self.waves(p,t)
        return v

def integrate(velocity,positions,t0,t1,hours=3.,walk_km=0.,rng=None,record=False):
    """Midpoint RK2 in geodetic coordinates plus optional isotropic increments.

    walk_km is RMS horizontal distance after a day of independent increments.
    Stochastic trials here describe dispersion sensitivity. They do not
    implement the time reversal of a diffusion process.
    """
    p=np.array(positions,dtype=float,copy=True)
    assert p.ndim==2 and p.shape[1]==2 and hours>0
    n=max(1,ceil(abs(t1-t0)/hours))
    dt=(t1-t0)/n
    trace=[p.copy()] if record else None
    if walk_km and rng is None:
        raise ValueError("Specify random generator for dispersion")
    for k in range(n):
        t=t0+k*dt
        m=degrees_per_metre(p[:,1])
        mid=p+(1800*dt)*velocity(p,t)*m
        f=velocity(mid,t+dt*.5)
        dr=(3600*dt)*f
        if walk_km:
            dr+=rng.normal(0,1000*walk_km*np.sqrt(abs(dt)/48),size=dr.shape)
        p+=dr*degrees_per_metre(mid[:,1])
        if record:
            trace.append(p.copy())
    return np.array(trace) if record else p

def album_positions(objects):
    return np.column_stack((objects['lon'],objects['lat']))
