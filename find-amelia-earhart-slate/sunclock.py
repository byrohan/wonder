"""When can a local Sun line round to 157/337 near Howland?

All times July 2, 1937 UT1 approximating GMT. Azimuth is referenced to
true north at the observer. Slopes on a chart and courses are different
observables. No emission or turn time inferred directly from this test.
"""
from functools import lru_cache
import numpy as np
from scipy.optimize import minimize_scalar,brentq
from pyproj import Geod
from predawn import coefficients,angles,observer,body,ROOT
from sea import H
G=Geod(ellps='WGS84')
Q=H-[360.,0.]
CALL=np.array([19.2,19+28/60,20+13/60])


def location(r,bearing,centre=Q):
    a=np.asarray(bearing)
    n=np.ones_like(a,dtype=float)
    return np.array(G.fwd(n*centre[0],n*centre[1],a,n*np.asarray(r)*1852.)[:2])


def azimuth(hr,p):
    gha,dec=coefficients('Sun',hr)
    lon,lat=np.deg2rad(p)
    h=lon+gha
    north=np.cos(lat)*np.tan(dec)-np.sin(lat)*np.cos(h)
    east=-np.sin(h)
    return np.rad2deg(np.arctan2(east,north))


def extreme(hr,r,centre=Q,high=True):
    # For a body east of the observer above the horizon, local azimuth
    # strictly increases with latitude at fixed longitude. Its interior
    # cannot be a maximum. Confirm the solar hour-angle bounds separately.
    sign=-1 if high else 1
    def obj(b):
        return sign*azimuth(hr,location(r,b,centre))
    k=np.arange(0,360,2)
    start=k[np.argmin(obj(k))]
    res=minimize_scalar(obj,bounds=(start-2,start+2),method='bounded')
    return sign*res.fun,res.x%360


def closest(hr,tol=.5):
    if abs(azimuth(hr,Q)-67)<=tol:return 0.,np.nan,Q
    root=brentq(lambda r:extreme(hr,r)[0]-(67-tol),0,800)
    u,b=extreme(hr,root)
    return root,b,location(root,b)


def allowed(hr,cap=87,v=180,slack=0):
    return cap+(np.min(abs(CALL-hr))+slack/60)*v


def crossing(cap=87,v=180,slack=0,tol=.5,centre=Q):
    # A moving aircraft must be in every such disc. Using only the
    # smallest is a relaxation when ranging against a common fixed point.
    def f(t):return extreme(t,allowed(t,cap,v,slack),centre)[0]-67+tol
    grid=np.linspace(18+45/60,CALL[-1],181)
    flags=np.array([f(t)>=0 for t in grid])
    if flags[-1]:return CALL[-1]
    n=np.flatnonzero(flags)[-1]
    return brentq(f,grid[n],grid[n+1])


def clock(t):
    s=round(3600*t)
    return f'{s//3600:02d}:{s//60%60:02d}:{s%60:02d}'


def verify():
    from skyfield.api import load_file,load,wgs84
    e=load_file(str(ROOT/'de421.bsp'))
    ts=load.timescale(builtin=True)
    errs=[]
    for t in [19.,*CALL]:
        r,b,x=closest(t)
        for lon,lat in [Q,x,location(87,extreme(t,87)[1])]:
            for m in (0.,304.8,2438.4):
                topo=(e['earth']+wgs84.latlon(lat,lon,elevation_m=m)).at(ts.ut1(1937,7,2,hour=t))
                alt,az,_=topo.observe(e['sun']).apparent().altaz()
                err=az.degrees-azimuth(t,[lon,lat])
                errs.append(err)
    print('JPL vs direction max degrees',len(errs),max(abs(np.array(errs))))
    assert max(abs(np.array(errs)))<.001
    # Dense boundary scan and 12 radii in the domain of the nominal
    # upper bound. Check that the azimuth maxima never increase after
    # the tabulated deadline for the central setting by enough to match.
    t0=crossing()
    bearing=np.arange(0.,360.,.25)
    diff=[]
    for t in np.linspace(18.75,CALL[-1],180):
        r=allowed(t)
        p=location(r*np.linspace(0,1,12)[:,None],np.broadcast_to(bearing,(12,len(bearing))))
        peak=extreme(t,r)[0]
        diff.append(peak-azimuth(t,p).max())
        if t>t0:assert peak<66.5
    print('dense check max disagreement degrees',np.max(np.abs(diff)))
    assert max(abs(np.array(diff)))<.0001
    print('max possible 1-min grid late gap, nominal, deg',
        max(extreme(t,allowed(t))[0] for t in np.arange(19.5,20.22,1/60))-66.5)


def main():
    print('time, Howland az, min and max at 87 NM, closest point rounding to 157')
    for h in [18.25,18.5,18.75,19.,19.1,*CALL[:2],19.75,20.,CALL[2]]:
        dist,az,p=closest(h)
        print(clock(h),np.round([azimuth(h,Q),extreme(h,87,high=False)[0],
              extreme(h,87)[0],dist,az,*p],4).tolist())
    for cap,v,slack in [(0,0,0),(87,0,0),(87,180,0),(87,200,2),
                          (100,200,2),(130,200,2),(160,200,2),(210,200,2)]:
        times=[clock(crossing(cap,v,slack,tol)) for tol in [.5,1.,1.5,2.]]
        print('cap, speed, timing slack min',cap,v,slack,'latest by tolerances .5/1/1.5/2',times)
    print('20:13 distances by tolerances .5/1/1.5/2/3',
          [round(closest(CALL[-1],tol)[0],2) for tol in [.5,1,1.5,2,3]])
    verify()


if __name__=='__main__':main()
