"""Independent R43 check with direct observer ephemerides, plus precision tests.

Positive signed distance means a launch along 337 true from the reference.
Negative is 157 true. Altitudes are geometric topocentric center altitudes.
"""
from math import degrees
from datetime import datetime, timedelta
from functools import lru_cache
import numpy as np
from pyproj import Geod
from scipy.optimize import minimize_scalar,brentq
import ephem

T0=datetime(1937,7,2,20,13)
G=Geod(ellps='WGS84')
REF=(-176.6167,0.8067)


def offset(d,b=337.,ref=REF):
    return G.fwd(*ref,b,d*1852.)[:2]


def local(t,pt=REF):
    observer=ephem.Observer()
    observer.lon,observer.lat=map(float,np.radians(pt))
    observer.elevation=0.
    observer.pressure=0.
    observer.date=T0+timedelta(minutes=t)
    s=ephem.Sun(observer)
    return degrees(s.az),degrees(s.alt)


@lru_cache(maxsize=None)
def high(t,r):
    if r==0:
        return local(t)[0],0.
    def neg(b):
        return -local(t,offset(r,b))[0]
    # Global search around the rim followed by local refinement in bearing.
    grid=np.arange(0,360,4)
    start=float(grid[np.argmin([neg(b) for b in grid])])
    p=minimize_scalar(neg,bounds=(start-4,start+4),method='bounded',
                      options={'xatol':.005})
    return -p.fun,p.x%360


def cutoff(r,tol=.5):
    def residual(t):
        return high(t,r)[0]-(67.-tol)
    if residual(0)>=0:
        return 0.
    assert residual(-120)>0
    return brentq(residual,-120.,0.,xtol=.002)


def shift(t,d):
    # Moving perpendicular to 337 at each sample (067 clockwise inland normal
    # at the reference), find where the target altitude actually holds.
    base=offset(d)
    h=local(t)[1]
    def f(x):
        return local(t,offset(x,67,base))[1]-h
    return brentq(f,-75,75,xtol=.0002)


def report():
    print('PyEphem',ephem.__version__,'Sun at reference at 2013 UTC',local(0))
    print('radius NM, latest UTC and age (min) admitting lower limit 66.5 deg, max az at 2013, ages for total tolerances 1,2,3,4 deg')
    for r in (0,50,100,200,250,300,350):
        t=cutoff(r)
        clock=T0+timedelta(minutes=t)
        print(r,clock.strftime('%H%M:%S'),round(-t,2),round(high(0,r)[0],4),
              *[round(abs(cutoff(r,e)),2) for e in (1.,2.,3.,4.)])
    print('minimum radius NM for contemporaneous 157 rounded',
          brentq(lambda r:high(0,r)[0]-66.5,325,375,xtol=.002))
    print('At 100 NM, (1908,1909) UTC',high(-65,100),high(-64,100))
    assert high(-65,100)[0]>66.5>high(-64,100)[0]
    for t in (-65,-64,0):
        # Independent interior mesh sanity test of the rim assumption.
        largest=max(local(t,offset(r,b))[0] for r in range(0,101,5) for b in range(0,360,3))
        assert abs(high(t,100)[0]-largest)<.001
    print('Displacement NM along true 067 at signed distances from Howland')
    dists=(-200,-150,-100,-50,0,50,100,150,200)
    print('time azimuth altitude',*dists)
    for t in (-146,-86,-65,-61,-55,0):
        print((T0+timedelta(minutes=t)).strftime('%H%M'),*np.round(local(t),3),
              *[round(shift(t,d),2) for d in dists])


if __name__=='__main__':
    report()
