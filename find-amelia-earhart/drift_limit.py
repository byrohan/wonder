"""Bound the best simultaneous recovery of two rain gaps by one constant drift.

The search over a continuum is conditional on chart polygons and the release
epochs. No inference about the chance of seeing a specific object is intended.
"""
from math import radians, hypot, cos
from shapely import union_all
from shapely.affinity import translate
import numpy as np
from lexington import unit
from gaps import definition, CLOCK, MASKS, sweep, evaluate


def endpoint_range(key, epoch, window, uncertain_start, source):
    lo,hi = CLOCK[key]-epoch
    if not window:
        lo=hi=(lo+hi)/2
    if uncertain_start:
        width=np.ptp(CLOCK[source])/2
        lo,hi=lo-width,hi+width
    return lo,hi


def bound_gap(case, cell, window=True, uncertain_start=False, offset=0.):
    a,b,r,s=cell
    # Enclose all velocities in the cell by a disk about its polar midpoint.
    # Squared distance increases with |angle|, convex in speed, so extremes suffice.
    h,k=(a+b)/2,(r+s)/2
    v=k*unit(h)
    ang=radians((b-a)/2)
    dv=max(hypot(q*cos(ang)-k,q*np.sin(ang)) for q in (r,s))
    domain,epoch,keys=definition(case)
    source={"rain14":"14pm","rain15":"15am"}[case]
    possibilities=[]
    for key in keys:
        lo,hi=endpoint_range(key,epoch,window,uncertain_start,source)
        # Bound extra displacement by max elapsed time times the velocity radius.
        # Enclose the error disk with an axis-aligned square. Use linear
        # sweeps for its Minkowski sum to avoid approximating circular arcs.
        pad=max(abs(lo),abs(hi))*dv+offset+1.e-7
        q=translate(MASKS[key],*(-lo*v))
        sw=sweep(q,-(hi-lo)*v) if hi>lo else q
        if sw.distance(domain)>pad:
            continue
        xs=sweep(translate(sw,-pad,-pad),np.array([2*pad,0.]))
        padded=sweep(xs,np.array([0.,2*pad]))
        possibilities.append(padded.intersection(domain))
    return 100*union_all(possibilities).area/domain.area


def test_limit(ceiling,cap,window=True,uncertain_start=False,offset=0.,max_depth=13):
    """Each subdomain must be ruled out by at least one of the two gaps."""
    stack=[((a,a+30.,0.,cap),0) for a in range(0,360,30)]
    n=0
    biggest=0.
    while stack:
        cell,depth=stack.pop()
        n+=1
        a,b,r,s=cell
        h,k=(a+b)/2,(r+s)/2
        for case in ("rain14","rain15"):
            upper=bound_gap(case,cell,window,uncertain_start,offset)
            if upper<ceiling:
                biggest=max(biggest,upper)
                break
        else:
            if depth==max_depth:
                return False,n,cell
            stack.extend(((aa,bb,rr,ss),depth+1)
                         for aa,bb in [(a,h),(h,b)] for rr,ss in [(r,k),(k,s)])
    return True,n,biggest


def report():
    for args in [(90.,.9,True,False),(90.,.94,False,False),(90.,.85,True,True),(90.,.7,True,True,3.)]:
        value=test_limit(*args)
        print("ceiling, cap, window, variable epoch, optional padding",args,
              "all cells excluded, cells, worst cap or unresolved",value,flush=True)
    for a,s in [(307.5,.925),(307.5,.95),(307.5,.975),(310,1.175),(311.5,1.1125)]:
        print("degree, kt",a,s)
        for case in ("east","rain14","rain15"):
            print(case,evaluate(case,unit(a)*s).round(3))


if __name__=="__main__":
    report()
