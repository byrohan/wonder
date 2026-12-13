"""Reachability for any time-varying velocity inside a convex set.

Propagate search regions backwards, including all times in each ship leg
and flight window. This is an opportunity envelope, not detection coverage.
"""
import numpy as np
import shapely as shp
from shapely.geometry import LineString
from fleet import (DIGEST,route,legs,REF_XY,LINE,NORMAL,SHIFT,CLOCK,MASKS,
                   sections,unit)
from lexington import scenarios

SPEED=scenarios()
PRINT=SPEED["print"]
OMIT=SPEED["drop DR"]
KEEP=SPEED["16 rows"]
ENVELOPE=np.array([PRINT,OMIT,KEEP])
QUADS=32


def velocity(leeway=0.,shift=0.):
    v=ENVELOPE.copy()
    if leeway:
        v=np.vstack([v,v+leeway*unit(300)])
    if shift:
        # Isotropic disk approximation circumscribed about the requested radius.
        v=(v[:,None]+shift/np.cos(np.pi/24)*unit(np.arange(0,360,15))[None]).reshape(-1,2)
    return np.array(shp.MultiPoint(v).convex_hull.exterior.coords[:-1])


def bins(a,b,x,y,v):
    """Ship leg endpoints at times a,b. Output all possible point preimages."""
    both=np.concatenate([x[:,None]-a[:,None,None]*v,
                         y[:,None]-b[:,None,None]*v],axis=1)
    return shp.convex_hull(shp.multipoints(both))


def ship_parts(p,v):
    whole=legs(p,False)[0]
    t=whole[:,0]
    xy=whole[:,1:]
    return bins(t[:-1],t[1:],xy[:-1],xy[1:],v)


def flight_parts(k,v):
    # For a triangle, Minkowski-add the convex hull of all admissible reverse
    # displacements during the flight. Covers even nonconvex polygon outlines.
    a,b=CLOCK[k]+SHIFT
    points=np.concatenate([-a*v,-b*v])
    poly=MASKS[k]
    tri=shp.get_parts(shp.constrained_delaunay_triangles(poly))
    assert abs(shp.area(tri).sum()-poly.area)<1e-6
    vertices=shp.get_coordinates(tri).reshape(len(tri),4,2)[:,:3]
    xyz=(vertices[:,:,None]+points[None,None]).reshape(len(tri),-1,2)
    return shp.convex_hull(shp.multipoints(xyz))


def groups(tracks,v):
    return {**{k:ship_parts(p,v) for k,p in tracks.items()},
            **{k:flight_parts(k,v) for k in CLOCK}}


def inflated(parts,r=7.,padding=0.,swan=0.,max_dist=280.):
    """Buffer by circumscribing polygon for conservative exclusion calculations."""
    areas={}
    for k,shapes in parts.items():
        reach=r if k in DIGEST else 0.
        reach+=swan if k=="SWAN" else padding
        keep=shp.distance(shapes,shp.Point(REF_XY))<max_dist+reach
        source=shp.union_all(shapes[keep])
        if reach>0:
            # Each buffer chord then lies at least the stated radius away
            # with straight-sided edges. Use larger factor to cover GEOS
            # rounding the segment count to the nearest whole segment.
            source=shp.buffer(source,reach/np.cos(np.pi/(2*QUADS)),quad_segs=QUADS)
        areas[k]=source
    return areas


def missing(poly,cross=0.,a=0.,b=200.):
    c=REF_XY+cross*NORMAL
    ray=LineString([c+a*LINE,c+b*LINE])
    gap=ray.difference(poly)
    out=[]
    for obj in shp.get_parts(gap):
        if obj.is_empty:
            continue
        x=(np.asarray(obj.coords)-c)@LINE
        if max(x)>min(x)+1e-4:
            out.append((round(float(min(x)),3),round(float(max(x)),3)))
    return sorted(out)


def sense(parts,ab=(85.,140.)):
    """Smallest extra clearance beyond nominal thresholds over a trial interval."""
    x=LineString(REF_XY+np.array(ab)[:,None]*LINE)
    d=[]
    for k,shapes in parts.items():
        v=shp.distance(x,shapes)
        d.append((round(float(np.min(v)-(7 if k in DIGEST else 0)),4),k,int(np.argmin(v))))
    return sorted(d)


def main():
    tracks={k:route(k) for k in DIGEST}
    print("EN velocity vertices",ENVELOPE)
    for label,v in [("print",PRINT[None]),("omit",OMIT[None]),("keep",KEEP[None]),
                    ("hull",velocity()),("hull+0.02",velocity(shift=.02)),
                    ("hull+0.05",velocity(shift=.05)),
                    ("hull+0.15NW",velocity(leeway=.15)),
                    ("hull+0.30NW",velocity(leeway=.30))]:
        parts=groups(tracks,v)
        for pad in [0,3]:
            fg=inflated(parts,padding=pad,swan=10 if pad else 0)
            a=shp.union_all(list(fg.values()))
            print(label,pad,"gaps",missing(a))
        print("clearance",sense(parts)[:3])


if __name__=="__main__":
    main()
