"""Intersect a possible 337/157 line with Itasca's early swept corridor.

The aircraft's crossing co-ordinate is not its last known position. Shift
along or perpendicular to the line as explicit geometric sensitivities.
"""
from pathlib import Path
import argparse
import numpy as np
from shapely.geometry import LineString
from shapely import contains_xy
from crossing import H,SCALE,LINE,NORMAL,MODES,DEG
from tracks import START, unit, models
from footprint import covered, DAY, ALL, release_frame

# Same origin used to express aircraft and ship coordinates.
CENTER=(H-np.array([180+203/60,.8]))*SCALE
TRACKS=models()
REF=20+13/60-11.5
DRIFTS={"still":np.zeros(2),"west":unit(270.),"northwest":.45*unit(314.)}
NAMES=["no update","mid fix","late fix","wind update"]


def intervals(poly,cross=0.,origin=CENTER):
    center=origin+cross*NORMAL
    axis=LineString(center+np.array([-1,1])[:,None]*1000*LINE)
    result=[]
    cut=poly.intersection(axis)
    for part in getattr(cut,"geoms",[cut]):
        if part.is_empty or part.geom_type!="LineString":
            continue
        d=(np.array(part.coords)-center)@LINE
        result.append((min(d),max(d)))
    return sorted(result)


def percent(ranges,s,shift=0):
    """Count positions translated by shift, including both boundaries."""
    n=np.zeros_like(shift,dtype=int)
    for a,b in ranges:
        n+=np.searchsorted(s,b-shift,side="right")-np.searchsorted(s,a-shift,side="left")
    return 100*n/len(s)


def sorted_s(data,name="chater",early=False):
    out=[]
    for k in MODES:
        a=data[name+"_"+k]
        m=np.isfinite(a[:,1])
        if early:
            m&=a[:,0]<=20+13/60
        out.append(np.sort(a[m,1]))
    return out


def corridor(k,r=7.,v="still",windows=DAY):
    return covered(TRACKS[k],r,DRIFTS[v],REF,windows,q=128)


def compare(ss,r=7.,v="still",cross=0.,shift=0.,windows=DAY):
    x=[]
    for k in TRACKS:
        segments=intervals(corridor(k,r,v,windows),cross)
        x.append([percent(segments,s,shift) for s in ss])
    return np.stack(x)


def bracket(v):
    return " ".join(f"{x:5.1f}–{y:5.1f}" for x,y in zip(v.min(axis=0),v.max(axis=0)))


def validate(ss):
    # Independent point-to-segment distances on every track and two drift scenarios.
    for k in TRACKS:
        for v in ("still","west"):
            lines=release_frame(TRACKS[k],DAY,DRIFTS[v],REF)
            for cross in [0,-10.,10.]:
                s=np.linspace(-200,200,20001)
                q=CENTER+s[:,None]*LINE+cross*NORMAL
                closest=np.full(len(s),np.inf)
                for line in lines:
                    for a,b in zip(line.coords,list(line.coords)[1:]):
                        vec=np.subtract(b,a)
                        if vec@vec>0:
                            t=np.clip((q-a)@vec/(vec@vec),0,1)
                            d=np.linalg.norm(q-a-t[:,None]*vec,axis=1)
                            closest=np.minimum(closest,d)
                ranges=intervals(corridor(k,7,v),cross)
                mask=np.zeros(len(s),bool)
                for a,b in ranges:
                    mask|=(s>=a)&(s<=b)
                assert np.all(mask==(closest<=7)) or np.max(abs(closest[mask!=(closest<=7)]-7))<.001
                assert abs(percent(ranges,s)-100*mask.mean())<1e-8
    print("grid/segment check passed")


def southwest_limit(k,v="still",windows=ALL,r=7.):
    # Exact projected edge of a union of capsules. A linear functional
    # on a segment attains its minimum at an endpoint, then add the radius.
    p=np.vstack([np.asarray(line.coords) for line in
                 release_frame(TRACKS[k],windows,DRIFTS[v],REF)])
    return r-np.min((p-CENTER)@NORMAL)


def table(data):
    ss=sorted_s(data)
    print("Reported line through R25 Howland proxy, signed NM toward 337")
    for k in TRACKS:
        print(k,"day",np.round(intervals(corridor(k)),2).tolist(),
              "24h",np.round(intervals(corridor(k,windows=ALL)),2).tolist())
    print("Farthest 247-degree offset, 7 NM, all hours")
    for v in DRIFTS:
        limits=np.array([southwest_limit(k,v) for k in TRACKS])
        print(v,limits.round(3))
        assert limits.max()<11
        for k in TRACKS:
            assert not intervals(corridor(k,7.,v,ALL),-11)
    print("percent across track choices"," | ".join(NAMES))
    for r in [3,5,7,10]:
        for v in DRIFTS:
            print("day",r,v,bracket(compare(ss,r,v)))
    print("night included 7 still",bracket(compare(ss,windows=ALL)))
    early=sorted_s(data,early=True)
    print("line by 2013",list(map(len,early)),bracket(compare(early)))
    for x in [-15,-10,-7,-5,0,5,7,10,15]:
        print("translate toward 067",x,bracket(compare(ss,cross=x)))
    for y in [-120,-90,-60,-30,0,30,60,90,120]:
        print("translate toward 337",y,bracket(compare(ss,shift=y)))
    for name in ["r25","flat18","rapid","scale","rapidscale","takeoff","low","high","slow","refine"]:
        if name+"_none" in data:
            print(name,bracket(compare(sorted_s(data,name))))
    validate(ss)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--path",type=Path,default=Path("out/crossings.npz"))
    cfg=p.parse_args()
    with np.load(cfg.path) as data:
        table(data)
