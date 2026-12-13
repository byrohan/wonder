"""Advect the missed areas along the *displacements* of nearby buoy tracks."""
import argparse
from pathlib import Path
import csv
import time

import numpy as np
from shapely import union_all, intersection_all
from shapely.affinity import translate
from gaps import MASKS, CLOCK, definition, sweep, unit
from drifters import Region, DURATION

SITES=("east","rain14","rain15")
OUT=Path("out/analogue.csv")
ZERO=np.zeros(2)


def whole_window(poly,offsets):
    """For a piecewise-linear path, inside at all or any times in a flight.

    Sweep each segment in the release frame. For the all-times calculation,
    subtract the swept complement from the initial shape. Each segment's
    bounding rectangle contains every preimage needed to test that segment.
    """
    parts=[]
    holes=[]
    first=translate(poly,*(-offsets[0]))
    radius=np.linalg.norm(offsets-offsets[0],axis=1).max()+1
    outside=poly.envelope.buffer(radius,join_style="mitre").difference(poly)
    for a,b in zip(offsets,offsets[1:]):
        parts.append(sweep(translate(poly,*(-a)),a-b))
        holes.append(sweep(translate(outside,*(-a)),a-b))
    return first.difference(union_all(holes)),union_all(parts)


def geometry(site,window,leeway=ZERO,brackets=False,margin=0.,keys=None):
    region,ref,flights=definition(site)
    if keys is not None:
        flights=[k for k in flights if k in keys]
    groups=[[],[],[]]
    for k in flights:
        a,b=CLOCK[k]-ref
        mid=(a+b)*.5
        poly=MASKS[k]
        step=window.offset(mid)+mid*leeway
        shapes=[None,translate(poly,*(-step)),None]
        if brackets:
            ts=np.r_[a, np.arange((np.floor(a/6)+1)*6,b,6), b]
            offsets=window.offset(ts)+ts[:,None]*leeway
            # Quick reject if no possible overlap even at most favourable time.
            radius=np.linalg.norm(offsets-step,axis=1).max()+margin+1e-7
            if shapes[1].distance(region)>radius:
                continue
            low,high=whole_window(poly,offsets)
            if margin>0:
                low=low.buffer(-margin)
                high=high.buffer(margin)
            shapes[0]=low
            shapes[2]=high
        for i,shape in enumerate(shapes):
            if shape is not None and shape.intersects(region):
                groups[i].append(region.intersection(shape))
    return [union_all(g) for g in groups]


def shares(site,window,leeway=ZERO,brackets=False,margin=0.,keys=None):
    shapes=geometry(site,window,leeway,brackets,margin,keys)
    v=np.array([s.area for s in shapes])*100/definition(site)[0].area
    if brackets:
        assert np.min(np.diff(v))>=-1e-6,(site,window.uid,v)
    else:
        v[[0,2]]=np.nan
    return v


def analyze(region,path=OUT,all_bounds=False):
    path.parent.mkdir(exist_ok=True,parents=True)
    t0=time.monotonic()
    cache={}
    with path.open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["site","season","max_radius","uid","epoch","year","month","x","y","distance",
                    "drogue","depth","status","peak_ci","dx","dy","net_speed","inner","mid","outer",
                    "inner3","outer3","last_two","plus15","plus30","plus45","plus60"])
        for site in SITES:
            for radius,season in [(90,"jja"),(90,"jul"),(90,"all"),(180,"jja")]:
                windows=region.select(site,radius,season)
                for x in windows:
                    row=[site,season,radius,x.uid,x.time,x.year,x.month,*x.xy,x.dist,
                         x.drogue,x.depth,x.reason or "ok",x.error]
                    if x.reason:
                        w.writerow(row+[""]*13)
                        continue
                    key=(site,x.i)
                    # All JJA starts within 90 NM have full interval results.
                    full=all_bounds or (season=="jja" and radius==90)
                    if key not in cache or (full and np.isnan(cache[key][3])):
                        dx=x.offset(DURATION[site])
                        speed=np.linalg.norm(dx)/DURATION[site]
                        v=shares(site,x,brackets=full)
                        bounds=shares(site,x,brackets=True,margin=3.)[[0,2]] if full else [np.nan,np.nan]
                        if full:
                            assert bounds[0]<=v[0]+1e-6 and bounds[1]>=v[2]-1e-6
                        later=shares(site,x,keys=[k for k in CLOCK if k>="17am"])[1]
                        extra=[shares(site,x,u*unit(300.))[1] for u in (.15,.30,.45,.60)]
                        cache[key]=[*dx,speed,*v,*bounds,later,*extra]
                    w.writerow(row+list(np.round(cache[key],7)))
                f.flush()
                print(site,radius,season,"selected",len(windows),"unique track/site",len(cache),
                      round(time.monotonic()-t0,1),"s",flush=True)


def read(path=OUT):
    return np.genfromtxt(path,names=True,delimiter=",",dtype=None,encoding="utf8")


def subset(raw,site,radius=90,season="jja",status=None):
    rows=raw[(raw["site"]==site)&(raw["season"]==season)&
             (raw["max_radius"]==max(radius,90))&(raw["distance"]<=radius)&
             (raw["status"]=="ok")]
    if status is not None:
        rows=rows[rows["drogue"]==status]
    assert len(np.unique(rows["uid"]))==len(rows)
    return rows


def summary(raw):
    print("site season radius drogue n median[25,75] count reaching 90% plain +.15 +.30 +.45 +.60 kt")
    for site in SITES:
        for r,s in [(90,"jja"),(45,"jja"),(90,"jul"),(90,"all"),(180,"jja")]:
            for drogue in [1,0]:
                x=subset(raw,site,r,s,drogue)
                if len(x)==0:
                    continue
                v=np.percentile(x["mid"],[50,25,75])
                count=[sum(x[k]>=90) for k in ("mid","plus15","plus30","plus45","plus60")]
                print(site,s,r,drogue,len(x),v.round(1),*count)
                if r==90 and s=="jja":
                    print("   count >=90%  inner3/inner/mid/outer/outer3/17-18 alone",
                          *(sum(x[k]>=90) for k in ("inner3","inner","mid","outer","outer3","last_two")))
                    print("   years represented",len(np.unique(x["year"])),"net speed kt 10/50/90%",
                          np.percentile(x["net_speed"],[10,50,90]).round(2))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--read",action="store_true")
    p.add_argument("--full",action="store_true")
    p.add_argument("--csv",type=Path,default=OUT)
    args=p.parse_args()
    if not args.read:
        analyze(Region(),args.csv,args.full)
    summary(read(args.csv))
