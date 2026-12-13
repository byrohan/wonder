"""Time-register charted searches. Areas are overlap opportunities, never detections."""
import argparse
import csv
from pathlib import Path
import time
import numpy as np
from shapely import union_all
from shapely.geometry import Polygon
from shapely.affinity import translate
from lexington import estimates, masks, times, scenarios, pct, unit

MASKS=masks()
CLOCK=times()
CASES={
    "east":("east_hatch","13am"),
    "rain14":("squall14","14pm"),
    "rain15":("squall15","15am"),
    "noon16":("estimate",84.),  # 13 July at 00:00 to 16 July noon
}


def definition(case):
    shape,ref=CASES[case]
    if shape=="estimate":
        return estimates(),ref,[k for k in CLOCK if k>="16am"]
    return MASKS[shape],CLOCK[ref].mean(),[k for k in CLOCK if CLOCK[k].mean()>CLOCK[ref].mean()]


def sweep(p, step):
    """Exact union of p with all its translations through a linear step.

    New interior points are swept by a boundary edge. A translating edge
    sweeps a parallelogram. Handles concavities, even where endpoints miss.
    """
    if p.is_empty or np.linalg.norm(step)<1e-11:
        return p
    parts=[p,translate(p,*step)]
    for poly in getattr(p,"geoms",[p]):
        if poly.geom_type!="Polygon":
            raise ValueError("need polygonal input")
        for ring in [poly.exterior,*poly.interiors]:
            xy=np.asarray(ring.coords)
            for a,b in zip(xy,xy[1:]):
                quad=Polygon([a,b,b+step,a+step])
                if quad.area>1e-10:
                    parts.append(quad)
    return union_all(parts)


def three_footprints(p, v, ta, tb, margin):
    """Brackets when each flight's clock within its operating window is unknown.

    Inner is the set inside for the whole window, outer is the set inside
    at some time. The difference via the swept complement handles concavities.
    Optional margin perturbs flight boundaries only. Units NM and hours.
    """
    mid=translate(p,*(-.5*(ta+tb)*v))
    first=translate(p,*(-ta*v))
    step=-(tb-ta)*v
    outer=sweep(first,step)
    # Big enough to cover every possible preimage of a point of 'first'.
    envelope=first.envelope.buffer(np.linalg.norm(step)+1.,join_style="mitre")
    inner=first.difference(sweep(envelope.difference(first),step))
    if margin>0:
        outer=outer.buffer(margin)
        inner=inner.buffer(-margin)
    return inner,mid,outer


def evaluate(case, v, margin=0., until=18, brackets=True, epoch=None):
    region, ref, keys=definition(case)
    if epoch is not None:
        ref=epoch
    groups=[[],[],[]]
    for k in keys:
        if int(k[:2])>until:
            continue
        t=CLOCK[k]-ref
        poly=MASKS[k]
        if brackets:
            shapes=three_footprints(poly,v,*t,margin)
        else:
            shapes=[None,translate(poly,*(-v*t.mean())),None]
        for group,p in zip(groups,shapes):
            if p is not None and p.intersects(region):
                group.append(p.intersection(region))
    a=np.array([100*union_all(g).area/region.area for g in groups])
    if brackets:
        assert np.min(np.diff(a))>-1.e-7, (case,a)
    return a


def table():
    for key in CASES:
        d,t,keys=definition(key)
        print(f"{key:10s} {d.area:.1f} sq NM   reference {t:.3f} hours from 13 July 0000")
        print("case             in throughout / midpoint / in at some time   +/- 3 NM")
        for name,v in scenarios().items():
            a=evaluate(key,v)
            b=evaluate(key,v,margin=3.)
            print(f"{name:14s}    {a[0]:6.2f}      {a[1]:6.2f}      {a[2]:6.2f}     [{b[0]:5.1f}, {b[2]:5.1f}]")
        if key=="noon16":
            print("Stationary cumulative by July 16,17,18",
                  *(round(evaluate(key,scenarios()["static"],until=i)[1],3) for i in range(16,19)))
    # At the printed set and drift, compare afternoon against morning reference.
    for hour in [6.6,8.45,12.,14.2]:
        print(f"Eastern gap at 13 July {hour:g}h", evaluate("east",scenarios()["print"],epoch=hour).round(2))
    for rate in [0,.01,.02,.03,.04]:
        print(f"Eastern gap with extra {rate:.0%} of 15 kt toward 300 deg",
              evaluate("east",scenarios()["print"]+rate*15*unit(300)).round(2))


def grid(path,step):
    """Scan direction and speed for the two charted rain losses and eastern gap."""
    path.parent.mkdir(parents=True,exist_ok=True)
    t0=time.monotonic()
    with path.open("w",newline="") as f:
        w=csv.writer(f)
        keys=["east","rain14","rain15"]
        w.writerow(["course","speed"]+[k+s for k in keys for s in ("_inner","_mid","_outer")])
        # Include a wide range of headings around west and northwest. A grid
        # checks for adverse drift directions without assigning probabilities.
        for a in np.arange(240,360.00001,step):
            for b in np.arange(.1,2.00001,step*.025):
                v=unit(a)*b
                z=np.hstack([evaluate(k,v) for k in keys])
                w.writerow([round(a,4),round(b,5),*z.round(6)])
            f.flush()
            print(f"course {a:g}, elapsed {time.monotonic()-t0:.1f} seconds",flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--grid",type=Path)
    ap.add_argument("--step",type=float,default=1.)
    cfg=ap.parse_args()
    if cfg.grid:
        grid(cfg.grid,cfg.step)
    else:
        table()
