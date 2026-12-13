"""Actual-buoy sensitivity of the seven-track conditional gap.

Cross-check against direct vector calculations. All motions are transported
from a sampled origin to one point, never stitched between instruments.
"""
import argparse
import csv
import time
from pathlib import Path
import numpy as np
import shapely as shp
from fleet import DIGEST,route,legs,unit,REF_XY,LINE,NORMAL,HOURS,HOWLAND
from moving_line import Launches,Region,NODES,air,sample

SHIP=list(DIGEST)
LEVELS=["any_strict","day_nominal","all_nominal","any_broad","early",
        "all_ship","later_sea","any_air","day_air","no_hit"]
DISTS=[0,40,75,90,100,110,115,120,125,130,131,135,140,143,150,160,180,200]


class Fleet:
    def __init__(self):
        self.tracks={k:route(k) for k in SHIP}
        self.intervals=[]
        for i,k in enumerate(SHIP):
            block=[]
            for light in (True,False):
                for track in legs(self.tracks[k],light):
                    t=track[:,0]
                    knots=NODES[(t[0]<NODES)&(NODES<t[-1])]
                    nodes=np.unique(np.r_[t,knots])
                    xy=np.stack([np.interp(nodes,t,track[:,j]) for j in (1,2)],axis=1)
                    block.append((light,k,nodes,xy))
            self.intervals+=block

    def prepare(self,cutoff=30.):
        # Split darkness from day by subtracting solar boundaries from
        # continuously interpolated ship tracks. Also split at 6 h nodes.
        records=[]
        for i,k in enumerate(SHIP):
            track=self.tracks[k]
            z=legs(track,False)[0]
            t=z[:,0]
            extras=NODES[(t[0]<NODES)&(NODES<t[-1])]
            mark=np.array([u for leg in legs(track,True) for u in leg[[0,-1],0]])
            # Distinguish the Itasca early window from later activity.
            change=24+19+10/60-(8+43/60)
            cut=[change] if k=="ITASCA" and t[0]<change<t[-1] else []
            ts=np.unique(np.r_[t,extras,mark,cut])
            x,y=[np.interp(ts,t,z[:,j]) for j in (1,2)]
            for j in range(len(ts)-1):
                a,b=ts[j],ts[j+1]
                mid=(a+b)/2
                # Greenwich hour of release plus longitude/15.
                solar=(20+13/60+mid+12+(x[j]+x[j+1])/1800)%24
                lit=6<=solar<=18
                early=k=="ITASCA" and mid<change
                records.append((a,b,x[j],y[j],x[j+1],y[j+1],i,lit,early))
        self.records=np.array(records)
        self.cutoff=cutoff
        return self

    def fast(self,p):
        # A dense array of real-valued row records is passed across the
        # public C ABI. A separate slow path checks segment arithmetic.
        import ctypes as ct
        if not hasattr(self,"library"):
            self.library=ct.CDLL(str(Path("out/nearest.so").resolve()))
            self.library.nearest.argtypes=[ct.c_int,ct.c_int,ct.c_int,ct.c_int]+[ct.c_void_p]*3
            self.library.nearest.restype=None
        z=np.ascontiguousarray(p,dtype=np.float64)
        r=np.ascontiguousarray(self.records,dtype=np.float64)
        assert z.shape[1:]==(len(NODES),2) and r.shape[1]==9
        out=np.empty((len(z),2*len(SHIP)+2),dtype=np.float64)
        self.library.nearest(len(z),len(NODES),len(SHIP),len(r),z.ctypes.data,r.ctypes.data,out.ctypes.data)
        return out

    def slow(self,p):
        # Independent check using GEOS distance to piecewise linear relative track.
        d=np.full((len(p),2*len(SHIP)+2),np.inf)
        zero=shp.Point(0,0)
        for lit,k,t,xy in self.intervals:
            j=SHIP.index(k)+(0 if lit else len(SHIP))
            s=sample(p,t)-xy[None]
            dist=shp.distance(zero,shp.linestrings(s))
            d[:,j]=np.minimum(d[:,j],dist)
            if k=="ITASCA":
                mask=t<=24+19+10/60-(8+43/60)+1e-8
                if mask.sum()>=2:
                    j=-2 if lit else -1
                    d[:,j]=np.minimum(d[:,j],shp.distance(zero,shp.linestrings(s[:,mask])))
        return d

    def test(self):
        # Use artificial east and west paths to exercise all time breaks.
        rng=np.random.default_rng(7)
        p=REF_XY+rng.uniform(-150,150,(120,1,2))
        p=p+np.cumsum(rng.uniform(-10,10,(120,len(NODES),2)),axis=1)
        direct=self.slow(p)
        fast=self.fast(p)
        err=np.abs(fast-direct)
        print("max difference vs GEOS in NM",float(err.max()),flush=True)
        np.testing.assert_allclose(fast,direct,atol=1e-7)

    def evaluate(self,p,fast=True):
        d=self.fast(p) if fast else self.slow(p)
        n=len(SHIP)
        low,mid,high=air(p).T
        day=d[:,:n].min(axis=1)<=7
        ship=d[:,n:2*n].min(axis=1)<=7
        broad=np.any(d[:,n:2*n]<=np.array([17 if k=="SWAN" else 10 for k in SHIP]),axis=1)
        early=d[:,-2]<=7
        # "broad" here is any chart time plus a larger ship radius.
        # This trial variant does not expand flight outlines.
        return np.column_stack([low|(d[:,:n].min(axis=1)<=3),day|mid,ship|mid,
                                broad|high,early,ship,day&~early,high,mid,~(day|mid)])


def run(args):
    fleet=Fleet().prepare()
    if not args.slow:
        fleet.test()
    if args.check:
        return
    reg=Region()
    t0=time.monotonic()
    args.out.parent.mkdir(exist_ok=True,parents=True)
    with args.out.open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["season","radius","axis","cross","rate","bearing","sample",
                    "n","ids","years",*LEVELS])
        for season in args.seasons:
            setup=Launches(reg,season,args.radius)
            for off in args.offsets:
                for axis in args.axis:
                    center=REF_XY+axis*LINE+off*NORMAL
                    paths,groups,years,n=setup.cohort(center)
                    if n==0:
                        continue
                    if not args.slow:
                        np.testing.assert_allclose(fleet.fast(paths[:3]),fleet.slow(paths[:3]),atol=1e-7)
                    for speed,bearing in [(0,0)]+[(s,a) for s in args.rates for a in args.headings]:
                        delta=speed*NODES[:,None]*unit(bearing)
                        vals=np.concatenate([fleet.evaluate(paths[j:j+1000]+delta,not args.slow)
                                             for j in range(0,len(paths),1000)])
                        for name,(wt,i) in groups.items():
                            v=np.average(vals[i],axis=0,weights=wt)
                            assert np.all(np.diff(v[:4])>=-1e-10)
                            w.writerow([season,args.radius,axis,off,speed,bearing,name,
                                        len(i),n,len(set(years[i])),*v.round(8)])
                    f.flush()
                    print(season,off,axis,len(paths),round(time.monotonic()-t0,2),"s",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    p.add_argument("--slow",action="store_true")
    p.add_argument("--out",type=Path,default=Path("out/fleet.csv"))
    p.add_argument("--radius",type=float,default=90)
    p.add_argument("--seasons",nargs="+",default=["jja","all"])
    p.add_argument("--offsets",type=float,nargs="+",default=[0])
    p.add_argument("--axis",type=float,nargs="+",default=DISTS)
    p.add_argument("--rates",nargs="*",type=float,default=[.15,.3,.45,.6])
    p.add_argument("--headings",nargs="+",type=float,default=[300])
    run(p.parse_args())
