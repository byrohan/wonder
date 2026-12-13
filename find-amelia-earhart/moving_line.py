"""A single trajectory from a release point through early and late searches.

Use all eligible six-hour starts near each site, but give each ID total
weight one. Also compute a closest-start-per-ID comparison. Outputs are
sample fractions, not disappearance or detection probabilities.
"""
from pathlib import Path
import time
import argparse
import csv
import numpy as np
import shapely as shp
from drifters import Region, HOWLAND
from line_search import CENTER, LINE, NORMAL, REF, TRACKS
from footprint import DAY,clip
from tracks import unit, interp
from gaps import MASKS, CLOCK

REF_XY=HOWLAND+CENTER
SHIFT=11*24-REF
HOURS=SHIFT+CLOCK["18pm"][-1]
NODES=np.arange(0,HOURS+6,6)
assert NODES[-2]<HOURS<=NODES[-1]
DISTANCES=np.arange(-200,201,10)
OFFSETS=np.array([-30,-20,-15,-11,-5,0,5,10,15,20,30])
TERMS=("n","ids","years","early_all","early","early_some","late_all","late","late_some",
       "joint","either","strict","broad","late_only","early_only","miss","ever5","ever3")


def sample(p,t):
    """Interpolate an N by times by 2 matrix of offsets."""
    u=np.atleast_1d(t)/6
    lo=np.floor(u).astype(int)
    a=(u-lo)[None,:,None]
    assert np.all((lo>=0)&(lo+1<p.shape[1]))
    return p[:,lo]*(1-a)+p[:,lo+1]*a


def daylight():
    intervals=[]
    for key,track in TRACKS.items():
        legs=[]
        for start,end in DAY:
            events=clip(track,start,end)[:,0]
            knots=NODES+REF
            t=np.unique(np.r_[events,knots[(knots>start)&(knots<end)]])
            legs.append((t-REF,HOWLAND+interp(track,t)))
        intervals.append((key,legs))
    return intervals


DAYTRACKS=daylight()
FLIGHTS=[]
for name in CLOCK:
    lo,hi=CLOCK[name]+SHIFT
    inside=NODES[(lo<NODES)&(NODES<hi)]
    poly=MASKS[name]
    shp.prepare(poly)
    FLIGHTS.append((name,poly,np.r_[lo,inside,hi],(lo+hi)/2))


def ship(paths):
    # On the union of all break times the relative path is linear. Orthogonal
    # projection with clamping gives exact closest approach on each leg.
    distance=[]
    for name,legs in DAYTRACKS:
        best=np.full(len(paths),np.inf)
        for t,pos in legs:
            d=sample(paths,t)-pos[None]
            v=np.diff(d,axis=1)
            u=d[:,:-1]
            f=np.clip(-np.sum(u*v,axis=2)/np.maximum(np.sum(v*v,axis=2),1e-20),0,1)
            q=u+v*f[:,:,None]
            best=np.minimum(best,(q[:,:,0]**2+q[:,:,1]**2).min(axis=1))
        distance.append(np.sqrt(best))
    return np.stack(distance,axis=1)


def air(paths):
    inside=np.zeros((len(paths),3),bool)
    for key,poly,t,mid in FLIGHTS:
        q=sample(paths,t)
        # A 6h break inside a flight is a vertex, not an averaged velocity.
        line=shp.linestrings(q)
        z=sample(paths,mid)[:,0]
        inside[:,0]|=shp.covers(poly,line)
        inside[:,1]|=shp.contains_xy(poly,z[:,0],z[:,1])
        inside[:,2]|=shp.intersects(poly,line)
    assert np.all(inside[:,0]<=inside[:,1]) and np.all(inside[:,1]<=inside[:,2])
    return inside


def evaluate(p):
    early=ship(p)
    sure,late,maybe=air(p).T
    nominal=early[:,list(TRACKS).index("log28")]
    e=nominal<=7
    low=early.max(axis=1)<=7
    high=early.min(axis=1)<=7
    return np.column_stack([low,e,high,sure,late,maybe,e&late,e|late,
                            low|sure,high|maybe,late&~e,e&~late,~(late|e),
                            (nominal<=5)|late,(nominal<=3)|late])


class Launches:
    def __init__(self,reg,season,radius):
        z=reg.d
        # All sites are within 203 NM of REF_XY.
        idx,_=reg.candidates(REF_XY,210+radius,season)
        self.nraw=len(idx)
        ok=[]
        for i in idx:
            w=reg.window(i,HOURS,0)
            if w.drogue==1 and not w.reason:
                ok.append(i)
        ok=np.array(ok)
        self.idx=ok
        self.xy=reg.xy[ok]
        self.uid=z["id"][z["row"][ok]]
        self.year=reg.year[ok]
        self.time=z["time"][ok]
        self.radius=radius
        self.reg=reg
        print(season,self.nraw,len(ok),"eligible",len(np.unique(self.uid)),"IDs",flush=True)

    def cohort(self,origin):
        d=np.linalg.norm(self.xy-origin,axis=1)
        ix=np.flatnonzero(d<=self.radius)
        # Same order used for nearest eligible start and all-start average.
        rank=np.lexsort((self.idx[ix],self.time[ix],d[ix],self.uid[ix]))
        ix=ix[rank]
        uid=self.uid[ix]
        _,first,counts=np.unique(uid,return_index=True,return_counts=True)
        groups={ "all":(np.repeat(1./counts,counts),np.arange(len(ix))),
                 "closest":(np.ones(len(first)),first) }
        i=self.idx[ix]
        xy=self.reg.xy[i[:,None]+np.arange(len(NODES))]
        return origin+xy-xy[:,:1],groups,self.year[ix],len(first)


def main(config):
    root=Region()
    outfile=config.out
    outfile.parent.mkdir(exist_ok=True,parents=True)
    clock=time.monotonic()
    with outfile.open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["season","radius","axis","offset","rate","heading","weight",*TERMS])
        for season in config.seasons:
            launches=Launches(root,season,config.radius)
            for offset in config.offsets:
                for axis in config.axis:
                    origin=REF_XY+axis*LINE+offset*NORMAL
                    p,groups,year,n=launches.cohort(origin)
                    if n==0:
                        continue
                    for rate,head in [(0,0)]+[(s,h) for h in config.headings for s in config.rates]:
                        extra=rate*NODES[:,None]*unit(head)
                        values=np.concatenate([evaluate(p[j:j+2048]+extra)
                                               for j in range(0,len(p),2048)])
                        for mode,(weight,take) in groups.items():
                            a=np.average(values[take],weights=weight,axis=0)
                            assert abs(a[7]+a[12]-1)<1e-8
                            assert a[8]<=a[7]+1e-8<=a[9]+1e-8
                            w.writerow([season,config.radius,axis,offset,rate,head,mode,
                                        len(take),n,len(np.unique(year[take])),*a.round(8)])
                f.flush()
                print(season,offset,round(time.monotonic()-clock,1),"s",flush=True)


def cli():
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,default=Path("out/moving.csv"))
    p.add_argument("--radius",type=float,default=90)
    p.add_argument("--seasons",nargs="+",choices=("all","jja","jul"),default=["jja","all"])
    p.add_argument("--axis",nargs="+",type=float,default=DISTANCES)
    p.add_argument("--offsets",nargs="+",type=float,default=OFFSETS)
    p.add_argument("--rates",nargs="*",type=float,default=[.15,.3,.45,.6])
    p.add_argument("--headings",nargs="+",type=float,default=[300])
    return p.parse_args()


if __name__=="__main__":
    main(cli())
