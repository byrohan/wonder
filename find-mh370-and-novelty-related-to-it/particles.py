"""Forward drift grid for the March 23 image-conditional tests.

Treat each origin, model and floating behaviour separately. Do not multiply
the 12 ratings as independent observations. No fit to a specific aircraft type.
"""
import argparse
from pathlib import Path
import time
import numpy as np
from sources import DATA,features
from transport import GEOD,Velocity,integrate,START,IMAGE,MODELS,CASES,distance
from geo import write_csv

OFFSETS=np.array([-25,-12.5,0,12.5,25.])
BENCH={'CSIRO':(92.8,-35.6),'hole6':(94.45410,-33.87390),'hole7':(87.82790,-37.94154),
       'hole14':(93.82822,-34.16914),'hole1':(93.20246,-34.56126)}
N=1024
SEED=3702014
PATH=DATA/'ensemble'

def origins():
    # Travel northeast along the reference arc. Its right-hand side is SE,
    # approximately away from the satellite. Sample at uniform 10 km intervals.
    a=np.array(features('arc7')[0]['geometry']['coordinates'],float)
    a=a[(a[:,1]>=-40.)&(a[:,1]<=-31.)]
    az,_,d=GEOD.inv(a[:-1,0],a[:-1,1],a[1:,0],a[1:,1])
    s=np.r_[0.,np.cumsum(d)]
    t=np.arange(0,s[-1],10000.)
    lon,lat=[np.interp(t,s,v) for v in a.T]
    heading=np.interp(t,(s[1:]+s[:-1])*.5,az)
    rows=[]
    for along,(x,y,bearing) in enumerate(zip(lon,lat,heading)):
        for nm in OFFSETS:
            u,v,_=GEOD.fwd(x,y,bearing+90,nm*1852)
            rows.append(dict(label="grid",along_km=along*10,cross_nm=nm,lon=round(u,7),lat=round(v,7)))
    for name,(x,y) in BENCH.items():
        rows.append(dict(label=name,along_km=None,cross_nm=None,lon=x,lat=y))
    return rows

def coords(rows):
    return np.array([(r['lon'],r['lat']) for r in rows])

def forward(model,case,pts,n,seed,step=3.0):
    v=Velocity(model,case)
    p=np.repeat(pts,n,axis=0)
    rng=np.random.default_rng(seed)
    q=integrate(v,p,START,IMAGE,hours=step,walk_km=9.26,rng=rng)
    return q.reshape(len(pts),n,2)

def get(model,case,n=N,seed=SEED):
    path=PATH/f"{model}-{case}-{n}-{seed}.npy"
    if not path.exists():
        path.parent.mkdir(exist_ok=True,parents=True)
        pts=coords(origins())
        now=time.monotonic()
        print('integrating',model,case,len(pts)*n,flush=True)
        # Common random numbers isolate sensitivity across model choices.
        q=forward(model,case,pts,n,seed)
        assert np.isfinite(q).all()
        with path.with_suffix('.tmp').open('wb') as f:
            np.save(f,q,allow_pickle=False)
        path.with_suffix('.tmp').replace(path)
        print("elapsed seconds",round(time.monotonic()-now,1),flush=True)
    return np.load(path,allow_pickle=False)

def convergence():
    pts=coords(origins())
    checks=[]
    for model in MODELS:
        for case in CASES:
            v=Velocity(model,case)
            coarse=integrate(v,pts,START,IMAGE,hours=3)
            fine=integrate(v,pts,START,IMAGE,hours=1)
            alt=integrate(Velocity(model,case,noon=False),pts,START,IMAGE,hours=3)
            for field,q in [('dt1h',fine),('daily00Z',alt)]:
                d=distance(coarse,q)
                checks.append(dict(model=model,case=case,change=field,
                                   median_km=round(float(np.median(d)),4),
                                   p95_km=round(float(np.percentile(d,95)),4),
                                   max_km=round(float(d.max()),4)))
    write_csv("integration.csv",checks)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=N)
    p.add_argument('--test',action='store_true')
    p.add_argument('--seed',type=int,default=SEED)
    a=p.parse_args()
    if a.test:
        convergence()
    else:
        for model in MODELS:
            for case in CASES:
                get(model,case,a.n,a.seed)
