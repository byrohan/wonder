"""Local NOAA Global Drifter Program analogues of search-time motion.

Select starts without looking at where an object will end up. Keep identical
buoy IDs separate from one another only at the raw observation stage.
"""
from pathlib import Path
import argparse
from dataclasses import dataclass
import numpy as np
from drift_fetch import ROOT
from gaps import CASES, CLOCK, definition

HOWLAND=np.array([203.,48.])
SITES={k:np.array(definition(k)[0].centroid.coords[0]) for k in CASES}
SITES["howland"]=HOWLAND
SEASONS={"all":range(1,13),"jja":range(6,9),"jul":[7]}
DURATION={k: CLOCK["18pm"][1]-definition(k)[1] for k in CASES}
DURATION["howland"]=11*24+CLOCK["18pm"][1]-(10+40/60)


@dataclass
class Window:
    i: int
    uid: int
    time: int
    row: int
    month: int
    year: int
    xy: np.ndarray
    delta: np.ndarray
    drogue: int
    depth: float
    error: float
    dist: float
    reason: str

    def offset(self,h):
        """Linear interpolation with an explicit check against extrapolation."""
        t=np.arange(len(self.delta))*6.
        assert np.min(h)>=-1.e-9 and np.max(h)<=t[-1]+1.e-9
        return np.stack([np.interp(h,t,z) for z in self.delta.T],axis=-1)


class Region:
    def __init__(self,folder=ROOT):
        with np.load(Path(folder)/"region.npz") as z:
            self.d={k:z[k] for k in z.files}
        z=self.d
        self.xy=np.stack([z["lon"]-180,z["lat"]],axis=1)*60
        assert np.all(np.diff(z["obs"])>0)
        assert np.all(np.isfinite(z["time"]))
        m=z["time"].astype("datetime64[s]").astype("datetime64[M]").astype(int)
        self.year=m//12+1970
        self.month=m%12+1
        print("Regional obs, rows, distinct IDs, years",len(m),len(np.unique(z["row"])),
              len(np.unique(z["id"][z["row"]])), self.year.min(),self.year.max(),flush=True)

    def candidates(self,center,radius=90.,season="jja"):
        x,y=center
        keep=np.flatnonzero((np.abs(self.xy[:,0]-x)<=radius)&
                            (np.abs(self.xy[:,1]-y)<=radius))
        d=np.linalg.norm(self.xy[keep]-center,axis=1)
        m=(d<=radius)&np.isin(self.month[keep],list(SEASONS[season]))
        return keep[m],d[m]

    def window(self,i,hours,dist):
        z=self.d
        n=1+int(np.ceil(hours/6))
        s=slice(i,i+n)
        row=z["row"][i]
        xy=self.xy[s]
        drogue=z["drogue_status"][i]
        error=max(np.max(np.abs(z[k][s])) for k in ("err_lat","err_lon"))
        reason=""
        if (len(xy)!=n or z["row"][s][-1]!=row or
            z["obs"][s][-1]-z["obs"][i]!=n-1 or
            not np.all(np.diff(z["time"][s])==21600)):
            reason="gap"
        elif drogue not in (0,1) or np.any(z["drogue_status"][s]!=drogue):
            reason="status"
        elif not all(np.all(np.isfinite(z[k][s])) for k in ("err_lat","err_lon")) or error>.1:
            reason="error"
        return Window(int(i),int(z["id"][row]),int(z["time"][i]),int(row),
                      int(self.month[i]),int(self.year[i]),xy[0],xy-xy[0],int(drogue),
                      float(z["DrogueCenterDepth"][row]),float(error),dist,reason)

    def select(self,site,radius=90.,season="jja",hours=None):
        center=SITES[site] if isinstance(site,str) else site
        if hours is None:
            hours=DURATION[site]
        ix,d=self.candidates(center,radius,season)
        ids=self.d["id"][self.d["row"][ix]]
        # Order by ID, distance to centre, time, then regional index.
        rank=np.lexsort((ix,self.d["time"][ix],d,ids))
        at=rank[np.unique(ids[rank],return_index=True)[1]]
        return [self.window(ix[j],hours,d[j]) for j in at]


def census(z):
    from collections import Counter
    print("site    radius season selected kept drogued bare excluded, 5/50/95% 6h-step speed (kt)")
    for key in SITES:
        for radius,season in [(45,"jja"),(90,"jja"),(90,"jul"),(90,"all"),(180,"jja")]:
            windows=z.select(key,radius,season)
            ok=[w for w in windows if not w.reason]
            a=sum(w.drogue==1 for w in ok)
            dropped=Counter(w.reason for w in windows if w.reason)
            if ok:
                step=np.diff([w.delta for w in ok],axis=1)
                speed=np.percentile(np.linalg.norm(step,axis=2)/6,[5,50,95])
            else:
                speed=np.zeros(3)
            print(f"{key:8s} {radius:3g}  {season:3s}  {len(windows):4d} {len(ok):4d}  {a:4d}  {len(ok)-a:4d}",
                  dict(dropped),speed.round(2))
        print(flush=True)


if __name__=="__main__":
    census(Region())
