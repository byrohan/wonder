"""Empirical signal injection at alternate historical locations.

This is a detection-power experiment on processed depth rasters. It does
not simulate a sonar, raw pings, salvage, decay, or historic position error.
"""
import argparse
import time

import cv2
import numpy as np
import pandas as pd
import rasterio

from extension import SURVEYS
from fetch import CACHE,catalog,download
from grids import members,open_member,projection
from inventories import gsi
from scan import objects
from seabed import cases,mosaic,plane,cutout,MAL

N=101
CENTER=N//2
SCALE=5.
STRENGTH=[0.,.25,.5,1.]


def signal(z,dx,dy):
    """Taper a locally detrended patch at the edge, retaining both signs."""
    d=np.hypot(dx,dy)
    h,_=plane(z,dx,dy)
    taper=np.clip((110-d)/25,0,1)
    return np.ascontiguousarray(taper*h,dtype='f')


def donors(p):
    g=gsi()
    selected=g[g.wrecklen_m.between(90,165)&(g.h2odepth_m>70)&g.survey_id.isin(SURVEYS)]
    db=catalog()
    donors={}
    for s in [MAL]+sorted(set(selected.survey_id)):
        f=selected[selected.survey_id==s]
        entries=[('analogue',a.x,a.y) for a in f.itertuples()]
        if s==MAL:
            entries=[('candidate',*p['unnamed'])]
        path=download(db,'GRID_URL',s)
        for name in members(path):
            with open_member(path,name) as r:
                if projection(r)!=32629 or not np.allclose(r.res,(5.,5.)):
                    continue
                for j,(kind,x,y) in enumerate(entries):
                    key=(s,j)
                    i,k=r.index(x,y)
                    if key in donors or not (0<=i<r.height and 0<=k<r.width):
                        continue
                    z,dx,dy=cutout(r,x,y,250)
                    if np.isfinite(z).all():
                        donors[key]=(kind,signal(z,dx,dy))
    print('Donor selection: eligible catalogue',len(selected),'usable',len(donors)-1,
          'plus one candidate',flush=True)
    return list(donors.values())


def local_score(z):
    mask=np.isfinite(z)
    # Same component definition and scoring as the wide search. Cache the
    # unmodified background as a paired negative control at every draw.
    bound=int(50/SCALE)
    area=(CENTER-bound,CENTER-bound,CENTER+bound+1,CENTER+bound+1)
    return max([0.]+[float(t['score']) for t in objects(z,mask,SCALE,area)
                       if np.hypot(t['col']-CENTER,t['row']-CENTER)*SCALE<=50])


def trial_set(site,z,donor,gen,count):
    kind,patch=donor
    out=np.empty((count,len(STRENGTH)),dtype=float)
    for j in range(count):
        r=np.sqrt(gen.random())*750/SCALE
        alpha=gen.uniform(0,2*np.pi)
        i,k=np.rint(len(z)//2+r*np.array([np.sin(alpha),np.cos(alpha)])).astype(int)
        sample=np.ascontiguousarray(z[i-CENTER:i+CENTER+1,k-CENTER:k+CENTER+1])
        assert sample.shape==patch.shape and np.isfinite(sample).all()
        mat=cv2.getRotationMatrix2D((CENTER,CENTER),gen.uniform(0,360),1.)
        mat[:,2]+=gen.uniform(-.5,.5,2)
        warped=cv2.warpAffine(patch,mat,(N,N),flags=cv2.INTER_LINEAR)
        out[j,0]=local_score(sample)
        for k,f in enumerate(STRENGTH[1:],1):
            out[j,k]=local_score(sample+f*warped)
    return [dict(case=site,kind=kind,strength=f,draws=count,
                 detected=int((out[:,k]>0).sum()),
                 score6=int((out[:,k]>=6).sum()),
                 score9=int((out[:,k]>=9).sum()),
                 improved6=int(((out[:,k]>=6)&(out[:,0]<6)).sum()))
            for k,f in enumerate(STRENGTH)]


def experiment(count=512):
    p=cases()
    patches=donors(p)
    seed=np.random.default_rng(19170503)
    rows=[]
    start=time.monotonic()
    for j in [0,1]:
        with rasterio.open(mosaic(j,p)) as r:
            for key,(x,y) in p.items():
                if key=='unnamed' or (key=='1969')!=bool(j):
                    continue
                z,_,_=cutout(r,x,y,1010)
                for i,patch in enumerate(patches):
                    obs=trial_set(key,z,patch,seed,count)
                    rows.extend([dict(donor=i,**row) for row in obs])
                    if i%5==0:
                        print(key,'donor',i,'elapsed',round(time.monotonic()-start,1),flush=True)
                pd.DataFrame(rows).to_csv(CACHE/f'injections-{count}.csv',index=False)
    return pd.DataFrame(rows)


def summarize(df):
    cols=['detected','score6','score9','improved6']
    grouped=df.groupby(['case','kind','strength'],as_index=False)[['draws']+cols].sum()
    grouped[cols]=grouped[cols].divide(grouped.draws,axis=0)*100
    return grouped.round(3)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--draws',type=int,default=512)
    args=parser.parse_args()
    results=experiment(args.draws)
    print(summarize(results).to_string(index=False))
