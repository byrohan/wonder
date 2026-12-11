"""Search for elongated positive relief with paired flanks on a blind shortlist.

Only the top 40 original proposals per sheet group are considered. The code
uses their rank, grid spacing and local depth values. It never reads labels.
"""
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys
import time

import cv2
import numpy as np
import pandas as pd

from fetch import CACHE
from extension import SURVEYS

cv2.setNumThreads(1)
ANGLES=np.arange(0,180,5)
LENGTHS=[20,30,45,65,90,120,155,190]
OFFSETS=[-.24,0,.24]
U=np.linspace(-.5,.5,15,dtype='f')
V=np.array([-1.7,-1.2,-.85,-.28,0,.28,.85,1.2,1.7],dtype='f')


@lru_cache(maxsize=4)
def grid(cell,n):
    designs=np.array(list(product(ANGLES,LENGTHS,[3.,5.,7.],OFFSETS,[-.3,0.,.3])),dtype='f')
    angle,L,R,x,y=designs.T
    a=np.deg2rad(angle[:,None,None])
    B=np.maximum(7,L/R)
    along=(x[:,None,None]+U[None,:,None])*L[:,None,None]
    across=(y[:,None,None]+V[None,None,:])*B[:,None,None]
    ca=np.cos(a)/cell
    sa=np.sin(a)/cell
    ix=(n-1)/2+along*ca-across*sa
    iy=(n-1)/2+along*sa+across*ca
    maps=cv2.convertMaps(ix.reshape(len(ix),-1),iy.reshape(len(iy),-1),cv2.CV_16SC2)
    return angle,L,B,maps


def fit(z,cell):
    # Rows are possible hull templates. Samples run along a straight spine
    # and two sets of flanks, with symmetry and consistency checked below.
    assert z.ndim==2 and z.shape[0]==z.shape[1]
    a,L,B,maps=grid(float(cell),len(z))
    q=cv2.remap(z,*maps,interpolation=cv2.INTER_LINEAR,
                borderMode=cv2.BORDER_CONSTANT,borderValue=np.nan)
    q=q.reshape(len(L),len(U),len(V))
    # Estimate the background roughness via first differences well outside
    # the templates' central regions. Do not reward a slope as relief.
    m=len(z)//2
    radius=np.hypot(*np.ogrid[-m:m+1,-m:m+1])*cell
    yy,xx=np.gradient(z)
    use=(radius>=100)&(radius<=180)&np.isfinite(xx+yy)
    noise=np.median(np.hypot(xx[use],yy[use])) if use.sum() else 1.
    left=q[:,:,:3].mean(axis=2)
    right=q[:,:,6:].mean(axis=2)
    centre=q[:,:,3:6].mean(axis=2)
    profile=centre-(left+right)*.5
    low=centre-np.maximum(left,right)
    # Require a complete template. The interior response rewards sustained
    # prominence and penalizes isolated spikes and strongly one-sided ridges.
    avg=profile.mean(axis=1)
    spread=profile.std(axis=1)
    both=low.mean(axis=1)
    regular=np.clip(profile/(.15+np.maximum(avg[:,None],0)),0,1).mean(axis=1)
    score=(.55*avg+.45*both)*regular*np.sqrt(L/50)/(.22+noise+.35*spread)
    valid=np.isfinite(score)
    if not valid.any():
        return dict(template=0)
    i=np.argmax(np.where(valid,score,-np.inf))
    transverse=(a==(a[i]+90)%180)&valid&(L==L[i])
    cross=max(0.,score[transverse].max(initial=0.))
    return dict(template=float(score[i]),length_m=float(L[i]),width_m=float(B[i]),
                two_sided=float(both[i]),support=float(regular[i]),mean_m=float(avg[i]),
                variability=float(spread[i]),perpendicular=float(cross),noise=float(noise),
                directionality=float(score[i]/(.2+cross)))


def chips(s):
    path=CACHE/(s+'-relief.npz')
    if not path.is_file():
        return
    f=pd.read_csv(CACHE/(s+'.csv')).sort_values('score',ascending=False,kind='stable')
    with np.load(path) as source:
        for i,t in enumerate(f.head(40).itertuples()):
            yield i,source[str(i)],t.cell


def analyze(keys):
    start=time.monotonic()
    for s in keys:
        out=CACHE/(s+'-profiles.csv')
        if out.exists():
            continue
        rows=[dict(rank=i+1,**fit(z,cell)) for i,z,cell in chips(s)]
        if rows:
            pd.DataFrame(rows).to_csv(out,index=False)
        print(s,len(rows),'elapsed',round(time.monotonic()-start,2),flush=True)


if __name__=='__main__':
    legs=list(SURVEYS)
    for stage in (sys.argv[1:] or ['regional','coastal','shelf']):
        if stage not in ['regional','coastal','shelf']:
            raise ValueError(stage)
        legs.extend(p.name.split('-')[0] for p in sorted(CACHE.glob('*-'+stage+'.json')))
    analyze(legs)
