"""Coverage of the mapped areas for modelled objects along and across the arc."""
import time
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates
from functools import lru_cache

from swaths import CAMERA,project,local,margin_map,ZOOM,margin
from replay import cases,N,sources,filename,ZERO,UNIT,R,restore,HOURS


@lru_cache(None)
def screen_lookup():
    # 0.05° lattice, evaluate at interpolated coordinates. Covers all int16 inputs.
    axis=np.arange(-330,331)/20
    x,y=np.meshgrid(axis,axis)
    p=CAMERA().loc['pooled'].to_numpy()
    q=project(local(np.stack((x,y),axis=-1)+ZERO),p)
    return ((q+.5)*ZOOM-.5).transpose(2,0,1).copy()


def evaluate(a,j):
    src=screen_lookup()
    z=a.reshape(-1,2)[:,::-1].T.astype(float)*(20/UNIT)+330
    pos=np.stack([map_coordinates(d,z,order=1) for d in src[::-1]])
    return map_coordinates(margin_map(j),pos,order=1,cval=-100.).reshape(a.shape[:-1])


def assess(key):
    m,dep,sd,law=key
    a=np.load(filename(key),mmap_mode='r')
    p=CAMERA().loc['pooled'].to_numpy()
    data=[]
    audit=[]
    for first in range(0,len(a),48):
        z=a[first:first+48]
        x=np.stack([evaluate(z[:,j],j) for j in range(5)],axis=1)
        if first==0:
            for j in range(5):
                sub=z[:4,j,:,::3,:]
                exact=margin(j,project(local(restore(sub)),p))
                approx=x[:4,j,:,::3]
                diff=np.abs(approx-exact)
                audit.append(dict(model=m,depth=dep,rms_km=sd,law=law,day=j,n=exact.size,
                         max_px=diff.max(),flips=((exact>=0)!=(approx>=0)).sum()))
        full=(x>=0)
        central=full[:,:,1,:]
        sums=central.sum(axis=1,dtype=np.int8)
        # One common time per day, allowed to vary between days.
        small=(x>=2).sum(axis=-1).min(axis=-1).sum(axis=-1)
        large=(x>=-2).sum(axis=-1).max(axis=-1).sum(axis=-1)
        data.append(pd.DataFrame(dict(model=m,depth=dep,rms_km=sd,law=law,
            source=first+np.arange(len(z)),**{'d'+str(j):central[:,j].sum(axis=-1) for j in range(5)},
            distinct=(sums>0).sum(axis=-1),multiple=(sums>1).sum(axis=-1),
            h00=full[:,:,0].sum(axis=(1,2)),h12=full[:,:,2].sum(axis=(1,2)),
            low=small,high=large,n=N)))
    return pd.concat(data),pd.DataFrame(audit)


if __name__=='__main__':
    start=time.monotonic()
    a=[]
    b=[]
    for key in cases():
        t,u=assess(key)
        a.append(t)
        b.append(u)
        print(key,round(time.monotonic()-start,1),'elapsed',flush=True)
    q=pd.concat(a)
    q.to_csv(R/'replay_counts.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    pd.concat(b).to_csv(R/'replay_validate.csv',index=False,float_format='%.8f')
