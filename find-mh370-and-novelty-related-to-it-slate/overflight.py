"""Recalculate the area fraction in the CSIRO Part IV illustration.
Membership of the broad chart marking is a necessary input to a simplified
sweep-width calculation. It does not tell us who or what the searchers saw.
"""
from itertools import product
import numpy as np
import pandas as pd

from bran import FILES,raw,sample,local,R
from swaths import CAMERA,project,margin,DATES

FITS=('mean','hand','br15','br16')
HOURS=np.arange(0,12.01,.25)
EDGES=(0,2,5,-2,-5)
DAYCOL=['d'+str(j) for j in range(5)]


def origin():
    base=raw(15,'1.2')[:,0]
    assert all(np.array_equal(raw(*k)[:,0],base) for k in FILES)
    q=local(base)
    r=np.linalg.norm(q,axis=1)
    ring=np.where(r<4.6,2,3)
    theta=np.degrees(np.arctan2(q[:,0],q[:,1]))%360
    assert (ring==2).sum()==99 and np.abs(r-1.852*ring).max()<.02
    return pd.DataFrame(dict(path=np.arange(1,200),ring=ring,radius_km=r,azimuth=theta))


def places(m,w):
    return local(np.array([[sample(m,w,20+j+h/24) for h in HOURS] for j in range(5)]))


def exposures(b,meta):
    n=b.shape[-1]
    visits=b.sum(axis=0)
    return dict(**meta,n=n,**dict(zip(DAYCOL,b.sum(axis=-1))),
                distinct=(visits>0).sum(),multiple=(visits>1).sum(),
                total=b.sum(),mean_days=b.sum()/n,**{'times'+str(j):(visits==j).sum() for j in range(6)})


def process():
    t=origin()
    t.to_csv(R/'launch_rings.csv',index=False,float_format='%.6f')
    cases=[]
    detail=[]
    bands=[]
    coords={key:places(*key) for key in FILES}
    items={}
    # Keep an external loop over the day to reuse rasterized distances.
    for fit in FITS:
        store={}
        for j in range(5):
            for (m,w),q in coords.items():
                for name,row in CAMERA().iterrows():
                    a=project(q[j],row.to_numpy())
                    assert np.all((a>1)&(a<[479,396]))
                    z=margin(j,a,fit)
                    store.setdefault((m,w,name),[]).append(z)
        for (m,w,name),a in store.items():
            base=dict(model=m,wind=w)
            u=np.stack(a)
            if fit=='mean' and name=='pooled':
                s=u[:,24]
                items[m,w]=s
                one=t.copy()
                one['model']=m
                one['wind']=w
                for j,col in enumerate(DAYCOL):one[col]=s[j]
                detail.append(one)
                for h in (0,6,12):
                    for ring in (0,2,3):
                        keep=(t.ring==ring).to_numpy() if ring else np.ones(len(t),bool)
                        cases.append(exposures(u[:,h*4,:][:,keep]>=0,dict(**base,hour=h,ring=ring)))
            for delta in EDGES:
                b=(u>=delta)
                v=b.sum(axis=-1)
                bands.append(dict(**base,camera=name,fit=fit,erode_px=delta,
                    noon=v[:,-1].sum(),central=v[:,24].sum(),midnight=v[:,0].sum(),
                    day_min=v.min(axis=-1).sum(),day_max=v.max(axis=-1).sum(),
                    item_min=b.all(axis=1).sum(),item_max=b.any(axis=1).sum(),
                    robust_unique=b.all(axis=1).any(axis=0).sum(),
                    possible_unique=b.any(axis=1).any(axis=0).sum()))
        print(fit,flush=True)
    q=pd.DataFrame(cases)
    a=pd.DataFrame(bands)
    pd.concat(detail).to_csv(R/'bran_margin.csv',index=False,float_format='%.7f')
    q.to_csv(R/'bran_counts.csv',index=False,float_format='%.7f')
    a.to_csv(R/'bran_sensitivity.csv',index=False)
    print(q.query('hour==6').round(3).to_string(index=False))
    print(a.groupby(['model','wind','erode_px']).agg({'day_min':'min','day_max':'max','item_min':'min',
                                      'item_max':'max','robust_unique':'min','possible_unique':'max'}))
    # Compare winds at fixed geometry and time on each day, rather than
    # changing the time and footprint separately for the two clouds.
    print('Nominal, total inside per 199 releases',[(k,int((s>=0).sum())) for k,s in items.items()])


if __name__=='__main__':process()
