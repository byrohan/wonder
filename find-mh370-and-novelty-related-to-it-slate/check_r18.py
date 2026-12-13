"""Independent numerical check of Cobalt R18, using separate public data crops."""
import argparse
from itertools import product

import numpy as np
import pandas as pd
from buoy_search import fixes,state
from drift import track,distance,R

MODES={'passive':(0,0,'waves'),'waves':(0,100,'waves'),'deep':(15,0,'waves'),
       'w1.2':(0,1.2,'check_wind'),'w3':(0,3.,'check_wind')}


def intervals():
    a=fixes()
    out=[]
    for j in [0,17,33]:
        q=a[a.longitude.between(79,116)&a.latitude.between(-45,-20)&(a.time==j)]
        b=a[a.time==j+15][['ID','longitude','latitude']]
        d=q.merge(b,suffixes=('','_end'),on='ID',validate='one_to_one')
        d['state']=state(d.drogue_lost_date,j,j+15)
        assert not d.drogue_lost_date.isna().any()
        out.append(d[d.state.isin(['on','off'])])
    return pd.concat(out).sort_values(['ID','time']).reset_index(drop=True)


def compare(partial,hours=3,order=2):
    a=intervals()
    src=a[['longitude','latitude']].to_numpy()
    dest=a[['longitude_end','latitude_end']].to_numpy()
    time=a.time.to_numpy()
    base=distance(src,dest)
    print('dates',a.time.value_counts().to_dict(),'IDs',a.ID.nunique())
    keep=np.isclose(time,0)
    print('nearest Mar 8 to reference',distance(src[keep],[92.8,-35.6]).min())
    out=[]
    for rev in [False,True]:
        p,q,t1,t2=(dest,src,time+15,time) if rev else (src,dest,time,time+15)
        for model,case in product(('glob','g12'),list(MODES)[:3] if partial else MODES):
            depth,pct,extra=MODES[case]
            v=track(p,t1,t2,'check_'+model,depth,pct,hours=hours,order=order,extra=extra)
            e=distance(q,v)
            out.append(pd.DataFrame(dict(ID=a.ID,start=time.astype(int),state=a.state,reverse=int(rev),model=model,
                law=case,stationary=base,error=e)))
    x=pd.concat(out,ignore_index=True)
    x['common']=x.groupby(['ID','start','reverse']).error.transform('count')==(6 if partial else 10)
    return x


def scores(x):
    rows=[]
    valid=x[x.common]
    for keys,t in valid.groupby(['state','reverse','model','law']):
        g=t.groupby('ID',sort=True)[['stationary','error']].mean()
        diff=(g.stationary-g.error).to_numpy()
        rng=np.random.default_rng(3700308)
        boot=diff[rng.integers(0,len(g),(10000,len(g)))].mean(1)
        lo,hi=np.quantile(boot,[.025,.975])
        rows.append(dict(zip(['state','reverse','model','law'],keys),n=len(t),ids=len(g),mean_km=g.error.mean(),
            frozen_km=g.stationary.mean(),better=(diff>0).sum(),within50=(t.error<=50).sum(),
            within100=(t.error<=100).sum(),gain=diff.mean(),lower=lo,upper=hi))
    return pd.DataFrame(rows)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--partial',action='store_true')
    args=p.parse_args()
    a=compare(args.partial)
    b=scores(a)
    extra='_partial' if args.partial else ''
    b.to_csv(R/('r18_scores'+extra+'.csv'),index=False,float_format='%.6f')
    a.to_csv(R/('r18_paths'+extra+'.csv'),index=False,float_format='%.6f')
    print('missing',a.error.isna().sum(),'of',len(a))
    print(b.query('state=="off" and reverse==0').round(3).to_string(index=False))
    print('March 8 median',a.query('state=="off" and reverse==0 and start==0').groupby(
        ['model','law']).error.median().min())
