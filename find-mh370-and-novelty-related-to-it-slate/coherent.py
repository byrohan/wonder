"""Stress the apparent high-overlap corridor with spatially coherent errors.
Transfer of a buoy residual is a counterfactual, not a proposed correction.
"""
import numpy as np
import pandas as pd
from drift import WGS,track,distance,on_arc
from buoy_search import fixes
from season import DAYS,merged,hit,setup
from focus import keys
from belt_stress import belt
from replay import EPOCH,params,sources,R
from season import draw_for
import time

N=2048
SEED=871047


def control():
    a=fixes()
    t=np.array(DAYS)-1+.25
    u=a[(a.time==0)&(a.drogue_lost_date>max(t))].copy()
    u['km']=distance(u[['longitude','latitude']].to_numpy(),on_arc(31.3))
    u=u[u.km<=500].sort_values('km')
    assert len(u)==2
    rows=[]
    for row in u.itertuples():
        true=a[a.ID==row.ID].set_index('time').loc[t,['longitude','latitude']].to_numpy()
        for m in ('glob','g12'):
            q=track(np.array([row.longitude,row.latitude]),0,t,'april_'+m,15,0,hours=1)
            az,_,d=WGS.inv(*q.T,*true.T)
            assert np.isfinite(d).all()
            rows.extend(dict(ID=row.ID,start_km=row.km,model=m,day=j,bearing=b,km=s/1000)
                for j,b,s in zip(DAYS,az,d))
    return pd.DataFrame(rows)


def subset():
    a=belt()
    select=a[(a.site=='original')&a.south.between(31.199,31.376)&(a.offset_nm.isin([-20,0,20]))].copy()
    assert len(select)==24
    return select.reset_index(drop=True)


def recalc(key,ctrl,sites):
    m,d,sd,law=key
    az,r,f,a,noise=draw_for(key,N,SEED)
    p=sites[['lon','lat']].to_numpy()
    u,v,b,dist=np.broadcast_arrays(p[:,None,0],p[:,None,1],az,r)
    q=np.stack(WGS.fwd(u,v,b,dist)[:2],axis=-1)
    scale=np.array([.25,.5,1.])
    drivers=ctrl[ctrl.model==m].ID.unique()
    info=[('none',0.)]+[(i,v) for i in drivers for v in scale]
    visits=np.zeros((len(info),len(sites),N),dtype=np.int16)
    t=EPOCH
    def step(stop,index):
        nonlocal q,t
        a0=noise[:,index:index+1]
        n=np.broadcast_to(a0,(len(p),)+a0.shape)
        q=track(q,t,stop,'april_'+m,d,f,a,noise=n,group=8,order=2,
                extra='waves' if law=='waves' else 'april_wind')
        t=stop
        assert np.isfinite(q).all()
    vectors=ctrl[ctrl.model==m].set_index(['ID','day'])
    for day in range(1,53):
        j=day-1
        h=(20-EPOCH)/20 if j<20 else 1.
        t0=t
        # Keep the same numerical step sequence as the main simulation.
        step(t0+h*.25,j)
        if day in DAYS:
            raw=merged()[0][day][0]
            visits[0]+=hit(q,raw)
            # Smallest possible separation to a modestly dilated rectangle
            # screens distant items. Bounds use conservative scales at these latitudes.
            xmin,ymin,xmax,ymax=raw.bounds
            x,y=q[...,0],q[...,1]
            assert np.abs(y).max()<50
            for k,(ident,factor) in enumerate(info[1:],1):
                c=vectors.loc[ident,day]
                length=factor*c.km
                pad=length/60+.02
                can=(x>=xmin-pad)&(x<=xmax+pad)&(y>=ymin-pad)&(y<=ymax+pad)
                if not can.any():continue
                xnew,ynew,_=WGS.fwd(x[can],y[can],np.full(can.sum(),c.bearing),np.full(can.sum(),length*1000))
                visits[k,can]+=hit(np.c_[xnew,ynew],raw)
        if day<52:step(t0+h,j)
    out=[]
    for (ident,factor),z in zip(info,visits):
        q=sites.copy()
        q['model']=m
        q['depth']=d
        q['law']=law
        q['rms_km']=sd
        q['control']=ident
        q['factor']=factor
        q['n']=N
        q['distinct']=(z>0).sum(axis=1)
        q['total']=z.sum(axis=1)
        out.append(q)
    return pd.concat(out)


if __name__=='__main__':
    setup()
    start=time.monotonic()
    v=control()
    v.to_csv(R/'coherent_error.csv',index=False,float_format='%.7f')
    print(v.groupby(['model','ID']).km.agg(['min','max']),flush=True)
    parts=[]
    for key in keys():
        a=recalc(key,v,subset())
        parts.append(a)
        print(key,round(time.monotonic()-start,1),flush=True)
    b=pd.concat(parts)
    b.to_csv(R/'coherent.csv',index=False,float_format='%.7f')
