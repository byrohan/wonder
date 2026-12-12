"""Measure what changes when the two models must share the same leeway settings."""
import pandas as pd
import numpy as np
from pyproj import Transformer

from pair_fields import *

ECEF=Transformer.from_crs(4979,4978,always_xy=True)

def xyz(x):
    return ECEF.transform(x[...,0].ravel(),x[...,1].ravel(),np.zeros(x[...,0].size))


def shift_pair(t,s):
    az,_,m=WGS.inv(*t[0],*t[1])
    return np.array([WGS.fwd(*t[0],az,offset)[:2] for offset in [1000*s,m+1000*s]])


def summarize(p,d,target,context):
    # model x depth x launch x response x object
    rows=[]
    for depth,dep in enumerate(DEPTHS):
        e=d[:,depth]
        for lo in [0.,1.2]:
            allow=WIND[:,0]>=lo
            a=e[:,:,allow,:]
            wind=WIND[allow]
            base=dict(**context,depth=dep,minimum_pct=lo,n=len(p))
            def add(key,loss,windidx=None,held=None):
                j=loss.argmin()
                r=dict(**base,condition=key,min_km=loss[j],lon=p[j,0],lat=p[j,1],
                       from_center=distance(p[j],CENTER))
                for tol in [10,25,40,50,75,100,150]:
                    r[f'within{tol}']=int(np.sum(loss<=tol))
                if windidx is not None:
                    w1,w2=wind[windidx[j]]
                    r.update(east_pct=w1[0],east_left=w1[1],west_pct=w2[0],west_left=w2[1])
                    if held is not None:
                        x=held[j,windidx[j],[0,1]]
                        r.update(held_max=x.max(),held_e=x[0],held_w=x[1])
                rows.append(r)
            for k,name in enumerate(MODELS):
                add(name,a[k].min(1).max(1),a[k].argmin(1),a[1-k])
            add('retune_each_model',a.min(2).max((0,2)))
            joint=a.max(0)
            add('same_settings',joint.min(1).max(1),joint.argmin(1))
            add('same_for_both_objects',joint.max(2).min(1))
    return rows


def fake(p,q,t):
    # Chord distances for fast screening, then report ellipsoidal distances at each optimum.
    x,y,z=xyz(q)
    for shift in range(-120,121,5):
        u=shift_pair(t,shift)
        X,Y,Z=xyz(u)
        shape=q.shape[:-1]
        d2=np.zeros(shape)
        for from_axis,to_axis in zip((x,y,z),(X,Y,Z)):
            d2+=(from_axis.reshape(shape)-to_axis)**2
        d=np.sqrt(d2)*.001
        for i,dep in enumerate(DEPTHS):
            joint=d[:,i].max(0)
            idx=joint.argmin(axis=1)
            f=joint.min(1).max(1)
            j=f.argmin()
            best=q[:,i,j,:,:,:][:,idx[j],[0,1],:]
            exact=distance(best,u).max()
            assert abs(exact-f[j])<.2
            yield dict(translation_km=shift,depth=dep,lon=p[j,0],lat=p[j,1],
                  t1_lon=u[0,0],t1_lat=u[0,1],t2_lon=u[1,0],t2_lat=u[1,1],best_km=exact,
                  east_pct=WIND[idx[j,0],0],east_left=WIND[idx[j,0],1],
                  west_pct=WIND[idx[j,1],0],west_left=WIND[idx[j,1],1],
                  within50=int(np.sum(f<50)),within75=int(np.sum(f<75)))


def run():
    rows=[]
    for area,step,shift,hours in [('disk',.5,.5,3),('disk',1,.5,1),('disk',1,0.,3),('belt',2,.5,3)]:
        p,q,t=read(area,step,shift,hours)
        context=dict(area=area,step=step,field_shift=shift,hours=hours)
        d=distance(q,t)
        rows.extend(summarize(p,d,t,context))
        if step==.5:
            z=pd.DataFrame(fake(p,q,t))
            z.to_csv(R/'translations.csv',index=False,float_format='%.7f')
            for dep,g in z.groupby('depth'):
                e=g[g.translation_km==0].iloc[0].best_km
                print('depth',dep,'actual',e,'n better',(g.best_km<e).sum(),'best',g.loc[g.best_km.idxmin()].to_dict(),flush=True)
        print('done',context,flush=True)
    a=pd.DataFrame(rows)
    a.to_csv(R/'pair_grid.csv',index=False,float_format='%.8f')
    print(a[(a.step==.5)&(a.minimum_pct==0)].round(2).to_string(index=False))


if __name__=='__main__':
    run()
