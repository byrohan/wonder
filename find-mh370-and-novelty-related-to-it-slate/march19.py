"""Distance to candidate long-leg axes inferred from the D12 search polygon.
The polygon is an area record, not navigation telemetry or an instrument model.
"""
import numpy as np
import pandas as pd
from pyproj import Transformer
from focus import keys,PROBES,K,FRESH,draw_for,WGS,track,EPOCH,setup
from sar import merged,R,sh

T=Transformer.from_crs(4326,'+proj=aeqd +lon_0=88 +lat_0=-40 +ellps=WGS84 +units=km',always_xy=True)
c,s=np.cos(np.radians(36)),np.sin(np.radians(36))
TURN=np.array([[c,-s],[s,c]])
# High-curvature sections between changes in tangent and long straight edges.
CAPS=[(585,632),(2,47),(49,94),(96,141),(143,188),(190,235),(237,284),
      (285,332),(334,383),(385,432),(434,483),(485,534),(536,582)]
HOURS=np.arange(0,13,1)


def project(q):
    return np.stack(T.transform(q[...,0],q[...,1]),axis=-1)@TURN


def circular():
    q=np.array(merged()[0][12][0].exterior.coords)
    assert q.shape==(633,2)
    w=project(q)
    rows=[]
    for i,(lo,hi) in enumerate(CAPS):
        a=w[lo:hi+1]
        b=np.linalg.lstsq(np.c_[a*2,np.ones(len(a))],(a*a).sum(axis=1),rcond=None)[0][:2]
        r=np.linalg.norm(a-b,axis=1)
        rows.append(dict(number=i,first=lo,last=hi,u=b[0],v=b[1],radius=r.mean(),spread=np.ptp(r)))
    result=pd.DataFrame(rows)
    assert (result.spread<.03).all()
    return result,w


def axes():
    z,w=circular()
    xy=z[['u','v']].to_numpy()
    end=xy[:7]
    start=xy[7:][::-1]
    # Missing western cap in northernmost swath. Bound its long part by the
    # visible change in direction at vertex 584. No invented connecting path.
    north=w[584]-[0,z.radius.iloc[0]]
    left=np.vstack((north,start))
    alt=left.copy()
    # Alternative top row follows its neighbour at the eastern cap spacing.
    alt[0,1]=end[0,1]+(left[1,1]-end[1,1])*(left[0,0]-end[0,0])/(left[1,0]-end[1,0])
    return z,{'edge':(left,end),'parallel':(alt,end)}


def distance_to_axes(xy,pair,shift=0):
    # Finite segments in the local km projection.
    base,end=pair
    diff=np.full(xy.shape[:-1],1e5)
    row=np.zeros_like(diff,int)
    for k,(b,e) in enumerate(zip(base,end)):
        v=e-b
        q=xy-b-[0,shift]
        a=np.clip((q@v)/(v@v),0,1)
        d=np.linalg.norm(q-a[...,None]*v,axis=-1)
        row=np.where(d<diff,k,row)
        diff=np.minimum(diff,d)
    return diff,row


def at_times(key):
    m,dep,_,law=key
    az,r,f,a,noise=draw_for(key,K,FRESH)
    x,y=PROBES['R4S']
    q=np.stack(WGS.fwd(np.full(K,x),np.full(K,y),az,r)[:2],axis=-1)
    # Exact hours on March 19. Start at 01 UTC March 8, update perturbations
    # every 24 h up to midnight March 19, then every subsequent calendar day.
    kw=dict(model='check_'+m,depth=dep,percent=f,left=a,order=4,hours=1.,
        extra='waves' if law=='waves' else 'april_wind',group=24)
    q=track(q,EPOCH,11,noise=noise[:,:11],**kw)
    out=[q]
    for j in range(12):
        q=track(q,11+j/24,11+(j+1)/24,noise=noise[:,11:12],**kw)
        out.append(q)
    out=np.stack(out)
    assert np.isfinite(out).all()
    return out


def main():
    setup()
    caps,templates=axes()
    caps.to_csv(R/'march_caps.csv',index=False,float_format='%.7f')
    rows=[]
    detail=[]
    area=merged()[0][12][0]
    for key in keys():
        m,d,sd,law=key
        q=at_times(key)
        xy=project(q)
        inside=sh.contains_xy(area,q[...,0],q[...,1])
        rec=dict(model=m,depth=d,rms_km=sd,law=law,n=K)
        for version,pair in templates.items():
            for shift in (-5,0,5):
                dist,row=distance_to_axes(xy,pair,shift)
                r=dict(**rec,axis=version,shift_km=shift,inside=int(inside[6].sum()),
                    median_km=np.median(dist[6]),west_of_top=int((xy[6,:,0]<pair[0][0,0]).sum()),
                    closest_top=int((row[6]==0).sum()))
                for cut in (1,2,5,10):
                    h=dist<=cut
                    r['at6_'+str(cut)]=int(h[6].sum())
                    r['any_'+str(cut)]=int(h.any(axis=0).sum())
                    r['all_'+str(cut)]=int(h.all(axis=0).sum())
                rows.append(r)
                if version=='edge' and shift==0:
                    for j in range(len(q)):
                        detail.append(dict(**rec,hour=j,inside=int(inside[j].sum()),
                            **{f'within{cut}':int((dist[j]<=cut).sum()) for cut in (1,2,5,10)}))
        print(key,flush=True)
    pd.DataFrame(rows).to_csv(R/'march_axes.csv',index=False,float_format='%.6f')
    pd.DataFrame(detail).to_csv(R/'march_hours.csv',index=False)


if __name__=='__main__':main()
