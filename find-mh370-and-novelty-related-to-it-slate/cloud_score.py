"""Conservative overlap scores for the two photo groups, by launch and product."""
from itertools import product
import numpy as np
import pandas as pd

from ensemble import *
from pair_fit import shift_pair


def radii(q,target,limits=(25,50,100)):
    # All relevant positions are well within the nonpolar Indian Ocean. Use a
    # broad filter, then check exact WGS84 geodesic distances on every survivor.
    n,k=q.shape[:2]
    out=np.zeros((2,len(limits),n,2),dtype=np.int32)
    for j in (0,1):
        lon,lat=target[j]
        a=q[:,:,j,0]
        b=q[:,:,j,1]
        mask=(abs(a-lon)<1.6)&(abs(b-lat)<1.4)
        ix,iy=np.nonzero(mask)
        e=distance(q[ix,iy,j].astype(float),target[j])
        part=ix*2+(iy>=k//2)
        for u,cut in enumerate(limits):
            out[:,u,:,j]=np.bincount(part[e<=cut],minlength=2*n).reshape(n,2).T
    return out


def score(counts):
    # min of the four counts across both current models and both observations
    return counts.min(axis=(0,-1))


def summarize(v,n,meta,p,lat,off,center):
    """v has shape (model, split, site, target)."""
    full=v.sum(1)
    weak=score(full)
    paired=np.sqrt((full[:,:,0]*full[:,:,1]).min(axis=0))
    selections=[]
    for key,stat in [('minimum',weak),('geometric',paired)]:
        j=int(stat.argmax())
        selections.append(dict(**meta,metric=key,maximum=stat[j]/n,example=stat[center]/n,
                lon=p[j,0],lat=p[j,1],south=lat[j],offset_nm=off[j],
                half_max=int((stat>=stat[j]/2).sum()) if stat[j]>0 else 0,
                at_peak=','.join(str(t) for t in full[:,j,:].ravel()),
                center_counts=','.join(str(t) for t in full[:,center,:].ravel()),
                n=n))
        if not stat[j]:
            for k in ('lon','lat','south','offset_nm','at_peak'):
                selections[-1][k]=None
    split=score(v[:,0])
    j=split.argmax()
    validation=dict(**meta,train_site=j,south=lat[j],offset_nm=off[j],
          fit=split[j]*2/n,test=score(v[:,1])[j]*2/n,
          test_at_center=score(v[:,1])[center]*2/n,test_best=score(v[:,1]).max()*2/n)
    if not split[j]:
        for k in ('train_site','south','offset_nm','test'):
            validation[k]=None
    return selections,validation


def collect(n=4096,seed=22791):
    p=launch_grid()
    lat=np.repeat(LAT,len(OFF))
    off=np.tile(OFF,len(LAT))
    center=int(np.where((lat==29.7)&(off==0))[0][0])
    ref=targets()[0]
    summaries=[]
    details=[]
    validation=[]
    for key in keys(n,seed):
        model,d,sd,kind,_,_=key
        if model!='glob':continue
        other=('g12',)+key[1:]
        print(key,flush=True)
        c=np.stack([radii(np.load(path(x),mmap_mode='r'),ref) for x in [key,other]])
        for j,cut in enumerate((25,50,100)):
            meta=dict(depth=d,rms_km=sd,law=kind,tolerance_km=cut)
            rows,test=summarize(c[:,:,j],n,meta,p,lat,off,center)
            validation.append(test)
            summaries.extend(rows)
            a=c[:,:,j].sum(axis=1)
            details.append(pd.DataFrame(dict(**meta,site=np.arange(len(p)),glob_e=a[0,:,0],glob_w=a[0,:,1],
                g12_e=a[1,:,0],g12_w=a[1,:,1])))
    pd.DataFrame(dict(site=np.arange(len(p)),south=lat,offset_nm=off,lon=p[:,0],lat=p[:,1])).to_csv(
        R/'starts.csv',index=False,float_format='%.7f')
    pd.concat(details).to_csv(R/'cloud_counts.csv',index=False)
    pd.DataFrame(validation).to_csv(R/'cloud_split.csv',index=False,float_format='%.7f')
    a=pd.DataFrame(summaries)
    a.to_csv(R/'cloud_summary.csv',index=False,float_format='%.7f')
    print(a[(a.metric=='minimum')&(a.tolerance_km==50)].round(4).to_string(index=False))


if __name__=='__main__':collect()
