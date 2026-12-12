"""Falsification check for a peak at the edge. Extra origins are mathematical controls."""
import time
import numpy as np
import pandas as pd
import argparse
from ensemble import *
from cloud_score import radii, shift_pair, score

SOUTH=np.round(np.arange(28,32.001,.05),2)
NORMAL=np.arange(-100,51,10)
N=8192
SEED=812049


def extended():
    a=on_arc(SOUTH)
    az=WGS.inv(*on_arc(SOUTH-.001).T,*on_arc(SOUTH+.001).T)[0]
    x,y,b,r=np.broadcast_arrays(a[:,None,0],a[:,None,1],az[:,None]+90,NORMAL[None,:])
    return np.stack(WGS.fwd(x,y,b,r*1852)[:2],axis=-1).reshape(-1,2)


def getkeys():
    for d,sd,kind in product((15,0),NOISE,['mixed','wide']):
        yield tuple((m,d,sd,kind,N,SEED) for m in MODELS)


def generate_extended(threads):
    p=extended()
    grid('wind')
    start=time.monotonic()
    stop=targets()[1]
    for keypair in getkeys():
        for key in keypair:
            simulate(key,stop,p,threads)
            print(key,'time',round(time.monotonic()-start),flush=True)


def screen(a,goal):
    # Candidate selection for r=50 km with an intentionally generous
    # rectangular screen, then all pairs within 1 km of the threshold
    # by direct WGS84 inverse. Coordinates are WGS84 lon,lat.
    out=[]
    for j in (0,1):
        x,y=goal[j]
        xx,yy=a[:,:,j,0],a[:,:,j,1]
        i,k=np.nonzero((abs(xx-x)<.6)&(abs(yy-y)<.5))
        u=xx[i,k].astype(float)
        v=yy[i,k].astype(float)
        mid=np.radians((v+y)/2)
        w=1-.0066943799901413165*np.sin(mid)**2
        ax=6378.137*np.cos(mid)/np.sqrt(w)
        ay=6335.43932729/w**1.5
        delta=np.hypot(np.radians(u-x)*ax,np.radians(v-y)*ay)
        close=abs(delta-50)<1
        delta[close]=distance(np.c_[u[close],v[close]],goal[j])
        out.append(np.bincount(i[delta<=50],minlength=len(a)))
    return np.stack(out,axis=1)


def assess_extended():
    p=extended()
    s=np.repeat(SOUTH,len(NORMAL))
    n=np.tile(NORMAL,len(SOUTH))
    modes={'base':np.abs(n)<=20,'large':np.ones(len(p),bool)}
    ref=targets()[0]
    hit=[]
    locations=[]
    for ka,kb in getkeys():
        print(ka,flush=True)
        for j in range(-100,101,20):
            goal=shift_pair(ref,j)
            parts=[]
            for key in [ka,kb]:
                z=np.load(path(key),mmap_mode='r')
                v=screen(z,goal)
                if j==0:
                    np.testing.assert_array_equal(v,radii(z,ref,[50]).sum(axis=0)[0])
                parts.append(v)
            g=np.stack(parts)
            w=score(g)
            prod=np.sqrt((g[:,:,0]*g[:,:,1]).min(axis=0))
            meta=dict(depth=ka[1],rms_km=ka[2],law=ka[3])
            if j==0:
                locations.append(pd.DataFrame(dict(**meta,south=s,offset_nm=n,glob_e=g[0,:,0],glob_w=g[0,:,1],
                                                    g12_e=g[1,:,0],g12_w=g[1,:,1])))
            for mode,keep in modes.items():
                for metric,q in [('minimum',w),('geometric',prod)]:
                    idx=np.argmax(np.where(keep,q,-1))
                    hit.append(dict(**meta,shift_km=j,region=mode,metric=metric,
                        lat_ref=s[idx],offset_nm=n[idx],longitude=p[idx,0],latitude=p[idx,1],value=q[idx]/N,
                        half=int(((q>=q[idx]/2)&keep).sum()) if q[idx] else 0,
                        counts=','.join(str(t) for t in g[:,idx,:].ravel())))
    a=pd.DataFrame(hit)
    a.to_csv(R/'wider.csv',index=False,float_format='%.7f')
    pd.concat(locations).to_csv(R/'wider_counts.csv',index=False)
    print(a[(a.shift_km==0)&(a.metric=='minimum')].round(4).to_string(index=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--threads',type=int,default=3)
    a=parser.parse_args()
    generate_extended(a.threads)
    assess_extended()
