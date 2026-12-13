"""Replay selected sources in a single process, testing raw polygons one at a time."""
import numpy as np
import pandas as pd
import shapely as sh
from season import *
from sar import layers

SELECT=[0,144,424,704,1003,1012,1219,1664,1671,1687]


def single(key,p):
    m,d,s,law=key
    az,r,f,a,noise=draw_for(key)
    q=np.stack(WGS.fwd(np.full(N,p[0]),np.full(N,p[1]),az,r)[:2],axis=1)
    out=np.zeros(N,dtype=np.uint64)
    t=EPOCH
    seen=set()
    for index in range(52):
        step=(20-EPOCH)/20 if index<20 else 1.
        t0=t
        day=index+1
        for part in [.25,1.]:
            t1=t0+step*part
            q=track(q,t,t1,'april_'+m,d,f,a,hours=3,order=2,noise=noise[:,index:index+1],group=8)
            t=t1
            assert np.isfinite(q).all()
            if part==1 or day not in DAYS:continue
            raw=np.zeros(N,bool)
            first=np.zeros(N,bool)
            for fid,g in layers()[day]:
                h=sh.intersects_xy(g,q[:,0],q[:,1])
                raw|=h
                k=sh.normalize(g)
                if k not in seen:first|=h
                seen.add(k)
            out[raw]|=np.uint64(1<<day)
            if day in REPEAT:out[raw&~first]|=np.uint64(1<<(53+REPEAT.index(day)))
    return out


if __name__=='__main__':
    points=sources()[0]
    rows=[]
    for key in cases():
        saved=np.load(cached(key))
        for j in SELECT:
            a=single(key,points[j])
            b=saved['bits'][j]
            rows.append(dict(model=key[0],depth=key[1],rms_km=key[2],law=key[3],source=j,n=N,
                        mismatch=np.sum(a!=b),bit_changes=np.bitwise_count(a^b).sum()))
        print(key,'changed paths',sum(r['mismatch'] for r in rows),flush=True)
    pd.DataFrame(rows).to_csv(R/'season_verify.csv',index=False)
