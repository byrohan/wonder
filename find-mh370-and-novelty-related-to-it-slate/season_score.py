"""Summarize simulated positions in dated polygons. A match counts a mapped opportunity only."""
import numpy as np
import pandas as pd
from season import *

ALL=np.uint64(sum(1<<d for d in DAYS))
FIVE=np.uint64(sum(1<<d for d in range(21,26)))
EARLY=np.uint64((1<<21)-1)&ALL
LATER=ALL&~(EARLY|FIVE)


def first(bits):
    """Bits 53 and 54 mark positions that only hit a repeated feature."""
    mask=((bits>>53)&np.uint64(1))<<31 | ((bits>>54)&np.uint64(1))<<35
    return (bits&ALL)&~mask


def summarize(bits,lost,key):
    m,d,s,law=key
    a=(bits&ALL)
    b=first(bits)
    assert ((a&b)==b).all()
    c=np.bitwise_count(a)
    before=np.bitwise_count(a&EARLY)
    mid=np.bitwise_count(a&FIVE)
    after=np.bitwise_count(a&LATER)
    assert (c==before+mid+after).all()
    ds=dict(model=m,depth=d,rms_km=s,law=law,source=np.arange(len(a)),n=a.shape[-1])
    cols=dict(missing=(lost!=0).sum(1),total=c.sum(1),distinct=(a!=0).sum(1),multi=(c>=2).sum(1),
              early=before.sum(1),five=mid.sum(1),later=after.sum(1),ever_five=(mid>0).sum(1),
              later_only=((after>0)&(mid==0)&(before==0)).sum(1),
              first_total=np.bitwise_count(b).sum(1),first_distinct=(b!=0).sum(1))
    daily={f'd{j}':((a>>j)&1).sum(1) for j in DAYS}
    return pd.DataFrame(dict(**ds,**cols)),pd.DataFrame(dict(**ds,**daily))


def evaluate(partial=False):
    a=[]
    b=[]
    for key in cases():
        if not cached(key).exists() and partial:continue
        with np.load(cached(key)) as z:
            u,v=summarize(z['bits'],z['lost'],key)
        a.append(u)
        b.append(v)
        print(key,'missing',u.missing.sum(),flush=True)
    a,b=pd.concat(a),pd.concat(b)
    if not partial:
        for label,z in [('counts',a),('daily',b)]:
            z.to_csv(R/('season_'+label+'.csv.gz'),index=False,compression=dict(method='gzip',mtime=0))
    return a,b


if __name__=='__main__':evaluate()
