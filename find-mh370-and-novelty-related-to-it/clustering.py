"""Test how much close-pair information is independent of one NE cluster.

Scene-conditioned random labelling is a descriptive reference. GA considered
nearby similar objects when labelling, invalidating an independent-label null
as a discovery test. This quantifies dependence, not the origin of objects.
"""
import json
import numpy as np
from pyproj import Geod
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import squareform
from objects import objects
from geo import write_csv
from sources import OUT

SEED=3700323
SCALES=np.array([50,100,200,250,300,500,1000,2000,5000,10000])
GEOD=Geod(ellps='WGS84')

def distances(a):
    i,j=np.triu_indices(len(a),1)
    return squareform(GEOD.inv(a['lon'][i],a['lat'][i],a['lon'][j],a['lat'][j])[2])

def cluster(a):
    return (a['scene']==4)&np.isin(a['point'],[2,3,4,5])

def shuffle(labels, groups, rng, n):
    """Uniformly redistribute labels within each stratum, fixing all stratum totals."""
    out=np.zeros((n,len(labels)),bool)
    for g in np.unique(groups):
        idx=np.flatnonzero(groups==g)
        k=int(labels[idx].sum())
        if k>0:
            sample=np.argpartition(rng.random((n,len(idx))),k-1,axis=1)[:,:k]
            out[np.arange(n)[:,None],idx[sample]]=True
    return out

def random_labels(a,case,minclass=5,n=200000):
    labels=a["kind"]>=minclass
    strata=a["scene"]
    if case=="size":
        # Coarse intra-scene size strata for a simple visibility check.
        strata=strata*10+np.digitize(a['pixels'],[150,250])
    D=distances(a)
    i,j=np.where(np.triu(D<=SCALES[-1],1))
    bins=np.searchsorted(SCALES,D[i,j])
    counts=np.empty((n+1,len(SCALES)),np.int32)
    rng=np.random.default_rng(SEED)
    def pairs(z):
        hits=z[:,i]&z[:,j]
        return np.cumsum(np.column_stack([hits[:,bins==k].sum(axis=1) for k in range(len(SCALES))]),axis=1)
    counts[0]=pairs(labels[None,:])[0]
    for t in range(1,n+1,2500):
        chunk=shuffle(labels,strata,rng,min(2500,n+1-t))
        counts[t:t+len(chunk)]=pairs(chunk)
    # Adjust for choosing a radius by comparing the smallest marginal upper-tail
    # rank across all tested scales with its random-labelling distribution.
    tails=np.empty_like(counts,dtype=float)
    for k,col in enumerate(counts.T):
        lookup=np.cumsum(np.bincount(col)[::-1])[::-1]/len(col)
        tails[:,k]=lookup[col]
    best=tails.min(axis=1)
    adjusted=float(np.mean(best<=best[0]))
    result=[dict(case=case,min_class=minclass,scale_m=s,pairs_obs=int(c),null_mean=round(float(m),4),
                 tail=round(float(t),7),min_tail_adjusted=round(adjusted,7))
            for s,c,m,t in zip(SCALES,counts[0],counts[1:].mean(axis=0),tails[0])]
    print(case,minclass,labels.sum(),"min tail",round(best[0],6),"adjusted",round(adjusted,6))
    return result

def main():
    a=objects()
    D=distances(a)
    c=cluster(a)
    print("Quartet max distance (m)",D[c][:,c].max())
    print("Groups at 300 m",connected_components(D[a['kind']==5][:,a['kind']==5]<=300,directed=False)[0])
    rows=[]
    for label,mask in [('all',np.ones(len(a),bool)),('size',np.ones(len(a),bool)),('exclude_quartet',~c)]:
        rows+=random_labels(a[mask],label)
    rows+=random_labels(a,'all',4)
    write_csv("object_pairs.csv",rows)
    close=[]
    for i,j in zip(*np.where(np.triu(D<1000,1))):
        assert a[i]['scene']==a[j]['scene']
        close.append(dict(scene=a[i]['scene'],i=a[i]['point'],j=a[j]['point'],distance_m=round(D[i,j],2),
                          class_i=a[i]['kind'],class_j=a[j]['kind']))
    write_csv("nearby.csv",close)

if __name__=="__main__":
    main()
