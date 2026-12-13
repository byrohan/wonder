"""Checks on the four bridge series during the flights, including motion bias."""
from itertools import combinations
import numpy as np
from search_weather import (SITES, CARRIER, SAMPLE, END, SEC, at, observed,
                            definition, describe, interp, bridge)
from fleet import route, EPOCH


def norms(x):
    return np.linalg.norm(x,axis=-1)


def slope(a,b):
    x=a-a.mean(axis=0)
    y=b-b.mean(axis=0)
    return (x*y).sum()/(x*x).sum()


def series():
    sets={}
    for k in CARRIER:
        t,obs,xy=observed(k)
        use=(t>=definition('east')[1])&(t<=END)
        t,obs,xy=t[use],obs[use],xy[use]
        grid=at(SEC+t*3600,xy)
        z=obs-grid
        # Reconstructed over-ground velocity preceding each log report.
        q=route(k)
        times=t+13*24+11.5-EPOCH
        assert times[0]-1>=q[0,0] and times[-1]<=q[-1,0]
        track=interp(times,q[:,0],q[:,1:])
        delta=norms(track-xy)
        assert np.max(delta)<.02
        v=track-interp(times-1,q[:,0],q[:,1:])
        rows=[r for r in bridge() if r.ship==k and definition('east')[1]<=r.hour<=END]
        print(k,len(rows),'vis under 7 NM or zero',[(r.stamp,r.vis) for r in rows if r.vis<7],
              'max position disagreement NM',delta.max().round(4))
        print('obs-model vs velocity slope, residual norm before / after full apparent wind adjustment',
              slope(v,z).round(3),norms(z).mean().round(2),norms(z+v).mean().round(2))
        # Allow an intercept and fit the same response to motion in both components.
        print('mean residual',np.round(z.mean(axis=0),2),'after subtracting slope*velocity',
              np.round((z-slope(v,z)*v).mean(axis=0),2))
        sets[k]=(t,xy,z,v)
        assert len(t)==len(np.unique(t))
    return sets


def pairs(sets):
    for k,h in combinations(CARRIER,2):
        a,b=sets[k],sets[h]
        t,i,j=np.intersect1d(a[0],b[0],return_indices=True)
        r=norms(a[1][i]-b[1][j])
        m=r<30
        if sum(m)>=10:
            # Common wind signal approximately cancels in a close ship pair.
            rel=(a[2][i]-b[2][j])[m]
            v=(a[3][i]-b[3][j])[m]
            print('pair <30 NM',k,h,len(rel),'mean residual difference',np.round(rel.mean(axis=0),2),
                  'slope',round(slope(v,rel),3))
    for site in SAMPLE:
        for cutoff in [60,120]:
            vectors=[]
            for k,(t,xy,z,v) in sets.items():
                use=(t>=definition(site)[1])&(norms(xy-SITES[site])<=cutoff)
                vectors.extend(z[use])
            print('local residual',site,cutoff,len(vectors),
                  np.mean(vectors,axis=0).round(2) if vectors else 'none')


if __name__=='__main__':
    pairs(series())
