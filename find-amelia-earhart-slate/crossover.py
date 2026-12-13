"""Compare optimized non-overlapping regions for possible unsuccessful searches."""
from pathlib import Path
import argparse
import numpy as np
from exposure import ROOT,AREA,TESTS,RATE
from linkpaths import sliding


def batch(kind,count):
    with np.load(ROOT/f'{kind}_{count}_n10_only0.npz') as f:
        return f['hist'],f['exposed']


def switches(h,x):
    # Integrate a 20 NM square centred at every integer grid point.
    y,z=np.indices((h.shape[0]-19,h.shape[1]-19))
    sb=np.stack([z+AREA[0]+10,y+AREA[2]+10],axis=2).reshape(-1,2)
    area=sliding(h,20).ravel()
    for i in range(3):
        for horizon in ('24h','48h','7d','end','24h_3','24h_10','48h_3','48h_10','48h_nights'):
            loss=sliding(x[i,TESTS.index(horizon)],20).ravel()
            # Start at q=0, find the first q where a lower-loss window
            # overtakes the current leader. Continue along the upper hull.
            j=area.argmax()
            seq=[(0,tuple(map(int,sb[j])))]
            while True:
                u=np.flatnonzero(loss<loss[j]-1e-12)
                if not len(u):break
                crosses=(area[j]-area[u])/(loss[j]-loss[u])
                k=crosses.argmin()
                if crosses[k]>1:break
                j=u[k]
                assert crosses[k]>=seq[-1][0]-1e-9
                seq.append((float(crosses[k]),tuple(map(int,sb[j]))))
            for a,b in zip(seq,seq[1:]+[(1,None)]):
                q=(a[0]+b[0])/2
                jj=(sb==a[1]).all(1)
                scores=area-q*loss
                assert np.isclose(scores.max(),scores[jj][0],atol=1.e-12)
            print(horizon,'wind',RATE[i],[(round(d,4),s) for d,s in seq])


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--model',default='olive',choices=['olive','paired','narrow','high','low','partial','heading','noon','forecast'])
    p.add_argument('--count',type=int,default=256)
    a=p.parse_args()
    switches(*batch(a.model,a.count))
