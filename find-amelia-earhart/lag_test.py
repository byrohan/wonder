"""An independent random draw for the two competing steamer and Ontario scenarios."""
import argparse
import numpy as np
from sight_profile import profile,OUT,Winds


def lag(x):
    # Cumulative average minute-weighted count for lags in [0, T] at integer T.
    return np.cumsum(x[:,2,:15][:,::-1],axis=1)/np.arange(1,16)


def table(a,k,z,n):
    vals=lag(z)
    who=vals[0]>vals[1]
    print(a,k,'first lag in whole minutes with more Ontario draws',
          np.flatnonzero(who)[0]+1 if who.any() else 'none')
    print('per million prior draws, under uniform maximum lags of 5, 10, 15 min',
          np.round(vals[:,[4,9,14]]*1.e6/(19*n),2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=50000)
    p.add_argument('--read',action='store_true')
    cfg=p.parse_args()
    OUT.mkdir(exist_ok=True,parents=True)
    met=None if cfg.read else Winds()
    for a in (90,60):
        for k in (0,1):
            path=OUT/f'lag-{a}-{cfg.n}-{k}.npy'
            if cfg.read:
                q=np.load(path)
            else:
                q=profile(met,cfg.n,.1,a,k,seed=73409)
                np.save(path,q)
            table(a,k,q,cfg.n)
