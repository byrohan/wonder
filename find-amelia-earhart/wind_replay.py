"""Replay conditional crossings with a proxy for meridional wind covariance."""
import argparse
from memory_test import first,finish,describe,Winds
from wind_compare import PATHS,trace,samples,np


def pattern(a,b,level,path):
    h = np.arange(60,241)/10.
    d = trace(a,path,h,level=level)-trace(b,path,h,level=level)
    start = (.5*(d[:,:45]+d[:,1:46])).mean(axis=1)
    later = d[:,45:-1]
    x = (start-start.mean())/start.std()
    z = (later-later.mean(axis=0))/later.std(axis=0)
    # One linear projection per time step. A common day index preserves
    # covariance of the remaining discrepancies across the later leg.
    rho = x@z/len(x)
    eps = z-x[:,None]*rho
    assert np.max(abs(eps.mean(axis=0)))<1.e-10
    np.testing.assert_allclose(eps.T@eps/len(x)+np.outer(rho,rho),z.T@z/len(x),atol=1.e-10)
    return rho,eps


def result(name,arr,seen,lag=5):
    vals,order = describe(arr,seen,lag)
    print(name,'lag',lag,'medians',np.round([v[0][1] for v in vals],2),
          'signed gap',round(float(vals[1][0][1]-vals[0][0][1]),2),
          'steamer farther NW',round(float(order),4),
          'intervals',*[v[0][[0,2]].round(1).tolist() for v in vals],
          'effective n',[round(v[1]) for v in vals] if not name.startswith('pooled') else 'reused draws',flush=True)


def run(cfg):
    met = Winds()
    grouped = [first(5.5+.1*i,cfg.n,.1,met,cfg.seed+i,60,cfg.variant) for i in range(19)]
    early = [np.concatenate(g) for g in zip(*grouped)]
    seen = early[2]
    print('N',cfg.n*19,'with possible sight',len(seen))
    rng = np.random.default_rng(3007)
    ix = rng.integers(92,size=len(seen))
    saved = {}
    for name in ('same','fast'):
        z = finish(met,.1,60,cfg.variant,early,name,1)
        result(name,z,seen)
    for yr,level,a,b in samples():
        paths = {'Station':[PATHS['Steamer'][1]]*3} if cfg.station else PATHS
        for name,path in paths.items():
            if not cfg.both and name=='Ontario':
                continue
            r,eps = pattern(a,b,level,path)
            key = f'{name}-{yr}-{level}'
            print('rho at 1030, 1300, 1600, 1900',r[[0,25,55,85]].round(2))
            for east in (['same','new'] if cfg.east else ['same']):
                y = finish(met,.1,60,cfg.variant,early,east,1,
                           north=lambda j,old:r[j]*old+eps[ix,j])
                result(key+'-'+east,y,seen)
                saved[key+'-'+east] = y
    for east in ('same','new'):
        members = [arr for key,arr in saved.items() if key.endswith('-'+east)]
        if not members:
            continue
        # Equal numbers of prior draws per template, retain distinct weights
        # for flights that pass each observation screen.
        for lag in (5,15):
            result('pooled-'+east,np.vstack(members),np.tile(seen,(len(members),1,1)),lag)


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--seed',type=int,default=73409)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--variant',choices=['updated','ebyn'],default='updated')
    p.add_argument('--both',action='store_true')
    p.add_argument('--station',action='store_true')
    p.add_argument('--east',action='store_true')
    run(p.parse_args())
