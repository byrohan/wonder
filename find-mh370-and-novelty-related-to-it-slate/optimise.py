"""Search for a joint fit to both approximate photo groups. A counterexample search,
not a rigorous lower bound. Both models see the same position and object responses."""
import time
import pandas as pd
import numpy as np
from scipy.optimize import differential_evolution
from pair_fields import *


def objective(params,dep,shift=.5,hours=3.,target=None,stop=None,full=False):
    z=np.atleast_2d(params)
    x,y,p1,a1,p2,a2=z.T
    r=np.hypot(x,y)
    loc=np.stack(WGS.fwd(np.full_like(x,CENTER[0]),np.full_like(x,CENTER[1]),
                    np.degrees(np.arctan2(x,y)),r*1000)[:2],axis=-1)
    if target is None:target,stop=targets()
    pred=np.stack([track(loc[:,None,:],T0,stop,model,dep,np.c_[p1,p2],np.c_[a1,a2],
                shift=shift,hours=hours) for model in MODELS])
    d=distance(pred,target)
    if full:return loc,pred,d
    # Penalize points beyond the disk using a steep linear cost.
    return d.max((0,2))+np.maximum(0,r-RADIUS)*100


def solve(job):
    dep,shift,seed,low=job
    target,stop=targets()
    def score(z):return objective(z.T,dep,shift,3,target,stop)
    bounds=[(-RADIUS,RADIUS)]*2+[(low,3),(-20,20)]*2
    res=differential_evolution(score,bounds,seed=seed,popsize=12,maxiter=140,tol=1e-5,
             polish=False,vectorized=True,updating='deferred',mutation=(.45,1.),recombination=.8)
    x,y,p1,a1,p2,a2=res.x
    pos,pred,d=objective(res.x,dep,shift,.5,target,stop,True)
    r=float(np.hypot(x,y))
    return dict(depth=dep,shift=shift,minimum_pct=low,seed=seed,generations=res.nit,
                radius=r,inside=r<=RADIUS,lon=pos[0,0],lat=pos[0,1],
                east_pct=p1,east_left=a1,west_pct=p2,west_left=a2,
                coarse=res.fun,refit_km=d.max(),glob_e=d[0,0,0],glob_w=d[0,0,1],g12_e=d[1,0,0],g12_w=d[1,0,1])


if __name__=='__main__':
    engine()
    for m,d,s in product(MODELS,DEPTHS,[.5,0.]):grid(m,d,s)
    grid('wind')
    jobs=list(product(DEPTHS,[.5,0.],range(761,769),[0.,1.2]))
    q=[]
    with ThreadPoolExecutor(3) as pool:
        for i,v in enumerate(pool.map(solve,jobs)):
            print(i,v['depth'],v['shift'],v['minimum_pct'],round(v['radius'],3),round(v['refit_km'],3),flush=True)
            q.append(v)
    df=pd.DataFrame(q)
    df.to_csv(R/'minimax.csv',index=False,float_format='%.9f')
    print(df[df.inside].groupby(['depth','shift','minimum_pct']).refit_km.agg(['min','median','max']).round(2))
