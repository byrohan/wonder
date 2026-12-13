"""Exposure to the search for debris from held-out endpoint windows.

Use the previously tested, weather-matched NOAA drifter estimator. Each
window has its own weather weights. Do not require any actual flotation.
"""
from functools import lru_cache
import numpy as np
import argparse,time
from holdout import OUT,PICKS
from sea import ROT
from sample import Archive
from replay import records,ship_dist
from windage import offset
from ocean_weather import climate,ocean,START
from hindcast import load,SCALES,kernels,METHODS

DIR=OUT/'ocean'
VARIANTS=['geo','gradient','joint','uniform']
TAGS=['24h','48h','72h','48h_3','48h_10','48h_dark']
RATES=[0.,.01,.03]


def weights(d,points=PICKS):
    loc=np.array(list(points.values()))@ROT
    features=climate(ocean(),np.full(len(loc),START),loc,1937)
    z=np.column_stack([loc,features])/SCALES
    x=np.column_stack([d['xyz'],d['features']])/SCALES
    _,inv,count=np.unique(d['ids'],return_inverse=True,return_counts=True)
    out=[]
    for name,mat in zip(METHODS,kernels(z,x)):
        if name in VARIANTS:
            mat/=count[inv]
            mat/=mat.sum(1)[:,None]
            out.append((VARIANTS.index(name),mat))
    wt=np.stack([q[1] for q in sorted(out)],1)
    with np.load('sources/cv_6_20_id_1.npz') as f:
        # Ensure the three replicated geographic positions have matching weights.
        for key,i in [('G',1),('east',2),('B20',4)]:
            np.testing.assert_allclose(wt[list(points).index(key)],f['w'][i,[METHODS.index(v) for v in VARIANTS]],atol=1.e-9)
    return loc,wt


@lru_cache(None)
def legs(delay):
    return records(delay,72)


def generate(subset,points=PICKS):
    d=load(6)
    loc,wt=weights(d,points)
    z=Archive()
    assert np.array_equal(z.t[d['idx']],d['clock'])
    paths=z.paths(d['idx'],72)
    DIR.mkdir(exist_ok=True,parents=True)
    start=time.monotonic()
    print('drifter sample',len(paths),len(np.unique(d['ids'])),len(np.unique(d['years'])),flush=True)
    for label in subset:
        j=list(points).index(label)
        mid=loc[j]
        u=np.arange(20)-9.5
        grid=mid+np.stack(np.meshgrid(u,u),axis=-1).reshape(-1,2)@ROT
        for c,rate in enumerate(RATES):
            path=DIR/f'{label}_{c}.npz'
            if path.exists():continue
            ans=np.zeros((len(VARIANTS),len(TAGS),10,400))
            edges=[]
            for i in range(10):
                delay=i/2
                p,edge=offset(paths,mid,rate,delay=delay)
                edges.append(edge)
                rec=legs(delay)
                for low in range(0,len(p),240):
                    section=slice(low,low+240)
                    m=ship_dist(p[section],grid,rec,10.)
                    day=m[:,0]
                    r24=day[:,:2].min(1)
                    r48=day[:,:4].min(1)
                    r72=np.minimum(r48,day[:,4])
                    allhours=np.minimum(r48,m[:,1,:4].min(1))
                    hits=[r24<=49,r48<=49,r72<=49,r48<=9,r48<=100,allhours<=49]
                    for it,mask in enumerate(hits):
                        if mask.any():
                            ans[:,it,i]+=np.einsum('qb,bc->qc',wt[j,:,section],mask)
            assert ans.min()>=0. and ans.max()<1.000001 and np.min(np.diff(ans[:,:3],axis=1))>=-1.e-7
            tmp=path.with_suffix('.part.npz')
            np.savez_compressed(tmp,grid=ans.astype('f'),edges=edges)
            tmp.replace(path)
            print(label,c,'edge % max',max(edges),'gradient %, uniform release locations/time',
                  np.round(100*ans[1].mean((1,2)),4),'sec',round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--labels',nargs='+',default=list(PICKS))
    generate(p.parse_args().labels)
