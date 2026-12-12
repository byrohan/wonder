"""Compare object-conditioned and scene-only transport scores.

The label score is the average of encounter kernels for ONE hypothetical
object, never a product over 12 independent detections. The control replaces
each point by the mean over all detections in that image. These scores have
no prior for a crash or for the probability any object is aircraft material.
"""
from pathlib import Path
import argparse
import numpy as np
from scipy.spatial.distance import cdist
from pyproj import Transformer
from particles import BENCH,N,SEED,get,origins,coords
from transport import MODELS,CASES,album_positions,distance
from geo import write_csv
from clustering import cluster,shuffle
from objects import objects
from sources import OUT

METRIC=Transformer.from_crs(4326,'+proj=aeqd +lon_0=91 +lat_0=-35 +datum=WGS84',always_xy=True)
SCALE=[20.,50.,100.]

def km(pts):
    return np.column_stack(METRIC.transform(*pts.T))/1000.

def kernels(samples,obs):
    """Average over particles. Separately return two halves for convergence checks."""
    n=len(samples)
    xy=km(obs)
    out=np.empty((2,len(SCALE),n,len(obs)))
    for start in range(0,n,32):
        group=samples[start:start+32]
        d2=cdist(km(group.reshape(-1,2)),xy,'sqeuclidean').reshape(len(group),2,-1,len(obs))
        for i,sd in enumerate(SCALE):
            out[:,i,start:start+len(group)]=np.exp(d2*(-.5/sd**2)).mean(axis=2).transpose(1,0,2)
    return out

def weights(a,kind):
    w=(a['kind']==5).astype(float)
    if kind=='quartet_once':
        w[cluster(a)]=.25
    elif kind=='without_quartet':
        w[cluster(a)]=0
    elif kind=='broad':
        w=(a['kind']>=4).astype(float)
    elif kind=='all_objects':
        w[:]=1
    elif kind!='top':
        raise ValueError(kind)
    return w/w.sum()

def matched_weights(a,w):
    q=np.zeros_like(w)
    for k in np.unique(a['scene']):
        m=a['scene']==k
        q[m]=w[m].mean()
    return q

def norm(p):
    return p/p.sum(axis=-1,keepdims=True)

def tv(x,y):
    return np.sum(np.abs(norm(x)-norm(y)),axis=-1)/2

def describe(a,grid,scores,name,bw,variant,weights_in):
    w=weights_in
    background=matched_weights(a,w)
    ng=len(grid)-len(BENCH)
    s=scores@w
    q=s[:,:ng]
    p=q.mean(axis=0)
    c=scores.mean(axis=0)[:ng]@background
    best=np.argmax(p)
    rival=np.argmax(c)
    points=coords(grid)
    peak,control=points[[best,rival]]
    return dict(model=name,width_km=bw,variant=variant,peak_lon=peak[0],peak_lat=peak[1],
                control_lon=control[0],control_lat=control[1],
                peak_shift_km=round(float(distance(peak,control)),2),
                tv_matched=round(float(tv(p,c)),6),
                tv_halves=round(float(tv(q[0],q[1])),6),
                **{k:round(float(v/p.max()),7) for k,v in zip(BENCH,s.mean(axis=0)[ng:])})

def null_scan(a,score,n=20000):
    """Random-label reference, fixing the count in each image."""
    rng=np.random.default_rng(120370)
    w=weights(a,'top')
    matched=matched_weights(a,w)
    ref=score@matched
    d=float(tv(score@w,ref))
    samples=[]
    for i in range(0,n,1000):
        z=shuffle(a['kind']==5,a['scene'],rng,min(1000,n-i))
        samples.extend(tv(z@score.T,ref))
    return dict(draws=n,tv=round(d,6),q025=round(float(np.quantile(samples,.025)),6),
                median=round(float(np.median(samples)),6),q975=round(float(np.quantile(samples,.975)),6),
                upper_tail=round((1+int(np.sum(np.array(samples)>=d)))/(n+1),6))

def main(n,seed,suffix):
    a=objects()
    grid=origins()
    obs=album_positions(a)
    tables={}
    for model in MODELS:
        for case in CASES:
            print(model,case,flush=True)
            k=kernels(get(model,case,n,seed),obs)
            tables[model+'_'+case]=k
    # Equal weight per surface case is a sensitivity scenario, not model probabilities.
    tables["surface_mix"]=np.mean([v for k,v in tables.items() if not k.endswith('_deep')],axis=0)
    standard=[]
    effects=[]
    profiles=[]
    for model,record in tables.items():
        for j,sd in enumerate(SCALE):
            for kind in ('top','quartet_once','without_quartet','broad','all_objects'):
                w=weights(a,kind)
                standard.append(describe(a,grid,record[:,j],model,sd,kind,w))
            if model=='surface_mix':
                score=record[:,j,:-len(BENCH)].mean(axis=0)
                effects.append(dict(width_km=sd,**null_scan(a,score)))
                w=weights(a,"top")
                obs_profile=norm(score@w)
                control=norm(score@matched_weights(a,w))
                balanced=norm(score@weights(a,"quartet_once"))
                for item,v,c,b in zip(grid,obs_profile,control,balanced):
                    profiles.append(dict(**item,width_km=sd,top=round(v,10),control=round(c,10),
                                         quartet_once=round(b,10)))
    write_csv('selection'+suffix+'.csv',standard)
    write_csv('selection_null'+suffix+'.csv',effects)
    write_csv('source_profiles'+suffix+'.csv',profiles)
    print(effects)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=N)
    p.add_argument('--seed',type=int,default=SEED)
    p.add_argument('--suffix',default='')
    args=p.parse_args()
    main(args.n,args.seed,args.suffix)
