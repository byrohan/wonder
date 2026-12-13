"""Choose equal-area search windows without assigning priors to scenarios.

Candidates are integer nautical-mile centres in s,b coordinates. Each
must fit the full square in the common domain. All input weights are
normalized *before* restricting the footprint, preserving escaped mass.
"""
from pathlib import Path
import argparse,time,subprocess
import numpy as np
from morning import ROOT,FORECASTS
from sight import SHAPE,LO,FIELDS
from released import flights
from reports import sweep

CACHE=ROOT/'bundles'
PREVIOUS=('olive','paired','narrow','high','low','partial','heading','noon','forecast')


def dawn():
    # Split by top-level seed to avoid putting replays of one approach
    # on opposite sides. The physical models and sources are shared.
    for seed in range(12):
        for k in FORECASTS:
            for j in (0,1):
                with np.load(ROOT/'summary_20000_0.1_0'/f'{seed}_{k}_{j}.npz') as f:
                    weights=f['values'][:,:,FIELDS.index('ctr')]
                    h=(f['grid'].astype(float)/weights[:,:,None,None]).mean(1)
                    if seed==0 and k==next(iter(FORECASTS)) and j==0:
                        names=f['names'].tolist()
                        out=np.zeros((2,*h.shape))
                    assert f['names'].tolist()==names
                    out[seed//6]+=h/60
    return names,out


def older():
    prev=np.zeros((len(PREVIOUS),*SHAPE))
    for i,key in enumerate(PREVIOUS):
        z=0.
        for sb,t,w in flights(key,256 if key=='olive' else 12):
            z+=w.sum()
            ij=np.floor(sb-LO).astype(int)
            keep=((ij>=0)&(ij<SHAPE)).all(1)
            np.add.at(prev[i],tuple(ij[keep].T),w[keep])
        prev[i]/=z
        print('older',key,prev[i].sum(),flush=True)
    return ['prior_'+s for s in PREVIOUS],prev


def prepare(archive=False):
    CACHE.mkdir(parents=True,exist_ok=True)
    p=CACHE/'dawn.npz'
    if not p.exists():
        names,y=dawn()
        np.savez(p,names=names,h=y)
    p=CACHE/'prior.npz'
    if archive and not p.exists():
        names,y=older()
        np.savez(p,names=names,h=y)


def matrices(name,r):
    with np.load(CACHE/'dawn.npz') as f:
        labels=f['names'].tolist()
        m=f['h']
    if name in ('train','test'):
        m=m[int(name=='test')]
    else:m=m.mean(0)
    if name in ('correct','broad'):
        ix=[j for j,k in enumerate(labels) if k not in ['heading','half']]
        labels=[labels[j] for j in ix]
        m=m[ix]
    if name=='broad':
        with np.load(CACHE/'prior.npz') as f:
            ix=[j for j,k in enumerate(f['names']) if k not in ['prior_partial','prior_heading']]
            labels+=[f['names'][j] for j in ix]
            m=np.concatenate([m,f['h'][ix]])
    if name in ('prior','all'):
        with np.load(CACHE/'prior.npz') as f:
            if name=='all':
                labels+=f['names'].tolist()
                m=np.concatenate([m,f['h']])
            else:
                labels=f['names'].tolist()
                m=f['h']
    return labels,np.stack([sweep(v,r)[2] for v in m])


def centre(ij,r):
    return np.asarray(ij)+LO+r


def check(points,r,A):
    pts=np.array(points).reshape(-1,2)
    for i,p in enumerate(pts):
        assert (abs(pts[:i]-p).max(1)>=2*r).all()
    assert (pts>=0).all() and (pts<np.array(A.shape[1:])).all()
    return A[:,pts[:,0],pts[:,1]].sum(1)


def tool():
    CACHE.mkdir(parents=True,exist_ok=True)
    exe=CACHE/'pack'
    src=Path('pack.cpp')
    if not exe.exists() or exe.stat().st_mtime<src.stat().st_mtime:
        subprocess.run(['c++','-O3','-std=c++17',str(src),'-o',str(exe)],check=True)
    return str(exe)


def solve(A,r,k):
    b=np.ascontiguousarray(A,dtype=np.float64)
    t=time.perf_counter()
    out=subprocess.run([tool(),*map(str,[*A.shape,2*r,k])],input=b.tobytes(),stdout=subprocess.PIPE,check=True)
    scores=[];plans=[];nodes=[]
    for j,row in enumerate(out.stdout.decode().splitlines()):
        q=row.split()
        points=np.array(q[2:],int).reshape(k,2)
        truth=check(points,r,A if j==len(A) else A[j:j+1])
        if j==len(A):truth=truth/np.array(scores)
        assert abs(truth.min()-float(q[0]))<1.e-9,(q,truth)
        scores.append(float(q[0]));nodes.append(int(q[1]))
        plans.append(points)
    assert len(scores)==len(A)+1
    print('solve',len(A),'shape',A.shape[1:],'nodes',nodes[-1],'s',round(time.perf_counter()-t,2),flush=True)
    return np.array(scores[:-1]),plans[-1],scores[-1],np.stack(plans[:-1])


def run(name,r,k):
    labels,A=matrices(name,r)
    best,spots,ratio,plans=solve(A,r,k)
    mass=check(spots,r,A)
    ctr=centre(spots,r)
    print(name,'side',2*r,'k',k,ctr.tolist(),'min efficiency',round(ratio,5),
          'mass % min median max',np.round(100*np.percentile(mass,[0,50,100]),4),
          'binding',labels[(mass/best).argmin()],flush=True)
    for j,label in enumerate(labels):
        print(' ',label,'mass/best %',np.round([mass[j]*100,best[j]*100],4),'eff',round(mass[j]/best[j],4),
              'own',centre(plans[j],r).tolist())
    np.savez(CACHE/f'{name}-{2*r}-{k}.npz',labels=labels,best=best,spots=spots,ratio=ratio,plans=plans,mass=mass)


def validate(name,other,r,k):
    with np.load(CACHE/f'{name}-{2*r}-{k}.npz') as f:spots=f['spots']
    with np.load(CACHE/f'{other}-{2*r}-{k}.npz') as f:best=f['best']
    labels,A=matrices(other,r)
    mass=check(spots,r,A)
    print('transfer',name,'to',other,'side',2*r,'k',k,'min/median/max ratio',
          np.round(np.percentile(mass/best,[0,50,100]),4),'min/median/max mass%',
          np.round(100*np.percentile(mass,[0,50,100]),4),'binding',labels[(mass/best).argmin()])


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--archive',action='store_true')
    p.add_argument('--prep',action='store_true')
    p.add_argument('--cases',nargs='+',default=['correct','dawn','train','test'])
    p.add_argument('--sizes',nargs='+',type=int,default=[20,10])
    p.add_argument('--k',nargs='+',type=int,default=[1,2,3])
    a=p.parse_args()
    prepare(a.archive)
    if a.prep:raise SystemExit
    for side in a.sizes:
        r=side//2
        for k in a.k:
            for name in a.cases:
                run(name,r,k)
            for x,y in [('train','test'),('correct','dawn'),('dawn','prior'),('correct','broad'),('dawn','all')]:
                if x in a.cases and y in a.cases:validate(x,y,r,k)
