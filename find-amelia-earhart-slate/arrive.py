"""R87 approach with Rose's R154, R156, R245–246 and R251 paired fuel.

Adapted from the public code blocks in those Wonder results. Work in NM,
knots and UTC, with g in full minutes after the final call (20:13).
"""
import argparse
from pathlib import Path
import numpy as np
import airbase as a

BASE=Path('sources/approach')
KEYS=['updated0','ebyn0','updated1','ebyn1']
POWER=np.array([[212,232,253,287,333,378,431,503,581,684,771],
                [330,332,350,376,418,451,508,564,655,726,821],
                [498,476,480,500,520,556,596,670,726,812,896]])
SPEED=np.arange(100,201,10)
BURNS=(1.,1.08,.92)
CURRENT=np.array([183.3833,.8067])
OLD=np.array([360-176-43/60,49/60])


def conditions(k,seed=73409):
    met=a.Winds()
    variant=k[:-1]
    a.H=CURRENT if k.endswith('0') else OLD
    grouped=[a.first(5.5+.1*i,20000,.1,met,seed+i,60,variant) for i in range(19)]
    early=[np.concatenate(g) for g in zip(*grouped)]
    sight=early[2][:,:,0]
    ix=np.random.default_rng(3007).integers(92,size=len(sight))
    u,change=early[3:5]
    extra=np.c_[u+change,u,early[-1],sight]
    out=[]
    for yr,level,v,w in a.samples():
        for path in a.PATHS.values():
            rho,eps=a.pattern(v,w,level,path)
            x=a.finish(met,.1,60,variant,early,'same',1,
                       north=lambda j,old:rho[j]*old+eps[ix,j])
            keep=(x[:,0]>=18.7)&(x[:,0]<=19.3)
            out.append(np.column_stack([x[keep],extra[keep]]))
    a.H=CURRENT
    return np.concatenate(out)


def burn(p):
    return np.interp(p,[0,200,250,300,350,375,400,800],[0,34.3,39.2,46.5,53.6,57.5,62,124])


def fuel(x):
    # Rose R245 and R246. Preserve her speed interpolation, clipping,
    # 0.1 h integration steps and 320 min censoring for comparison.
    t,s,v,u,h=x[:,:5].T
    scale=np.asarray(BURNS)[:,None]
    f=np.full((len(scale),len(x)),1000.)
    for j in range(10,192):
        hr=j/10+.05
        r=(1-.00687535*np.interp(hr,[4.3,5,6.5,7.3,18.5,19.2],[7,10,10,8,8,1]))**2.12805
        g=np.where(hr<h,(620.9+14.6*h)/(h-1),u) if hr<10.5 else v
        l,m,y=[np.interp(1.15078*g*r,SPEED,row) for row in POWER]
        d=(f-2.5)/600
        p=(m+np.where(d>1,y-m,m-l)*(d-1))/(1.52*r)
        f-=scale*burn(p)/10
    l,m,_=[np.interp(1.15078*v*.98543,SPEED,row) for row in POWER]
    z=np.zeros_like(f)
    for i in range(320):
        p=(l+(m-l)*np.maximum(f,0)/600)/1.49785
        f-=scale*burn(p)/60
        z+=f>0
    return (z-61).T


def prepare(seed=73409):
    BASE.mkdir(exist_ok=True,parents=True)
    for k in KEYS:
        path=BASE/f'{k}-{seed}.npz'
        if path.exists():continue
        print('starting',k,seed,flush=True)
        x=conditions(k,seed)
        # Remove zero weights AFTER the weather replay, retaining their
        # original place when drawing correlated residual series.
        q=fuel(x)
        np.savez_compressed(path,x=x,minutes=q)
        print('saved',path,len(x),'weighted medians (nominal, fast, slow)')
        for w in x[:,5:7].T:
            print([np.searchsorted(np.bincount(z.astype(int).clip(0),w*(z>=0)).cumsum(),
                                   .5*w[z>=0].sum()) for z in q.T],flush=True)


def draw(seed=643,n=24000,approach=73409,rate=1.):
    r=np.random.default_rng(seed)
    pop=[]
    for j,k in enumerate(KEYS):
        with np.load(BASE/f'{k}-{approach}.npz') as a0:
            x=a0['x']
            g=a0['minutes'][:,BURNS.index(rate)]
        t,s,v,u,h,*weights=x.T
        along=s+2.85*int(k[-1])
        b=np.full_like(g,-5.27*int(k[-1]))
        for m,w in enumerate(weights):
            ix=r.choice(len(x),n,p=w/w.sum())
            pop.append(np.array([t[ix]*60,along[ix],v[ix],g[ix],b[ix],np.full(n,2*j+m)]))
    return np.concatenate(pop,axis=1)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--seed',type=int,default=73409)
    cfg=p.parse_args()
    prepare(cfg.seed)
    for rate in BURNS:
        t,s,v,g,b,case=draw(approach=cfg.seed,rate=rate)
        print('rate',rate,'n',len(t),'out before 20:13',round(np.mean(g<0),5),'censored',round(np.mean(g==259),5))
        for lo,hi in [(0,45),(45,90),(90,150),(150,260)]:
            i=(g>=lo)&(g<hi)
            if not i.any():continue
            print(lo,i.mean().round(6),np.median(s[i]).round(3),np.median(v[i]).round(3))
