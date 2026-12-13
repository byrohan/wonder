"""Conditional Howland crossings after a moving-ship encounter.

Vary dependence of unresolved winds either side of a sight or of a fix.
No wind correlation or prior for flight choice is inferred here.
"""
import argparse
import numpy as np
from pathlib import Path
from crossing import H,START,NORMAL,LINE,SCALE,move,Draws,Winds
from encounter import NAURU,steer,MODES
from sight_window import POINT,AXES,MOVE,interval
from tracks import unit

POS = Path('out/memory')
CASES = ('same','half','new','atfix','none','slow','fast')
LAGS = (5,15)


def control(nav,speed,aim,t,variant):
    split,kt,d2,s2,_ = MODES[variant]
    pred = np.where((nav[:,0]<split)[:,None],-kt*unit(112.5),-s2*unit(d2))
    target = np.broadcast_to(H,nav.shape)
    if aim and t<14:
        target = np.where((nav[:,0]<NAURU[0]-.15)[:,None],NAURU-[0,aim/60],target)
    return steer(nav,target,pred,speed),pred


def first(t0,n,dt,met,seed,aim,variant):
    draws = Draws.generate(n,seed)
    initial = 133+7*draws.speed
    residual = 4*draws.bias+np.array([0.,MODES[variant][-1]])
    a = np.tile(START,(n,1))
    nav = a.copy()
    seen = np.zeros((n,2,len(LAGS)))
    for j in range(round((10.5-t0)/dt)):
        t = round(t0+j*dt,7)
        t1 = round(t+dt,7)
        wind = met.at(t,a)+residual
        assert np.isfinite(wind).all()
        heading,pred = control(nav,initial,aim,t,variant)
        p = move(a,heading+wind,dt)
        nav = move(nav,heading+pred,dt)
        if t1>10.25:
            aa = (POINT-a[:,None])*AXES+(t-10.5)*MOVE
            bb = (POINT-p[:,None])*AXES+(t1-10.5)*MOVE
            lo,hi = interval(*np.moveaxis(aa,-1,0),*np.moveaxis(bb-aa,-1,0),
                             heading[:,0,None],heading[:,1,None])
            left = 60*(t-10.5+lo*dt)
            right = 60*(t-10.5+hi*dt)
            for k,m in enumerate(LAGS):
                seen[:,:,k] += np.maximum(0,np.minimum(right,0)-np.maximum(left,-m))/m
        a = p
    assert t1==10.5
    assert np.all((seen>=0)&(seen<=1+1.e-8))
    keep = np.flatnonzero(np.any(seen[:,:,1]>0,axis=1))
    return [x[keep] for x in (a,nav,seen,initial,5+10*draws.measurement[:,0],
                               11+3*draws.phase,draws.noise,draws.bias,draws.bands[0],
                               np.arange(n),np.full(n,t0))]


def finish(met,dt,aim,variant,early,case,accel,north=None):
    start,planned,seen,initial,change,fix,noise,old,fresh,idx,t0 = early
    n = len(start)
    a = start.copy()
    nav = planned.copy()
    speed = initial+accel*change
    hold = np.zeros(n,bool)
    heading = np.zeros_like(a)
    out = np.full((n,2),np.nan)
    end = np.zeros(n,bool)
    b = np.array([0.,MODES[variant][-1]])
    if case=='same':
        after = old
    elif case=='half':
        after = .5*old+np.sqrt(.75)*fresh
    elif case in ('new','atfix','slow','fast'):
        after = fresh
    elif case=='none':
        after = np.zeros_like(old)
    else:
        raise ValueError(case)
    for j in range(round((24-10.5)/dt)):
        t = round(10.5+j*dt,7)
        t1 = round(t+dt,7)
        error = np.where((fix>=t)[:,None],old,after) if case=='atfix' else after
        if case in ('slow','fast'):
            # Smoothly rotate into an independent error, preserving marginal SD.
            rho = np.exp(-(t-10.5)/(6. if case=='slow' else 2.))
            error = rho*old+np.sqrt(1.-rho**2)*fresh
        if north is not None:
            error = error.copy()
            error[:,1] = north(j,old[:,1])
        wind = met.at(t,a)+(4*error+b)
        bad = ~np.isfinite(wind).all(axis=1)
        end |= bad
        wind[bad] = 0.
        proposed,pred = control(nav,speed,aim,t,variant)
        heading = np.where(hold[:,None],heading,proposed)
        hold |= ((nav-H)*SCALE)@NORMAL > -60.
        p = move(a,heading+wind,dt)
        nav = move(nav,heading+pred,dt)
        reset = (fix>=t)&(fix<t1)
        nav[reset] = p[reset]+noise[reset]/6
        x0 = ((a-H)*SCALE)@NORMAL
        x1 = ((p-H)*SCALE)@NORMAL
        hit = (x0<0)&(x1>=0)&~end
        if hit.any():
            y0 = ((a[hit]-H)*SCALE)@LINE
            y1 = ((p[hit]-H)*SCALE)@LINE
            f = -x0[hit]/(x1[hit]-x0[hit])
            out[hit] = np.column_stack([t+f*dt,y0+(y1-y0)*f])
            end |= hit
        a = np.where(end[:,None],a,p)
        if end.all():
            break
    return out


def quantile(x,w):
    i = np.argsort(x)
    q = w[i].cumsum()
    return x[i[np.searchsorted(q,q[-1]*np.array([.05,.50,.95]))]]


def describe(out,seen,lag):
    t,y = out.T
    good = (t>=18.7)&(t<=19.3)
    vals = []
    for s in range(2):
        w = seen[:,s,LAGS.index(lag)]
        keep = good&(w>0)
        if not np.any(keep):
            return None
        v = w[keep]
        z = y[keep]
        vals.append((quantile(z,v),v.sum()**2/(v@v),v.sum(),v[z>0].sum()/v.sum()))
    # Exact pairwise comparison with independent, time-weighted conditional draws.
    i = np.argsort(y[good])
    a,b = seen[good,:,LAGS.index(lag)][i].T
    order = ((a.cumsum()-.5*a)@b)/(a.sum()*b.sum())
    return vals,order


def run(cfg,met,aim):
    if not cfg.read:
        groups = [first(5.5+.1*i,cfg.n,cfg.dt,met,cfg.seed+i,aim,cfg.variant) for i in range(19)]
        early = [np.concatenate(g) for g in zip(*groups)]
        seen = early[2]
        print('eligible',aim,len(seen),'of',19*cfg.n,flush=True)
    for accel in cfg.accel:
        path = POS/f'{cfg.variant}-{aim}-{cfg.seed}-{cfg.n}-{cfg.dt}-{accel}.npz'
        if cfg.read:
            with np.load(path) as z:
                seen = z['seen']
                outputs = {case:z[case] for case in CASES}
        else:
            outputs = {case:finish(met,cfg.dt,aim,cfg.variant,early,case,accel) for case in CASES}
            if cfg.verify:
                ref = Path('out/encounter')/f'window-{aim}-{cfg.n}-{cfg.dt}-{accel}.npz'
                assert cfg.seed==70002 and cfg.variant=='updated'
                ix = early[-2]+cfg.n*np.rint((early[-1]-5.5)*10).astype(int)
                with np.load(ref) as z:
                    np.testing.assert_allclose(z['out'][ix,2:],outputs['same'],atol=1.e-8)
                    v = z['duration'][:,:,[1,0]]/LAGS
                    np.testing.assert_allclose(v[ix],seen,atol=1.e-8)
                    np.testing.assert_allclose(v.sum(axis=0),seen.sum(axis=0),atol=1.e-8)
                    print('Full simulation cross-check passed',flush=True)
            np.savez_compressed(path,seen=seen,**outputs)
        for lag in LAGS:
            for case,y in outputs.items():
                x = describe(y,seen,lag)
                if x is None:
                    continue
                vals,order = x
                print(aim,accel,lag,case,*[(q.round(1).tolist(),round(n),round(float(s)*1.e6/(19*cfg.n),1),
                                             round(float(pos),3)) for q,n,s,pos in vals],round(order,4),flush=True)


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--seed',type=int,default=70002)
    p.add_argument('--aim',type=int,nargs='+',default=[60])
    p.add_argument('--dt',type=float,choices=[.1,.05,.025],default=.1)
    p.add_argument('--accel',type=int,nargs='+',default=[1],choices=[0,1])
    p.add_argument('--variant',choices=['updated','ebyn'],default='updated')
    p.add_argument('--read',action='store_true')
    p.add_argument('--verify',action='store_true')
    cfg = p.parse_args()
    POS.mkdir(parents=True,exist_ok=True)
    met = None if cfg.read else Winds()
    for aim in cfg.aim:
        run(cfg,met,aim)
