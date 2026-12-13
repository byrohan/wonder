"""Independent R51 / R62 numerical check and continuous encounter variants.

Cases are paired Monte Carlo draws. No external code, downloaded trajectories
or other simulation outputs are used. Longitude first as in crossing.py.
"""
from pathlib import Path
import numpy as np
from crossing import Winds, Draws, START, H, NORMAL, SCALE, LINE, DEG, move
from tracks import unit
import argparse
import time

NAURU=np.array([166+55/60,-32/60])
BASE=np.array([[165.38,-2.98],[167.28,-1.67],[167.1427,-1.5154],[166.75,-5/3]])
LABEL=['Ontario','old','card','Navy','moving']
MODES={'early':(165.,13.5,67.5,18.,0.),
       'updated':(165.38,23.,67.5,18.,-3.3),
       'ebyn':(165.38,23.,78.75,20.,-3.3)}
# Track-plane scales for our short-range closest-pass calculation.
XY=60*np.column_stack([np.cos(np.r_[BASE[:,1],BASE[2,1]]*DEG),np.ones(5)])
OBJ=np.vstack([BASE,BASE[2]])
MOTION=np.zeros((5,2))
MOTION[-1]=11*unit(340.)


def steer(nav,target,wind,speed):
    d=DEG*(target[:,0]-nav[:,0])
    lat=DEG*nav[:,1]
    e=np.sin(d)
    n=np.cos(lat)*np.tan(DEG*target[:,1])-np.sin(lat)*np.cos(d)
    vec=np.stack([e,n],axis=1)/np.hypot(e,n)[:,None]
    component=(vec*wind).sum(axis=1)
    projected=np.sqrt(speed**2+component**2-(wind**2).sum(axis=1))
    return vec*(projected+component)[:,None]-wind


def block(t0,n,aim,case,met,seed,dt=.1,accel=False,observer=None):
    draws=Draws.generate(n,seed)
    split,kt,d2,s2,bias=MODES[case]
    initial=133+7*draws.speed
    stepup=5.+10*draws.measurement[:,0] if accel else np.zeros(n)
    residual=4*draws.bias+np.array([0.,bias])
    fix=11+3*draws.phase
    a=np.tile(START,(n,1))
    nav=a.copy()
    hold=np.zeros(n,bool)
    heading=np.zeros_like(a)
    out=np.full((n,4),np.nan)
    end=np.zeros(n,bool)
    dev=np.full((n,len(OBJ),2),np.inf)
    times=np.full_like(dev,np.nan)
    instant=np.zeros((n,len(OBJ)),bool)
    # Save exact relative chord endpoints to measure closest pass continuously.
    for j in range(int(round((24-t0)/dt))):
        t=round(t0+j*dt,7)
        t1=round(t+dt,7)
        speed=initial+(stepup if t>=10.5 else 0)
        wind=met.at(t,a)+residual
        bad=~np.isfinite(wind).all(axis=1)
        end|=bad
        wind[bad]=0.
        pred=np.where((nav[:,0]<split)[:,None],-kt*unit(112.5),-s2*unit(d2))
        target=np.broadcast_to(H,nav.shape)
        if aim and t<14:
            target=np.where((nav[:,0]<NAURU[0]-.15)[:,None],NAURU-[0,aim/60],target)
        heading=np.where(hold[:,None],heading,steer(nav,target,pred,speed))
        hold|=((nav-H)*SCALE)@NORMAL > -60.
        p=move(a,heading+wind,dt)
        nav=move(nav,heading+pred,dt)
        reset=(fix>=t)&(fix<t1)
        nav[reset]=p[reset]+draws.noise[reset]/6
        if observer is not None and 10.25<t1 and t<10.75:
            observer(t,t1,a,p,heading)
        if 8.5<=t1<=13.9:
            u=(a[:,None]-OBJ)*XY-(t-10.5)*MOTION
            v=(p[:,None]-OBJ)*XY-(t1-10.5)*MOTION
            d=v-u
            alpha=np.clip(-(u*d).sum(axis=2)/np.maximum((d*d).sum(axis=2),1e-12),0,1)
            # Index 0 uses end-of-step tests. Index 1 interpolates CPA.
            close=u+alpha[:,:,None]*d
            score=np.stack([(v*v).sum(axis=2),(close*close).sum(axis=2)],axis=-1)
            win=score<dev
            times[:,:,0]=np.where(win[:,:,0],t1,times[:,:,0])
            times[:,:,1]=np.where(win[:,:,1],t+alpha*dt,times[:,:,1])
            dev=np.minimum(dev,score)
            if t1==10.5:
                # +/-45 degrees relative to the actual aircraft nose.
                dot=-(v*heading[:,None]).sum(axis=-1)
                instant=(score[:,:,0]<144)&(dot>=np.sqrt(.5*score[:,:,0])*speed[:,None])
        if t1>=13:
            x0=((a-H)*SCALE)@NORMAL
            x1=((p-H)*SCALE)@NORMAL
            hit=(x0<0)&(x1>=0)&~end
            if hit.any():
                y0=((a[hit]-H)*SCALE)@LINE
                y1=((p[hit]-H)*SCALE)@LINE
                f=-x0[hit]/(x1[hit]-x0[hit])
                out[hit]=np.column_stack([np.full(len(f),t1),y1,t+f*dt,y0+(y1-y0)*f])
                end|=hit
        a=np.where(end[:,None],a,p)
        if end.all():
            break
    return out,dev,times,instant,stepup


def compute(cfg,aim,case,met):
    rows=[block(5.5+.1*i,cfg.n,aim,case,met,70002+i,cfg.dt,cfg.accel) for i in range(19)]
    out,d,t,instant,delta=[np.concatenate(k) for k in zip(*rows)]
    gate=(d<144.)&(t>=10.25-1e-9)&(t<=11.25+1e-9)
    print(case,aim,len(out),'crossed',np.isfinite(out[:,0]).sum(),
          'axis 5/50/95',np.nanpercentile(out[:,1],[5,50,95]).round(2),
          'interpolated',np.nanpercentile(out[:,3],[5,50,95]).round(2),
          'NNW, within20',np.round(100*np.array([np.mean(out[:,1]>0),np.mean(abs(out[:,1])<20)]),2))
    print(' Ship / sampled, sampled & by 1918, continuous, continuous & by 1918, instant, instant & by 1918, instant & line by 2013')
    for i,k in enumerate(LABEL):
        short=gate[:,i,0]
        fine=gate[:,i,1]
        a=instant[:,i]
        ok=out[:,0]<=19.3
        v=[short,short&ok,fine,fine&ok,a,a&ok,a&(out[:,0]<=20+13/60)]
        print(' ',k,np.round(100*np.mean(v,axis=1),4).tolist())
        if cfg.accel:
            filt=short&ok&(out[:,0]>=18.7)
            print('   1842-1918 count, median stepup',filt.sum(),
                  round(np.median(delta[filt]),2) if filt.sum()>=20 else None)
    key=f"{case}-{aim}-n{cfg.n}-dt{cfg.dt}"+('-speed' if cfg.accel else '')
    folder=Path('out/encounter')
    folder.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(folder/(key+'.npz'),out=out,d=d,t=t,instant=instant,delta=delta)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=2000,help='draws per start time')
    p.add_argument('--dt',type=float,choices=(.1,.05,.025),default=.1)
    p.add_argument('--aim',type=int,nargs='+',default=[0,120,90,60])
    p.add_argument('--case',nargs='+',choices=tuple(MODES),default=list(MODES))
    p.add_argument('--accel',action='store_true')
    cfg=p.parse_args()
    met=Winds()
    ts=time.monotonic()
    for b in cfg.case:
        for a in cfg.aim:
            compute(cfg,a,b,met)
            print('elapsed',round(time.monotonic()-ts,2),'s',flush=True)
