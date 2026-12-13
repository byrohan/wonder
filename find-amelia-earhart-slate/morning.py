"""Fly to a specified dawn hour before conditioning on a reported line.

Continue the R87 approach to 18:15, retaining actual and estimated velocity
separately. A hypothetical Sun observation updates only the normal coordinate.
"""
from pathlib import Path
import numpy as np
import airbase as a
from arrive import CURRENT,OLD,fuel
from sea import ROT

ROOT=Path('sources/morning')
FORECASTS={'ENE15':(67.5,15.),'ENE18':(67.5,18.),'ENE20':(67.5,20.),
           'EbN20':(78.75,20.),'E20':(90.,20.)}
START=18.25
SHOT=np.array([-23,-15,13,-9,-8,-14,-4,20,-10,27,-11],float)
MODE='morning'


def conditions(seed,forecast,chart,n=20000):
    met=a.Winds()
    a.H=CURRENT if not chart else OLD
    direction,speed=FORECASTS[forecast]
    a.MODES[MODE]=(165.38,23.,direction,speed,-3.3)
    group=[a.first(5.5+.1*i,n,.1,met,seed+i,60,MODE) for i in range(19)]
    early=[np.concatenate(v) for v in zip(*group)]
    ix=np.random.default_rng(3007).integers(92,size=len(early[0]))
    valid=early[2][:,:,0].sum(1)>0
    first=[v[valid] for v in early]
    ix=ix[valid]
    # Commands and the navigator's predicted positions are independent of
    # the fitted residual, except at the one position reset.
    for yr,level,v,w in a.samples():
        for path in a.PATHS.values():
            rho,eps=a.pattern(v,w,level,path)
            yield dawn(met,first,rho,eps,ix)
    a.H=CURRENT


def dawn(met,first,rho,eps,ix):
    start,planned,seen,initial,change,fix,noise,old,fresh,idx,t0=first
    true=start.copy()
    nav=planned.copy()
    speed=initial+change
    hold=np.zeros(len(nav),bool)
    command=np.zeros_like(nav)
    def discrepancy(j):
        return np.column_stack([old[:,0]*4,4*(rho[j]*old[:,1]+eps[ix,j])-3.3])
    # Update every six minutes to 18:12, then three minutes to 18:15.
    for j in range(78):
        t=round(10.5+j*.1,7)
        dt=.1 if j<77 else .05
        weather=met.at(t,true)+discrepancy(j)
        h,pred=a.control(nav,speed,60,t,MODE)
        command=np.where(hold[:,None],command,h)
        hold|=((nav-a.H)*a.SCALE)@a.NORMAL > -60.
        true=a.move(true,command+weather,dt)
        nav=a.move(nav,command+pred,dt)
        reset=(fix>=t)&(fix<t+dt)
        nav[reset]=true[reset]+noise[reset]/6
    assert np.isclose(t+dt,START)
    # Hold this near-line course until the first modeled turn.
    b0=(true-a.H)*a.SCALE@ROT.T
    expected=(command+pred)@ROT.T
    vec=discrepancy(77)@ROT.T
    # Save the midpoint velocities for the next 70 minutes at 5 min steps.
    vel=[]
    for j in range(14):
        tm=START+(j+.5)/12
        mid=a.move(true,command+pred,1/24)
        k=int((tm-10.5)*10)
        motion=command+met.at(tm,mid)+discrepancy(k)
        vel.append(motion@ROT.T)
        true=a.move(true,motion,1/12)
    core=np.column_stack((b0,expected,vec,speed,initial,t0,seen[:,:,0],*vel))
    return core[np.isfinite(core).all(1)]


def population(seed,forecast,chart,n=20000):
    x=np.vstack(list(conditions(seed,forecast,chart,n)))
    # Baseline plus high and low fuel use through 19:12 and beyond.
    # No 18:42–19:18 crossing selection has yet been applied.
    fuel_input=np.column_stack([x[:,:2],x[:,6:9]])
    minutes=fuel(fuel_input)
    return x,minutes


def pathpop(seed,forecast,chart,n=20000,cache=True):
    key=ROOT/f'{seed}-{forecast}-{chart}-{n}.npz'
    if key.exists():
        with np.load(key) as f:return f['x'].astype(float),f['g'].astype(float)
    x,g=population(seed,forecast,chart,n)
    x=x.astype('f')
    g=g.astype('int16')
    if cache:
        ROOT.mkdir(exist_ok=True,parents=True)
        np.savez_compressed(key,x=x,g=g)
    return x.astype(float),g.astype(float)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--seed',type=int,default=73409)
    p.add_argument('--n',type=int,default=20000)
    args=p.parse_args()
    for k in FORECASTS:
        for j in (0,1):
            x,g=pathpop(args.seed,k,j,args.n)
            print('DAWN',k,j,len(x),'b0 p10,50,90',np.percentile(x[:,1],[10,50,90]).round(2),
                  'exp median',np.median(x[:,2:4],0).round(1),'t',np.median(-x[:,1]/x[:,3]+START),flush=True)
