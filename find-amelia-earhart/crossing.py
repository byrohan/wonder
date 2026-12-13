"""Independent test of Wonder R25, plus forecast and search sensitivities.

East and north are in knots. Positions in longitude and latitude, degrees.
Use a common draw across variants to isolate changes in navigation assumptions.
Nothing here assigns probabilities to those assumptions.
"""
from dataclasses import dataclass
import argparse
from pathlib import Path
import time
import numpy as np
from scipy.ndimage import map_coordinates
from reanalysis import load
from tracks import unit

H=np.array([183.3833,.8067])
START=np.array([159+7/60,-4-33/60])
LINE=unit(337.)
NORMAL=unit(67.)
DEG=np.pi/180
SCALE=60*np.array([np.cos(H[1]*DEG),1])
MODES=("none","mid","late","learn")


class Winds:
    def __init__(self,spread=False):
        date,y,x,p,data=load(1937,True,spread)
        assert date==np.datetime64("1937-07-02T00") and len(data)==9
        self.x=x
        self.y=y
        self.logp=np.log(p[::-1])
        self.data=data[:,::-1]

    def grid(self,t,altitude=None):
        altitude=np.interp(t,[6.5,7.3,18.5,19.2],[10000,8000,8000,1000]) if altitude is None else altitude
        logp=np.log(1013.25)+5.2561*np.log1p(-6.87535e-6*altitude)
        assert self.logp[0]<=logp<=self.logp[-1]
        i=min(7,int(t/3))
        u=t/3-i
        j=min(len(self.logp)-2,np.searchsorted(self.logp,logp)-1)
        w=(logp-self.logp[j])/(self.logp[j+1]-self.logp[j])
        a=(1-u)*self.data[i,j:j+2]+u*self.data[i+1,j:j+2]
        return (1-w)*a[0]+w*a[1]

    def at(self,t,p,altitude=None):
        grid=self.grid(t,altitude)
        coords=(p[:,1]-self.y[0],p[:,0]-self.x[0])
        return np.column_stack([map_coordinates(grid[:,:,k],coords,order=1,cval=np.nan)
                                for k in range(2)])


@dataclass
class Draws:
    speed: np.ndarray
    bias: np.ndarray
    noise: np.ndarray
    phase: np.ndarray
    measurement: np.ndarray
    bands: np.ndarray

    @classmethod
    def generate(cls,n,seed=370702):
        rng=np.random.default_rng(seed)
        return cls(rng.standard_normal(n),rng.standard_normal((n,2)),
                   rng.standard_normal((n,2)),rng.random(n),rng.standard_normal((n,2)),
                   rng.standard_normal((9,n,2)))


def estimate(lon,variant):
    # Chater report PDF p.8: first split at Ontario, final split at 175.
    at=165. if variant=="r25" else 165+23/60
    first=lon<at
    second=(lon<175)|(variant in ("r25","flat18"))
    v=np.where(first[:,None],-13.5*unit(112.5),
               np.where(second[:,None],-18.*unit(67.5),-15.*unit(67.5)))
    # Contrast with the distinct message received at takeoff (p.7).
    if variant=="takeoff":
        v=np.where(first[:,None],-25.*unit(112.5),-20.*unit(78.75))
    return v


def command(position,wind,speed):
    """Great-circle tangent. Resolve the velocity triangle as ground minus wind."""
    lat=position[:,1]*DEG
    d=(H[0]-position[:,0])*DEG
    course=np.column_stack([np.sin(d),np.cos(lat)*np.tan(H[1]*DEG)-np.sin(lat)*np.cos(d)])
    course/=np.hypot(*course.T)[:,None]
    parallel=(course*wind).sum(axis=1)
    fwd=parallel+np.sqrt(speed**2-np.sum(wind*wind,axis=1)+parallel**2)
    return fwd[:,None]*course-wind


def move(pos,vel,dt):
    out=pos+dt/60*vel
    out[:,0]=pos[:,0]+dt/60*vel[:,0]/np.cos(pos[:,1]*DEG)
    return out


def run(met,draws,mode,variant="chater",dt=.05,mu=136.,t0=6.2,
        bias=4.,fixed=True,spread=None,altitude=None,perfect=False,start=START):
    n=len(draws.speed)
    assert mode in MODES
    tas=mu+4*draws.speed
    change=16+draws.phase if mode=="late" else 11+3*draws.phase
    pos=np.tile(start,(n,1))
    nav=pos.copy()
    known=np.zeros_like(pos)
    total=np.zeros_like(pos)
    corrected=np.zeros(n,dtype=bool)
    held=np.zeros(n,dtype=bool)
    velocity=np.zeros_like(pos)
    out=np.full((n,4),np.nan)
    stop=np.zeros(n,dtype=bool)
    for i in range(int(round((24-t0)/dt))):
        t=t0+i*dt
        # Stop integrating completed paths. Keep all remaining paths until 24Z.
        wind=met.at(t,pos,altitude)
        if not perfect:
            error=draws.bias if fixed else draws.bands[int(t/3)]
            wind+=error*(bias if spread is None else spread.at(t,pos,altitude))
        # An extreme draw can leave the meteorological box before
        # crossing. Censor such a draw and retain its NaN result.
        outside=~np.isfinite(wind).all(axis=1)
        if outside.any():
            if np.any(outside&~stop):
                print("grid exit",t,mode,int(np.sum(outside&~stop)),flush=True)
            stop|=outside
            wind[outside]=0.
        total+=wind
        expected=wind.copy() if perfect else estimate(nav[:,0],variant)
        if mode=="learn":
            expected[corrected]=known[corrected]
        # Last heading held once the believed position is 60 NM short of the line.
        proposed=command(nav,expected,tas)
        velocity=np.where(held[:,None],velocity,proposed)
        held|=(((nav-H)*SCALE)@NORMAL)>-60
        dest=move(pos,velocity+wind,dt)
        nav=move(nav,velocity+expected,dt)
        x0=((pos-H)*SCALE)@NORMAL
        x1=((dest-H)*SCALE)@NORMAL
        hit=(x0<0)&(x1>=0)&~stop
        if hit.any():
            q=-x0[hit]/(x1[hit]-x0[hit])
            a0=((pos[hit]-H)*SCALE)@LINE
            a1=((dest[hit]-H)*SCALE)@LINE
            out[hit]=np.column_stack([t+dt*q,a0+(a1-a0)*q,t+dt+np.zeros_like(q),a1])
            stop|=hit
        pos=np.where(stop[:,None],pos,dest)
        if mode!="none":
            reset=(t+dt>change)&~corrected
            nav[reset]=pos[reset]+draws.noise[reset]*(10./60)
            known[reset]=total[reset]/(i+1)+draws.measurement[reset]*4
            corrected|=reset
        if stop.all():
            break
    return out


def describe(label,x):
    good=np.isfinite(x[:,0])
    t,a,_,b=x[good].T
    q=lambda z:np.round(np.percentile(z,[5,50,95]),2)
    print(label,len(t),"t",q(t),"cross",q(a),"NNW %.2f%%"%(100*np.mean(a>0)),
          "within20 %.2f%%"%(100*np.mean(abs(a)<20)),"end",q(b),flush=True)


def experiment(n,dest,extra=False):
    dest.parent.mkdir(parents=True,exist_ok=True)
    met=Winds()
    draws=Draws.generate(n)
    outputs={}
    started=time.monotonic()
    for variant,dt in [("r25",.1),("flat18",.05),("chater",.05)]:
        for mode in MODES:
            key=variant+"_"+mode
            a=run(met,draws,mode,variant,dt)
            describe(key,a)
            outputs[key]=a
            if variant=="chater":
                b=outputs["flat18_"+mode]
                print(" paired 15 vs 18 after 175",mode,
                      np.round(np.nanpercentile(a[:,1]-b[:,1],[5,50,95]),3),flush=True)
            np.savez_compressed(dest,**outputs)
        print("elapsed s",round(time.monotonic()-started,1),flush=True)
    if extra:
        spread=Winds(True)
        variants={
            "rapid":dict(fixed=False),
            "scale":dict(spread=spread),
            "rapidscale":dict(fixed=False,spread=spread),
            "takeoff":dict(variant="takeoff"),
            "low":dict(altitude=4000),
            "high":dict(altitude=10000),
            "slow":dict(mu=128,t0=7.3),
            "refine":dict(dt=.025),
        }
        for name,options in variants.items():
            for mode in MODES:
                key=name+"_"+mode
                a=run(met,draws,mode,**options)
                describe(key,a)
                outputs[key]=a
            np.savez_compressed(dest,**outputs)
            print("elapsed s",round(time.monotonic()-started,1),flush=True)
    return outputs


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--n",type=int,default=20000)
    parser.add_argument("--extra",action="store_true")
    parser.add_argument("--path",type=Path,default=Path("out/crossings.npz"))
    args=parser.parse_args()
    experiment(args.n,args.path,args.extra)
