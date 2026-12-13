"""Exact sight windows for moving ships within the piecewise linear model."""
import argparse
from pathlib import Path
import numpy as np
from encounter import block,Winds,OBJ,XY,MOTION

# Jacobson Ontario navigation table rows 363-364, 10 and 11 GMT.
O0=np.array([165+22.13/60,-2-59.20/60])
O1=np.array([165+24.26/60,-2-58.90/60])
POINT=np.array([.5*(O0+O1),OBJ[-1]])
AXES=np.column_stack([60*np.cos(np.deg2rad(POINT[:,1])),[60,60]])
MOVE=np.array([(O1-O0)*AXES[0],MOTION[-1]])
WINDOWS=np.array([[-15,0],[-5,0],[-2,2],[-5,5],[-15,15]],float)
NAMES=['Ontario','steamer']


def interval(x,y,lat,lon,ux,uy,r=12.):
    """The relative displacement is (x,y)+s*(lat,lon), 0<=s<=1.
    Normalize heading to the positive y direction in a rotated frame.
    """
    vv=lat*lat+lon*lon
    assert np.min(vv)>1.e-12
    p=x*lat+y*lon
    disc=p*p-vv*(x*x+y*y-r*r)
    root=np.sqrt(np.maximum(disc,0.))
    left=np.where(disc>=0,np.maximum(0.,(-p-root)/vv),2.)
    right=np.minimum(1.,(-p+root)/vv)
    # Two forward half-planes, each bisecting a 90-degree viewing sector.
    for a in [-1.,1.]:
        h=ux-a*uy
        k=uy+a*ux
        c=x*h+y*k
        m=lat*h+lon*k
        bound=-c/np.where(m==0,1.,m)
        left=np.where(m>0,np.maximum(left,bound),left)
        right=np.where(m<0,np.minimum(right,bound),right)
        left=np.where((m==0)&(c<0),2.,left)
    return left,right


class Observer:
    def __init__(self,n):
        self.duration=np.zeros((n,len(POINT),len(WINDOWS)))
        self.instant=np.zeros((n,len(POINT)),bool)

    def __call__(self,t,t1,a,p,h):
        r0=(POINT-a[:,None])*AXES+(t-10.5)*MOVE
        r1=(POINT-p[:,None])*AXES+(t1-10.5)*MOVE
        l,b=interval(*np.moveaxis(r0,-1,0),*np.moveaxis(r1-r0,-1,0),
                     h[:,0,None],h[:,1,None])
        if t1==10.5:
            self.instant=(l<=1)&(b>=1)
        left=60*((t-10.5)+l*(t1-t))
        right=60*((t-10.5)+b*(t1-t))
        self.duration+=np.maximum(0.,np.minimum(right[:,:,None],WINDOWS[:,1])-
                                  np.maximum(left[:,:,None],WINDOWS[:,0]))


def test():
    q=np.random.default_rng(2907)
    raw=q.uniform(-25.,25.,(6,5000))
    a,b,c,d,x,y=raw
    start,stop=interval(*raw)
    vals=[]
    for f in (np.arange(501)+.5)/501:
        u,v=a+c*f,b+d*f
        good=(u*u+v*v<=144)&(x*u+y*v>=np.abs(u*y-v*x))
        assert np.all(good==((start<=f)&(stop>=f)))
        vals.append(good)
    assert np.max(abs(np.maximum(0.,stop-start)-np.mean(vals,axis=0)))<=.0021
    print('2,505,000 independent point-in-sector checks passed',flush=True)


def compute(met,n,aim,dt,accel):
    v=[]
    for i in range(19):
        observer=Observer(n)
        out,_,_,instant,change=block(5.5+.1*i,n,aim,'updated',met,70002+i,dt,accel,observer)
        assert np.array_equal(observer.instant[:,1],instant[:,-1])
        v.append((out,observer.instant,observer.duration,change))
    out,s,d,change=[np.concatenate(r) for r in zip(*v)]
    assert np.all(d>=0) and np.all(d<=np.ptp(WINDOWS,axis=1)+1.e-8)
    prob=d/np.ptp(WINDOWS,axis=1)
    hit=d>1e-8
    print('Aim',aim,'speed change',accel,'N',len(s),'dt',dt,'minutes',WINDOWS.tolist())
    for j,name in enumerate(NAMES):
        for desc,gate in [('all',np.ones(len(s),bool)),('1918',out[:,0]<=19.3),
                          ('2013',out[:,2]<=20+13/60),('1842-1918',(out[:,2]>=18.7)&(out[:,2]<=19.3))]:
            print(name,desc,'instant',int((s[:,j]&gate).sum()),
                  'possible',hit[gate,j].sum(axis=0).tolist(),
                  'time-weighted',np.round(prob[gate,j].sum(axis=0),1).tolist(),flush=True)
    path=Path('out/encounter')
    path.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(path/f'window-{aim}-{n}-{dt}-{int(accel)}.npz',out=out,
                        instant=s,duration=d,change=change)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--aim',type=int,nargs='+',default=[60,90,30])
    p.add_argument('--n',type=int,default=2000)
    p.add_argument('--dt',type=float,choices=(.1,.05,.025),default=.1)
    args=p.parse_args()
    test()
    met=Winds()
    for aim in args.aim:
        for acc in (False,True):
            compute(met,args.n,aim,args.dt,acc)
