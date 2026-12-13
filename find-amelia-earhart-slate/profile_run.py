"""Empirical hourly wind alternatives after the turn, matched by initial leg.

Historical profiles define plausible local wind changes for sensitivity tests.
The empirical alternatives have no privileged status as posterior estimates.
"""
from functools import lru_cache
from pathlib import Path
import os,time,subprocess,argparse
import numpy as np
import ctypes as ct
from course_run import (a,FORECASTS,ROT,OLD,CURRENT,Chart,opportunities,commands,
                        weather,LOC,simulate,SPECS,LO,SHAPE)
from sea import H
from orbits import inputs
from profile_check import en,ITASCA,BLACK,station,DIR

# label, source, radius NM, multiply scatter, time variation
CASES=[
 ('old',None,0,0,'off'),('reset',None,100,0,'off'),('fresh',None,100,1,'off'),
 ('Kanton','Kanton',100,1,'series'),('Tarawa','Tarawa',100,1,'series'),
 ('Funafuti','Funafuti',100,1,'series'),('local45','Kanton',45,1,'series'),
 ('local200','Kanton',200,1,'series'),('fixed7','Kanton',100,1,'flat'),
 ('fixed11','Kanton',100,1,'flat11'),('black','Kanton',100,1,'noon'),
 ('mph','Kanton',100,1,'mph'),('means','Kanton',100,0,'series'),
 ('blend','Kanton',100,.5,'blend'),('halfway','Kanton',100,1,'half'),
]
FAV={'old','Kanton','Tarawa','Funafuti','fresh','black','blend','local45','local200'}
POINTS={'B26':(-48,-26),'N28':(72,-28),'G':(88,-12),'east':(14,22),'B20':(-48,-20),
        'ahead':(14,-54),'inshore':(2,-14)}
RATES=[0.,.25,.4,.45,.5,.55,.6,.75,1.]
TIMES=18.+np.arange(121)/20


@lru_cache(None)
def kernel():
    DIR.mkdir(exist_ok=True,parents=True)
    dest=(DIR/f'wind{os.getpid()}.so').resolve()
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','-DLOW_ALTITUDE',
                    'bank.cpp','-o',str(dest)],check=True)
    fn=ct.CDLL(str(dest)).search
    dest.unlink()
    fn.argtypes=[ct.c_int]*3+[ct.c_double]*5+[np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')]*11+[ct.c_double]
    fn.restype=ct.c_int
    return fn


@lru_cache(None)
def centre():
    m=a.Winds()
    return np.vstack([m.at(t,H[None],1000.) for t in TIMES])@ROT.T


def curve(hours,v):
    return np.stack([np.interp(TIMES,hours,x) for x in v.T],1)


@lru_cache(None)
def series(source,mode):
    if source is None:
        return np.zeros((len(TIMES),2)),None
    v=station(source)
    surface=en(ITASCA[:,1:])
    def conditional(ref):
        keep=np.linalg.norm(v[:,4:6]-ref,axis=1)<=3.
        return v[keep,6:8]@ROT.T
    group=conditional(surface[2])
    means=np.stack([conditional(x).mean(0) for x in surface])
    t=ITASCA[:,0]
    mean=curve(t,means)
    if mode in ('noon','mph'):
        black=en(BLACK[1])@ROT.T
        if mode=='mph':black/=1.150779448
        mean=curve(np.r_[t,23.],np.vstack([means,black]))
    if mode=='flat':mean[:]=means[2]
    if mode=='flat11':
        group=conditional(surface[3])
        mean[:]=means[3]
    return np.ascontiguousarray((mean-centre())*(.5 if mode=='blend' else 1.)),group-group.mean(0)


def fields(n,seed,settings,x):
    label,source,radius,scatter,mode=settings
    mean,res=series(source,mode)
    rng=np.random.default_rng(seed)
    if res is None:
        noise=4.*rng.normal(size=(n,2))
    else:
        noise=res[rng.integers(len(res),size=n)]
    if mode=='half':
        # Average the original aloft discrepancy and local alternative.
        mean=mean/2
        noise=(noise+x[:,4:6])*.5
    return mean,np.ascontiguousarray(noise*scatter),radius


def fly(f,m,rule='level',fine=False):
    k,j,x,course,t,s,g,legs,noise=f
    bank,sense,gain,local,r=SPECS[rule]
    z=commands(legs,s,x[:,6],r)
    base=FORECASTS[k][1]*a.unit(FORECASTS[k][0])@ROT.T
    ctr=(OLD-CURRENT)*60@ROT.T*j
    y=np.empty((len(x),26))
    args=[np.ascontiguousarray(v,dtype=float) for v in [ctr,x,t,g,z,course,noise]]
    code=kernel()(len(x),z.shape[1]-1,sense,1/60 if fine else 1/30,
                np.deg2rad(3 if fine else 12),bank,base[1]*gain,local,weather(),*args,y,*m)
    assert code==0 and np.isfinite(y).all()
    return y


def raw(y,f,chart):
    gray=chart.mask(*(y[:,:2]@ROT).T)
    ok,light,_,bak,quiet,miss=opportunities(y,None,f[6],gray)
    w=f[2][:,9:11]*(ok*bak*quiet*(1-.9*light)*miss)[:,None]
    cell=np.floor((y[:,:2]-LO)/2).astype(int)
    dim=np.array(SHAPE)//2
    hit=((cell>=0)&(cell<dim)).all(1)
    j=cell[hit,0]*dim[1]+cell[hit,1]
    h=np.stack([np.bincount(j,weights=q[hit],minlength=np.prod(dim)).reshape(*dim) for q in w.T])
    choices=[(abs(y[:,:2]-p)<10).all(1) for p in POINTS.values()]
    u=w.T@np.stack([*choices,y[:,25]>0,y[:,13]>0,f[6]<62,y[:,0],y[:,1]],axis=1)
    return w.sum(0),h,u,(w*w).sum(0)


def merged(g,r=None,p=None):
    if r is not None:
        d,h,u=[(1.-p)*x+p*y for x,y in zip(g[:3],r[:3])]
        square=(1.-p)**2*g[-1]+p*p*r[-1]
    else:d,h,u,square=g
    assert d.min()>0
    b=(h/d[:,None,None]).mean(0)
    v=np.column_stack([u/d[:,None],d,d*d/square])
    for i,pt in enumerate(POINTS.values()):
        x,y=(pt-LO)//2
        assert abs(b[x-5:x+5,y-5:y+5].sum()-v[:,i].mean())<1.e-9
    return b,v


def tests(k,j,i,n,met,chart,fast=False):
    seed=30038+i*1231+j
    for key,law,f,_,_ in inputs(k,j,seed,i,n,met):
        name=key+'_'+law+'_'
        if fast and key!='base':continue
        for cfg in CASES:
            label=cfg[0]
            pre=name+label+'_'
            m=fields(len(f[2]),seed+654901,cfg,f[2])
            u=raw(fly(f,m,'south'),f,chart)
            v=raw(fly(f,m,'north'),f,chart)
            for p in (RATES if label in FAV else [0.,.5,1.]):
                yield pre+str(int(round(100*p))),*merged(u,v,p)
            if label in FAV:
                for q in ('near','plan','local','none','part'):
                    yield pre+q,*merged(raw(fly(f,m,q),f,chart))
            if label=='old':
                y=fly(f,m,'level')
                other=simulate(*f,SPECS['level'])
                np.testing.assert_allclose(y,other,atol=1.e-10,rtol=0.)
                yield pre+'sample',*merged(raw(y,f,chart))


def run(first,count,n,fast=False):
    root=DIR/f'run{n}_{int(fast)}'
    root.mkdir(parents=True,exist_ok=True)
    chart=Chart()
    met=a.Winds()
    start=time.monotonic()
    for i in range(first,first+count):
        path=root/f'{i}.npz'
        if path.exists():continue
        samples=[];h=None
        for k in FORECASTS:
            for j in (0,1):
                x,b,v=zip(*tests(k,j,i,n,met,chart,fast))
                if h is None:
                    labels=x;h=np.zeros((len(x),*b[0].shape))
                assert x==labels
                h+=np.stack(b)/10
                samples.append(np.stack(v))
                print('profile',i,k,j,len(labels),round(time.monotonic()-start,1),flush=True)
        tmp=path.with_suffix('.part.npz')
        np.savez_compressed(tmp,labels=labels,grid=h.astype('f'),values=np.stack(samples),
             cols=[*POINTS,'north','clip','early','s','b','mass','ess'])
        tmp.replace(path)
        print('finished',i,round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--fast',action='store_true')
    z=p.parse_args()
    run(z.first,z.count,z.n,z.fast)
