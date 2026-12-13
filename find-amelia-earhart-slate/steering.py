"""How much compensation for wind is enough to change a search priority?"""
import argparse
from functools import lru_cache
import ctypes as ct
import subprocess,time
from pathlib import Path
import numpy as np
from morning import ROOT,FORECASTS,pathpop,a,CURRENT,OLD,ROT
from sight import errors,which,plan,weather,summarize,fly,Chart,FIELDS,SHAPE

RUN=ROOT/'steering'
CHOICES=['fine','sym','observed']
GAIN=[0,25,40,50,60,65,70,75,80,85,90,95,100,105,110,120,130]
LEGS=['north','south','short','long','tight','wide']


@lru_cache(None)
def kernel():
    dest=(RUN/'course.so').resolve()
    subprocess.run(['c++','-O3','-std=c++17','-shared','-fPIC','steering.cpp','-o',str(dest)],check=True)
    g=ct.CDLL(str(dest)).course
    arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    g.argtypes=[ct.c_int]*2+[ct.c_double]*3+[arr]*8
    g.restype=ct.c_int
    return g


def parts(u,t,g,dt,chart,k,err):
    forecast=FORECASTS[k][1]*a.unit(FORECASTS[k][0])@ROT.T
    center=(OLD-CURRENT)*60@ROT.T*chart
    dest=np.empty((len(u),14))
    def test(label,correct=100,delay=-1,noise=0.,policy=dt):
        buf=[np.ascontiguousarray(v,dtype=float) for v in [center,u,t,g,policy,noise*err]]
        rc=kernel()(len(u),policy.shape[1]-1,.1,forecast[1]*correct/100,delay,weather(),*buf,dest)
        assert rc==0,rc
        if delay<0 and correct==100 and policy is dt:
            check=fly(u[:1000],t[:1000],g[:1000],dt[:1000],chart,k)
            np.testing.assert_allclose(check,dest[:1000],atol=1.e-9,rtol=0.)
        return label,dest
    for gain in GAIN:yield test('g'+str(gain),gain)
    for delay in [0,10,30,60]:
        for sd in [0,3,6]:
            yield test(f'local{delay}_{sd}',delay=delay,noise=sd)
    for label in LEGS:
        z=dt.copy()
        if label in ['north','south']:z[:,0]=1 if label=='north' else -1
        elif label=='short':z[:,1:]*=.7
        elif label=='long':z[:,1:]*=1.5
        elif label=='tight':z[:,1:]=.25
        elif label=='wide':z[:,1:]=.75
        yield test(label,policy=z)


def run(count=12):
    RUN.mkdir(parents=True,exist_ok=True)
    atlas=Chart()
    origin=time.monotonic()
    for i in range(count):
        for label in CHOICES:
            name=RUN/f'{label}_{i}.npz'
            if name.exists():continue
            m=np.zeros((len(GAIN)+12+len(LEGS),*SHAPE))
            all_sums=[]
            for k in FORECASTS:
                for j in (0,1):
                    x,f=pathpop(73409+i*100,k,j)
                    seed=30038+i*1231+j
                    e=errors(len(x),seed)[label]
                    t,ok=which(x,e)
                    ok&=f[:,0]>=0
                    u=x[ok]
                    g=f[ok,0]
                    dt=plan(len(x),seed+601)[ok]
                    err=np.random.default_rng(seed+779).normal(size=len(x))[ok]
                    tags=[];out=[]
                    for h,(tag,y) in enumerate(parts(u,t[ok],g,dt,j,k,err)):
                        s,z=summarize(y,u[:,9:11],g,e[ok],atlas)
                        val=s[:,FIELDS.index('ctr')]
                        assert val.min()>0
                        m[h]+=(z/val[:,None,None]).sum(0)/20
                        out.append(s/val[:,None])
                        tags.append(tag)
                    all_sums.append(out)
            tmp=name.with_suffix('.part.npz')
            np.savez_compressed(tmp,names=tags,grid=m.astype('f'),stats=all_sums)
            tmp.replace(name)
            print(i,label,len(tags),'sec',round(time.monotonic()-origin,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=12)
    run(p.parse_args().count)
