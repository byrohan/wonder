"""Cooper page 78 distinguishes quadrants independently of Sun glare."""
from pathlib import Path
import ctypes as ct
import argparse,time,subprocess
import numpy as np
from passes import RUN,source,plan,which,pathpop,errors,CHOICES,Chart,FORECASTS,a,ROT,CURRENT,OLD,weather,BASE,fly
from sight import SHAPE,LO,WINDOWS
from reports import sweep
from bundle import centre

PLACE=RUN/'sector'


def kernel():
    dst=(PLACE/'sector.so').resolve()
    subprocess.run(['c++','-std=c++17','-shared','-O3','-fPIC','sector.cpp','-o',str(dst)],check=True)
    f=ct.CDLL(str(dst)).course
    f.argtypes=[ct.c_int]*2+[ct.c_double]*3+[np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')]*8
    f.restype=ct.c_int
    return f


def scores(y,wt,g,chart):
    z=y[:,:2]
    h,side,b,r0=y[:,2:6].T
    ranges=y[:,6:9].max(1)
    ok=(ranges<=87)&(ranges<=r0)
    slots=(g[:,None]>np.arange(32,183,30)).sum(1)
    radio=wt*(BASE[slots]*ok)[:,None]
    ink=chart.mask(*(z@ROT).T)
    base=radio*(1-.9*ink[:,None])
    baker=1-.6*np.clip((10-b)/7.,0.,1.)
    standard=base*baker[:,None]
    def detect(d,r):return np.clip((r-d)/(r*2/3),0.,1.)
    tail=y[:,14:].reshape(len(y),5,2)
    for j in range(5):np.testing.assert_allclose(tail[:,j].min(1).clip(max=25),h.clip(max=25),atol=1.e-8)
    def all_segments(axis,back=10.,front=20.):
        dark,light=tail[:,axis,:].T
        return np.maximum(detect(dark,back),detect(light,front))
    def store(key,prob,prior=standard):
        weight=prior*(1-.9*prob[:,None])
        weight=(weight/weight.sum(0)).mean(1)
        grid=np.zeros(SHAPE)
        cell=np.floor(z-LO).astype(int)
        use=((cell>=0)&(cell<SHAPE)).all(1)
        np.add.at(grid,tuple(cell[use].T),weight[use])
        return key,grid
    old=detect(h,np.where(side>0,20.,8.))
    coop=all_segments(1)
    yield store('nearest',old)
    yield store('sun',all_segments(0,8.))
    yield store('sun10',all_segments(0))
    yield store('se8',all_segments(1,8.))
    yield store('se10',coop)
    yield store('ese',all_segments(2))
    yield store('sse',all_segments(3))
    yield store('hard',((tail[:,1,0]<10)|(tail[:,1,1]<20)).astype(float))
    yield store('left',all_segments(4))
    yield store('both',np.minimum(coop,all_segments(4)))
    yield store('noB',coop,base)
    yield store('B15',coop,base*(1-.9*detect(b,15))[:,None])
    yield store('noChart',coop,radio*baker[:,None])
    yield store('r65',coop,standard*(ranges<=65)[:,None])
    yield store('no5',coop,standard*(np.minimum(h,b)>=5)[:,None])
    yield store('no10',coop,standard*(np.minimum(h,b)>=10)[:,None])


def run(count):
    PLACE.mkdir(parents=True,exist_ok=True)
    source()
    fn=kernel()
    chart=Chart()
    t0=time.monotonic()
    for i in range(count):
        file=PLACE/f'{i}.npz'
        if file.exists():continue
        agg={}
        for k in FORECASTS:
            for j in (0,1):
                x,f=pathpop(73409+100*i,k,j)
                seed=30038+i*1231+j
                p=plan(len(x),seed+601)
                e0=errors(len(x),seed)
                for key in CHOICES:
                    e=e0[key]
                    t,ok=which(x,e)
                    ok&=f[:,0]>=0
                    v,g=x[ok],f[ok,0]
                    dt=p[ok]
                    y=np.empty((len(v),24))
                    centre0=(OLD-CURRENT)*60@ROT.T*j
                    forecast=FORECASTS[k][1]*a.unit(FORECASTS[k][0])@ROT.T
                    buf=[np.ascontiguousarray(z,dtype=np.float64) for z in [centre0,v,t[ok],g,dt,np.zeros(len(g))]]
                    assert fn(len(v),64,.1,forecast[1],-1.,weather(),*buf,y)==0
                    np.testing.assert_allclose(fly(v[:100],t[ok][:100],g[:100],dt[:100],j,k),y[:100,:14],atol=1.e-9)
                    for tag,grid in scores(y,v[:,9:11],g,chart):
                        label=key+'_'+tag
                        if label not in agg:agg[label]=np.zeros(SHAPE)
                        agg[label]+=grid/10
        tmp=file.with_suffix('.part.npz')
        np.savez_compressed(tmp,names=list(agg),values=np.stack(list(agg.values())).astype('f'))
        tmp.replace(file)
        print('sector',i,len(agg),'sec',round(time.monotonic()-t0,1),flush=True)


def read(n):
    y=[]
    for i in range(n):
        with np.load(PLACE/f'{i}.npz') as f:
            y.append(f['values'])
            labels=f['names'].tolist()
    return labels,np.asarray(y,dtype=float)


def report(n):
    labels,y=read(n)
    a=(np.array([WINDOWS[k] for k in ['NW','east','Baker','inshore']])-LO)
    t=np.stack([y[:,:,s-10:s+10,b-10:b+10].sum((2,3)) for s,b in a],axis=2)
    for j,name in enumerate(labels):
        p,weight,_=sweep(y[:,j].mean(0),10)
        q=t[:,j].mean(0)
        print(name,'best',p,round(100*weight,4),'G E S I',np.round(q*100,4),'S>G',sum(t[:,j,2]>t[:,j,0]))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=12)
    a0=p.parse_args()
    run(a0.count)
    report(a0.count)
