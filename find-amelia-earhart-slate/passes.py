"""Opposing flight hypotheses and the two island non-reports.

Accumulate actual close passes per endpoint class after the same
sighting weights used earlier, and also without those sighting weights.
"""
from pathlib import Path
from hashlib import sha256
import subprocess,time
import argparse
import numpy as np
import steering as st
from steering import CHOICES,errors,plan,which,pathpop,Chart,ROOT,FORECASTS,a,ROT,weather,CURRENT,OLD
from sight import fly,LO,SHAPE,WINDOWS
from dependence import BASE

RUN=ROOT/'passes'
PDF='https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/407_PI_17_37E_Box96_File_580_81_January_June_1937_inclusive.pdf'
DIST=np.array([1,3,5,10,15])
TILES={**WINDOWS,'NW2':(74,-27),'Bsmall':(-43,-19),'NWsmall':(69,-26),'W':(14,-53)}


def source():
    p=Path('sources/cooper.pdf')
    if not p.exists():
        subprocess.run(['curl','-fsSL','--proto','=https','--proto-redir','=https','--max-time','150',
                        '--max-filesize','100000000',PDF,'-o',str(p)],check=True)
    assert sha256(p.read_bytes()).hexdigest()=='8b6f218c34ca1d5b905c0d257e478b0071623684965e472352fd9db286d49650'
    print('Cooper report, PDF p.77, §5(e). Check the scan for the statement about both islands.')


def kernel():
    import ctypes as ct
    dst=(RUN/'watch.so').resolve()
    subprocess.run(['c++','-std=c++17','-shared','-O3','-fPIC','watch.cpp','-o',str(dst)],check=True)
    g=ct.CDLL(str(dst)).course
    g.argtypes=[ct.c_int]*2+[ct.c_double]*3+[np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')]*8
    g.restype=ct.c_int
    return g


def trial(fn,x,f,i,j,k,atlas):
    seed=30038+i*1231+j
    errors0=errors(len(x),seed)
    p=plan(len(x),seed+601)
    noise=np.random.default_rng(seed+779).normal(size=len(x))
    for key in CHOICES:
        e=errors0[key]
        t,ok=which(x,e)
        ok&=f[:,0]>=0
        v,g=x[ok],f[ok,0]
        dt=p[ok]
        y=np.empty((len(v),32))
        centre=(OLD-CURRENT)*60@ROT.T*j
        forecast=FORECASTS[k][1]*a.unit(FORECASTS[k][0])@ROT.T
        buf=[np.ascontiguousarray(z,dtype=np.float64) for z in [centre,v,t[ok],g,dt,3*noise[ok]]]
        for label,gain,delay,direction in [('default',1,-1,0),('local',1,30,0),('half',.5,-1,0),
                                             ('heading',0,-1,0),('north',1,-1,1),('south',1,-1,-1)]:
            if direction:buf[4][:,0]=direction
            code=fn(len(v),64,.1,forecast[1]*gain,delay,weather(),*buf,y)
            assert code==0
            np.testing.assert_allclose(y[:,2],y[:,14])
            np.testing.assert_allclose(y[:,4],y[:,23])
            if label=='default':
                test=fly(v[:500],t[ok][:500],g[:500],dt[:500],j,k)
                np.testing.assert_allclose(test,y[:500,:14],atol=1.e-9)
            yield key+'_'+label,summarize(y,v[:,9:11],g,atlas)


def summarize(y,w,g,atlas):
    z=y[:,:2]
    h,b=y[:,14:23],y[:,23:32]
    p=np.minimum(h[:,0],b[:,0])
    last=y[:,6:9].max(1)
    gate=(last<=y[:,5])&(last<=87)
    reach=np.where(y[:,3]>0,20.,8.)
    miss=(1-.9*np.clip((reach-h[:,0])/(reach*2/3),0.,1.))*(1-.6*np.clip((10.-b[:,0])/7.,0.,1.))
    slots=(g[:,None]>np.arange(32,183,30)).sum(1)
    wt=w*(gate*BASE[slots]*(1-.9*atlas.mask(*(z@ROT).T)))[:,None]
    weights=np.stack([wt*miss[:,None],wt])
    weights/=weights.sum(1,keepdims=True)
    # Two normalized chart/forecast/ship mixtures. Keep the prior
    # visibility setting separate from the no-visibility control.
    wt=weights.mean(2)
    r=np.column_stack([np.ones(len(p)),p[:,None]<DIST,h[:,0,None]<DIST,b[:,0,None]<DIST,
                        h[:,4:]+b[:,4:]>=60,h[:,4:]+b[:,4:]>=120,
                        b[:,2,None]<DIST,b[:,3,None]<DIST,
                        (b[:,0]<10)&(b[:,1]<=20+13/60),(b[:,0]<10)&(b[:,1]<=20.5)])
    assert r.shape[1]==38
    rows=[]
    for key,c in [('all',None),*TILES.items()]:
        hit=slice(None) if c is None else (np.abs(z-c)<(5 if key in ['A','S10','Bsmall','NWsmall'] else 10)).all(1)
        rows.append(wt[:,hit]@r[hit].astype(float))
    return np.stack(rows)


def run(n):
    RUN.mkdir(exist_ok=True,parents=True)
    source()
    f=kernel()
    atlas=Chart()
    start=time.perf_counter()
    for i in range(n):
        file=RUN/f'{i}.npz'
        if file.exists():continue
        batches=[]
        for k in FORECASTS:
            for j in (0,1):
                x,fuel=pathpop(73409+100*i,k,j)
                keys,out=zip(*trial(f,x,fuel,i,j,k,atlas))
                batches.append(out)
        np.savez(file,names=keys,values=np.mean(batches,0))
        print('passes',i,'sec',round(time.perf_counter()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=12)
    run(p.parse_args().count)
