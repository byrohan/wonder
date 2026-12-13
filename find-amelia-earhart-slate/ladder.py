"""Test a parallel track search suggested in the December 3, 2026 interview.

Run bounds and spacing are analyst choices. Neither a ladder nor its
direction follows uniquely from the report of running north and south.
"""
import argparse,time
import ctypes as ct
import numpy as np
import os,subprocess
from functools import lru_cache
from feedback import (MI,FIX,FORECASTS,CASES,FIRST,errors,plan,relocate,populate,sight_groups,
    intercept,ROT,sample_model,train,layers,X_EDGES,Y_EDGES,on_descent,aloft,opportunities,
    LO,SHAPE,MODES,DIR,weather,a,OLD,CURRENT)
from focus import FROZEN,mask

ROOT=DIR/'ladders'
SPECS={'line':(0,0,False),'east8':(8,0,False),'west8':(-8,0,False),
       'east16':(16,0,False),'west16':(-16,0,False),
       'laterE':(12,19.5,False),'laterW':(-12,19.5,False),
       'turnE':(12,0,True),'turnW':(-12,0,True)}
TEST=['basic','near','running','radio','heading','close','gap','movingW','movingE','both','clear','unmapped','short','long']
COLUMNS=[*FROZEN,'common','disk','inner','northup','inE','s','b','s2013','b2013','r1912','r1930','r2013',
         'west','east','lastRun','lastConnector','offset','completed','g','windClip','nearest','extent',
         'north','square','left']
MAP=['basic','radio','heading']


@lru_cache(None)
def kernel():
    ROOT.mkdir(exist_ok=True,parents=True)
    dest=(ROOT/f'ladder{os.getpid()}.so').resolve()
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','ladder.cpp','-o',str(dest)],check=True)
    lib=ct.CDLL(str(dest));dest.unlink()
    arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    lib.ladder.argtypes=[ct.c_int,ct.c_double,ct.c_double]+[arr]*10+[ct.c_double,arr,arr]
    lib.ladder.restype=ct.c_int
    return lib.ladder


def ladder(f,layer,commands,fine=False):
    k,j,x,air,t,s,g,legs,noise=f
    pred=-FORECASTS[k][1]*a.unit(FORECASTS[k][0])@ROT.T
    ctr=(OLD-CURRENT)*60@ROT.T*j
    if layer is None:layer=(np.zeros((121,2)),np.zeros((len(x),2)),0.)
    args=[np.ascontiguousarray(v,dtype=float) for v in [ctr,pred,x,t,g,air,s,*layer[:2]]]
    y=np.empty((len(x),36))
    rc=kernel()(len(x),1/60 if fine else 1/30,np.deg2rad(3 if fine else 12),
                weather(),*args,layer[2],np.ascontiguousarray(commands,dtype=float),y)
    assert rc==0 and np.isfinite(y).all(),rc
    assert y[:,33].max()<1.e-7
    return y


def flights(k,j,i,n,met,small):
    info,snap,wind,g=populate(k,j,73409+i*100,n,met,906233+i*173)
    size=len(info);seed=30038+i*1231+j
    groups=sight_groups(size,seed+7301)
    e=errors(size,seed)['sym']
    z=plan(size,seed+601)
    rng=np.random.default_rng(seed+2978721)
    noise=np.column_stack([rng.normal(size=size),rng.choice([-1.,1.],size)])
    days=rng.random(size);idx=rng.integers(len(train()[1]),size=size)
    extent=rng.uniform(20.,50.,size)
    for fix in (FIX[:1] if small else FIX):
        q=CASES[fix]
        x,est,air,_=relocate(info,snap,wind,q,*groups['emp'],met)
        good=((snap[:,q.time-FIRST,2:]-a.H)*a.SCALE@ROT[1]<0)&(g>=0)
        t,s,accept=intercept(x,est,e)
        high=aloft(x,j,met)
        u=good&accept
        f=[k,j,x[u],air[u],t[u],s[u],g[u],z[u],noise[u]]
        before=np.linalg.norm(est[u]-.75*x[u,2:4],axis=1)
        corrected=est[u].copy();corrected[:,1]=x[u,1]+e[u]
        after=np.linalg.norm(corrected+x[u,2:4]/60.,axis=1)
        ranges=np.column_stack([before,after])
        for mode in MODES:
            m=sample_model(x[u],high[u],days[u],idx[u],mode)
            p=on_descent(f,m) if m is not None else f
            for key,(gap,when,atTurn) in SPECS.items():
                if fix!='base' and key in ['turnE','turnW','laterE','laterW']:continue
                cmd=np.empty((u.sum(),5))
                cmd[:,0]=z[u,0] if atTurn else np.where(s[u]>=0,-1.,1.)
                cmd[:,1]=extent[u]
                cmd[:,2:]=gap,when,float(atTurn)
                y=ladder(p,m,cmd)
                if small:
                    y2=ladder(p,m,cmd,True)
                    d=np.linalg.norm(y2[:,:2]-y[:,:2],axis=1)
                    print(key,mode,len(d),'max change',d.max(),'max plan error',y[:,33].max())
                    assert d.max()<.15 and np.all(y[:,31]*gap==y[:,32])
                    assert np.abs(np.linalg.norm(y[:,23:25],axis=1)-y[:,8]).max()<1.e-7
                    assert set(np.unique(y[:,29]))<={0.,1.,2.}
                    if gap==0:assert np.all(y[:,29]!=2)
                yield '_'.join([fix,mode,key]),y,p,ranges,size


def assess(y,p,r,view):
    sb=y[:,:2]
    x=p[2];g=p[6]
    cell=np.floor((sb@ROT-[X_EDGES[0],Y_EDGES[0]])/2).astype(int)
    inside=((cell>=0)&(cell<view.shape[::-1])).all(1)
    cov=np.zeros(len(y));cov[inside]=view[cell[inside,1],cell[inside,0]]
    ok,light,_,bak,quiet,_=opportunities(y,None,g,cov)
    none=ok*(1.-.9*light)*bak*quiet
    base=none*(1.-cov)
    def weight(unit):return np.exp(-.5*(((r/unit-[200.,100.])/25.)**2).sum(1))
    near=(y[:,26]>=10)&(y[:,26]<=30)&(y[:,8]>=.5*y[:,26])&(y[:,8]<=2.*y[:,26])
    run=y[:,29]==1
    radio=near&run
    close=radio&(y[:,30]<=10)
    shift=(y[:,23:25]-y[:,27:29])@ROT[:,0]
    west=shift < -10.
    east=shift > 10.
    # Penalties relative to the same parent in each forecast / chart / ship group.
    tests=np.column_stack([np.ones(len(y)),near,run,radio,close,near&(y[:,8]<=30.),
                           radio&(y[:,2]>=10.),radio&west,radio&east,
                           radio*(weight(MI)+weight(1.))/2.,(y[:,2]>=10.)&(y[:,4]>=10.),
                           np.ones(len(y)),y[:,34]<35,y[:,34]>=35])
    w=x[:,None,9:11]*(base[:,None]*tests)[:,:,None]
    j=TEST.index('unmapped')
    w[:,j]=x[:,9:11]*none[:,None]
    den=w.sum(0)
    total=np.tile(den[0],(len(TEST),1));total[j]=den[j]
    assert total.min()>0.
    weights=(w/total).mean(2)
    u=np.floor((sb-LO)/2).astype(int)
    keep=((u>=0)&(u<SHAPE)).all(1)
    d=np.column_stack([mask(sb),sb,y[:,23:25],y[:,6],y[:,26],y[:,8],west,east,run,y[:,29]==2,
                       y[:,32],y[:,31],g,y[:,13]>0,y[:,2],y[:,34],y[:,25]>0])
    vals=np.column_stack([weights.T@d,(weights*weights).sum(0),weights.sum(0)])
    assert vals.shape==(len(TEST),len(COLUMNS))
    label=u[keep,0]*SHAPE[1]+u[keep,1]
    return weights,vals,keep,label


def run(first,count,n,small):
    folder=ROOT/f'n{n}';folder.mkdir(exist_ok=True,parents=True)
    dest=folder/f'{first}-{count}.npz'
    if dest.exists() and not small:return
    met=a.Winds();view=layers()[1]['main']
    t=time.monotonic();samples=[];total=0;images={}
    for i in range(first,first+count):
        for k in FORECASTS:
            for j in [0,1]:
                val=[];names=[]
                for key,y,f,r,size in flights(k,j,i,n,met,small):
                    w,data,use,ind=assess(y,f,r,view)
                    names.extend(key+'_'+a for a in TEST);val.append(data)
                    for name in MAP:
                        tag=key+'_'+name
                        if tag not in images:images[tag]=np.zeros(SHAPE)
                        index=TEST.index(name)
                        h=np.bincount(ind,weights=w[use,index],minlength=np.prod(SHAPE)).reshape(SHAPE)
                        images[tag]+=h/(10*count)
                        if small:
                            for ix,pt in enumerate(FROZEN.values()):
                                a0,b0=(pt-LO)//2
                                assert abs(h[a0-5:a0+5,b0-5:b0+5].sum()-data[index,ix])<1.e-10
                if not samples:labels=names
                assert labels==names
                total+=size;samples.append(np.vstack(val))
                print('ladder',i,k,j,len(names),len(images),total,round(time.monotonic()-t,1),flush=True)
                if small:return
    tmp=dest.with_suffix('.part.npz')
    np.savez_compressed(tmp,keys=labels,ids=list(images),values=np.stack(samples),cols=COLUMNS,
          h=np.stack(list(images.values())).astype('f'),total=total)
    tmp.replace(dest)
    print('complete',dest,total,round(time.monotonic()-t,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=128)
    p.add_argument('--count',type=int,default=1)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--small',action='store_true')
    z=p.parse_args()
    run(z.first,z.count,z.n,z.small)
