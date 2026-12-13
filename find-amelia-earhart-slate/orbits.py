"""Circling, course estimates, timing and the last three loud calls.

Computes fixed-window scores per seed, with and without respecting several
plausible readings of the radio record. Orbit counts are hypothetical.
"""
from functools import lru_cache
from pathlib import Path
import ctypes as ct
import os,subprocess,time,argparse
import numpy as np
import course_run as c
from course_run import (a,ROT,CASES,FORECASTS,CURRENT,OLD,populate,sight_groups,
                        errors,plan,relocate,intercept,commands,weather,Chart,opportunities)
from starlines import FIRST,START
AREA=c.ROOT/'orbits'
FIXES=[('base','emp'),('jupiter','emp'),('southstar','emp'),('southstar','fine')]
# revolutions, bank angle, reversal choice, earliest exit when holding
HOLDS={'straight':(0,20,2,0.),'once':(1,20,2,0.),'three':(3,20,2,0.),
       'six':(6,20,2,0.),'wait':(-1,20,2,19.5),'late':(-1,20,2,19.75),
       'shortarc':(-1,20,0,19.5),'gentle':(-1,15,2,19.5),'tight':(-1,30,2,19.5)}
# Fixed squares in s,b. Original three plus held-out western and southern comparisons.
BOX={'NW':(88,-12),'east':(14,22),'Baker':(-48,-20),'SW':(-48,-26),'WestNW':(74,-27),
     'outside':(14,-44),'inshore':(2,-14),'north2':(86,-22),'south2':(-48,-30)}
LO=np.array([-180,-120])
SHAPE=(190,120)
# Separate 4 NM grid for the very extended one-reversal cases.
WIDE=np.array([-1000,-240])
WH=(500,120)


@lru_cache(None)
def kernel(lower=False,positions=False):
    AREA.mkdir(parents=True,exist_ok=True)
    dest=(AREA/f'orbit{os.getpid()}_{int(lower)}_{int(positions)}.so').resolve()
    subprocess.run(['c++',*(['-DRANGE_1930'] if positions else []),*(['-DLOW_ALTITUDE'] if lower else []),'-std=c++17','-O3','-shared','-fPIC','orbit.cpp','-o',str(dest)],check=True)
    fn=ct.CDLL(str(dest)).orbit
    dest.unlink()
    fn.argtypes=[ct.c_int]*4+[ct.c_double]*4+[np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')]*11
    if lower:fn.argtypes=fn.argtypes+[np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')]*2+[ct.c_double]
    fn.restype=ct.c_int
    return fn


def fly(k,j,x,air,t,s,g,legs,noise,rule,hold,fine=False,layer=None,positions=False,gain=1.):
    cycles,bank,sense,until=HOLDS[hold]
    z=commands(legs,s,x[:,6],rule)
    pred=-FORECASTS[k][1]*a.unit(FORECASTS[k][0])@ROT.T*gain
    ctr=(OLD-CURRENT)*60@ROT.T*j
    out=np.empty((len(x),43 if positions else 37))
    u=noise.copy()
    u[:,0]=np.where(u[:,0]>=0,1.,-1.)
    args=[np.ascontiguousarray(v,dtype=float) for v in [ctr,pred,x,t,g,z,air,u,s]]
    rc=kernel(layer is not None,positions)(len(x),z.shape[1]-1,cycles,sense,1/60 if fine else 1/30,
                np.deg2rad(3 if fine else 12),bank,until,weather(),*args,out,*(layer or ()))
    assert rc==0 and np.isfinite(out).all(),rc
    return out


def ranges(x,est,e):
    # Forecast DR propagated backwards 30 minutes from 18:15.
    first=np.linalg.norm(est-.5*x[:,2:4],axis=1)
    second=np.linalg.norm(est,axis=1)
    corrected=np.hypot(est[:,0],x[:,1]+e)
    return first,second,corrected


def evidence(y,g,d,chart):
    p=y[:,:2]
    gray=chart.mask(*(p@ROT).T)
    ok,light,_,bak,quiet,unseen=opportunities(y,None,g,gray)
    prior=bak*(1-.9*light)*quiet
    default=prior*ok*unseen
    r1,r2,r3=y[:,6:9].T
    last=y[:,6:9].max(1)
    order=(r2<r1)&(r2<r3)
    # "About" distances. Two unit choices, before or after a possible
    # correction. Smooth tapers are analysis inputs, not calibrated errors.
    def reports(unit=1.,sd=25.,correct=False):
        return np.exp(-.5*((d[0]/unit-200.)**2+(d[1+int(correct)]/unit-100.)**2)/sd**2)
    mi=1./1.150779448
    pair=reports(mi,correct=True)
    near=np.exp(-.5*(y[:,26]/20.)**2)
    line=np.exp(-.5*(y[:,29]/5.)**2)
    # Allow the closest of the strong calls to differ from the intended
    # 19:28 ordering through a paired distance-ratio comparison.
    sort=1./(1.+(r2/np.maximum(1.,r1))**2)/(1.+(r2/np.maximum(1.,r3))**2)
    return {'plain':default,'closest':default*order,
            'soft':default*sort,'100NM':default*reports(),
            '100mi':default*reports(mi),'updated':default*pair,
            'nautical':default*reports(correct=True),'coarse':default*reports(mi,50,True),
            'onYou':default*near,'onLine':default*line,
            'joint':default*pair*near*line,'jointSort':default*pair*near*line*sort,
            'jointOrder':default*pair*near*line*order,
            'jointNM':default*reports(correct=True)*near*line*sort,
            'cap60':prior*unseen*(last<=60.)*(last<=y[:,5]),
            'cap110':prior*unseen*(last<=110.)*(last<=y[:,5]),
            'loose':prior*unseen,
            'noChart':prior*ok,'noQuiet':ok*unseen*bak*(1-.9*light),
            'current':default*(y[:,34]==0)}


def stats(y,g,d):
    sb=y[:,:2]
    r1,r2,r3=y[:,6:9].T
    b={key:(abs(sb-pt)<10).all(1) for key,pt in BOX.items()}
    t=19.+28./60
    b.update(dict(first=d[0],second=d[1],fixed=d[2],dr1912=y[:,26],dr1928=y[:,27],
                  dr2013=abs(y[:,29]),r1912=r1,r1928=r2,r2013=r3,minutes=g,
                  closest=(r2<r1)&(r2<r3),northFirst=y[:,25]>0,northEnd=y[:,0]>0,
                  north1928hint=(y[:,20]>=t-5/60)&(y[:,20]<=t+5/60),
                  loops=y[:,35],circling=(y[:,30]<=t)&(y[:,31]>=t),
                  delay=(y[:,31]-y[:,30])*60,shiftS=y[:,32],shiftB=y[:,33],
                  turnAtLast=y[:,34],pass5=np.minimum(y[:,2],y[:,4])<5,
                  pass10=np.minimum(y[:,2],y[:,4])<10,clip=y[:,13]>0,
                  before2115=g<62,beyond100=np.linalg.norm(sb,axis=1)>100,
                  beyond200=np.linalg.norm(sb,axis=1)>200,west=sb[:,1]<0))
    return b


def summarize(y,g,d,chart,w,raw,single):
    p=evidence(y,g,d,chart)
    if single:p={k:p[k] for k in ('plain','closest','jointSort','noQuiet')}
    e=np.stack(list(p.values()),axis=1)
    u=(e[:,:,None]*w[:,None,:]).reshape(len(y),-1)
    mass=u.sum(0)
    assert mass.min()>0
    u/=mass
    result=stats(y,g,d)
    sums=np.column_stack(list(result.values())).T@u
    cols=[*result,'mass','ess']
    table=np.vstack([sums,mass/np.tile(raw,len(p)),1./(u*u).sum(0)]).T.reshape(len(p),2,-1)
    low,step,shape=(WIDE,4,WH) if single else (LO,2,SHAPE)
    cell=np.floor((y[:,:2]-low)/step).astype(int)
    keep=((cell>=0)&(cell<shape)).all(1)
    loc=cell[keep,0]*shape[1]+cell[keep,1]
    hits=u[keep].reshape(-1,len(p),2).mean(2)
    # Only the main, closest and combined sensitivity models need grids.
    for i,key in enumerate(p):
        grid=None
        if key in ('plain','closest','jointSort','joint','noChart','noQuiet'):
            grid=np.bincount(loc,weights=hits[:,i],minlength=np.prod(shape)).reshape(shape)
        yield key,table[i],cols,grid


def inputs(k,j,seed,i,n,met,allfuel=False):
    info,snap,wind,fuel=populate(k,j,i*100+73409,n,met)
    if allfuel:
        from arrive import fuel as minutes
        fuel=minutes(np.column_stack([np.zeros((len(info),2)),info[:,:3]]))
    groups=sight_groups(len(info),seed+7301)
    sun=errors(len(info),seed)
    legs=plan(len(info),seed+601)
    rng=np.random.default_rng(seed+2978721)
    noise=np.column_stack([rng.normal(size=len(info)),rng.choice([-1.,1.],len(info))])
    raw=info[:,3:5].sum(0)
    for key,law in FIXES:
        e=sun['fine' if law=='fine' else 'sym']
        x,est,air,diag=relocate(info,snap,wind,CASES[key],*groups[law],met)
        t,s,keep=intercept(x,est,e)
        at=snap[:,CASES[key].time-FIRST,2:4]
        keep&=((at-a.H)*a.SCALE@ROT[1]<0)&((fuel.max(1) if allfuel else fuel)>=0)
        fields=[k,j,x[keep],air[keep],t[keep],s[keep],fuel[keep],legs[keep],noise[keep]]
        d=ranges(x[keep],est[keep],e[keep])
        yield key,law,fields,d,raw


def stratum(k,j,i,n,met,chart):
    for key,law,f,d,raw in inputs(k,j,30038+i*1231+j,i,n,met):
        for rule in ['gamma','near','plan','single']:
            for hold in HOLDS:
                if rule=='single' and hold not in ['straight','wait']:continue
                if rule!='gamma' and hold not in ['straight','three','wait','late']:continue
                y=fly(*f,rule,hold)
                for label,v,cols,m in summarize(y,f[6],d,chart,f[2][:,9:11],raw,rule=='single'):
                    yield '_'.join([key,law,rule,hold,label]),v,cols,m


def run(first,count,n):
    folder=AREA/f'n{n}'
    folder.mkdir(exist_ok=True,parents=True)
    start=time.monotonic()
    met=a.Winds()
    chart=Chart()
    for i in range(first,first+count):
        path=folder/f'{i}.npz'
        if path.exists():continue
        grids={};wide={};tables=[]
        for k in FORECASTS:
            for j in (0,1):
                ids=[];one=[]
                for name,v,cols,m in stratum(k,j,i,n,met,chart):
                    ids.append(name);one.append(v)
                    if m is not None:
                        box=wide if m.shape==WH else grids
                        if name not in box:box[name]=m/10
                        else:box[name]+=m/10
                if not tables:names=ids
                assert names==ids
                tables.append(np.stack(one))
                print('orbit',i,k,j,len(ids),round(time.monotonic()-start,1),flush=True)
        tmp=path.with_suffix('.part.npz')
        np.savez_compressed(tmp,values=np.stack(tables),cols=cols,ids=names,
             grids=list(grids),wide=list(wide),h=np.stack(list(grids.values())).astype('f'),
             w=np.stack(list(wide.values())).astype('f'))
        tmp.replace(path)
        print('done',i,'seconds',round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--n',type=int,default=20000)
    k=p.parse_args()
    run(k.first,k.count,k.n)
