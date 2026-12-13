"""Test a historically suggested fix before daybreak, followed by a solar line.

Within each stratum compare the very same synthetic flights across
different geometries and pilot choices, including finite banked turns.
"""
import argparse,time,subprocess
from functools import lru_cache
import ctypes as ct
from pathlib import Path
import numpy as np
from starlines import (ROOT,CASES,FORECASTS,populate,relocate,intercept,sight_groups,a,ROT,CURRENT,OLD)
from sight import errors,plan,weather,fly,Chart,SHAPE,LO,WINDOWS
from dependence import BASE

LOC=ROOT/'runs'
# s along 337 true and b along 067 true. Each definition uses the
# original unrounded endpoint after applying the observation filters.
AREAS={**WINDOWS,'WestNW':(74,-27),'Bsmall':(-43,-19),'W':(14,-53),'NWsmall':(69,-26)}
MEASURES=[*AREAS,'b0','s0','hour','s','b','r1','r2','r3','r1944','s2013','b2013',
          'nturn','bank','how5','bak5','how10','bak10','northfirst','northend','early',
          'clip','upto19','adrift','ddr','dfix','nominal','angle','raw_n','raw_b','raw_pass',
          'dn_s','dn_b','shift','unshaded']
SPECS={
    # code: bank degrees, reversal sense, crosswind correction fraction,
    # observed local crosswind error SD (negative turns off), leg duration law
    'jump':(0,0,1,-1,'gamma'),
    'sameview':(0,0,1,-1,'gamma'),
    'level':(20,2,1,-1,'gamma'),
    'near':(20,2,1,-1,'near'),
    'north':(20,2,1,-1,'north'),
    'south':(20,2,1,-1,'south'),
    'shallow':(10,2,1,-1,'gamma'),
    'steep':(30,2,1,-1,'gamma'),
    'left':(20,-1,1,-1,'gamma'),
    'right':(20,1,1,-1,'gamma'),
    'shortarc':(20,0,1,-1,'gamma'),
    'grow':(20,2,1,-1,'grow'),
    'plan':(20,2,1,-1,'plan'),
    'firstlong':(20,2,1,-1,'firstlong'),
    'single':(20,2,1,-1,'single'),
    'local':(20,2,1,3,'gamma'),
    'part':(20,2,.75,-1,'gamma'),
    'none':(20,2,0,-1,'gamma'),
    'half':(20,2,.5,-1,'gamma'),
    'nearlocal':(20,2,1,3,'near'),
    'silent':(20,2,1,-1,'quiet'),
}
STANDARD=('jump','sameview','level','near','north','south','grow','plan','firstlong','single','local','part','none','nearlocal')
EXTENDED=('base','jupiter','southstar','three','aimNorth','aimSouth')


@lru_cache(None)
def kernel():
    LOC.mkdir(exist_ok=True,parents=True)
    # Compile into a private file so separate seed ranges can run together.
    import os
    dest=(LOC/f'course{os.getpid()}.so').resolve()
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','bank.cpp','-o',str(dest)],check=True)
    fn=ct.CDLL(str(dest)).search
    dest.unlink()
    fn.argtypes=[ct.c_int]*3+[ct.c_double]*5+[np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')]*9
    fn.restype=ct.c_int
    return fn


def commands(z,s,speed,kind):
    if kind in ('gamma','quiet'):return z
    p=z.copy()
    towards=np.where(s>=0,-1.,1.)
    if kind in ('near','plan','single'):p[:,0]=towards
    if kind in ('north','south'):p[:,0]=1 if kind=='north' else -1
    if kind=='grow':
        # Half legs 15,30,45,... min give excursions about the origin.
        p[:,1:]=np.arange(1,p.shape[1])*.25
    elif kind=='plan':
        # Estimated island point, plus a 30 NM allowance, then
        # reverse through gradually widening bounds.
        p[:,1]=(abs(s)+30)/speed
        k=np.arange(2,p.shape[1])
        p[:,2:]=(60+20*(k-2))/speed[:,None]
    elif kind=='firstlong':p[:,1]=.75
    elif kind=='single':
        p[:,1]=(abs(s)+40)/speed
        p[:,2:]=8.
    return p


def simulate(k,j,x,course,t,s,g,legs,noise,spec,fine=False):
    bank,sense,gain,local,rule=spec
    z=commands(legs,s,x[:,6],rule)
    base=FORECASTS[k][1]*a.unit(FORECASTS[k][0])@ROT.T
    ctr=(OLD-CURRENT)*60@ROT.T*j
    dest=np.empty((len(x),26))
    args=[np.ascontiguousarray(v,dtype=float) for v in [ctr,x,t,g,z,course,noise]]
    rc=kernel()(len(x),z.shape[1]-1,sense,1/60 if fine else 1/30,
                np.deg2rad(3 if fine else 12),bank,base[1]*gain,local,weather(),*args,dest)
    assert rc==0,rc
    return dest


def opportunities(y,w,g,grey):
    r1,r2,r3=y[:,6:9].T
    last=y[:,6:9].max(1)
    ok=(last<=y[:,5])&(last<=87.)
    b=y[:,4]
    def vis(d,edge):return np.clip((edge-d)/(edge*2/3),0.,1.)
    light=np.maximum(vis(y[:,14],10.),vis(y[:,15],20.))
    basic=vis(y[:,2],np.where(y[:,3]>0,20.,8.))
    unseen=1-.6*np.clip((10.-b)/7.,0.,1.)
    slot=(g[:,None]>np.arange(32,183,30)).sum(1)
    return ok,light,basic,unseen,BASE[slot],1-.9*grey


def reduce(y,w,g,est,diag,chart,rule,initial,selected):
    sb=y[:,:2]
    grey=chart.mask(*(sb@ROT).T)
    ok,light,basic,bak,quiet,unseen=opportunities(y,w,g,grey)
    prior=ok*bak*quiet*unseen
    if rule=='jump':prob=prior*(1-.9*basic)
    elif rule=='silent':prob=ok*bak*unseen*(1-.9*light)
    else:prob=prior*(1-.9*light)
    full=prob[:,None]*w
    denom=full.sum(0)
    if denom.min()<=0:raise RuntimeError(('empty stratum',rule,len(y),denom))
    u=full/denom
    q=u.mean(1)
    cell=np.floor((sb-LO)/2).astype(int)
    keep=((cell>=0)&(cell<np.asarray(SHAPE)//2)).all(1)
    width=SHAPE[1]//2
    grid=np.bincount(cell[keep,0]*width+cell[keep,1],weights=q[keep],
                     minlength=SHAPE[0]*width//2).reshape(-1,width)
    values=[(abs(sb-p)<(5 if name in ('A','S10','Bsmall','NWsmall') else 10)).all(1)
            for name,p in AREAS.items()]
    values.extend([y[:,10],y[:,9],y[:,11],sb[:,0],sb[:,1],*y[:,6:9].T,y[:,22],y[:,23],y[:,24],
                   y[:,16],y[:,17]*60,y[:,2]<5,y[:,4]<5,y[:,2]<10,y[:,4]<10,y[:,25]>0,sb[:,0]>0,g<62,
                   y[:,13]>0,diag[:,6],abs(est),abs(diag[:,0]),abs(diag[:,2]),diag[:,5],diag[:,4],
                   y[:,9]>0,y[:,9]<-37,np.minimum(y[:,2],y[:,4])<10,
                   y[:,9]**2,y[:,10]**2,abs(y[:,9]-est),~grey])
    assert len(values)==len(MEASURES),(len(values),len(MEASURES))
    v=np.column_stack(values).T@u
    stats=np.vstack([v,denom/initial,selected/initial,(w*ok[:,None]).sum(0)/initial,1./(u*u).sum(0)])
    return grid,stats.T


def stratum(info,snap,wind,fuel,k,j,i,met,chart,cases,light):
    seed=30038+i*1231+j
    groups=sight_groups(len(info),seed+7301)
    sun=errors(len(info),seed)
    legs=plan(len(info),seed+601)
    rng=np.random.default_rng(seed+2978721)
    noise=np.column_stack([rng.normal(size=len(info)),rng.choice([-1.,1.],len(info))])
    initial=info[:,3:5].sum(0)
    for key in cases:
        for law,group in groups.items():
            e=sun['fine' if law=='fine' else 'sym']
            x,est,air,diag=relocate(info,snap,wind,CASES[key],*group,met)
            t,s,keep=intercept(x,est,e)
            # Do not assume we could re-enter the approach after
            # the estimated normal coordinate has already passed zero.
            at=snap[:,CASES[key].time-58,2:4]
            keep&=((at-a.H)*a.SCALE@ROT[1]<0)&(fuel>=0)
            data=[k,j,x[keep],air[keep],t[keep],s[keep],fuel[keep],legs[keep],noise[keep]]
            w=x[keep,9:11]
            selected=w.sum(0)
            tests=SPECS if key in EXTENDED else STANDARD
            if light:tests=('level','north','south')
            for name in tests:
                y=simulate(*data,SPECS[name])
                hit,stats=reduce(y,w,data[6],data[5],diag[keep],chart,name,initial,selected)
                yield f'{key}_{law}_{name}',hit,stats


def run(first=0,count=12,n=20000,light=False):
    area=LOC/f'n{n}_{int(light)}'
    area.mkdir(exist_ok=True,parents=True)
    start=time.monotonic()
    met=a.Winds()
    chart=Chart()
    cases=['base','jupiter','southstar'] if light else list(CASES)
    for i in range(first,first+count):
        file=area/f'{i}.npz'
        # Prevent a second process from working on the same checkpoints.
        import fcntl
        with file.with_suffix('.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            if file.exists():continue
            sums={};tables=[]
            for k in FORECASTS:
                for j in (0,1):
                    chunk=area/f'tmp_{i}_{k}_{j}.npz'
                    if chunk.exists():
                        with np.load(chunk) as f:
                            names=f['names'].tolist();h=f['h'];v=f['values']
                    else:
                        args=populate(k,j,i*100+73409,n,met)
                        print('prefix',i,k,j,len(args[0]),round(time.monotonic()-start,1),flush=True)
                        rows=stratum(*args,k,j,i,met,chart,cases,light)
                        names,h,v=zip(*rows)
                        h=np.stack(h).astype('f')
                        v=np.stack(v)
                        tmp=chunk.with_suffix('.part.npz')
                        np.savez_compressed(tmp,h=h,names=names,values=v)
                        tmp.replace(chunk)
                        print('stratum',i,k,j,len(names),'sec',round(time.monotonic()-start,1),flush=True)
                    for key,row in zip(names,h):
                        if key not in sums:sums[key]=row.astype(float)/10
                        else:sums[key]+=row/10
                    assert list(names)==list(sums)
                    tables.append(v)
            tmp=file.with_suffix('.part.npz')
            cols=MEASURES+['mass','selected','range','ess']
            np.savez_compressed(tmp,h=np.stack(list(sums.values())).astype('f'),names=names,
                                values=np.stack(tables),fields=cols)
            tmp.replace(file)
            for k in FORECASTS:
                for j in (0,1):(area/f'tmp_{i}_{k}_{j}.npz').unlink()
            print('complete seed',i,'seconds',round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--count',type=int,default=12)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--light',action='store_true')
    args=p.parse_args()
    run(args.first,args.count,args.n,args.light)
