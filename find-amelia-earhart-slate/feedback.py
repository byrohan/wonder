"""Revisit Wonder R343 and R354 with banked trajectories and measured wind proxies.

Correct the forecast drift, the estimated offset from an intended line, or
both. This is an experiment in steering rules, not an inferred pilot policy.
"""
import ctypes as ct
import os,subprocess,argparse,time
from functools import lru_cache
import numpy as np
import ephem
from morning import SHOT
from orbits import weather,a,CURRENT,OLD,ROT,commands,fly,opportunities,LO,SHAPE,FORECASTS
from island_run import sample_model,DIR,aloft,on_descent,train,layers,X_EDGES,Y_EDGES
from course_run import CASES,plan,populate,sight_groups,errors,relocate,intercept
from starlines import FIRST
from predawn import observer
from sea import H

ROOT=DIR/'feedback'
MI=1609.344/1852.
MODES=['local','paired','carry']
FIX=['base','jupiter','southstar']
TARGETS={'east':(16,24),'middle':(6,22),'E12':(12,24),'G':(88,-16),'G4':(90,-4),
    'B22':(-48,-22),'B26':(-48,-26),'N28':(72,-28),'K':(52,-14),'inner':(2,-14),'W':(14,-54)}
# clock in statute mph, feedback strength, drift weight, retrospective fix,
# Sun error law, Sun gain, repeated?, rule for first direction.
RULES={
 'open':(0,0,0,0,None,0,0,'gamma'),
 'zero':(0,1,0,0,None,0,0,'gamma'),
 'drift':(0,0,1,0,None,0,0,'gamma'),
 'fixwind':(0,1,1,1,None,0,0,'gamma'),
 'damped':(0,1,.5,1,None,0,0,'gamma'),
 'shared':(0,1,0,0,'same',1,0,'gamma'),
 'fresh':(0,1,0,0,'new',1,0,'gamma'),
 'hourly':(0,1,0,0,'new',1,1,'gamma'),
 'partial':(0,1,.5,1,'new',.5,0,'gamma'),
 'good':(0,1,0,0,'fine',1,0,'gamma'),
 'consistent':(0,1,0,0,'both',1,0,'gamma'),
 'several':(0,1,0,0,'both',1,1,'gamma'),
 'toward':(0,1,0,0,'new',1,0,'near'),
 'toward5':(0,1,0,0,'both',1,0,'near'),
 'schedule':(150,0,0,0,None,0,0,'gamma'),
 'clock':(150,1,0,0,None,0,0,'gamma'),
 'repeat':(150,1,0,0,'new',1,0,'gamma'),
 'slow':(135,1,0,0,None,0,0,'gamma'),
 'fast':(165,1,0,0,None,0,0,'gamma'),
}
TEST=['basic','statute','nautical','near','joint','weakChart','noSurvey','quiet30']
SAVE=['basic','statute','near','joint','weakChart','noSurvey']
COLS=[*TARGETS,'turn','clock','r1745','r1816','r1912','r1930','r2013','s','b','b2','absb','g',
      'north','shot','shots','innovation','drifts','windChange','capped','plot','clip','jointPair','square','left']


@lru_cache(None)
def library(save_xy=False):
    ROOT.mkdir(exist_ok=True,parents=True)
    dest=(ROOT/f'feedback{os.getpid()}.so').resolve()
    subprocess.run(['c++',*(['-DSAVE_1930_XY'] if save_xy else []),'-std=c++17','-O3','-shared','-fPIC','feedback.cpp','-o',str(dest)],check=True)
    lib=ct.CDLL(str(dest));dest.unlink()
    arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    lib.feedback.argtypes=[ct.c_int]*2+[ct.c_double]*2+[arr]*12+[ct.c_double]+[arr]*4
    lib.feedback.restype=ct.c_int
    lib.heights.argtypes=[ct.c_int,arr,arr,arr]
    lib.heights.restype=None
    return lib


@lru_cache(None)
def sun():
    table=[]
    for j in range(361):
        obs=observer(*H,18.+j/60)
        body=ephem.Sun(obs)
        table.append([float(body.g_dec),float(obs.sidereal_time())-float(body.g_ra)])
    u=np.array(table);u[:,1]=np.unwrap(u[:,1])
    return u


def check_sun():
    r=np.random.default_rng(37)
    z=r.uniform([-180,-120,18.], [200,120,24.],size=(300,3))
    h=np.empty(len(z))
    library().heights(len(z),z,sun(),h)
    exact=[np.rad2deg(float(ephem.Sun(observer(*p,t)).alt))*60 for p,t in zip(H+z[:,:2]@ROT/60,z[:,2])]
    diff=abs(h-exact)
    print('max, median absolute Sun altitude error in arcminutes',diff.max(),np.median(diff))
    assert diff.max()<.2


def model(f,layer,rng,rule,fine=False,save_xy=False):
    k,j,x,air,t,s,g,legs,noise=f
    mph,centre,drift,retro,law,gain,repeat,first=RULES[rule]
    z=commands(legs,s,x[:,6],first)
    pred=-FORECASTS[k][1]*a.unit(FORECASTS[k][0])@ROT.T
    ctr=(OLD-CURRENT)*60@ROT.T*j
    if layer is None:layer=(np.zeros((121,2)),np.zeros((len(x),2)),0.)
    settings=[centre,drift,gain,repeat,19.47,20.5,retro,5./60]
    args=[np.ascontiguousarray(v,dtype=float) for v in [ctr,pred,x,t,g,z,air,noise,s,*layer[:2]]]
    y=np.empty((len(x),36))
    rc=library(save_xy).feedback(len(x),z.shape[1]-1,1/60 if fine else 1/30,
             np.deg2rad(3 if fine else 12),weather(),*args,layer[2],sun(),
             np.ascontiguousarray(rng),np.array(settings,dtype=float),y)
    assert rc==0 and np.isfinite(y).all(),rc
    return y


def flights(k,j,i,n,met,small):
    info,snap,wind,g=populate(k,j,73409+i*100,n,met,906233+i*173)
    size=len(info)
    seed=30038+i*1231+j
    groups=sight_groups(size,seed+7301)
    e=errors(size,seed)
    z=plan(size,seed+601)
    rng=np.random.default_rng(seed+2978721)
    noise=np.column_stack([rng.normal(size=size),rng.choice([-1.,1.],size)])
    days=rng.random(size)
    idx=rng.integers(len(train()[1]),size=size)
    for fix in (FIX[:1] if small else FIX):
        q=CASES[fix]
        x,est,air,_=relocate(info,snap,wind,q,*groups['emp'],met)
        high=aloft(x,j,met)
        valid=((snap[:,q.time-FIRST,2:]-a.H)*a.SCALE@ROT[1]<0)&(g>=0)
        for clock in [0,150,135,165,-1]:
            take=e['fine' if clock==-1 else 'sym']
            y=x.copy()
            if clock>0:
                vel=y[:,2:4];vel*=clock*MI/np.linalg.norm(vel,axis=1)[:,None]
            t,s,ok=intercept(y,est,take)
            u=ok&valid
            f=[k,j,y[u],air[u],t[u],s[u],g[u],z[u],noise[u]]
            prev=np.linalg.norm(est[u]-.5*y[u,2:4],axis=1)
            update=est[u].copy();update[:,1]=x[u,1]+take[u]
            second=np.linalg.norm(update+y[u,2:4]/60.,axis=1)
            ranges=np.column_stack([prev,second])
            nr=u.sum()
            generator=np.random.default_rng(seed+657)
            # Only the first few turns can see the Sun before the cutoff.
            draws=np.zeros((nr,z.shape[1]-1,2))
            draws[:,:,1]=generator.normal(size=draws.shape[:2])*3.
            fresh=generator.choice(SHOT,size=draws.shape[:2])*generator.choice([-1.,1.],size=draws.shape[:2])
            fine=generator.normal(size=draws.shape[:2])*5.
            for mode in MODES:
                if mode=='paired' and clock in [135,165]:continue
                layer=sample_model(x[u],high[u],days[u],idx[u],mode)
                p=on_descent(f,layer) if layer is not None else f
                for name,rule in RULES.items():
                    mph,_,_,_,law,_,_,first=rule
                    if (-1 if law=='both' else mph)!=clock:continue
                    if small and mode!='local' and name not in ['open','zero','several']:continue
                    if law=='same':draws[:,:,0]=take[u,None]
                    elif law in ['both','fine']:draws[:,:,0]=fine
                    else:draws[:,:,0]=fresh
                    result=model(p,layer,draws,name)
                    if small:
                        if name=='open':
                            ref=fly(*p,first,'straight',layer=layer,positions=True)
                            np.testing.assert_allclose(result[:,:26],ref[:,:26],rtol=0.,atol=1.e-8)
                            np.testing.assert_allclose(result[:,26],np.linalg.norm(ref[:,41:43],axis=1))
                        trial=model(p,layer,draws,name,True)
                        err=np.linalg.norm(trial[:,:2]-result[:,:2],axis=1)
                        print('step',mode,name,nr,'median p99 max',np.percentile(err,[50,99,100]),flush=True)
                        assert err.max()<.15
                    yield '_'.join([fix,mode,name]),result,p,ranges,size


def measure(y,f,r,view):
    sb=y[:,:2];g=f[6]
    u=np.floor((sb@ROT-[X_EDGES[0],Y_EDGES[0]])/2).astype(int)
    inside=((u>=0)&(u<view.shape[1:][::-1])).all(1)
    cov=np.zeros((len(y),2));cov[inside]=view[:,u[inside,1],u[inside,0]].T
    ok,light,_,bak,quiet,_=opportunities(y,None,g,cov[:,0])
    p=ok*(1.-.9*light)*bak*quiet
    def weight(unit):return np.exp(-.5*(((r/unit-[200.,100.])/25.)**2).sum(1))
    x=f[2]
    stat=weight(MI)
    near=(y[:,26]>=10)&(y[:,26]<=30)&(y[:,8]>=y[:,26]*.5)&(y[:,8]<=y[:,26]*2.)
    end=p*(1.-cov[:,0])
    w=np.column_stack([end,end*stat,end*weight(1.),end*near,end*stat*near,p*(1.-cov[:,1]),p,end*(g<=30)])
    weights=x[:,None,9:11]*w[:,:,None]
    den=weights.sum(0)
    for k in ['statute','nautical','near','joint','quiet30']:den[TEST.index(k)]=den[0]
    assert den.min()>0.
    b=(weights/den).mean(2)
    val=np.column_stack([*[(abs(sb-pt)<10).all(1) for pt in TARGETS.values()],y[:,11],np.linalg.norm(x[:,2:4],axis=1),
        r,y[:,6],y[:,26],y[:,8],sb,y[:,1]**2,abs(y[:,1]),g,y[:,25]>0,y[:,27]>0,y[:,27:31],
        y[:,31]>0,abs(y[:,33]),y[:,13]>0,((abs(sb-TARGETS['east'])<10).all(1)|(abs(sb-TARGETS['B22'])<10).all(1))])
    data=np.column_stack([b.T@val,(b*b).sum(0),b.sum(0)])
    assert data.shape==(len(TEST),len(COLS))
    return b,data


def run(first,count,n,small):
    check_sun()
    folder=ROOT/f'n{n}';folder.mkdir(exist_ok=True,parents=True)
    dest=folder/f'{first}-{count}.npz'
    if dest.exists() and not small:return
    met=a.Winds()
    atlas=layers()[1]
    survey=np.stack([atlas[k] for k in ['main','rest0']])
    t=time.monotonic();samples=[];total=0
    for i in range(first,first+count):
        for k in FORECASTS:
            for j in [0,1]:
                val=[];names=[];grids=[];sub=[]
                for key,y,f,r,size in flights(k,j,i,n,met,small):
                    w,v=measure(y,f,r,survey)
                    names.extend(key+'_'+a for a in TEST);val.append(v)
                    cell=np.floor((y[:,:2]-LO)/2).astype(int)
                    use=((cell>=0)&(cell<SHAPE)).all(1)
                    label=cell[use,0]*SHAPE[1]+cell[use,1]
                    for case in SAVE:
                        h=np.bincount(label,weights=w[use,TEST.index(case)],minlength=np.prod(SHAPE)).reshape(SHAPE)
                        grids.append(h);sub.append(key+'_'+case)
                        if small:
                            for index,pt in enumerate(TARGETS.values()):
                                b,c=(pt-LO)//2
                                assert abs(h[b-5:b+5,c-5:c+5].sum()-v[TEST.index(case),index])<1.e-9
                if not samples:
                    labels=names;ids=sub;data=np.zeros((len(sub),*SHAPE))
                assert labels==names and ids==sub
                data+=np.stack(grids)/(count*10)
                total+=size;samples.append(np.vstack(val))
                print('feedback',i,k,j,len(labels),len(ids),total,round(time.monotonic()-t,1),flush=True)
                if small:return
    tmp=dest.with_suffix('.part.npz')
    np.savez_compressed(tmp,keys=labels,ids=ids,values=np.stack(samples),cols=COLS,h=data.astype('f'),total=total)
    tmp.replace(dest)
    print('complete',dest,total,round(time.monotonic()-t,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=78)
    p.add_argument('--count',type=int,default=1)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--small',action='store_true')
    z=p.parse_args()
    run(z.first,z.count,z.n,z.small)
