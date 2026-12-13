"""Test the reported distances as timed chart readings or rounded estimates.

Motivation: the time associated with a reported position in March 1937 can
differ from its reception time. Use both miles and nautical miles. Equal
scenario weight is a design convention. No estimate of the historical lag.
"""
import numpy as np
import time,argparse
from feedback import MI,MODES,TARGETS,FIX,ROOT as OTHER
from island_run import sample_model,aloft,on_descent,train,layers,X_EDGES,Y_EDGES
from orbits import a,CURRENT,OLD,ROT,fly,opportunities,LO,SHAPE,FORECASTS
from course_run import CASES,plan,populate,sight_groups,errors,relocate,intercept
from starlines import FIRST

ROOT=OTHER.parent/'delays'
# After correction, before, last round half-hour, last round hour,
# 17:30 then updated 18:16, 17:00 then updated 18:16, unequal delays.
CLOCKS={'now':('1745','after'),'prior':('1745','before'),
        'half':('1730','1800'),'hour':('1700','1800'),
        'early':('1730','after'),'older':('1700','after'),
        'lag':('1745','1800'),'time11':('1744','1811')}
TESTS=['plain','near','cascade','one','two','round','hard']
COLS=[*TARGETS,'r1','r2','delta','speed','over','minus','correction','sight','r1912','r1930','r2013',
      'g','s','b','turn','clip','square','left']
KINDS=['take','skip','half','reverse']


def arrivals(k,j,i,n,met,quick):
    info,snap,wind,g=populate(k,j,73409+i*100,n,met,906233+i*173)
    size=len(info)
    seed=30038+i*1231+j
    groups=sight_groups(size,seed+7301)
    e=errors(size,seed)['sym']
    z=plan(size,seed+601)
    rng=np.random.default_rng(seed+2978721)
    noise=np.column_stack([rng.normal(size=size),rng.choice([-1.,1.],size)])
    days=rng.random(size);idx=rng.integers(len(train()[1]),size=size)
    for fix in (FIX[:1] if quick else FIX):
        q=CASES[fix]
        x,est,air,_=relocate(info,snap,wind,q,*groups['emp'],met)
        vel=x[:,2:4]
        good=((snap[:,q.time-FIRST,2:]-a.H)*a.SCALE@ROT[1]<0)&(g>=0)
        # At 17:00 the optional running fix at 17:12 has not happened.
        # Use the stored estimate and do not extrapolate through that reset.
        q0=snap[:,int(65-FIRST),2:]
        d={'1700':np.linalg.norm((q0-a.H)*a.SCALE,axis=1)}
        for label,minutes in [('1730',-45),('1744',-31),('1745',-30),('1800',-15),
                              ('1811',-4),('before',1)]:
            d[label]=np.linalg.norm(est+(minutes/60)*vel,axis=1)
        high=aloft(x,j,met)
        for name,factor in zip(KINDS,[1.,0.,.5,-1.]):
            if name!='take' and fix!='base':continue
            step=(x[:,1]+e-est[:,1])*factor
            updated=est.copy();updated[:,1]+=step
            d['after']=np.linalg.norm(updated+vel/60,axis=1)
            t,s,accept=intercept(x,est,updated[:,1]-x[:,1])
            u=accept&good
            f=[k,j,x[u],air[u],t[u],s[u],g[u],z[u],noise[u]]
            for mode in (MODES if name=='take' else ['local','carry']):
                m=sample_model(x[u],high[u],days[u],idx[u],mode)
                p=on_descent(f,m) if m is not None else f
                y=fly(*p,'gamma','straight',layer=m,positions=True)
                extra=np.column_stack([step[u],e[u]])
                yield '_'.join([fix,name,mode]),y,f,{key:v[u] for key,v in d.items()},extra,size


def measure(y,f,d,extra,view):
    sb=y[:,:2];g=f[6]
    cell=np.floor((sb@ROT-[X_EDGES[0],Y_EDGES[0]])/2).astype(int)
    inside=((cell>=0)&(cell<view.shape[::-1])).all(1)
    cov=np.zeros(len(y));cov[inside]=view[cell[inside,1],cell[inside,0]]
    ok,light,_,bak,quiet,_=opportunities(y,None,g,cov)
    prior=ok*(1.-.9*light)*bak*quiet*(1.-cov)
    w=f[2][:,9:11]*prior[:,None]
    assert np.min(w.sum(0))>0.
    w=(w/w.sum(0)).mean(1)
    r=np.linalg.norm(y[:,41:43],axis=1)
    near=(r>=10)&(r<=30)&(y[:,8]>=r*.5)&(y[:,8]<=r*2.)
    speed=np.linalg.norm(f[2][:,2:4],axis=1)
    lead=[(abs(sb-pt)<10).all(1) for pt in TARGETS.values()]
    true=np.column_stack([extra,y[:,6],r,y[:,8],g,sb,y[:,11],y[:,13]>0])
    for key,(first,second) in CLOCKS.items():
        one=d[first];two=d[second]
        diff=one-two
        for label,unit in [('mi',MI),('nm',1.)]:
            a1=one/unit-200.;a2=two/unit-100.
            b1=np.exp(-.5*(a1/25.)**2)
            b2=np.exp(-.5*(a2/25.)**2)
            # 'cascade' passes on unknown time association as a test
            # with broader rounding. No extra hard range requirement.
            b=b1*b2
            v=np.column_stack([b,b*near,np.sqrt(np.sqrt(b)),b1,b2,
                      (abs(a1)<=50)&(abs(a2)<=50),(abs(a1)<=25)&(abs(a2)<=25)])
            w0=w[:,None]*v
            data=np.column_stack([*lead,one,two,diff,speed,diff>100*unit,diff<0.,true])
            result=np.column_stack([w0.T@data,(w0*w0).sum(0),w0.sum(0)])
            assert result.shape==(len(TESTS),len(COLS))
            yield key+'_'+label,w0,result


def run(first,count,n,small):
    folder=ROOT/f'n{n}';folder.mkdir(exist_ok=True,parents=True)
    dest=folder/f'{first}-{count}.npz'
    if dest.exists() and not small:return
    met=a.Winds();view=layers()[1]['main']
    t=time.monotonic();samples=[];total=0
    for i in range(first,first+count):
        for k in FORECASTS:
            for j in [0,1]:
                val=[];names=[];grids=[];sub=[]
                for key,y,f,d,extra,size in arrivals(k,j,i,n,met,small):
                    cell=np.floor((y[:,:2]-LO)/2).astype(int)
                    use=((cell>=0)&(cell<SHAPE)).all(1)
                    label=cell[use,0]*SHAPE[1]+cell[use,1]
                    for clocks,w,v in measure(y,f,d,extra,view):
                        prefix=key+'_'+clocks+'_'
                        names.extend(prefix+a for a in TESTS);val.append(v)
                        if '_take_' not in key:continue
                        for case in ['plain','near']:
                            h=np.bincount(label,weights=w[use,TESTS.index(case)],minlength=np.prod(SHAPE)).reshape(SHAPE)
                            grids.append(h);sub.append(prefix+case)
                            if small:
                                for index,pt in enumerate(TARGETS.values()):
                                    b,c=(pt-LO)//2
                                    assert abs(h[b-5:b+5,c-5:c+5].sum()-v[TESTS.index(case),index])<1.e-9
                if not samples:
                    labels=names;ids=sub;data=np.zeros((len(sub),*SHAPE))
                assert labels==names and ids==sub
                data+=np.stack(grids)/(count*10)
                total+=size;samples.append(np.vstack(val))
                print('delays',i,k,j,len(labels),len(ids),total,round(time.monotonic()-t,1),flush=True)
                if small:return
    tmp=dest.with_suffix('.part.npz')
    np.savez_compressed(tmp,keys=labels,ids=ids,values=np.stack(samples),cols=COLS,h=data.astype('f'),total=total)
    tmp.replace(dest)
    print('complete',dest,total,round(time.monotonic()-t,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=94)
    p.add_argument('--count',type=int,default=1)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--small',action='store_true')
    z=p.parse_args()
    run(z.first,z.count,z.n,z.small)
