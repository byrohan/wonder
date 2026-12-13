"""Carry the Howland observations into the approach and final legs.

A station-specific alternative to the modern spatial transfer, with a
second historical question. How much fits Itasca's own early conjecture?
The conjecture is never treated as independent positional evidence.
"""
import time,argparse
from functools import lru_cache
import numpy as np
from local_check import reported,ROSE,ROT,en
from profile_run import ITASCA,centre,curve
from orbits import a,fly,LO,SHAPE,FORECASTS,opportunities,Chart
from terrain import layers,X_EDGES,Y_EDGES
from altitude import train,aloft,scenario,DIR
from radius import on_descent,initial,FIX
from sea import H
from skyreport import sweep
ROOT=DIR/'island'
SITES={'E16':(16,24),'B26':(-48,-26),'N28':(72,-28),'G':(88,-12),'W':(14,-54),
       'inside':(2,-14),'K':(52,-14),'E30':(16,30),'E40':(16,40),'E14':(14,24)}
CORE=['local','paired','replay','carry']
ALL=CORE+['mph','weak','strong','flat','narrow','broad','omit21','omit28','black','blend']
RULES=[('gamma','straight',1.),('gamma','straight',.75),('gamma','straight',.5),
       ('gamma','straight',0.),('gamma','three',1.),('gamma','wait',1.),
       ('near','straight',1.),('plan','straight',1.),('north','straight',1.),('south','straight',1.)]
TEST=['basic','close','soft','end30','noChart','nosurvey','weak','allow50','sector','pass','both','nearBoth']
MAP=['basic','close','soft','end30','noChart','nosurvey','allow50','pass']
EXTRA=['clip','early','within30','nw','annulusNW','passNW','sector','sector86','actualSearch',
       'north','west','r30','s30','b30','sLast','bLast','s','b','windS','windB','time','square','left']
COLS=[*SITES,*EXTRA]


@lru_cache(None)
def observed():
    return reported()[:10]


def sample_model(x,high,days,noise,key):
    if key=='carry':return None
    if key=='paired':return scenario(x,high,noise,'paired')
    local=observed()
    surface=ITASCA[:,1:].copy()
    if key=='weak':surface[:,1]=np.where(surface[:,1]==7.,3.,6.)
    if key=='strong':surface[:,1]=np.where(surface[:,1]==7.,10.,14.)
    power=1609.344/1852 if key=='mph' else 1.
    diff=(local[:,1]-local[:,0])*power
    if key=='flat':diff=diff*0.
    if key=='replay':
        diff=local[:,1]-ROSE[:10]
        delta=np.zeros_like(centre())
    else:
        ship=en(surface)@ROT.T
        t0=ITASCA[:,0]
        if key=='black':
            # Bring the estimated 1,000 ft wind to the noon reading.
            # The island report is hours later than the ship observations.
            from profile_check import BLACK
            ship=np.vstack([ship,en(BLACK[1])@ROT.T-diff.mean(0)@ROT.T])
            t0=np.r_[t0,23.]
        delta=curve(t0,ship)-centre()
    if key=='omit21' or key=='omit28':
        # Leave out dates that matter most for the out-of-site fit.
        diff=np.delete(diff,1 if key=='omit21' else 6,axis=0)
    residual=diff[(len(diff)*days).astype(int)]@ROT.T
    if key=='blend':
        # Reanalysis + contemporary surface estimate in equal parts.
        residual=.5*(residual+(local[:,1]-ROSE[:10])[(len(local)*days).astype(int)]@ROT.T)
        delta=delta*.5
    radius={'narrow':45.,'broad':200.}.get(key,100.)
    return np.ascontiguousarray(delta),np.ascontiguousarray(residual),radius


def assess(y,f,m,layer):
    xy=y[:,:2]
    en0=xy@ROT
    g=f[6]
    u=np.floor((en0-np.array([X_EDGES[0],Y_EDGES[0]]))/2).astype(int)
    inside=((u>=0)&(u<layer.shape[1:][::-1])).all(1)
    cov=np.zeros((len(y),layer.shape[0]))
    cov[inside]=layer[:,u[inside,1],u[inside,0]].T
    ok,light,_,bak,quiet,_=opportunities(y,None,g,np.zeros(len(y)))
    p=ok*bak*quiet*(1-.9*light)
    r=np.linalg.norm(y[:,41:43],axis=1)
    r3=y[:,8]
    annulus=(r>=10)&(r<=30)
    soft=np.exp(-.5*((r-20.)/10.)**2-.5*(np.log(np.maximum(r3,1.)/np.maximum(r,1.))/.7)**2-g/30.)
    e,n=(y[:,41:43]@ROT).T
    nw=(e<0)&(n>0)
    # The 337..090 sector is the intersection of two half planes.
    radius=np.linalg.norm(xy,axis=1)
    sector=(xy[:,1]>=0)&(en0[:,1]>=0)&(radius<=100.)
    tight=sector&(radius<=100*1609.344/1852)
    early=sector&(en0[:,0]<=en0[:,1])&(radius>=40.)
    pass_nw=nw&(r<=30.)
    end=p*(1.-cov[:,0])
    mult=np.column_stack([end,end*annulus,end*soft,end*(g<=30),p*(1.-cov[:,1]),p,
        p*(1.-cov[:,2]),p*(1.-cov[:,3]),end*sector,end*pass_nw,end*pass_nw*sector,end*nw*annulus*sector])
    w=f[2][:,9:11]
    q=mult[:,:,None]*w[:,None,:]
    # Set equal shares by chart, forecast, ship and seed first. For
    # further conditions, let stratum weights change with survival.
    den=q.sum(0)
    for test in ['close','soft','end30','sector','pass','both','nearBoth']:
        den[TEST.index(test)]=den[0]
    assert den.min()>0.
    b=(q/den).mean(2)
    counts=np.stack([(abs(xy-pt)<10.).all(1) for pt in SITES.values()],axis=1)
    wind=f[2][:,4:6]+centre()[30]
    if m is not None:wind=centre()[30]+m[0][30]+m[1]
    v=np.column_stack([counts,y[:,13]>0,g<62,r<=30,nw,annulus&nw,pass_nw,sector,tight,early,
                       xy[:,0]>0,xy[:,1]<0,r,y[:,41:43],y[:,23:25],xy,wind,g])
    vals=np.column_stack([b.T@v,(b*b).sum(0),b.sum(0)])
    assert vals.shape==(len(TEST),len(COLS))
    return b,vals


def maps(y,b,which):
    cell=np.floor((y[:,:2]-LO)/2).astype(int)
    keep=((cell>=0)&(cell<SHAPE)).all(1)
    ind=cell[keep,0]*SHAPE[1]+cell[keep,1]
    h=np.stack([np.bincount(ind,weights=b[keep,TEST.index(k)],minlength=np.prod(SHAPE)).reshape(SHAPE) for k in which])
    return h


def simulate(k,j,i,n,met,layer,small):
    rng=np.random.default_rng(1998028+i*71+j)
    out=[];grid=[];keys=[];ids=[];daily=[]
    for ix,f,size in initial(k,j,i,n,met,FIX[:1] if small else FIX):
        x=f[2];high=aloft(x,j,met)
        days=rng.random(len(x));idx=rng.integers(len(train()[1]),size=len(x))
        for mode in ALL:
            m=sample_model(x,high,days,idx,mode)
            p=on_descent(f,m) if m is not None else f
            for rid,(rule,hold,gain) in enumerate(RULES):
                if rid>0 and mode not in CORE:continue
                if rid>0 and mode=='replay' and rid not in [1,4,5,6,7]:continue
                if small and (mode not in ['carry','local'] or rid not in (0,1,5)):continue
                y=fly(*p,rule,hold,layer=m,positions=True,gain=gain)
                if small:
                    fine=fly(*p,rule,hold,layer=m,positions=True,gain=gain,fine=True)
                    use=[0,1,6,7,8,37,38,39,40,41,42]
                    err=abs(y[:,use]-fine[:,use]).max()
                    print('fine',mode,rid,err)
                    assert err<.12
                    s,b=y[:,:2].T;e,north=(y[:,:2]@ROT).T
                    angle=np.degrees(np.arctan2(e,north))%360
                    assert np.all(((angle>337)|(angle<90))==((b>0)&(north>0)))
                w,vals=assess(y,p,m,layer)
                if mode=='local' and rid==0:
                    daily.append(np.stack([np.bincount((days*10).astype(int),weights=w[:,0]*v,minlength=10)
                           for v in [np.ones(len(y))]+[(abs(y[:,:2]-pt)<10).all(1) for pt in SITES.values()]]))
                label='_'.join([FIX[ix],mode,rule,hold,str(int(gain*100))])+'_'
                keys.extend([label+t for t in TEST])
                out.append(vals)
                save=MAP if rid==0 or (mode in ['carry','local'] and rid in [1,5]) else ['basic','soft']
                h=maps(y,w,save)
                ids.extend([label+t for t in save])
                grid.append(h)
    return keys,ids,np.concatenate(out),np.concatenate(grid),np.stack(daily),size


def run(first,count,n,small):
    root=ROOT/str(n)
    root.mkdir(exist_ok=True,parents=True)
    path=root/f'{first}-{count}.npz'
    if path.exists() and not small:return
    t=time.monotonic()
    met=a.Winds()
    _,atlas=layers()
    layer=np.stack([atlas[k] for k in ['main','rest0','weak','rest50']])
    total=0;v=[];day=[];a0=None
    for i in range(first,first+count):
        for k in FORECASTS:
            for j in (0,1):
                names,subset,z,h,u,size=simulate(k,j,i,n,met,layer,small)
                total+=size
                if a0 is None:
                    labels=names;ids=subset;a0=np.zeros_like(h)
                    ix=[labels.index(s) for s in ids]
                assert labels==names and ids==subset
                for item,loc in enumerate(SITES.values()):
                    x,y=(loc-LO)//2
                    np.testing.assert_allclose(h[:,x-5:x+5,y-5:y+5].sum((1,2)),z[ix,item],atol=1.e-10)
                a0+=h/(10*count);v.append(z);day.append(u)
                print('island',i,k,j,len(labels),len(subset),total,round(time.monotonic()-t,1),flush=True)
                if small:return
    tmp=path.with_suffix('.tmp.npz')
    np.savez_compressed(tmp,h=a0.astype('f'),ids=ids,v=np.stack(v),cols=COLS,keys=labels,days=np.stack(day),total=total)
    tmp.replace(path)
    print('done',path,total,round(time.monotonic()-t,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=36)
    p.add_argument('--count',type=int,default=1)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--small',action='store_true')
    k=p.parse_args()
    run(k.first,k.count,k.n,k.small)
