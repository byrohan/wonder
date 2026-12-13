"""Separate the location at the final call from the location at exhaustion.

An exact replay at the call or a uniformly chosen delay is a sensitivity
test. The speed-linked model is retained alongside those alternatives.
"""
import argparse,time
import numpy as np
from ladder import (FORECASTS,CASES,FIRST,errors,plan,relocate,populate,sight_groups,intercept,
    ROT,sample_model,train,layers,X_EDGES,Y_EDGES,on_descent,aloft,opportunities,
    LO,SHAPE,MODES,DIR,a,ladder,mask,FROZEN)
from orbits import fly
from arrive import fuel
from ranking import Chart

ROOT=DIR/'endtime'
TIMES=['call','soon','half','later','linked','high']
ROUTES=['open','hold','east8','west8','east16','west16']
TEST=['basic','near','radio','clear','exclude','raw','wider','close','early','burnLimit','west']
MAP=['basic','radio','exclude']
COLUMNS=[*FROZEN,'common','disk','inner','northup','inE','s','b','s2013','b2013','r1912','r1930','r2013',
         'west10','east10','lastRun','g','nominal','high','excess','fastOK','clip','nearest','north',
         'atCallDistance','gray','square','left']


def paths(k,j,i,n,met,small):
    info,snap,wind,g=populate(k,j,73409+i*100,n,met,906233+i*173)
    size=len(info);seed=30038+i*1231+j
    groups=sight_groups(size,seed+7301)
    e=errors(size,seed)['sym']
    z=plan(size,seed+601)
    rng=np.random.default_rng(seed+2978721)
    noise=np.column_stack([rng.normal(size=size),rng.choice([-1.,1.],size)])
    days=rng.random(size);idx=rng.integers(len(train()[1]),size=size)
    extent=rng.uniform(20.,50.,size)
    q=CASES['base']
    x,est,air,_=relocate(info,snap,wind,q,*groups['emp'],met)
    good=((snap[:,q.time-FIRST,2:]-a.H)*a.SCALE@ROT[1]<0)&(g>=0)
    t,s,accept=intercept(x,est,e)
    high=aloft(x,j,met)
    u=good&accept
    f=[k,j,x[u],air[u],t[u],s[u],g[u],z[u],noise[u]]
    rates=fuel(np.c_[np.zeros((u.sum(),2)),info[u,:3]])
    assert np.array_equal(rates[:,0],g[u]) and np.all(rates[:,1]<=rates[:,0])
    nom,fast=rates[:,:2].T
    clock=rng.random(len(nom))
    delays=[0.*clock,clock*15,15.+30*clock,45.+45*clock,nom,np.maximum(fast,0.)]
    cmd=np.empty((u.sum(),5))
    cmd[:,0]=np.where(s[u]>=0,-1.,1.)
    cmd[:,1]=extent[u]
    cmd[:,3:]=0.
    for mode in MODES:
        m=sample_model(x[u],high[u],days[u],idx[u],mode)
        p=on_descent(f,m) if m is not None else f.copy()
        for name in ROUTES:
            saved=None
            for tag,delay in zip(TIMES,delays):
                p[6]=delay
                if name in ['open','hold']:
                    y=fly(*p,'gamma','straight' if name=='open' else 'wait',layer=m,positions=True)
                    point=y[:,41:43]
                    run=y[:,34]==0
                else:
                    cmd[:,2]=int(name[4:])*(1 if name.startswith('east') else -1)
                    y=ladder(p,m,cmd)
                    point=y[:,27:29]
                    run=y[:,29]==1
                # All histories for a given rule must agree up to the call.
                # Midpoint weather integration can depend slightly on the last step.
                check=np.c_[y[:,23:25],point,y[:,6:9]]
                if saved is None:
                    saved=check
                    np.testing.assert_allclose(y[:,:2],y[:,23:25],rtol=0.,atol=1.e-8)
                change=np.linalg.norm(check-saved,axis=1)
                if change.max()>.1:raise ValueError((name,tag,change.max()))
                if small:print(mode,name,tag,'max drift through call',change.max(),flush=True)
                yield '_'.join([mode,name,tag]),y,p,point,run,nom,fast,tag,size


def assess(y,p,pt,run,nom,fast,tag,view,chart):
    sb=y[:,:2];g=p[6]
    x=p[2]
    gray=chart.mask(*(sb@ROT).T)
    cell=np.floor((sb@ROT-[X_EDGES[0],Y_EDGES[0]])/2).astype(int)
    inside=((cell>=0)&(cell<view.shape[::-1])).all(1)
    cov=np.zeros(len(y));cov[inside]=view[cell[inside,1],cell[inside,0]]
    ok,light,_,bak,quiet,_=opportunities(y,None,g,cov)
    no=ok*quiet*(1.-.9*light)*bak
    clear=ok*quiet*(y[:,2]>=10.)*(y[:,4]>=10.)
    base=no*(1.-cov)
    r=np.linalg.norm(pt,axis=1)
    near=(r>=10)&(r<=30)&(y[:,8]>=.5*r)&(y[:,8]<=2.*r)
    radio=near&run
    wide=(r>=8)&(r<=45)&(y[:,8]>=r/3)&(y[:,8]<=3*r)&run
    shift=(y[:,23:25]-pt)@ROT[:,0]
    west=shift < -10.
    east=shift > 10.
    # Exclusion test takes printed gray literally. 'raw' keeps the late range
    # and direction conditions but omits any survey adjustment.
    cols=np.column_stack([base,base*near,base*radio,clear*radio*(1.-cov),clear*radio*(1.-gray),
         no*radio,base*wide,base*radio*(y[:,8]<=30.),base*radio*(nom<=15),
         base*radio*(fast<0),base*radio*west])
    w=x[:,None,9:11]*cols[:,:,None]
    # Keep the unfixed group denominator so changes in survival are visible.
    den=(x[:,9:11]*ok[:,None]).sum(0)
    assert den.min()>0.
    if tag=='high':w*= (fast>=0)[:,None,None]
    weights=(w/den).mean(2)
    u=np.floor((sb-LO)/2).astype(int)
    keep=((u>=0)&(u<SHAPE)).all(1)
    d=np.column_stack([mask(sb),sb,y[:,23:25],y[:,6],r,y[:,8],west,east,run,g,nom,fast,
        g>nom,fast>=0,y[:,13]>0,y[:,2],y[:,25]>0,np.linalg.norm(sb-y[:,23:25],axis=1),gray])
    vals=np.column_stack([weights.T@d,(weights*weights).sum(0),weights.sum(0)])
    assert vals.shape==(len(TEST),len(COLUMNS))
    label=u[keep,0]*SHAPE[1]+u[keep,1]
    return weights,vals,keep,label


def run(first,count,n,small):
    folder=ROOT/f'n{n}';folder.mkdir(exist_ok=True,parents=True)
    dest=folder/f'{first}-{count}.npz'
    if dest.exists() and not small:return
    met=a.Winds();view=layers()[1]['main'];chart=Chart()
    t=time.monotonic();samples=[];total=0;images={}
    for i in range(first,first+count):
        for k in FORECASTS:
            for j in [0,1]:
                val=[];names=[]
                for key,y,f,pt,run,nom,fast,tag,size in paths(k,j,i,n,met,small):
                    w,data,use,ind=assess(y,f,pt,run,nom,fast,tag,view,chart)
                    names.extend(key+'_'+a for a in TEST);val.append(data)
                    for name in MAP:
                        label=key+'_'+name
                        if label not in images:images[label]=np.zeros(SHAPE)
                        index=TEST.index(name)
                        h=np.bincount(ind,weights=w[use,index],minlength=np.prod(SHAPE)).reshape(SHAPE)
                        images[label]+=h/(10*count)
                        if small:
                            for ix,ref in enumerate(FROZEN.values()):
                                a0,b0=(ref-LO)//2
                                assert abs(h[a0-5:a0+5,b0-5:b0+5].sum()-data[index,ix])<1.e-10
                if not samples:labels=names
                assert labels==names
                total+=size;samples.append(np.vstack(val))
                print('endtime',i,k,j,len(names),len(images),total,round(time.monotonic()-t,1),flush=True)
                if small:return
    tmp=dest.with_suffix('.part.npz')
    np.savez_compressed(tmp,keys=labels,ids=list(images),values=np.stack(samples),cols=COLUMNS,
          h=np.stack(list(images.values())).astype('f'),total=total)
    tmp.replace(dest)
    print('complete',dest,total,round(time.monotonic()-t,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=144)
    p.add_argument('--count',type=int,default=1)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--small',action='store_true')
    z=p.parse_args()
    run(z.first,z.count,z.n,z.small)
