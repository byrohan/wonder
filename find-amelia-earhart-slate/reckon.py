"""Vary the use of a Sun sight, the early range clocks and fuel jointly.

Inspect whether the two 'about' calls can constrain an update to the
estimated position. Do not treat the range reports as actual positions.
"""
import numpy as np
import argparse,time
from holdout import release,PICKS
from seareach import generate
from island_run import sample_model,DIR,aloft,on_descent,train,fly,opportunities,ROT,layers,X_EDGES,Y_EDGES
from course_run import a,CASES,plan,populate,sight_groups,errors,relocate,intercept,FORECASTS
from starlines import FIRST
from orbits import LO,SHAPE
from arrive import fuel

ROOT=DIR/'reckon'
EXTRA={'E16':(16,24),'E12':(12,24),'EastMid':(6,22),'EastLow':(0,20),'E30':(16,30),
       'West':(14,-54),'G2':(86,-20),'EastSouth':(-10,22)}
AREAS={**{k:PICKS[k] for k in ['B26','N28','G','east']},**EXTRA}
FIXES=['base','jupiter','southstar']
WIND=['local','carry','paired']
BURN=['nom','more','less']
UPDATES={'take':1.,'half':.5,'skip':0.,'reverse':-1.,'double':2.,'fine':1.,'signed':1.}
TESTS=['basic','stat','naut','late','early','before','loose','precise','close','both','joint','soon','relaxed']
SAVE=['basic','stat','both','joint','soon']
COLS=[*AREAS,'r1745','r1816','change','absolute','eastUpdate','r1930','r2013','g','early','fifteen','clip',
      'turn','s','b','b1930','b2013','sdot','quiet','parent','square','mass']


def cases(k,j,i,n,met,small):
    info,snap,wind,_=populate(k,j,73409+i*100,n,met,906233+i*173)
    total=len(info)
    raw=info[:,3:5].sum(0)
    g=fuel(np.column_stack([np.zeros((total,2)),info[:,:3]]))
    seed=30038+i*1231+j
    groups=sight_groups(total,seed+7301)
    sight=errors(total,seed)
    legs=plan(total,seed+601)
    rng=np.random.default_rng(seed+2978721)
    noise=np.column_stack([rng.normal(size=total),rng.choice([-1.,1.],total)])
    dates=rng.random(total)
    profile=rng.integers(len(train()[1]),size=total)
    for fix in (FIXES[:1] if small else FIXES):
        q=CASES[fix]
        x,est,air,_=relocate(info,snap,wind,q,*groups['emp'],met)
        ok=((snap[:,q.time-FIRST,2:]-a.H)*a.SCALE@ROT[1]<0)
        high=aloft(x,j,met)
        for name,scale in UPDATES.items():
            if small and name not in ['take','reverse']:continue
            e=sight['observed' if name=='signed' else 'fine' if name=='fine' else 'sym']
            offset=(x[:,1]+e-est[:,1])*scale
            # A signed intercept advances the navigator's cross-line
            # estimate only. No displacement of the actual aircraft.
            corrected=est.copy();corrected[:,1]+=offset
            t,s,keep=intercept(x,est,corrected[:,1]-x[:,1])
            if name=='take':
                t0,s0,ok0=intercept(x,est,e)
                np.testing.assert_allclose(t[keep],t0[keep])
                np.testing.assert_allclose(s[keep],s0[keep])
                assert np.array_equal(keep,ok0)
            prev=np.linalg.norm(est-.5*x[:,2:4],axis=1)
            first=np.linalg.norm(est-.75*x[:,2:4],axis=1)
            second=np.linalg.norm(corrected+x[:,2:4]/60,axis=1)
            pre=np.linalg.norm(est+x[:,2:4]/60,axis=1)
            rngs=np.stack([prev,second,first,pre,offset],axis=1)
            for bi,burn in enumerate(BURN):
                if bi>0 and name not in ('take','skip','reverse'):continue
                u=ok&keep&(g[:,bi]>=0.)
                if not np.any(u):raise RuntimeError('no admissible rows')
                f=[k,j,x[u],air[u],t[u],s[u],g[u,bi],legs[u],noise[u]]
                for mode in WIND:
                    if name not in ['take','skip','reverse'] and mode!='local':continue
                    if bi>0 and mode=='paired':continue
                    m=sample_model(x[u],high[u],dates[u],profile[u],mode)
                    p=on_descent(f,m) if m is not None else f
                    y=fly(*p,'gamma','straight',layer=m,positions=True)
                    yield '_'.join([fix,name,burn,mode]),y,f,rngs[u],raw,total


def measure(y,f,r,raw,pd):
    before,after,early,pre,offset=r.T
    g=f[6]
    w=f[2][:,9:11]/raw
    sb=y[:,:2]
    u=np.floor((sb@ROT-[X_EDGES[0],Y_EDGES[0]])/2).astype(int)
    inside=((u>=0)&(u<pd.shape[::-1])).all(1)
    cov=np.zeros(len(y));cov[inside]=pd[u[inside,1],u[inside,0]]
    ok,light,_,bak,quiet,_=opportunities(y,None,g,cov)
    base=ok*(1-.9*light)*bak*(1.-cov)*quiet
    main=w*base[:,None]
    parent=main.sum(0)
    assert parent.min()>0
    normal=(main/parent).mean(1)
    def likelihood(d1=before,d2=after,sd=25.,unit=1609.344/1852):
        return np.exp(-.5*(((d1/unit-200)/sd)**2+((d2/unit-100)/sd)**2))
    r30=np.linalg.norm(y[:,41:43],axis=1)
    r3=y[:,8]
    near=(r30>=10)&(r30<=30)
    similar=(r3>=r30*.5)&(r3<=2.*r30)
    soft=np.exp(-.5*((r30-20.)/10.)**2-.5*(np.log(np.maximum(r3,1.)/np.maximum(r30,1.))/.7)**2)
    l=likelihood()
    mult=np.column_stack([np.ones(len(w)),l,likelihood(unit=1.),likelihood(d2=np.linalg.norm(
              np.column_stack([f[5]+(18.25-f[4])*f[2][:,2],-f[2][:,3]*(f[4]-18.25)]),axis=1)),
              likelihood(d1=early),likelihood(d2=pre),likelihood(sd=50),likelihood(sd=12.5),
              near,near&similar,l*soft,l*soft*np.exp(-g/30),soft])
    v=normal[:,None]*mult
    assert len(TESTS)==v.shape[1]
    points=[(abs(sb-pos)<10.).all(1) for pos in AREAS.values()]
    z=np.column_stack([*points,before,after,offset,abs(offset),offset>0,r30,r3,g,g<62,g<=15,y[:,13]>0,
           f[4],sb,y[:,42],y[:,24],y[:,25],quiet])
    diag=np.column_stack([v.T@z,np.full(len(TESTS),parent.mean()),(v*v).sum(0),v.sum(0)])
    assert diag.shape==(len(TESTS),len(COLS))
    return v,diag


def one(k,j,i,n,met,pd,small):
    labels=[];grids=[];release_ids=[];records=[];maps=[];hist=[]
    for key,y,f,r,raw,size in cases(k,j,i,n,met,small):
        v,d=measure(y,f,r,raw,pd)
        records.append(d)
        labels.extend(key+'_'+q for q in TESTS)
        sb=y[:,:2]
        cell=np.floor((sb-LO)/2).astype(int)
        use=((cell>=0)&(cell<SHAPE)).all(1)
        ids=cell[use,0]*SHAPE[1]+cell[use,1]
        fix,upd,burn,mode=key.split('_')
        for name in SAVE:
            col=TESTS.index(name)
            m=np.bincount(ids,weights=v[use,col],minlength=np.prod(SHAPE)).reshape(SHAPE)
            maps.append(m);grids.append(key+'_'+name)
            for ix,pt in enumerate(AREAS.values()):
                x,b=(pt-LO)//2
                assert abs(d[col,ix]-m[x-5:x+5,b-5:b+5].sum())<1.e-9
            if upd=='take' and (burn=='nom' or mode=='local') and name in ['basic','both','soon']:
                hist0=np.zeros((len(AREAS),10,400))
                release(hist0,sb,f[6],v[:,col],AREAS)
                np.testing.assert_allclose(hist0.sum((1,2)),d[col,:len(AREAS)],atol=1.e-9)
                hist.append(hist0);release_ids.append(key+'_'+name)
    return labels,grids,release_ids,np.vstack(records),np.stack(maps),np.stack(hist),size


def run(first,count,n,small):
    folder=ROOT/f'n{n}'
    folder.mkdir(exist_ok=True,parents=True)
    target=folder/f'{first}-{count}.npz'
    if target.exists() and not small:return
    start=time.monotonic()
    pd=layers()[1]['main']
    met=a.Winds()
    table=[];total=0
    for i in range(first,first+count):
        for k in FORECASTS:
            for j in (0,1):
                a1,a2,a3,v,b,h,size=one(k,j,i,n,met,pd,small)
                if not table:
                    labels=a1;grids=a2;names=a3
                    data=np.zeros_like(b);hist=np.zeros_like(h)
                assert labels==a1 and grids==a2 and names==a3
                total+=size
                data+=b/(10*count);hist+=h/(10*count);table.append(v)
                print('reckon',i,k,j,len(v),len(b),len(h),total,round(time.monotonic()-start,1),flush=True)
                if small:return
    tmp=target.with_suffix('.part.npz')
    np.savez_compressed(tmp,labels=labels,grids=grids,release=names,cols=COLS,v=np.stack(table),
              h=data.astype('f'),hist=hist.astype('f'),total=total)
    tmp.replace(target)
    print('complete',target,total,round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=60)
    p.add_argument('--count',type=int,default=1)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--ocean',action='store_true')
    p.add_argument('--small',action='store_true')
    z=p.parse_args()
    if z.ocean:generate(EXTRA,{**PICKS,**EXTRA})
    else:run(z.first,z.count,z.n,z.small)
