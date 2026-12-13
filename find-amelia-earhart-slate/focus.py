"""Independent test of fixed eastern windows, including the 12 NM overlap.

The overlap and the data-poor 6 NM radius circle are chosen BEFORE this
set of seeds. They need not coincide with a peak in any one realization.
"""
import numpy as np
import argparse,time
from feedback import (MI,FIX,model,SHOT,a,FORECASTS,CASES,FIRST,errors,plan,relocate,
                      populate,sight_groups,intercept,ROT,sample_model,train,layers,
                      X_EDGES,Y_EDGES,on_descent,aloft,opportunities,fly,ROOT as PARENT)
from holdout import release,PICKS
from seareach import generate
from sight import LO,SHAPE
ROOT=PARENT.parent/'focus'
FROZEN={'E16':(16,24),'E32':(24,32),'mid':(20,28),'gap':(20,26),'E30':(16,30),
        'E12':(12,24),'B26':(-48,-26),'B22':(-48,-22),'N28':(72,-28),'G2':(88,-16),'G4':(90,-4)}
OVER=['E16','E32','mid','gap','B26','G2']
WIND=['local','paired','replay','carry']
PILOT=['open','partial75','drift','fixwind','fresh','shared','toward']
TEST=['basic','wide','center','early','late','mi','nm','near','together','noChart','noSurvey','weak']
MAP=['basic','wide','mi','near','noSurvey']
EXTRA=['common','disk','inner','northup','inE','turn','r1','r2','r3','g','clip','grid','square','left']
COLS=[*FROZEN,*EXTRA]


def prepare():
    points={**PICKS,**FROZEN}
    generate([k for k in OVER if k not in PICKS],points)


def generate_flights(k,j,i,n,met,small):
    info,snap,wind,g=populate(k,j,73409+i*100,n,met,906233+i*173)
    size=len(info);seed=30038+i*1231+j
    groups=sight_groups(size,seed+7301)
    e=errors(size,seed)['sym']
    z=plan(size,seed+601)
    rng=np.random.default_rng(seed+2978721)
    noise=np.column_stack([rng.normal(size=size),rng.choice([-1.,1.],size)])
    days=rng.random(size);idx=rng.integers(len(train()[1]),size=size)
    for fix in (FIX[:1] if small else FIX):
        q=CASES[fix]
        x,est,air,_=relocate(info,snap,wind,q,*groups['emp'],met)
        good=((snap[:,q.time-FIRST,2:]-a.H)*a.SCALE@ROT[1]<0)&(g>=0)
        t,s,accept=intercept(x,est,e)
        # The 14 five-minute inbound steps cover 18:15 through 19:25.
        u=good&(x[:,3]>0)&(t>=18.25)&(t<=18.25+14/12.)
        assert not np.any(accept&good&~u)
        high=aloft(x,j,met)
        f=[k,j,x[u],air[u],t[u],s[u],g[u],z[u],noise[u]]
        before=np.linalg.norm(est[u]-.75*x[u,2:4],axis=1)
        corrected=est[u].copy();corrected[:,1]=x[u,1]+e[u]
        after=np.linalg.norm(corrected+x[u,2:4]/60.,axis=1)
        ranges=np.column_stack([before,after])
        draws=np.zeros((u.sum(),z.shape[1]-1,2))
        rgen=np.random.default_rng(seed+657)
        draws[:,:,1]=rgen.normal(size=draws.shape[:2])*3.
        fresh=rgen.choice(SHOT,size=draws.shape[:2])*rgen.choice([-1.,1.],size=draws.shape[:2])
        for mode in WIND:
            m=sample_model(x[u],high[u],days[u],idx[u],mode)
            p=on_descent(f,m) if m is not None else f
            for how in PILOT:
                if mode in ['paired','replay'] and how not in ['open','partial75','fixwind','fresh']:continue
                if how=='partial75':
                    h=fly(*p,'gamma','straight',layer=m,positions=True,gain=.75)
                    y=h[:,:27].copy();y[:,26]=np.linalg.norm(h[:,41:43],axis=1)
                else:
                    if how=='shared':draws[:,:,0]=e[u,None]
                    else:draws[:,:,0]=fresh
                    y=model(p,m,draws,how)
                if small and how=='open':
                    h=fly(*p,'gamma','straight',layer=m,positions=True)
                    np.testing.assert_allclose(y[:,:26],h[:,:26],rtol=0,atol=1.e-7)
                yield '_'.join([fix,mode,how]),y,p,ranges,accept[u],size


def mask(sb):
    square=np.stack([(abs(sb-v)<10.).all(1) for v in FROZEN.values()],axis=1)
    core=(abs(sb-FROZEN['mid'])<6.).all(1)
    assert (core==(square[:,0]&square[:,1])).all()
    disc=(np.square(sb-FROZEN['gap']).sum(1)<=36.)
    tiny=(abs(sb-FROZEN['mid'])<5.).all(1)
    card=(abs((sb-FROZEN['mid'])@ROT)<10.).all(1)
    union=square[:,0]|square[:,1]
    return np.column_stack([square,core,disc,tiny,card,union])


def assess(y,p,r,valid,view):
    sb=y[:,:2]
    x=p[2];g=p[6]
    cell=np.floor((sb@ROT-[X_EDGES[0],Y_EDGES[0]])/2).astype(int)
    inside=((cell>=0)&(cell<view.shape[1:][::-1])).all(1)
    cov=np.zeros((len(y),3));cov[inside]=view[:,cell[inside,1],cell[inside,0]].T
    ok,light,_,bak,quiet,_=opportunities(y,None,g,cov[:,0])
    prior=ok*(1.-.9*light)*bak*quiet
    t=y[:,11]
    def weight(unit):return np.exp(-.5*(((r/unit-[200.,100.])/25.)**2).sum(1))
    near=(y[:,26]>=10)&(y[:,26]<=30)&(y[:,8]>=.5*y[:,26])&(y[:,8]<=2.*y[:,26])
    base=prior*(1.-cov[:,0])
    std=base*valid
    a=weight(MI);b=weight(1.)
    q=np.column_stack([std,base,std*(abs(t-19.)<=.1),base*(t<18.9),base*(t>=19.1),
                  std*a,std*b,std*near,std*near*(a+b)/2.,prior*valid*(1.-cov[:,1]),
                  prior*valid,prior*valid*(1.-cov[:,2])])
    w=x[:,None,9:11]*q[:,:,None]
    den=w.sum(0)
    # Earlier and later windows condition within the widened population.
    for k in ['center','mi','nm','near','together']:den[TEST.index(k)]=den[0]
    for k in ['early','late']:den[TEST.index(k)]=den[1]
    assert den.min()>0.
    weights=(w/den).mean(2)
    u=np.floor(sb-LO).astype(int)
    keep=((u>=0)&(u<SHAPE)).all(1)
    d=np.column_stack([mask(sb),t,y[:,6],y[:,26],y[:,8],g,y[:,13]>0,keep])
    vals=np.column_stack([weights.T@d,(weights*weights).sum(0),weights.sum(0)])
    assert vals.shape==(len(TEST),len(COLS))
    label=u[keep,0]*SHAPE[1]+u[keep,1]
    return weights,vals,keep,label


def run(first,count,n,small):
    folder=ROOT/f'n{n}';folder.mkdir(exist_ok=True,parents=True)
    dest=folder/f'{first}-{count}.npz'
    if dest.exists() and not small:return
    met=a.Winds();atlas=layers()[1]
    view=np.stack([atlas[k] for k in ['main','rest0','weak']])
    t=time.monotonic();samples=[];total=0;images={};ocean={}
    for i in range(first,first+count):
        for k in FORECASTS:
            for j in [0,1]:
                val=[];names=[]
                for key,y,f,r,v,size in generate_flights(k,j,i,n,met,small):
                    w,data,use,ind=assess(y,f,r,v,view)
                    names.extend(key+'_'+a for a in TEST);val.append(data)
                    fix,mode,policy=key.split('_')
                    for name in (MAP if policy=='open' else ['basic']):
                        tag=key+'_'+name
                        if tag not in images:images[tag]=np.zeros(SHAPE)
                        index=TEST.index(name)
                        h=np.bincount(ind,weights=w[use,index],minlength=np.prod(SHAPE)).reshape(SHAPE)
                        images[tag]+=h/(10*count)
                        if small:
                            for ix,pt in enumerate(FROZEN.values()):
                                s,b=pt-LO
                                assert abs(h[s-10:s+10,b-10:b+10].sum()-data[index,ix])<1.e-10
                    if policy in ['open','fixwind','fresh']:
                        for name in ['basic','near']:
                            tag=key+'_'+name
                            if tag not in ocean:ocean[tag]=np.zeros((len(OVER),10,400))
                            release(ocean[tag],y[:,:2],f[6],w[:,TEST.index(name)]/(10*count),
                                    {u:FROZEN[u] for u in OVER})
                if not samples:labels=names
                assert labels==names
                total+=size;samples.append(np.vstack(val))
                print('focus',i,k,j,len(names),len(images),len(ocean),total,round(time.monotonic()-t,1),flush=True)
                if small:return
    tmp=dest.with_suffix('.part.npz')
    np.savez_compressed(tmp,keys=labels,ids=list(images),values=np.stack(samples),cols=COLS,
          h=np.stack(list(images.values())).astype('f'),release=list(ocean),hist=np.stack(list(ocean.values())).astype('f'),
          total=total)
    tmp.replace(dest)
    print('complete',dest,total,round(time.monotonic()-t,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=112)
    p.add_argument('--count',type=int,default=1)
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--small',action='store_true')
    p.add_argument('--ocean',action='store_true')
    z=p.parse_args()
    if z.ocean:prepare()
    else:run(z.first,z.count,z.n,z.small)
