"""Test a close 19:30 reception and short time remaining after 20:13.

All ranges in this file are assumptions. We have no signal calibration.
Keep the pilot's forecast fixed while changing the atmospheric model.
"""
import argparse,time
import numpy as np
from altitude import train,scenario,aloft,DIR
from holdout import initial
from orbits import fly,ROT,LO,SHAPE,Chart,a,CURRENT,OLD,FORECASTS,opportunities
from profile_run import TIMES
from skyreport import sweep

DEST=DIR/'radius'
FIX=['base','jupiter','southstar']
TURN=[('gamma','straight'),('gamma','three'),('gamma','wait'),('near','straight'),('plan','straight')]
WIND=['old','paired','descent']
BOX={'E':(16,24),'B':(-48,-26),'N':(72,-28),'G':(88,-12),'west':(14,-54),
     'inner':(2,-14),'east':(14,22),'E26':(16,26)}
FIELDS=[*BOX,'r1','r2','r30','r3','minutes','s30','b30','sLast','bLast','early','short',
        'annulus','westEnd','northEnd','s','b','clip','square','left']
# Range sensitivity at 19:30, last call and conditioning on short survival.
TEST=['basic','close','ring','outer','inner','shift','at28','like','final45','fuel15','fuel30',
      'close15','ring15','ring30','both','joint','joint45','noMap','noQuiet','soft','softFree']
SAVE=['basic','close','ring','fuel15','ring15','both','joint','soft','softFree']


def on_descent(f,m):
    # Add the low-altitude correction to each inbound precomputed velocity
    # at the midpoint of the time used. Leave forecast, sights, clock alone.
    # Freeze the baseline pressure field at its original sampling points.
    out=list(f)
    x=f[2].copy();out[2]=x
    ctr=(OLD-CURRENT)*60@ROT.T*f[1]
    place=x[:,:2]+ctr
    curve,noise,radius=m
    last=f[4]
    if radius==0:return out
    for i in range(14):
        start=18.25+i/12.
        dt=np.clip(last-start,0.,1/12.)
        mid=start+.5*dt
        low=np.clip((mid-18.5)/.7,0.,1.)
        if dt.max()<=0:break
        v=x[:,11+2*i:13+2*i]
        def add(p):
            k=low*np.exp(-.5*(p*p).sum(1)/radius**2)
            d=np.column_stack([np.interp(mid,TIMES,w) for w in curve.T])
            return k[:,None]*(d+noise-x[:,4:6])
        v+=add(place+.5*dt[:,None]*(v+add(place)))
        place+=dt[:,None]*v
    return out


def weight(y,f,chart):
    g=f[6]
    xy=y[:,:2]
    gray=chart.mask(*(xy@ROT).T)
    ok,light,_,bak,quiet,unseen=opportunities(y,None,g,gray)
    r1,r2,r3=y[:,6:9].T
    np.testing.assert_allclose(np.linalg.norm(y[:,37:39],axis=1),r1,atol=1.e-8)
    np.testing.assert_allclose(np.linalg.norm(y[:,39:41],axis=1),r2,atol=1.e-8)
    r=np.linalg.norm(y[:,41:43],axis=1)
    assert np.abs(r2-r).max()<10
    prior=bak*(1.-.9*light)*ok
    main=prior*quiet*unseen
    a0=(r>=10)&(r<=30)
    a1=(r>=15)&(r<=35)
    short=g<=15
    similar=(r3>=.5*r)&(r3<=2*r)
    both=a0&similar
    joint=both&short
    soft=np.exp(-.5*((r-20.)/10.)**2-.5*(np.log(np.maximum(r3,1.)/np.maximum(r,1.))/.7)**2-g/30.)
    base=np.stack([np.ones(len(g)),r<=30,a0,(r>=20)&(r<=40),(r>=5)&(r<=20),a1,
           (r2>=10)&(r2<=30),similar,r3<=45,short,g<=30,(r<=30)&short,
           a0&short,a0&(g<=30),both,joint,a0&short&(r3<=45)],axis=1)
    w=np.column_stack([main[:,None]*base,prior*quiet*joint,prior*unseen*joint,main*soft,prior*quiet*soft])
    assert w.shape[1]==len(TEST)
    u=w[:,:,None]*f[2][:,None,9:11]
    # Give original scenarios equal weight BEFORE applying extra tests.
    # Some stringent intersections have no support in a particular draw.
    # Renormalize only after pooling. Match the parent prior for each rule.
    den=np.broadcast_to(u[:,0].sum(0),u.shape[1:]).copy()
    for name,parent in [('noMap',prior*quiet),('noQuiet',prior*unseen),('softFree',prior*quiet)]:
        den[TEST.index(name)]=parent@f[2][:,9:11]
    assert den.min()>0
    u/=den
    p=u.mean(2)
    boxes=np.stack([(abs(xy-pt)<10.).all(1) for pt in BOX.values()],axis=1)
    values=np.column_stack([boxes,r1,r2,r,r3,g,y[:,41:43],y[:,23:25],g<62,short,a0,xy[:,1]<0,
                            xy[:,0]>0,xy,y[:,13]>0])
    diag=np.column_stack([p.T@values,(p*p).sum(0),p.sum(0)])
    assert diag.shape==(len(TEST),len(FIELDS))
    cell=np.floor((xy-LO)/2).astype(int)
    use=((cell>=0)&(cell<SHAPE)).all(1)
    label=cell[use,0]*SHAPE[1]+cell[use,1]
    h=np.stack([np.bincount(label,weights=p[use,i],minlength=np.prod(SHAPE)).reshape(SHAPE) for i in range(len(TEST))])
    for i,pt in enumerate(BOX.values()):
        s,b=(pt-LO)//2
        np.testing.assert_allclose(h[:,s-5:s+5,b-5:b+5].sum((1,2)),diag[:,i],atol=1.e-9)
    return h,diag


def sample(k,j,i,n,met,chart,small):
    rng=np.random.default_rng(775519+i*29+j)
    names=[];h=[];data=[]
    for ix,f,size in initial(k,j,i,n,met,FIX[:1] if small else FIX):
        x=f[2]
        idx=rng.integers(len(train()[1]),size=len(x))
        m=scenario(x,aloft(x,j,met),idx,'paired')
        desc=on_descent(f,m)
        for mode in WIND:
            layer=None if mode=='old' else m
            p=desc if mode=='descent' else f
            for rule,hold in TURN:
                if mode=='paired' and (rule,hold)!=TURN[0]:continue
                y=fly(*p,rule,hold,layer=layer,positions=True)
                if small:
                    base=fly(*p,rule,hold,layer=layer)
                    fine=fly(*p,rule,hold,fine=True,layer=layer,positions=True)
                    np.testing.assert_allclose(y[:,:37],base,atol=1.e-7,rtol=0.)
                    delta=abs(y[:,[0,1,6,7,8,*range(37,43)]]-fine[:,[0,1,6,7,8,*range(37,43)]]).max()
                    assert delta<.1
                    print('refined',mode,rule,hold,delta,flush=True)
                g,d=weight(y,p,chart)
                h.append(g);data.append(d)
                names.extend(['_'.join([FIX[ix],mode,rule,hold,q]) for q in TEST])
    return names,np.concatenate(h),np.concatenate(data),size


def run(first,count,n,small=False):
    met=a.Winds();chart=Chart()
    folder=DEST/f'n{n}-{int(small)}';folder.mkdir(exist_ok=True,parents=True)
    start=time.monotonic()
    path=folder/f'{first}-{count}.npz'
    if path.exists():return
    v=[];total=0;maps=forecast=None
    for i in range(first,first+count):
        parts=[]
        for k0,k in enumerate(FORECASTS):
            for j in [0,1]:
                names,h,u,size=sample(k,j,i,n,met,chart,small)
                total+=size
                if maps is None:
                    keys=names
                    ix=[r for r,s in enumerate(names) if s.split('_')[-1] in SAVE and '_gamma_straight_' in s]
                    maps=np.zeros_like(h)
                    forecast=np.zeros((len(FORECASTS),len(ix),*SHAPE))
                assert keys==names
                maps+=h/(10*count);forecast[k0]+=h[ix]/(2*count)
                parts.append(u)
                print('radius',i,k,j,len(names),'minLeft',round(u[:,-1].min(),5),total,round(time.monotonic()-start,1),flush=True)
                if small:break
            if small:break
        v.append(np.stack(parts))
    if small:return
    np.testing.assert_allclose(maps[ix],forecast.mean(0),atol=1.e-10)
    tmp=path.with_suffix('.part.npz')
    np.savez_compressed(tmp,keys=keys,h=maps.astype('f'),subset=ix,forecast=forecast.astype('f'),
         cols=FIELDS,v=np.stack(v),total=total)
    tmp.replace(path)
    print('saved',path,total,round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=20000)
    p.add_argument('--small',action='store_true')
    p.add_argument('--first',type=int,default=24)
    p.add_argument('--count',type=int,default=1)
    z=p.parse_args()
    run(z.first,z.count,z.n,z.small)
