"""Simulate alternative last fixes on the same approach histories.

Keep the 11-14h estimate reset. Optionally add a running fix before
sunrise. Analyze the geometry without assuming that a star was seen.
"""
from collections import namedtuple
import numpy as np
from predawn import gradient,ROOT
from morning import a,FORECASTS,START,SHOT,CURRENT,OLD,ROT,MODE,pathpop
from arrive import fuel

# First sight, epoch of second sight (tenths of an hour after 10:30),
# intended offset along the line (NM), prior scale (NM).
Sky=namedtuple('Sky','body time goal prior')
CASES={
 'base':Sky(None,67,0,40),
 'single':Sky('single',67,0,40),
 'jupiter':Sky('Jupiter',67,0,40),
 'moon':Sky('Moon',67,0,40),
 'altair':Sky('Altair',67,0,40),
 'southstar':Sky('Achernar',67,0,40),
 'northstar':Sky('Deneb',67,0,40),
 'fomalhaut':Sky('Fomalhaut',67,0,40),
 'three':Sky('triple',67,0,40),
 'before':Sky('Achernar',60,0,40),
 'later':Sky('Achernar',70,0,40),
 'weakprior':Sky('Achernar',67,0,150),
 'weakplanet':Sky('Jupiter',67,0,150),
 'aimNorth':Sky('Achernar',67,30.,40),
 'aimSouth':Sky('Achernar',67,-30.,40),
 'noSkyNorth':Sky(None,67,30.,40),
 'noSkySouth':Sky(None,67,-30.,40),
}
FIRST=58


def approaches(k,j,seed,n,met,weather_seed=3007):
    a.H=CURRENT if not j else OLD
    direction,speed=FORECASTS[k]
    a.MODES[MODE]=(165.38,23.,direction,speed,-3.3)
    group=[a.first(5.5+.1*i,n,.1,met,seed+i,60,MODE) for i in range(19)]
    early=[np.concatenate(v) for v in zip(*group)]
    ix=np.random.default_rng(weather_seed).integers(92,size=len(early[0]))
    valid=early[2][:,:,0].sum(1)>0
    start,nav,seen,initial,change,fix,noise,old,_,_,t0=[v[valid] for v in early]
    ix=ix[valid]
    vel=initial+change
    for yr,level,v,w in a.samples():
        for path in a.PATHS.values():
            rho,eps=a.pattern(v,w,level,path)
            def extra(h):
                return np.column_stack([old[:,0]*4,4*(rho[h]*old[:,1]+eps[ix,h])-3.3])
            x=start.copy()
            est=nav.copy()
            state=[]
            for h in range(71):
                t=10.5+h/10
                if h>=FIRST:state.append(np.column_stack([x,est]))
                if h==70:break
                air,pred=a.control(est,vel,60,t,MODE)
                x=a.move(x,air+met.at(t,x)+extra(h),.1)
                est=a.move(est,air+pred,.1)
                adjust=(fix>=t)&(fix<t+.1)
                est[adjust]=x[adjust]+noise[adjust]/6
            # Keep the north component at 16:30..19:24. The east
            # component has been constant since the ship report.
            wind=np.column_stack([4*old[:,0]]+[extra(h)[:,1] for h in range(60,90)])
            yield np.column_stack([vel,initial,t0,seen[:,:,0]]),np.stack(state,axis=1),wind


def populate(k,j,seed,n,met,weather_seed=3007):
    z=list(approaches(k,j,seed,n,met,weather_seed))
    info,snap,wind=[np.concatenate(q) for q in zip(*z)]
    g=fuel(np.column_stack([np.zeros((len(info),2)),info[:,:3]]))[:,0]
    return info,snap,wind,g


def sight_groups(n,seed):
    rng=np.random.default_rng(seed)
    sym=rng.choice(SHOT,(n,3))*rng.choice([-1.,1.],(n,3))
    return {'emp':(sym,np.sqrt(np.mean(SHOT**2))),'fine':(rng.normal(size=(n,3))*5,5.)}


def position(q,snap,noise,sd):
    # Combine celestial lines with a DR estimate. For a group at an
    # earlier time advance its position by the DR displacement to the
    # second or third sight. A positive residual is toward the body.
    i=q.time-FIRST
    true=snap[:,i,:2]
    err=(snap[:,i,2:]-true)*a.SCALE
    if q.body is None:return err,np.zeros(len(err)),np.zeros(len(err))
    bodies={'single':['Venus'],'triple':['Deneb','Achernar','Venus']}.get(q.body,[q.body,'Venus'])
    xx=yy=(sd/q.prior)**2
    xy=0.
    rx,ry=err.T*xx
    total=[]
    for j,body in enumerate(bodies):
        h=i+j+1-len(bodies)
        t=10.5+(FIRST+h)/10
        vec=gradient(body,t,snap[:,h,:2])
        u,w=vec.T
        corr=err-(snap[:,h,2:]-snap[:,h,:2])*a.SCALE
        response=noise[:,j]+(vec*corr).sum(1)
        rx=rx+u*response; ry=ry+w*response
        xx=xx+u*u;xy=xy+u*w;yy=yy+w*w
        total.append(vec)
    det=xx*yy-xy*xy
    assert np.min(det)>0
    out=np.column_stack([rx*yy-xy*ry,ry*xx-xy*rx])/det[:,None]
    phi=np.zeros(len(out))
    if len(bodies)>1:
        phi=np.degrees(np.arccos(np.clip(abs((total[0]*total[-1]).sum(1)),0.,1.)))
    u,w=ROT[0]
    posterior=sd*np.sqrt((u*u*yy-2*u*w*xy+w*w*xx)/det)
    return out,phi,posterior


def relocate(info,snap,wind,q,noise,sd,met):
    off,angle,nominal=position(q,snap,noise,sd)
    x=snap[:,q.time-FIRST,:2].copy()
    pos=x+off/a.SCALE
    err0=(snap[:,q.time-FIRST,2:]-x)*a.SCALE
    # Same intentional offset whether the estimated position changed
    # or not. Only change the destination after the candidate fix.
    target=a.H+q.goal*ROT[0]/a.SCALE
    speed=info[:,0]
    forecast=np.broadcast_to(-a.MODES[MODE][3]*a.unit(a.MODES[MODE][2]),x.shape)
    command=a.steer(pos,np.broadcast_to(target,x.shape),forecast,speed)
    def extra(h):
        return np.column_stack([wind[:,0],wind[:,1+h-60]])
    edge=np.zeros(len(pos),bool)
    def real(t,place):
        clipped=np.clip(place,[155.,-10.],[190.,9.])
        edge[:]|=(place!=clipped).any(1)
        return met.at(t,clipped)
    # Hold the forecast-corrected heading until the observation.
    for h in range(q.time,78):
        t=10.5+h/10
        dt=.05 if h==77 else .1
        motion=command+real(t,x)+extra(h)
        x=a.move(x,motion,dt)
        pos=a.move(pos,command+forecast,dt)
    first=(x-a.H)*a.SCALE@ROT.T
    estimate=(pos-a.H)*a.SCALE@ROT.T
    expected=(command+forecast)@ROT.T
    residual=extra(77)@ROT.T
    vel=[]
    for h in range(14):
        t=START+(h+.5)/12
        mid=a.move(x,command+forecast,1/24)
        motion=command+real(t,mid)+extra(int((t-10.5)*10))
        vel.append(motion@ROT.T)
        x=a.move(x,motion,1/12)
    data=np.column_stack((first,expected,residual,info,*vel))
    assert data.shape[1]==39 and np.all(np.isfinite(data))
    diag=np.column_stack([err0@ROT.T,off@ROT.T,angle,nominal,edge])
    return data,estimate,command@ROT.T,diag


def intercept(data,est,e):
    speed=data[:,3]
    # Rare extreme estimates can lead to sideways or backwards
    # motion. They cannot intercept the line in this time window.
    dt=-(data[:,1]+e)/np.maximum(speed,1.e-9)
    t=START+dt
    s=est[:,0]+dt*data[:,2]
    return t,s,(speed>0)&(t>=18.7)&(t<=19.3)


if __name__=='__main__':
    met=a.Winds()
    info,snap,wind,g=populate('ENE18',0,73409,20000,met)
    groups=sight_groups(len(info),43701)
    for key,q in CASES.items():
        x,z,air,details=relocate(info,snap,wind,q,*groups['emp'],met)
        print(key,'angle / nominal SD / along error SD / b median',
              np.round([np.median(details[:,4]),np.median(details[:,5]),details[:,2].std(),
                        np.median(x[:,1])],2))
    org,minutes=pathpop(73409,'ENE18',0)
    x,*_=relocate(info,snap,wind,CASES['base'],*groups['emp'],met)
    # Older runs drop rows at the weather boundary. Match by the
    # common wind offsets, speed, epoch and sight weights, in float32.
    from collections import defaultdict,deque
    def keys(a):
        return [v.tobytes() for v in a[:,4:11].astype('f')]
    bins=defaultdict(deque)
    for i,k in enumerate(keys(x)):bins[k].append(i)
    ii=np.array([bins[k].popleft() for k in keys(org)])
    print('baseline matched',len(ii),'of',len(x))
    print('baseline change in 1815 coords p50/95/99,max',
          np.round(np.percentile(np.linalg.norm(x[ii,:2]-org[:,:2],axis=1),[50,95,99,100]),5))
    np.testing.assert_array_equal(g[ii],minutes[:,0])
