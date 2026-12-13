"""Follow the highest minimum-contrast pair back to raw port traces.

SJ0901 research only, MGDS 14326, 10B. See OPPOSITE.md for references.
No navigational use. Coordinates are registration proxies.
"""
from pathlib import Path
import argparse,time
import numpy as np
import cv2
from project import FILES,ROOT,Line,cart,contrast,maps,corr,S,R,J,inventory
from raw import UTM

SPOTS=[(318985,1671,4206),(318983,2262,21563)]
ORDER=[355606,355625,355626,355147,355148,355160,355161]


def register(path='twins.sha256'):
    for row in Path(path).read_text().splitlines():
        if not row.split()[0].isnumeric():continue
        uid,name,size,digest=row.split()
        FILES[int(uid)]=(Path(name).name.split('.')[0],digest,None,None)


def line(uid):
    new=not (ROOT/f'{uid}.tar').exists()
    a=Line(uid,channel=0)
    if new:time.sleep(50)
    return a


def concatenate(uids):
    a=line(uids[0])
    for uid in uids[1:]:
        b=line(uid)
        assert a.ping[-1]+1==b.ping[0] and 0.<b.t[0]-a.t[-1]<2.
        for name,value in vars(a).items():
            if isinstance(value,np.ndarray) and value.ndim:
                setattr(a,name,np.concatenate([value,getattr(b,name)]))
    a.uid=tuple(uids)
    return a


def patch(spot):
    uid,r,c=spot
    centre=inventory()[uid].locate(r,c)
    return centre,next(x for x in maps(centre) if x[0]==uid)


def fit(x,view,speed=1500,sd=4,hole=75):
    centre,(uid,t,keep)=view
    u,m,xy,beam,height=cart(x,centre,speed,sd)
    z,ok=contrast(u,m)
    r,c=np.mgrid[-R:R+1,-R:R+1]
    mask=keep[S-R:S+R+1,S-R:S+R+1]&(np.hypot(r,c)>=hole)
    peaks=[]
    for use in [mask,mask&(c<-20),mask&(c>20)]:
        peaks.append(corr(-z,ok,t,use))
    all_,l,r=peaks
    def ix(a):return np.unravel_index(a.argmax(),a.shape)
    i,j=ix(all_)
    solution=(int(i-J),int(j-J))
    score=np.array([all_[i,j],r[ix(l)],l[ix(r)]])
    return score,solution,(xy,beam,height)


def locate(x,speed,sol,geom):
    xy,beam,h=geom
    q=sol[1]-1j*sol[0]
    rel=(q-xy)*np.conj(beam)
    step=x.interval[0]*speed/2.
    rows=np.flatnonzero((abs(rel.imag)<20)&(rel.real>0))
    assert len(rows)>0
    k=int(np.hypot(np.median(rel[rows].real),np.median(h[rows]))/step)
    col=np.arange(max(k-650,0),min(k+651,x.a.shape[1]))
    dz=np.sqrt(np.maximum(0,(step*col)**2-h[rows,None]**2))
    pos=xy[rows,None]+beam[rows,None]*dz
    amp=cv2.blur(x.a,(17,3))[np.ix_(rows,col)]
    dist=abs(q-pos)
    if np.min(dist)>12:return None
    i,j=np.unravel_index(np.where(dist<=12,amp,-1.).argmax(),amp.shape)
    p,s=rows[i],col[j]
    ref=x.a[max(0,p-32):p+33,s-350:s+351]
    return int(x.ping[p]),int(s),float(dist[i,j]),float(20*np.log10(amp[i,j]/np.median(ref))),p


def match(views,ids,details=False):
    for uid in ids:
        x=concatenate(uid) if isinstance(uid,tuple) else line(uid)
        print('source',uid,'pings',x.ping[[0,-1]],'t',x.t[[0,-1]],flush=True)
        for v in views:
            score,d,geom=fit(x,v)
            print('fit',uid,v[1][0],'r rTest lTest',score.round(3),'shift',d)
            if score.min()<.15:continue
            for gap in ([60,75,90] if details else [75]):
                for speed,sd in ([(1500,4),(1538,4),(1500,8)] if details else [(1500,4)]):
                    co,sol,g=fit(x,v,speed,sd,gap)
                    result=locate(x,speed,sol,g)
                    if result is None:continue
                    ping,col,off,db,p=result
                    print('peak',uid,v[1][0],gap,speed,sd,co.round(3),sol,ping,col,
                          np.round([off,db,x.t[p],x.alt[p],x.heading[p]],3))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--research',required=True,action='store_true')
    p.add_argument('--ids',nargs='+',type=int,default=ORDER)
    p.add_argument('--details',action='store_true')
    k=p.parse_args()
    register()
    views=[patch(v) for v in SPOTS]
    for v in views:print(v[1][0],v[0],UTM.transform(*v[0],direction='INVERSE'))
    match(views,k.ids,k.details)
    for ids in [(355625,355626),(355147,355148),(355160,355161)]:
        if set(ids)<=set(k.ids):match(views,[ids],k.details)
