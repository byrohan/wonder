"""R297 window comparison at the original and revised Howland origins."""
from pathlib import Path
import numpy as np
from sea import H,EARTH,ROT
from repeat import RUNS,FIRST
from ranking import Chart
from dependence import BASE
from released import flights
from gap import Surfaces,grid

CENTRES={'gap':(88,-12),'inner':(2,-14),'southern':(-48,-16),'east':(14,22),'outer south':(-48,-20)}
REF=np.array([360-176.617361,.807176])


def geo(sb):
    xy=np.asarray(sb)@ROT
    lon,lat,_=EARTH.fwd(np.broadcast_to(REF[0],len(xy)),np.broadcast_to(REF[1],len(xy)),
                        np.degrees(np.arctan2(*xy.T)),1852*np.linalg.norm(xy,axis=1))
    return np.c_[lon,lat]


def to_local(sb):
    xy=H+(sb@ROT)/60
    p=np.broadcast_to(REF,xy.shape)
    az,_,length=EARTH.inv(*p.T,*xy.T)
    en=np.stack([np.sin(np.radians(az)),np.cos(np.radians(az))],axis=1)*(length/1852)[:,None]
    return en@ROT.T


def compare(kind,n):
    data=[]
    for sb,t,w in flights(kind,n):
        # Only endpoints in a guard band around the rigid rectangle
        # boundaries can change membership in the second frame.
        hits=[]
        for c in CENTRES.values():
            d=np.abs(sb-c).max(1)
            a=d<10
            band=np.abs(d-10)<2
            corrected=a.copy()
            corrected[band]=(abs(to_local(sb[band])-c)<10).all(1)
            hits.extend([w[a].sum(),w[corrected].sum()])
        data.append([w.sum(),*hits])
    data=np.asarray(data)
    means=data.sum(0)
    print(kind,n,'% flat / R297 reference per window', (100*means[1:]/means[0]).reshape(-1,2).round(4).tolist())
    per=100*data[:,2::2]/data[:,0,None]
    for j in (1,2,3):
        x=per[:,0]-per[:,j]
        print('gap minus',list(CENTRES)[j],'mean pp / between-seed SD / SE / positive',
              np.round([x.mean(),x.std(ddof=1),x.std(ddof=1)/np.sqrt(n),np.sum(x>0)],4))


def summary(z):
    hist,c=grid(z.hist,2.)
    mask=np.flatnonzero((c==[88,-12]).all(1))[0]
    picks=np.array([np.flatnonzero((c==x).all(1))[0] for x in CENTRES.values()])
    for pd in [0.,.5,.9]:
        f=z.total@np.array([1.,1.-pd])
        a=(hist[:,0]+(1.-pd)*hist[:,1])
        for name,b in [('joint',a.sum(0)/f.sum()),('equal',(a/f[:,None]).mean(0))]:
            j=b.argmax()
            print(name,pd,'best',*c[j],round(100*b[j],3),'%, G I S E S2',np.round(100*b[picks],3))


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=64)
    p.add_argument('--paired',type=int)
    a=p.parse_args()
    print(*CENTRES)
    print('WGS84 centres, lon lat',geo(list(CENTRES.values())).round(6))
    if a.paired:
        from pairflight import CASES,CAST
        for kind,*_ in CASES:
            compare(kind,a.paired)
            z=Surfaces.read(CAST/f'{kind}_gap{a.paired}.npz')
            summary(z)
    else:
        compare('olive',a.count)
        z=Surfaces.read(RUNS/f'gap{a.count}.npz')
        summary(z)
