"""Static versus drifting targets during Itasca's July 3 evening watch."""
from datetime import datetime,timedelta
import numpy as np
import ephem
from scipy.optimize import brentq
from shapely.geometry import Point,LineString
from sea import T0,H,BOXES,boxes,ship,tracks,legs
from early import swept,area,cap

EPOCH=datetime(1937,7,2,20,13)
START=3*24+16+11.5-T0
STOP=START+8


def sky(pos,t,body=ephem.Sun):
    o=ephem.Observer()
    o.pressure=0.
    o.date=EPOCH+timedelta(hours=float(t))
    o.lon,o.lat=np.radians(pos)
    b=body(o)
    return float(np.degrees(b.alt))


def event(p,t):
    xy=tracks.interp(p[:,:3],t)
    return H+xy/60


def clock(t):
    dt=EPOCH+timedelta(hours=float(t))
    return dt.strftime('%d %H:%M:%S')+' UTC / '+(dt-timedelta(hours=11.5)).strftime('%d %H:%M:%S')+' ship'


def interval(p,box,r):
    intervals=[]
    for row in legs(p,START,STOP,False):
        t,a,b,u,c,d=row
        def f(v):
            return box.distance(Point(a+(c-a)*v,b+(d-b)*v))-r
        # Distance to a convex set is convex, with a possible flat bottom.
        l,h=0.,1.
        for _ in range(50):
            i,j=(2*l+h)/3,(2*h+l)/3
            if f(i)<f(j):h=j
            else:l=i
        m=(l+h)/2
        if f(m)>0:continue
        x=0 if f(0)<=0 else brentq(f,0,m)
        y=1 if f(1)<=0 else brentq(f,m,1)
        intervals.append([t+x*(u-t),t+y*(u-t)])
    return None if not intervals else (intervals[0][0],intervals[-1][1])


def main():
    np.set_printoptions(precision=3,suppress=True)
    p=ship('ITASCA')
    print('Geometric Sun and Moon on reconstructed ship. Columns',*BOXES)
    for level in [0,-.833,-6,-12,-18]:
        t=brentq(lambda u:sky(event(p,u),u)-level,START,START+5)
        a=legs(p,START,t,False)
        closest=np.array([min(LineString([r[1:3],r[4:]]).distance(b) for r in a) for b in list(boxes().values())[:3]])
        print('Solar altitude',level, clock(t),'min NM to A B N this watch so far',closest)
        print('min kt for 7 NM',cap(a,7)[:3],'possible % at 1 kt',area(swept(a,7,1,192))[:3])
    for r in [3,7,10,15,20]:
        print('Radius',r)
        for name,b in list(boxes().items())[:3]:
            q=interval(p,b,r)
            if q is None:continue
            t,u=q
            print(name,clock(t),'to',clock(u),'first Sun/Moon deg',
                  np.round([sky(event(p,t),t,body) for body in (ephem.Sun,ephem.Moon)],2))
        print('static % through ship 20:00 / 24:00',
              *[area(swept(legs(p,START,end,False),r,0,192))[:3] for end in [START+4,STOP]])
    # Independent short dead reckoning: go BACK from deck p.10 20:00 fix.
    # Speed column 17.4 NM per hour for all three legs. No drift added.
    times=START+np.array([0.,5/60,2.,3+10/60,4.])
    fix=np.array([-177-13/60+360,2+5.5/60])
    xy=(fix-H)*60
    legs_nm=np.diff(times)[:,None]*17.4*tracks.unit([30,262,211,242])
    back=xy-np.cumsum(legs_nm[::-1],axis=0)[::-1]
    v=np.c_[times,np.vstack([back,xy])]
    v=np.c_[v,times+T0+(v[:,1]/60+H[0]-360)/15]
    print('20:00 deck minus reconstruction NM',xy-tracks.interp(p[:,:3],times[-1]))
    print('back DR minus reconstruction at turns NM',np.linalg.norm(back-tracks.interp(p[:,:3],times[:-1]),axis=1))
    for k,b in list(boxes().items())[:3]:
        hit=interval(v,b,7)
        print(k,'independent 7 NM before 20:00',clock(hit[0]) if hit else 'none')
    for k,b in list(boxes().items())[:3]:
        t,_=interval(p,b,10)
        print('3 NM shift allowed, 7 NM nominal',k,clock(t),round(sky(event(p,t),t),2))


if __name__=='__main__':
    main()


def east_bound():
    # Any track arriving within r must have reached at least x_ship(t) - r.
    # The ratio of an affine numerator and positive affine time is monotone
    # or constant per leg, so vertices and the added cutoff give the exact bound.
    print('Necessary mean east velocity up to encounter from release, kt. A, B, N.')
    mx=np.array([b.bounds[2] for b in list(boxes().values())[:3]])
    for level in [-.833,-6,-12,-18]:
        p=ship('ITASCA')
        t=brentq(lambda u:sky(event(p,u),u)-level,START,START+5)
        for r in [7,10]:
            vals=[]
            speeds=[]
            for mode in ['jac','log28','log20','chart','evening','shore']:
                for wgs in [False,True]:
                    a=legs(ship('ITASCA',wgs,mode),0,t,False)
                    z=a.reshape(-1,3)
                    vals.append(((z[:,1,None]-r-mx)/z[:,0,None]).min(0))
                    speeds.append(cap(a,r)[:3])
            print(level,'radius',r,'Jacobson track',vals[0],'min all',np.min(vals,0),
                  'min scalar speed all variants',np.min(speeds,0))


if __name__=='__main__':
    east_bound()
