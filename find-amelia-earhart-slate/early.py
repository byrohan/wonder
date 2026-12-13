"""Bound short-lived surface encounters with drift of arbitrary changing direction."""
import numpy as np
from shapely import Point, LineString, MultiPoint, union_all
from sea import BOXES, boxes, ship, legs, SHIPS, T0


def swept(path,r,v,quad=48):
    """Hull of two disks, radius r+v*t. If v<0 truncate at first zero."""
    shapes=[]
    for t,x,y,u,X,Y in path:
        if r+v*t<0:
            continue
        if r+v*u<0:
            f=(-r/v-t)/(u-t)
            X,Y,u=x+(X-x)*f,y+(Y-y)*f,-r/v
        def disk(x,y,d):
            p=Point(x,y)
            return p.buffer(d,quad_segs=quad) if d>1e-10 else p
        shapes.append(disk(x,y,r+v*t).union(disk(X,Y,r+v*u)).convex_hull)
    return union_all(shapes)


def area(g):
    return np.array([100*g.intersection(b).area/b.area for b in boxes().values()])


def cap(path,r):
    """Minimize distance to square minus radius, divided by elapsed time."""
    squares=boxes()
    # Equivalent to testing continuous contact with a growing disk.
    import shapely
    poly=np.array(list(squares.values()),object)
    t=path[:,0]; u=path[:,3]
    def dist(z):
        e=path[:,1]+(path[:,4]-path[:,1])*z
        n=path[:,2]+(path[:,5]-path[:,2])*z
        p=shapely.points(e,n)
        return (shapely.distance(poly[:,None],p)-r)/(t+(u-t)*z)
    # Convex numerator over positive affine time is quasiconvex. Include endpoints.
    a=np.zeros((len(poly),len(t)))
    b=a+1
    edge=np.minimum(dist(a),dist(b))
    for _ in range(36):
        x=(2*a+b)/3
        y=(a+2*b)/3
        mask=dist(x)<dist(y)
        a=np.where(mask,a,x)
        b=np.where(mask,y,b)
    sp=np.minimum(edge,dist((a+b)/2))
    return np.maximum(0,np.min(sp,axis=1))


def main():
    print('Time from July 2 20:13 UTC. Columns',*BOXES)
    for k in SHIPS:
        a=legs(ship(k),hi=48,day=False)
        if len(a):
            print('nearest static rectangle distance all hours 48h',k,
                  np.round([min(b.distance(LineString([r[1:3],r[4:]])) for r in a) for b in boxes().values()],2))
    for hi in [12,24,36,48,72,96]:
        a=legs(ship('ITASCA'),hi=hi)
        print('daylight by',hi,'h min kt to 7 NM',np.round(cap(a,7),3))
        print('static %',np.round(area(swept(a,7,0)),2))
        for v in [1,2]:
            print('up to',v,'kt possible %',np.round(area(swept(a,7,v)),2))
    print('First 24 h sensitivities')
    for mode in ['jac','log28','log20','chart','evening','shore']:
        for wgs in [False,True]:
            a=legs(ship('ITASCA',wgs,mode),hi=24)
            print(mode,wgs,'min kt',np.round(cap(a,7),3),'possible 1 kt',np.round(area(swept(a,7,1)),2))
    for r in [3,7,10]:
        for day in [True,False]:
            a=legs(ship('ITASCA'),hi=24,day=day)
            print('radius',r,'day only',day,'min kt',np.round(cap(a,r),3),'possible 1 kt',np.round(area(swept(a,r,1)),2))
    for n in [24,48,192]:
        a=legs(ship('ITASCA'),hi=24)
        print(n,'quad segments possible 1 kt',area(swept(a,7,1,n)).round(5))
    for delay in [0,1,2,3]:
        a=legs(ship('ITASCA'),lo=delay,hi=24)
        a[:,[0,3]]-=delay
        print(delay,'h delay. Static, possible 1 kt, sufficient for contact under every 1 kt path')
        for v in [0,1,-1]:
            print(area(swept(a,7,v,192)).round(3))


if __name__=='__main__':
    main()
