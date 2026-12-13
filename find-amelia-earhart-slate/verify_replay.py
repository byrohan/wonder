"""Point-by-point GEOS check without the C++ encounter kernel or chart prefilter."""
import numpy as np
import shapely
from shapely.geometry import Point
from sea import flights,tiles,END,ship,SHIPS,tracks,H
from replay import records,ship_dist,flight_hits,HORIZONS,evaluate
from dusk import sky


def check(paths,delay=0.):
    z=records(delay)
    g=tiles(4).reshape(-1,2)
    n=len(HORIZONS)
    result=ship_dist(paths,g,z)
    geom=shapely.points(g)
    air=flight_hits(paths,g,delay)
    for i,p in enumerate(paths):
        for name in SHIPS:
            a=z[z[:,8]==SHIPS.index(name)]
            # Check that no gaps or overlaps were introduced when clipping.
            tm=a[:,0,None]*6+a[:,1:3]*6+delay
            tr=ship(name)
            assert np.isclose(tm[0,0],max(delay,tr[0,0]))
            assert np.isclose(tm[-1,1],min(END,tr[-1,0]))
            np.testing.assert_allclose(tm[1:,0],tm[:-1,1],atol=1e-7)
            np.testing.assert_allclose(a[:,3:5],tracks.interp(tr[:,:3],tm[:,0]),atol=1e-7)
            if i==0:
                for f in [.2,.8]:
                    ts=tm[:,0]*(1-f)+tm[:,1]*f
                    assert np.array_equal(a[:,7]%n,np.searchsorted(HORIZONS,ts-delay))
                    since=tracks.interp(tr[:,:3],ts)
                    lit=np.array([sky(H+q/60,t)>=-.833 for q,t in zip(since,ts)])
                    assert np.array_equal(lit,a[:,7]<n)
        for j in range(2*n):
            a=z[z[:,7]==j]
            t0,t1=a[:,0]+a[:,1],a[:,0]+a[:,2]
            def delta(t):
                return np.column_stack([np.interp(t,np.arange(len(p)),v) for v in p.T])
            lines=np.stack([a[:,3:5]-delta(t0),a[:,5:7]-delta(t1)],axis=1)
            ds=shapely.distance(shapely.multilinestrings(lines),geom) if len(a) else np.inf
            expected=np.minimum(ds,10)
            actual=np.sqrt(np.minimum(result[i,j//n,j%n],100))
            np.testing.assert_allclose(actual,expected,atol=2.e-5)
        test=np.zeros(len(g),bool)
        for _,(lo,hi,poly) in flights().items():
            pos=delta(np.array([((lo+hi)/2-delay)/6]))[0]
            test |= np.array([poly.covers(Point(q+pos)) for q in g])
        assert np.array_equal(test,air[i])
    print('Paths, origins, slots, h delay, checked',len(paths),len(g),n*2,delay)


if __name__=='__main__':
    p=np.random.default_rng(182).normal([-3.,.75],[3.,2.],size=(10,67,2))
    p[0]=0
    p[1]=[-6.,0]
    p[2]=[1.,-1.]
    p[:,0]=0
    for delay in [0.,1.5,3.]:
        check(p.cumsum(axis=1),delay)
