"""Insert one unknown July 8 point in the anonymous July 7–9 route.

Test whether the R267 speed and bearing restrictions allow the first
leg of that route to approach either island closely. Grid in course
and speed rather than north and east, with WGS84 positions throughout.
"""
from ships import slab,inv,G,M,EARTH,closest
import numpy as np


def mesh(step,turns=(5.,10.,15.,20.,30.,40.,60.)):
    a,c,d=slab(12)[[2691,7484,9202],:2]
    distance,course=inv(a,c)
    v3,h3=inv(c,d)
    v3/=24
    # Angle bisector between leg I and II is not necessarily the
    # bearing of the direct geodesic. Scan beyond the largest turn.
    v1=np.arange(6,18+step/4,step/2)
    h1=course+np.arange(-70,70+step/2,step)
    h,v=np.broadcast_arrays(h1[:,None],v1[None])
    lon,lat,_=EARTH.fwd(np.full_like(v,a[1]),np.full_like(v,a[0]),h,24*1852*v)
    b=np.stack([lat,lon%360],axis=2)
    v2,h2=inv(b,c)
    v2/=24
    dv=np.maximum(abs(v-v2),abs(v2-v3))
    dh=np.maximum(abs((h2-h+180)%360-180),abs((h2-h3+180)%360-180))
    ok=(v2>=6)&(v2<=18)&(dv<=3)
    print('step',step,'deg and',step/2,'kt')
    for limit in turns:
        keep=ok&(dh<=limit)
        beg=np.flatnonzero(keep.any(1))
        print('turn',limit,'count',keep.sum(),'bearings',h1[beg[[0,-1]]].round(4),
              'speeds 1 and 2',np.round([v[keep].min(),v[keep].max(),v2[keep].min(),v2[keep].max()],3))
        for name,island in [('Gardner',G),('McKean',M)]:
            # A perpendicular foot on the first leg is always interior
            # in this mesh. Check both ends and the nearest bearing.
            rad,az=inv(a,island)
            assert v[keep].min()*24>rad
            k=beg[np.argmin(abs(h1[beg]-az))]
            ends=[]
            for i in [beg[0],k,beg[-1]]:
                j=np.flatnonzero(keep[i])[0]
                f,_,miss=closest(a,b[i,j],island)
                assert 0<f<1
                ends.append([miss,h1[i],v1[j],f*24])
            bound=inv(c,island)[0]-24*v2[keep].max()
            # Triangle inequality screens the second leg for the minimum.
            assert bound>ends[1][0]
            print(' ',name,'min',np.round(ends[1],4),'end distances',
                  np.round([ends[0][0],ends[2][0]],3),'leg II lower',round(bound,3))
        # Test the exact initial bearing as well, to avoid mistaking
        # a near pass on the mesh for an inevitable nonzero separation.
        for name,island in [('Gardner',G),('McKean',M)]:
            _,az=inv(a,island)
            lon,lat,_=EARTH.fwd(np.full_like(v1,a[1]),np.full_like(v1,a[0]),
                                np.full_like(v1,az),24*1852*v1)
            r,t=inv(np.stack([lat,lon%360],axis=1),c)
            r/=24
            good=(r>=6)&(r<=18)&(abs(v1-r)<=3)&(abs(r-v3)<=3)
            angle=np.maximum(abs((t-az+180)%360-180),abs((t-h3+180)%360-180))
            winner=np.where(good,angle,np.inf).argmin()
            if limit==turns[0]:
                print(' ',name,'smallest turn allowance for direct bearing',round(angle[winner],4),
                      'kt legs I and II',np.round([v1[winner],r[winner]],4),
                      'July 8 lat lon',np.round([lat[winner],lon[winner]],5))
            if good.any() and angle[winner]<=limit:print(' ',name,'direct course feasible')


if __name__=='__main__':
    mesh(.1)
    mesh(.05)
