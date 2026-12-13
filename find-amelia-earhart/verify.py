"""Independent equal-area numerical integration and checks for the first two days."""
from math import pi
import numpy as np
from tracks import models, unit, interp, START, STOP
from footprint import sector, pct, covered, DAY, ALL, radial_cap, path_cap


def gridcheck(track, r, windows, velocity, release, n_r=800, n_b=700):
    # Uniform bins in squared range. Independent of Shapely's buffering and union.
    dist = np.sqrt(40**2+(200**2-40**2)*(np.arange(n_r)+0.5)/n_r)
    bearing = -23+68*(np.arange(n_b)+0.5)/n_b
    x,y = (dist[:,None,None]*unit(bearing)).reshape((-1,2)).T
    hit = np.zeros(x.size,dtype=bool)
    for v,w in zip(track,track[1:]):
        for a,b in windows:
            lo, hi = max(a, v[0], release),min(b, w[0])
            if lo >= hi:
                continue
            speed = (w[1:]-v[1:])/(w[0]-v[0]) - velocity
            start = v[1:] + (lo-v[0])*speed - (v[0]-release)*velocity
            dx,dy = x-start[0], y-start[1]
            vv = speed@speed
            t = np.clip((dx*speed[0]+dy*speed[1])/vv,0,hi-lo) if vv>0 else 0.
            hit |= (dx-speed[0]*t)**2 + (dy-speed[1]*t)**2 <= r*r
    return 100*hit.mean()


def verify():
    domain=sector()
    assert abs(domain.area - pi*68/360*(200**2-40**2)) < .002
    tracks=models()
    assert np.allclose(interp(tracks['log28'],20),[57,68])
    assert np.allclose(interp(tracks['log20'],36),[-2,32])
    assert np.allclose(interp(tracks['log28'],36),[-2,40])
    # Semicircular caps, overlap, clipping to release time, sign of relative velocity
    line=np.array([[0.,0.,0.],[1.,4.,0.],[2.,0.,0.]])
    assert abs(covered(line,1,[0,0],0,[(0,2)]).area-(8+pi))<.001
    assert abs(covered(line,1,[-1,0],.5,[(0,1)]).area-(5+pi))<.001
    assert covered(line,1,[0,0],2,[(0,2)]).is_empty
    for name,tr in tracks.items():
        assert tr[0,0]==START and tr[-1,0]==STOP and np.all(np.diff(tr[:,0])>0)
        for win in [DAY,ALL]:
            a=pct(covered(tr,7,windows=win),domain)
            print(name,"day" if win==DAY else "all",round(a,4),end=" ")
            b=gridcheck(tr,7,win,np.zeros(2),START)
            print("grid",round(b,4),flush=True)
            assert abs(a-b)<.025
            assert a < path_cap(7,win,23,0,domain.area)
            assert abs(a-pct(covered(tr,7,windows=win,q=256),sector(n=8192))) < .003
            radius,_=radial_cap(7,win,20,1,10,8+43/60)
            assert 196 < radius < 199
    v=np.array([-1.,.5])
    a=pct(covered(tracks["log28"],5,v,13,DAY),domain)
    b=gridcheck(tracks["log28"],5,DAY,v,13)
    assert abs(a-b)<.025
    print("PASS. Moving test:",round(a,4),round(b,4))


if __name__=="__main__":
    verify()
