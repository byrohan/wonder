"""Independent re-check of R66 and tighter time-specific speed bounds."""
from pyproj import Geod
from scipy.optimize import brentq
from ocean_logs import FILES,NAV,navigation
import numpy as np

FILES['PBY']=('PBY.pdf',NAV+'PBY.PDF',
              'ef6368983d914834fce479daada79470063bf394a5098fee5c46cac3a00d6499')
G=Geod(ellps='WGS84')
CENTRE=(-177.44045,2.74745)


def audit():
    data=navigation('PBY')
    pts=[]
    for t,(lat,lon,star,index) in sorted(data.items()):
        if not star:
            continue
        day_time=t-72
        d=G.inv(*CENTRE,lon,lat)[2]/1852
        pts.append((day_time,d))
    assert len(pts)==15
    print('minutes from 3 July 00 GMT and radii')
    print([(round(t*60),round(d,2)) for t,d in pts])
    for skip in range(4):
        tests=[]
        for i,(x,r) in enumerate(pts):
            for j in range(i+1,min(i+2+skip,len(pts))):
                y,s=pts[j]
                a,b=x-1/6,y+1/6
                # An object originating in a radius of 17 NM can be at most
                # 17 + speed * elapsed hours from the centre of the initial disk.
                def slack(t):
                    return 50+20+17+2*(t+3+47/60)
                coarse=(r+s-2*slack(b))/(b-a)
                # Work at the putative contact time. The first lower bound
                # decreases, the second increases, so minimize their maximum.
                def eq(t):
                    return (r-slack(t))*(b-t)-(s-slack(t))*(t-a)
                h=brentq(eq,a,b)
                v=(r-slack(h))/(h-a)
                assert v>=coarse and abs(v-(s-slack(h))/(b-h))<1.e-6
                # At 160 kt, invert to obtain the minimum positional allowance
                # required even if the target is optimally located.
                apex=(r-s+160*(b+a))/320
                m=np.clip(apex,a,b)
                allowance=max(0.,max(r-160*(m-a),s-160*(b-m))-slack(m)+50)
                tests.append((coarse,v,allowance,round(x*60),round(y*60)))
        print('omissions',skip,'min coarse and refined kt, needed position margin NM, active minutes')
        print(np.round(np.min(np.array(tests)[:,:3],axis=0),3),
              min(tests,key=lambda z:z[1])[3:])


if __name__=='__main__':
    audit()
