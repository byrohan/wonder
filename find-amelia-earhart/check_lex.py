"""Check chart arithmetic without clipping polygons. Requires numpy, matplotlib."""
import numpy as np
from matplotlib.path import Path
from shapely.geometry import Polygon
from lexington import shift_back
from gaps import CASES, definition, evaluate, CLOCK, MASKS, scenarios, three_footprints


def integrate(case, v, n):
    """Forward point transport with ray containment in raw mid-flight polygons."""
    reg,t0,keys=definition(case)
    lo,bt,hi,tp=reg.bounds
    xx,yy=np.meshgrid(lo+(hi-lo)*(np.arange(n)+.5)/n,bt+(tp-bt)*(np.arange(n)+.5)/n)
    pts=np.column_stack([xx.ravel(),yy.ravel()])
    pts=pts[Path(np.asarray(reg.exterior.coords)).contains_points(pts)]
    hit=np.zeros(len(pts),dtype=bool)
    for key in keys:
        poly=Path(np.asarray(MASKS[key].exterior.coords))
        hit|=poly.contains_points(pts+(CLOCK[key].mean()-t0)*v)
    return 100*hit.mean()


def verify():
    # Concavity check. A tracer visits a notch in mid-flight but is inside
    # the flight limits at both endpoints. It cannot count as inside throughout.
    p=Polygon([(0,0),(4,0),(4,4),(2.6,4),(2.6,1),(1.4,1),(1.4,4),(0,4)])
    vel=np.array([2.,0.])
    inside,mid,anytime=three_footprints(p,vel,0,1,0)
    assert abs(inside.area-2)<1.e-9
    assert abs(anytime.area-24)<1.e-9
    assert abs(mid.area-p.area)<1.e-9
    for case in CASES:
        region,t0,keys=definition(case)
        print(case)
        for label in ["static","print","drop DR","W 1.0","NW .75"]:
            v=scenarios()[label]
            upper=evaluate(case,v,margin=3.)
            a,b,c=evaluate(case,v)
            assert upper[0] <= a+1.e-6 and c <= upper[2]+1.e-6
            for key in keys:
                p=MASKS[key]
                times=CLOCK[key]-t0
                inner,_,outer=three_footprints(p,v,*times,0.)
                for h in np.linspace(*times,7):
                    f=shift_back(p,h,v)
                    assert inner.difference(f).area < 1.e-6
                    assert f.difference(outer).area < 1.e-6
            grid=integrate(case,v,640)
            print(label, "%.4f vs %.4f%% grid"%(b,grid),flush=True)
            assert abs(b-grid)<.15
    print("PASS")


if __name__=="__main__":
    verify()
