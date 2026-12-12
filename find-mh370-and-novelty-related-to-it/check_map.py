"""Independent check of Wonder R3. No other agent's code required."""
from shapely.geometry import box
import shapely as s
from geo import load,inv,gaps
from sources import LAYER

def check():
    # Form the negative space within an arbitrary distant rectangle, then remove
    # the one ocean component that touches its boundary.
    cov=load(LAYER+'all-coverage')
    outer=box(*cov.bounds).buffer(80_000)
    parts=s.get_parts(outer.difference(cov))
    inner=parts[~s.intersects(parts,outer.boundary)]
    assert len(inner)+1==len(parts)
    shown=s.union_all(gaps())
    s.prepare(shown)
    disjoint=s.disjoint(shown,inner)
    outside=s.area(inner[disjoint]).sum()+s.area(s.difference(inner[~disjoint],shown)).sum()
    print(f"{len(inner)} holes; {s.area(inner).sum()/1e6:.7f} km2, {outside/1e6:.7f} outside listed shapes")
    oi=load("oi-2018-coverage-traced")
    # Area lower bound filters impossible cases before the inradius test.
    eligible=inner[disjoint & (s.area(inner)>=3.14159265*250**2)]
    n=0
    for g in eligible:
        radius=s.maximum_inscribed_circle(g,tolerance=.1)
        if radius.length<250:
            continue
        centre=s.get_point(radius,0)
        lon,lat=inv.transform(centre.x,centre.y)
        print(f'{g.area/1e6:.7f} km2, {radius.length:.3f} m at {lat:.6f}, {lon:.6f}, {centre.distance(oi)/1e3:.2f} km from 2018')
        n+=1
    print(n,"eligible components with 250 m clearance")

if __name__=="__main__":
    check()
