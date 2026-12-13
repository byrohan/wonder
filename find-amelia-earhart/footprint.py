"""Geometry only. A contact opportunity is approach within r nautical miles."""
import math
import numpy as np
from shapely.geometry import Polygon, LineString
from shapely import union_all
from tracks import START, STOP, unit, interp, models, to_clock, anchors

# Near Howland, centre of Sun at -0.833 deg. Rounded fixed window in ship hours.
DAY = [(START, 18+25/60), (30+15/60, 42+25/60)]
ALL = [(START, STOP)]


def sector(lo=40, hi=200, a=-23, b=45, n=2048):
    v = unit(np.linspace(a, b, n+1))
    return Polygon(np.vstack([lo*v, hi*v[::-1]]))


def clip(track, start, end):
    if start < track[0, 0] or end > track[-1, 0] or start >= end:
        raise ValueError("time outside track or reversed")
    mid = track[(track[:, 0] > start) & (track[:, 0] < end)]
    return np.vstack([np.r_[start, interp(track, start)], mid, np.r_[end, interp(track, end)]])


def release_frame(track, windows, drift, release):
    """A target has displacement (t-release)*drift. Subtract it from the searcher."""
    segments = []
    for a, b in windows:
        if release >= b:
            continue
        v = clip(track, max(a, release), b)
        xy = v[:, 1:] - (v[:, 0, None]-release)*np.asarray(drift)
        segments.append(LineString(xy))
    return segments


def covered(track, r=7, drift=(0., 0.), release=START, windows=DAY, q=64):
    lines = release_frame(track, windows, drift, release)
    return union_all([line.buffer(r, quad_segs=q) for line in lines])


def pct(shape, domain):
    return 100 * shape.intersection(domain).area / domain.area


def path_cap(r, windows, vmax, dmax, area):
    """Tube bound for a common time-dependent displacement under a speed cap."""
    return 100*sum(2*r*(b-a)*(vmax+dmax) + math.pi*r*r for a,b in windows)/area


def radial_cap(r, windows, vmax, dmax, err, release, omit_noon3=True):
    """Bound range of contactable release points using only fixes and speed caps.

    Triangle inequality: a contact at t must be <= |p_i| + err + v|t-t_i|
    + r + d*(t-release) from Howland for EVERY fix i. Maximise their lower
    envelope exactly by testing ends and pairwise intersections between fixes.
    It even allows each potential target to drift in a different direction.
    """
    fixes = anchors()
    if omit_noon3:
        fixes = fixes[fixes[:,0] != 36]
    f = fixes[:,0]
    dist = np.linalg.norm(fixes[:,1:],axis=1)
    best = (-np.inf, None)
    for left,right in windows:
        if release >= right:
            continue
        cuts = np.union1d([max(left,release),right], f[(f>max(left,release)) & (f<right)])
        for a,b in zip(cuts,cuts[1:]):
            m = np.sign((a+b)/2-f)*vmax
            k = dist - m*f
            tests = [a,b]
            for i in range(len(f)):
                for j in range(i):
                    if m[i] != m[j]:
                        t = (k[i]-k[j])/(m[j]-m[i])
                        if a < t < b:
                            tests.append(t)
            for t in tests:
                val = np.min(dist+vmax*np.abs(t-f)) + err + r + dmax*(t-release)
                best = max(best, (float(val),float(t)))
    return best


def summary():
    domain = sector()
    tr = models()
    print("Sector area (NM^2)", round(domain.area, 3))
    print("In-range % of sector. Order:", *tr)
    for tag,win in [("day",DAY), ("all",ALL)]:
        for r in [1,3,5,7]:
            for west in [0,0.5,1,2]:
                areas=[pct(covered(q, r, (-west,0), START, win), domain) for q in tr.values()]
                print(f"{tag} r={r} west={west:.1f} kt", *(f"{a:6.2f}" for a in areas))
    print("July 6 reported wedge vs. July 2-3 tracks only, stationary, %")
    wedge = sector(0,120,-40,45)
    for win in (DAY,ALL):
        for r in [3,5,7]:
            print("day" if win==DAY else "all", r,
                  *(f"{pct(covered(q,r,windows=win),wedge):.2f}" for q in tr.values()))
    print("Radial ceilings, area ceilings and speed caps")
    for tag,win in [("day", DAY), ("all", ALL)]:
        for vmax,dmax,err in [(18,0,5),(20,1,10),(20,2,10),(22,2,15)]:
            radius,t = radial_cap(7,win,vmax,dmax,err,8+43/60)
            tube = path_cap(7,win,vmax,dmax,domain.area)
            print(tag, f"ship {vmax}, target {dmax} kt, fix error {err} NM:",
                  f"{radius:.2f} NM at {to_clock(t)} | common translation cap {tube:.2f}%")
    print("Farthest approach centres from Howland, day / all, stationary target")
    for name,v in tr.items():
        print(name, *[round(max(np.linalg.norm(np.asarray(seg.coords),axis=1).max()
                           for seg in release_frame(v,win,(0,0), START)), 2) for win in (DAY, ALL)])


if __name__ == "__main__":
    summary()
