"""Quantify extent, connectivity, and the clear radius of each enclosed void."""
import json
import numpy as np
from affine import Affine
from rasterio.features import rasterize
from scipy.ndimage import distance_transform_edt
from shapely.geometry import Polygon,Point
from pyproj import Geod

from geo import load, arc, gaps, geographic, projected, write_csv
from sources import OUT
from sonar import components, runs, parse, absent_runs

EARTH=Geod(ellps="WGS84")

def review_circle(nm):
    az=np.arange(0,360.,.25)
    x,y,_=EARTH.fwd(np.full_like(az,95.3),np.full_like(az,-33.177),az,np.full_like(az,nm*1852))
    return Polygon(zip(x,y))

def windows(poly,g):
    """Generate scanline intervals of cell centres inside a polygon."""
    left,south,right,north=poly.bounds
    x0=max(0,int((left-g.west)*g.rate)-4)
    x1=min(g.w,int((right-g.west)*g.rate)+4)
    y0=max(0,int((g.north-north)*g.rate)-4)
    y1=min(g.h,int((g.north-south)*g.rate)+4)
    starts=[];stops=[]
    for y in range(y0,y1,1024):
        transform=Affine(1/g.rate,0,g.x(x0-.5),0,-1/g.rate,g.y(y-.5))
        mask=rasterize([(poly,0)],out_shape=(min(y+1024,y1)-y,x1-x0),fill=1,transform=transform,dtype=np.uint8)
        # Convert selected regions into intervals, padding to force the two endpoints.
        z=np.pad(mask,((0,0),(2,2)),constant_values=1)
        z[:,0]=z[:,-1]=0
        a,b=absent_runs(z)
        take=(a%z.shape[1]!=0)&(b%z.shape[1]!=0)
        row,col=np.divmod(a[take],z.shape[1])
        start=(row+y)*g.w+x0+col-2
        starts.append(start)
        stops.append(start+(b-a)[take])
    return np.concatenate(starts),np.concatenate(stops)

def count_inside(a,b,idx,queries):
    """Counts per query interval using cumulative run lengths."""
    u,v=a[idx],b[idx]
    prefix=np.r_[0,np.cumsum(v-u)]
    start_ext=np.r_[u,np.iinfo(np.int64).max]
    def upto(x):
        j=np.searchsorted(v,x,side="right")
        return prefix[j]+np.maximum(x-start_ext[j],0)
    # Use a non-overflowing sentinel in the last position.
    return [upto(end)-upto(start) for start,end in queries]

def overlap(g,a,b,labels):
    regions=[geographic(p) for p in gaps()]+[review_circle(n) for n in [10,40]]
    queries=[windows(p,g) for p in regions]
    absent=count_inside(a,b,slice(None),queries)
    enclosed=count_inside(a,b,labels>0,queries)
    areas=g.areas()/1e6
    result=[]
    for ix,((start,stop),none,hole) in enumerate(zip(queries,absent,enclosed)):
        w=areas[start//g.w]
        assert np.all((none>=hole)&(hole>=0)&(stop-start>=none))
        ident=ix+1 if ix<40 else ("GA10" if ix==40 else "GA40")
        result.append(dict(id=ident,area_km2=float(np.sum((stop-start)*w)),present_km2=float(np.sum((stop-start-none)*w)),
                           enclosed_km2=float(np.sum(hole*w)),open_km2=float(np.sum((none-hole)*w))))
    return result

def rounded(rows):
    return [{k:round(v,6) if isinstance(v,float) else v for k,v in row.items()} for row in rows]

def largest_disk(a,b,g):
    """Discrete centre with the greatest centre-to-nearest-other-cell distance (m)."""
    row,col=np.divmod(a,g.w)
    y0,x0=row.min()-1,col.min()-1
    h=row.max()-y0+2
    w=(col+b-a).max()-x0+1
    if h*w>200_000_000:
        raise ValueError(f"Unexpectedly large hole {w} x {h}")
    region=np.zeros((h,w),dtype=bool)
    for y,x,length in zip(row-y0,col-x0,b-a):
        region[y,x:x+length]=True
    lon,lat=g.x(x0+w/2),g.y(y0+h/2)
    dx=EARTH.inv(lon,lat,lon+1/g.rate,lat)[2]
    dy=EARTH.inv(lon,lat,lon,lat+1/g.rate)[2]
    dist=distance_transform_edt(region,(dy,dx))
    y,x=np.unravel_index(np.argmax(dist),dist.shape)
    return float(g.x(x+x0)),float(g.y(y+y0)),float(dist[y,x]),float(np.hypot(dx,dy)/2)

def catalogue(g,a,b,labels,area):
    oi=load("oi-2018-coverage-traced")
    line=arc()
    gapshapes=gaps()
    selected=np.flatnonzero(area>=.01)
    order=selected[np.argsort(-area[selected],kind="stable")]
    # Avoid repeated scans through all runs.
    ix=np.flatnonzero(area[labels]>=.01)
    ix=ix[np.argsort(labels[ix],kind="stable")]
    tags=labels[ix]
    rows=[]
    for rank,c in enumerate(order,1):
        ids=ix[np.searchsorted(tags,c):np.searchsorted(tags,c,side="right")]
        lon,lat,r,eps=largest_disk(a[ids],b[ids],g)
        p=projected(Point(lon,lat))
        gap_dist=np.array([p.distance(q) for q in gapshapes])
        signed=oi.boundary.distance(p) * (-1 if oi.contains(p) else 1)
        rows.append(dict(rank=rank,km2=float(area[c]),lon=lon,lat=lat,radius_m=r,half_diag_m=eps,
                     arc_nm=float(p.distance(line)/1852),oi2018_signed_km=float(signed/1000),
                     near_gap_id=int(np.argmin(gap_dist))+1,near_gap_m=float(gap_dist.min()),
                     ga22_nm=float(EARTH.inv(lon,lat,95.3,-33.177)[2]/1852)))
    return rows

def report(g):
    a,b=runs(g)
    areas=g.areas()/1e6
    totals={}
    suffix="" if (g.rate,g.shift)==(25000,0.) else f"-{g.rate}-{g.shift}"
    sums=np.load(g.path())["km2"]
    totals.update(union_km2=float(sums[1:].sum()),cells=int(g.w*g.h),runs=len(a),
                  masks_km2=[round(v,6) for v in sums.tolist()])
    for diag in [True,False]:
        labels=components(a,b,g.w,diag)
        weights=areas[a//g.w]*(b-a)
        area=np.bincount(labels,weights=weights)
        area[0]=0.
        print("Components",len(area)-1,"enclosed",area.sum(),"km², max",area.max(),flush=True)
        rows=catalogue(g,a,b,labels,area)
        top=sorted(rows,key=lambda r:-r["radius_m"])
        print("Largest radii",rounded(top[:3]),flush=True)
        tag="8" if diag else "4"
        totals[tag]={"holes":len(area)-1,"all_km2":float(area.sum()),"ge_1ha":len(rows),
                     "ge_1ha_km2":float(area[area>=.01].sum()),
                     "radii_ge_100m":sum(r["radius_m"]>=100 for r in rows)}
        if rows:
            write_csv("holes"+tag+suffix+".csv",rounded(rows))
        if diag:
            clipped=overlap(g,a,b,labels)
            write_csv("overlap"+suffix+".csv",rounded(clipped))
            totals["gaps"]={k:round(sum(t[k] for t in clipped[:40]),6) for k in clipped[0] if k!="id"}
            totals["reviews"]=rounded(clipped[40:])
            print(totals["gaps"],totals["reviews"],flush=True)
        del labels,weights
    (OUT/("inventory"+suffix+".json")).write_text(json.dumps(totals,indent=2)+"\n")

if __name__=="__main__":
    report(parse())
