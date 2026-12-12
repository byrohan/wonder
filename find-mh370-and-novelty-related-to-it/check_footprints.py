"""Test R15 rectangles in each sensor and R16 depth ranges at the R9 centres."""
from contextlib import ExitStack
import numpy as np
from pyproj import Geod,Transformer
import rasterio
from rasterio.windows import Window
from shapely.geometry import Polygon
from terrain import bathy
from clearance import native_patch
from fetch_sonar import NAMES,paths
from sonar import native_valid
from check_flat import relative,SITES,metric,PROJ
from geo import write_csv

RECTS=np.array([(801583,572762,43.98),(806650,581095,43.0),(754402,625725,44.0),
    (696719,659777,135.13),(692811,663079,133.62),(706468,669167,134.4),
    (703442,671766,134.88),(462382,858673,133.51),(473028,866975,133.21),
    (440236,877514,134.31),(386766,920145,41.0),(402183,926829,135.45)])
POINTS=np.column_stack((94+RECTS[:,0]*1e-6,-33-RECTS[:,1]*1e-6))
GEOD=Geod(ellps='WGS84')

def footprint(lon,lat,bearing):
    dx=np.array([-100,100,100,-100])
    dy=np.array([-300,-300,300,300])
    x,y,_=GEOD.fwd(np.full(4,lon),np.full(4,lat),
                   bearing+np.rad2deg(np.arctan2(dx,dy)),np.hypot(dx,dy))
    return Polygon(np.column_stack(PROJ.transform(x,y)))

def verify(src,lon,lat,bearing):
    best=500.
    margin=-np.inf
    for ds,name in zip(src,NAMES):
        patch=native_patch(ds,lon,lat,600)
        if patch is None:
            continue
        z,x,y=patch
        # A conservative pixel circumradius over the entire local patch.
        xscale,yscale=ds.res
        d=GEOD.inv(lon,lat+.01,lon+xscale/2,lat+.01+yscale/2)[2]
        if name=='gophoenix':
            assert np.any(z==243)
            assert min(x[-1]-lon,lon-x[0],y[0]-lat,lat-y[-1])>.00399
            test=z!=243
        else:
            test=native_valid(z,name)
        r,c=np.nonzero(test)
        if not len(r):
            continue
        az,_,distance=GEOD.inv(np.full(len(c),lon),np.full(len(r),lat),x[c],y[r])
        theta=np.deg2rad(az-bearing)
        width=np.abs(distance*np.sin(theta))-100
        length=np.abs(distance*np.cos(theta))-300
        edge=np.hypot(np.maximum(width,0),np.maximum(length,0))
        best=min(best,edge.min()-d-.001)
    return float(best)

def rectangles():
    data=[]
    polygons=[footprint(x,y,b) for (x,y),b in zip(POINTS,RECTS[:,2])]
    along,cross=relative(POINTS)
    with ExitStack() as stack:
        src=[stack.enter_context(rasterio.open(p)) for p in paths()]
        for i,((x,y),b) in enumerate(zip(POINTS,RECTS[:,2])):
            sep=min(polygons[i].distance(g) for j,g in enumerate(polygons) if j!=i)
            d=verify(src,x,y,b)
            data.append(dict(rank=i+1,lon=round(x,6),lat=round(y,6),bearing=b,
                             along_m=round(along[i],1),cross_m=round(cross[i],1),
                             clear_m=round(d,3),nearest_polygon_utm_m=round(sep,1)))
    write_csv('rectangles.csv',data)

def relief():
    data=[]
    with bathy() as ds:
        f=Transformer.from_crs(4326,ds.crs,always_xy=True)
        b=Transformer.from_crs(ds.crs,4326,always_xy=True)
        for k,(x,y) in enumerate(SITES,1):
            u,v=f.transform(x,y)
            j,i=ds.index(u,v)
            w=Window(i-8,j-8,17,17)
            z=ds.read(1,window=w,masked=True).astype(float).filled(np.nan)
            yy,xx=np.indices(z.shape)
            X,Y=ds.window_transform(w)*(xx+.5,yy+.5)
            lon,lat=b.transform(X,Y)
            d=GEOD.inv(np.full_like(X,x),np.full_like(Y,y),lon,lat)[2]
            approx=np.hypot(X-u,Y-v)*np.cos(np.deg2rad(y))
            def span(r):
                v=z[r<=500.]
                return round(float(np.nanmax(v)-np.nanmin(v)),2)
            data.append(dict(rank=k,lon=x,lat=y,cells=np.sum(d<=500),
                             geod_range_m=span(d),merc_range_m=span(approx)))
    write_csv('relief.csv',data)

if __name__=='__main__':
    rectangles()
    relief()
