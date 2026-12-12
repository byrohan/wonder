"""Verify the largest voids in each native sensor product, without the common grid."""
import csv
from contextlib import ExitStack
import numpy as np
from pyproj import Transformer
import rasterio as rio
from rasterio.windows import Window

from fetch_sonar import NAMES, paths
from geo import write_csv
from sonar import native_valid
from sources import OUT
from terrain import bathy, terrain_at

def native_patch(ds,lon,lat,extent):
    """Read every native cell in a generous geographic box, clipped to TIFF limits."""
    # Within 32-41 S, even 80 km per degree of longitude is conservative.
    x=extent/80000
    y=extent/100000
    r0,c0=ds.index(lon-x,lat+y)
    r1,c1=ds.index(lon+x,lat-y)
    r0,c0=max(0,r0-2),max(0,c0-2)
    r1,c1=min(ds.height,r1+3),min(ds.width,c1+3)
    if r0>=r1 or c0>=c1:
        return None
    z=ds.read(1,window=Window(c0,r0,c1-c0,r1-r0))
    return z,ds.transform.c+(c0+np.arange(c1-c0)+.5)*ds.transform.a,ds.transform.f+(r0+np.arange(r1-r0)+.5)*ds.transform.e

def certificate(points,extent):
    """Conservative Euclidean distance from centred 600 x 200 m rectangles to data.

    Use a 5 m circumradius for ALL native pixels. At the local scales here the
    AEQD tangential distortion is <1 ppm. Lower bounds may be negative on overlap.
    Only centres within 317 m of the nearest sensor radius can affect the optimum.
    """
    nearest=min(np.hypot(points[:,0],points[:,1]).min(initial=extent),extent)
    pts=points[np.hypot(points[:,0],points[:,1])<=nearest+317]
    def at(bearing):
        theta=np.deg2rad(bearing)
        dx,dy=pts.T
        u=dx*np.sin(theta)+dy*np.cos(theta)
        v=dx*np.cos(theta)-dy*np.sin(theta)
        d=np.hypot(np.maximum(np.abs(u)-300,0),np.maximum(np.abs(v)-100,0))
        return float(min(d.min(initial=extent),extent-np.hypot(300,100))-5)
    margins=[at(angle) for angle in range(0,180,5)]
    return float(nearest-5),float(max(margins)),int(5*np.argmax(margins))

def verify(src,lon,lat,r):
    extent=max(900.,r+500.)
    t=Transformer.from_crs(4326,f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84",always_xy=True)
    pts=[]
    raw_min=extent
    sensor=""
    for name,ds in zip(NAMES,src):
        patch=native_patch(ds,lon,lat,extent)
        if patch is None:
            continue
        values,x,y=patch
        assert np.hypot(ds.res[0],ds.res[1])*112000/2 < 5.
        rows,cols=np.nonzero(native_valid(values,name))
        if len(rows):
            points=np.column_stack(t.transform(x[cols],y[rows]))
            if np.hypot(*points.T).min()<raw_min:
                sensor=name
                raw_min=np.hypot(*points.T).min()
            pts.append(points)
    data=np.concatenate(pts) if pts else np.empty((0,2))
    radius,margin,bearing=certificate(data,extent)
    return dict(nearest_sensor=sensor,native_lower_radius_m=round(radius,2),
                all_200m_square_margin_m=round(radius-np.hypot(100,100),2),
                rect600x200_margin_m=round(margin,2),rect_bearing_deg=bearing)

def read(name):
    with (OUT/name).open() as f:
        return [{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]

def main():
    candidates=sorted([r for r in read('holes8.csv') if r['radius_m']>=95],key=lambda r:-r["radius_m"])
    tables=[]
    with ExitStack() as stack:
        src=[stack.enter_context(rio.open(f)) for f in paths()]
        bath=stack.enter_context(bathy())
        for i,row in enumerate(candidates):
            lon,lat=row["lon"],row["lat"]
            record={**row,**verify(src,lon,lat,row["radius_m"]),**terrain_at(bath,lon,lat)}
            tables.append(record)
            if i%100==0:
                print(f"Site {i+1}/{len(candidates)}",flush=True)
    write_csv("clearance.csv",tables)
    for field in ["native_lower_radius_m","all_200m_square_margin_m","rect600x200_margin_m"]:
        for threshold in ([100,150,200,300] if field.startswith("native") else [0,50,100]):
            ok=[t for t in tables if t[field]>threshold]
            print(field,threshold,len(ok),"outside 2018 +3 km",sum(t["oi2018_signed_km"]>3 for t in ok))

if __name__=="__main__":
    main()
