"""Outline public raster voids at the 44 sampled centres, without hole filling."""
import csv
import json
from affine import Affine
import numpy as np
from rasterio.features import shapes
from shapely.geometry import shape, mapping, Point
import shapely as s

from geo import geographic,projected,clean

def valid_wgs84(g):
    # Reprojection can turn a shared corner into a sliver. Snap to a
    # sub-millimetre decimal grid, repair after transformation and orient.
    q=s.transform(g,lambda a:np.round(a,9))
    out=s.orient_polygons(clean(q))
    assert out.is_valid and out.geom_type in ("Polygon","MultiPolygon")
    return out
from sonar import Grid, components, runs
from sources import OUT

def outlines():
    g=Grid()
    start,stop=runs(g)
    labels=components(start,stop,g.w,True)
    weights=(stop-start)*g.areas()[start//g.w]/1e6
    area=np.bincount(labels,weights=weights)
    area[0]=0
    order=np.argsort(-area,kind='stable')
    with (OUT/"clearance.csv").open() as handle:
        rows=list(csv.DictReader(handle))
    features=[]
    focus=[]
    for raw in rows:
        rank=int(float(raw['rank']))
        ix=np.flatnonzero(labels==order[rank-1])
        a,b=start[ix],stop[ix]
        y,x=np.divmod(a,g.w)
        y0,x0=y.min(),x.min()
        z=np.zeros((y.max()-y0+1,(x+b-a).max()-x0),np.uint8)
        for i,j,n in zip(y-y0,x-x0,b-a):
            z[i,j:j+n]=1
        t=Affine(1/g.rate,0,g.x(x0-.5),0,-1/g.rate,g.y(y0-.5))
        parts=[shape(p) for p,v in shapes(z,mask=z.astype(bool),connectivity=4,transform=t) if v]
        region=projected(clean(s.union_all(parts)))
        assert abs(region.area/1e6-float(raw['km2']))<.00001
        centre=Point(float(raw['lon']),float(raw['lat']))
        assert region.contains(projected(centre))
        geom=valid_wgs84(geographic(region.simplify(5,preserve_topology=True)))
        assert geom.contains(centre)
        props={k:(v if k=="nearest_sensor" else float(v) if v else None) for k,v in raw.items()}
        props.update(rank=rank,meaning="Enclosed blank in public 5 m mosaics only. No inference about later coverage or identity.",
                     source="GA Phase 2 (Australia, Malaysia, China) + Cobalt, CC BY 4.0",simplify_m=5)
        features.append({"type":"Feature","geometry":mapping(geom),"properties":props})
        if rank in [6,7]:
            exact=valid_wgs84(s.union_all(parts))
            assert exact.contains(centre) and abs(projected(exact).area/1e6-float(raw['km2']))<.00001
            # Validate the exported coordinates against every contributing cell.
            from rasterio.features import rasterize
            again=rasterize([exact],out_shape=z.shape,transform=t)
            assert np.array_equal(z,again)
            more=dict(props,simplify_m=0,name='Northern blank' if rank==6 else 'Southern blank')
            focus.append(dict(type="Feature",geometry=mapping(exact),properties=more))
    (OUT/"two_footprints.geojson").write_text(json.dumps({"type":"FeatureCollection","features":focus},
                              separators=(',',':'),allow_nan=False)+"\n")
    (OUT/"sites.geojson").write_text(json.dumps({"type":"FeatureCollection","features":features},separators=(',',':'),allow_nan=False)+"\n")

if __name__=="__main__":
    outlines()
