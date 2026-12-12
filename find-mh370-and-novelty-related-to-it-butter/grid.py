"""Independent remeasurement of Wonder R30, without reading prebuilt image masks."""
import json, subprocess
from pathlib import Path
import numpy as np
import rasterio as rio
from rasterio.windows import Window
from pyproj import Geod,Transformer
from scipy.ndimage import label
from shapely import geometry,contains_xy,hausdorff_distance
from shapely import transform
from sea import verify, ROOT, FILES
SITES={6:(94.45410,-33.87390),7:(87.82790,-37.94154)}
GEOD=Geod(ellps='WGS84')
SOURCE='https://raw.githubusercontent.com/byrohan/wonder/a91af71c677045530d7bff3616d6be115ab92f93/find-mh370-and-novelty-related-to-it/results/'
HASH={'records':'cdb7f157f4247468d604473bd2d4b72f92d22975aaa39d1690bc59d9ba8b5902','sites':'53cf5b08db64d8a24bedb573a1abf4d82eaa0d76063b345c9e2d5a6b1d47e7cd'}
RESULTS=Path('results')
RESULTS.mkdir(exist_ok=True)
def shapes(name):
    p=ROOT/(name+'.geojson')
    if not p.exists(): subprocess.run(['curl','-sfSL','--retry','2',SOURCE+p.name,'-o',str(p)],check=True)
    verify(p,HASH[name])
    return {f['properties']['rank']:geometry.shape(f['geometry']) for f in json.loads(p.read_text())['features'] if 'rank' in f['properties']}
def open_all(): return {k:rio.open(ROOT/f'{k}.tif') for k in FILES}
def take(ds,x,y):
    """Native-cell lookup of two coordinate vectors (can also be 2D, broadcast)."""
    tr=ds.transform
    assert tr.a>0>tr.e and tr.b==tr.d==0 and ds.crs.to_epsg()==4326
    col=np.floor((np.asarray(x)-tr.c)/tr.a).astype(int)
    row=np.floor((np.asarray(y)-tr.f)/tr.e).astype(int)
    c=max(0,int(col.min()))
    r=max(0,int(row.min()))
    w=min(ds.width,int(col.max())+1)-c
    h=min(ds.height,int(row.max())+1)-r
    if min(w,h)<=0: return np.zeros(np.broadcast_shapes(col.shape,row.shape),np.uint16)
    a=ds.read(1,window=Window(c,r,w,h))
    v=a[np.clip(row-r,0,h-1),np.clip(col-c,0,w-1)]
    return np.where((row>=r)&(row<r+h)&(col>=c)&(col<c+w)&(v!=256),v,0)
def local(lon,lat):
    return Transformer.from_crs(4326,f'+proj=aeqd +lon_0={lon} +lat_0={lat} +ellps=WGS84',always_xy=True)
def audit():
    exact,simplified=shapes('records'),shapes('sites')
    print('valid sites',sum(g.is_valid for g in simplified.values()),'of',len(simplified))
    ds=open_all()
    out=[]
    for rank,(lon,lat) in SITES.items():
        g=exact[rank]
        assert g.is_valid
        # Study area from reported point alone, fixed 0.12° square
        n=25000
        x=(np.arange(-1500,1501)+np.floor(lon*n)+.5)/n
        y=(np.arange(-1500,1501)+np.floor(lat*n)+.5)/n
        blank=np.ones((len(y),len(x)),bool)
        for s in ds.values(): blank &= take(s,x[None,:],y[:,None])==0
        labels,count=label(blank,np.ones((3,3)))
        target=labels[1500,1500]
        mask=labels==target
        assert target>0 and not (mask[[0,-1]].any() or mask[:,[0,-1]].any())
        pred=contains_xy(g,x[None,:],y[:,None])
        # Point-in-polygon + exact planar grid cell area checks exclude extra parts.
        delta=int((pred!=mask).sum())
        projected=local(lon,lat).transform
        d=hausdorff_distance(transform(g,projected,interleaved=False),transform(simplified[rank],projected,interleaved=False),densify=.25)
        rec=dict(rank=rank,component=int(mask.sum()),polygon=int(pred.sum()),xor=delta,
                 polygon_area_px=g.area*n*n,hausdorff_m=float(d),geodesic_km2=abs(GEOD.geometry_area_perimeter(g)[0])*1e-6)
        assert delta==0 and abs(rec['polygon_area_px']-rec['component'])<1e-3
        out.append(rec)
        print(rec)
    (RESULTS/'outlines.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__': audit()
