"""Independently register two public 2018 search diagrams to their graticules."""
import numpy as np
from scipy import ndimage
from pyproj import Transformer,Geod
from later_sources import document
from geo import write_csv

CONTROL={10:(36,[134,334,536],[25,263,500]),
         18:(30,[102,253,402],[19,192,366])}
GEOD=Geod(ellps='WGS84')
TINT=np.array([169,207,194])

def panel(n):
    import pymupdf
    with pymupdf.open(document(n)) as pdf:
        p=pymupdf.Pixmap(pdf,CONTROL[n][0])
        return np.frombuffer(p.samples,dtype=np.uint8).reshape(p.height,p.width,p.n)[:,:,:3].copy()

# Observed integer pixel centres of eight crosses (row-major, zero-based).
# The central cross on the outline is ambiguous and intentionally excluded.
PIXELS={10:np.array([[133,23],[335,23],[537,27],[135,261],[532,266],[138,499],[330,499],[524,503]]),
        18:np.array([[101,18],[253,18],[404,20],[103,191],[399,194],[105,364],[249,364],[394,367]])}
LONLAT=np.array([[x,y] for y in [-32,-34,-36] for x in [92,94,96] if (x,y)!=(94,-34)])
from rasterio.features import shapes
from affine import Affine
import shapely as sh
from shapely.geometry import shape,Point
from shapely.ops import nearest_points
from sources import OUT
from context import positions
from check_flat import PROJ
from check_footprints import POINTS
import json

XY=np.column_stack(PROJ.transform(*LONLAT.T))
BACK=Transformer.from_crs(32746,4326,always_xy=True)
SITES={int(p['rank']):Point(*PROJ.transform(p['lon'],p['lat'])) for p in positions()}
OUTLINES={f['properties']['rank']:sh.transform(shape(f['geometry']),PROJ.transform,interleaved=False)
          for f in json.loads((OUT/'sites.geojson').read_text())['features']}
LIMITS=(8,20,35,50,65)
def fit(n,omit=-1):
    select=np.arange(8)!=omit
    # Fit projected coordinates from pixel centres. The archive is downsampled
    # independently along its two axes. Allow shift, rotation and shear.
    a=np.column_stack([PIXELS[n],np.ones(8)])
    b=np.linalg.lstsq(a[select],XY[select],rcond=None)[0]
    return Affine(*b.T.flatten()),np.linalg.norm(a@b-XY,axis=1)

def tint(n,limit):
    z=panel(n).astype(float)
    mask=np.linalg.norm(z-TINT,axis=2)<=limit
    size=ndimage.generate_binary_structure(2,1)
    m=ndimage.binary_closing(mask,size,iterations=2)
    m=ndimage.binary_opening(m,size)
    label,count=ndimage.label(m)
    hits=np.bincount(label.ravel())
    m=(hits[label]>=50)&(label!=0)
    return m

def polygons(m,model):
    # The GDAL transform is corner-based while the controls are centre-based.
    t=model*Affine.translation(-.5,-.5)
    return sh.union_all([sh.make_valid(shape(g)) for g,v in
        shapes(m.astype('uint8'),mask=m,transform=t) if v])

def signed_distance(g,p):
    if g.contains(p):
        return -g.boundary.distance(p)
    return g.distance(p)

def main():
    tests=[]
    sites=[]
    for n in [10,18]:
        h,w=panel(n).shape[:2]
        model,res=fit(n)
        print('update',n,'fit RMS m',np.sqrt(np.mean(res**2)).round(1),
              'LOO',np.round([fit(n,i)[1][i] for i in range(8)]))
        for limit in LIMITS:
            mask=tint(n,limit)
            for omit in range(-1,8):
                mod,errors=fit(n,omit)
                g=polygons(mask,mod)
                # First isolate Site 1 from the progress map itself.
                p=SITES[6]
                c,r=(~mod)*(p.x,p.y)
                assert 0<c<w-1 and 0<r<h-1
                test=nearest_points(p,g)[1]
                lon,lat=BACK.transform(test.x,test.y)
                tests.append(dict(update=n,threshold=limit,omit=omit,
                       holdout_m=round(errors[omit],1) if omit>=0 else None,
                       x=round(c,3),y=round(r,3),area_km2=round(g.area/1e6,1),
                       north_m=round(signed_distance(g,p),1),
                       edge_m=round(g.distance(OUTLINES[6]),1),
                       rectangle_center_min_m=round(min(g.distance(Point(*PROJ.transform(*pt))) for pt in POINTS),1),
                       nearest_lon=round(lon,5),nearest_lat=round(lat,5)))
                if omit!=-1:
                    continue
                for rank,site in sorted(SITES.items()):
                    i,j=(~mod)*(site.x,site.y)
                    if min(i,j,w-i,h-j)<3:
                        continue
                    sites.append(dict(update=n,threshold=limit,rank=rank,
                        center_m=round(signed_distance(g,site),1),
                        blank_m=round(g.distance(OUTLINES[rank]),1),
                        pct_overlap=round(100*g.intersection(OUTLINES[rank]).area/OUTLINES[rank].area,3)))
            print('RGB cutoff',limit,'primary',tests[-9]['north_m'],'edge',tests[-9]['edge_m'])
    write_csv('map_fits.csv',tests)
    write_csv('later_blanks.csv',sites)

if __name__=='__main__':
    main()
