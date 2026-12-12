"""Regional bathymetry for context. Do not treat ship mapping as debris imagery."""
import shutil
import zipfile
import numpy as np
from pyproj import Transformer,Geod
import rasterio
from rasterio.windows import Window
from sources import DATA, retrieve

BATHY = 'https://files.ausseabed.gov.au/survey/Southern%20Indian%20Ocean%20(MH370)%20Bathymetry%202017%20150m.zip'
SHA='17b310edaf77859159947b8791bacd39e547246a5b3db2e7398d6f53b3b7480c'

def bathy():
    name=DATA/"bathy.tif"
    if not name.exists():
        archive=retrieve(BATHY,'bathy.zip',SHA,210000000)
        with zipfile.ZipFile(archive) as z:
            img,=[i for i in z.infolist() if i.filename.endswith(".tif")]
            assert img.file_size==207058753
            with z.open(img) as f, name.with_suffix(".part").open("wb") as tmp:
                shutil.copyfileobj(f,tmp)
            name.with_suffix(".part").replace(name)
    return rasterio.open(name)

def terrain_at(dataset,lon,lat):
    transform=Transformer.from_crs(4326,dataset.crs,always_xy=True)
    x,y=transform.transform(lon,lat)
    r,c=dataset.index(x,y)
    patch=dataset.read(1,window=Window(c-6,r-6,13,13),masked=True,boundless=True).astype(float).filled(np.nan)
    # Mercator metre axes must be converted to local ground distance.
    back=Transformer.from_crs(dataset.crs,4326,always_xy=True)
    xi,yi=dataset.xy(r,c)
    geod=Geod(ellps="WGS84")
    dx,dy=[geod.inv(*back.transform(xi,yi),*back.transform(*dataset.xy(r+i,c+j)))[2] for i,j in [(0,1),(1,0)]]
    grad_y,grad_x=np.gradient(patch,dy,dx)
    slopes=np.rad2deg(np.arctan(np.hypot(grad_y,grad_x)))
    def value(v):
        return round(float(v),2) if np.isfinite(v) else None
    return dict(depth_m=value(-patch[6,6]),slope_deg=value(slopes[6,6]),
                slope_p90_deg=value(np.nanpercentile(slopes[1:-1,1:-1],90)) if np.isfinite(slopes[1:-1,1:-1]).any() else None)

if __name__=="__main__":
    with bathy() as ds:
        print(ds.shape,ds.crs,ds.res,ds.nodata)
        print(terrain_at(ds,95.3,-33.177))
