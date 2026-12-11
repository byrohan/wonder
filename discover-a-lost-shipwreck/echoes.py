"""Sample a backscatter mosaic in square windows about bathymetry peaks."""
import numpy as np
from pyproj import CRS
from rasterio.windows import Window
from scipy.ndimage import map_coordinates

from fetch import CACHE,download,catalog
from grids import members,open_member,change


def horizontal(r):
    c=CRS.from_wkt(r.crs.to_wkt())
    return (c.sub_crs_list[0] if c.is_compound else c).to_epsg()


def patch(r,x,y,rad=225):
    code=horizontal(r)
    xx,yy=change(32629,code,x,y)
    i,j=r.index(xx,yy)
    if min(i,j,r.height-i,r.width-j)<0:
        return None
    a,b=change(32629,code,x+rad,y+rad)
    cr=int(np.ceil(abs(a-xx)/r.res[0]*1.05))
    rr=int(np.ceil(abs(b-yy)/r.res[1]*1.05))
    if max(cr,rr)>700:
        raise ValueError('Check pixel size')
    z=r.read(1,window=Window(j-cr,i-rr,2*cr+1,2*rr+1),boundless=True,
             fill_value=0,out_dtype='float32')
    z[(z==r.nodata)|(z==0)]=np.nan
    if not np.isfinite(z).any():
        return None
    coord=np.arange(-rad,rad+1,2.5)
    X,Y=np.meshgrid(x+coord,y-coord)
    ll,lat=change(32629,code,X,Y)
    c,row=(~r.transform)*(ll,lat)
    return map_coordinates(z,[row-i+rr-.5,c-j+cr-.5],order=0,cval=np.nan)


def extract_bs(s,f):
    """Scores must be in descending stable order to use the rank cache."""
    path=CACHE/(s+'-bs.npz')
    if path.exists():
        d=np.load(path)
        if all(str(i) in d.files for i in f.index):
            return d
    source=download(catalog(),'BS_URL',s)
    d={}
    for name in members(source):
        with open_member(source,name) as r:
            for t in f.itertuples():
                z=patch(r,t.x,t.y)
                if z is None:
                    continue
                i=str(t.Index)
                if i not in d or np.isfinite(d[i]).sum()<np.isfinite(z).sum():
                    d[i]=z
    np.savez_compressed(path,**d)
    return d
