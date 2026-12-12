"""Extract sonar cross-track windows without using ranges. North-east along, SE across."""
from .fields import *
from .terrain_grid import KEYS
from .panels import fetch,layer
from grid import open_all,local,take
from pyproj.enums import TransformDirection
from scipy.ndimage import median_filter
import rasterio as rio
TILES=D/'stripes';TILES.mkdir(exist_ok=True)
def samples():
    for c in contacts():
        if c['CONTACT_RE'][:2] in ['FD','FE','FS','HH','RM']:
            yield 'C%02d'%c['id'],*c['lonlat'],'tow'
    yield from layer([n[0]for n in cases() if n[0].startswith('H')])
    for key,lon,lat in cases():
        if key.startswith(('L','T','S','N','P','D')):yield key,lon,lat,'gp' if key[0]in 'LNP' else 'tow'
def extract(lon,lat,s,step=5):
    y,x=pix(lon,lat);row=gc()[round(y)]
    theta=row[3];a=np.arange(-3000,3000,step)+step/2
    across=a[None,:];along=-a[:,None]
    east=np.cos(theta)*across+np.sin(theta)*along
    north=-np.sin(theta)*across+np.cos(theta)*along
    ll=local(lon,lat).transform(east,north,direction=TransformDirection.INVERSE)
    val=take(s,*ll)
    assert val.max()<256
    return np.ascontiguousarray(val,dtype=np.uint8)
def main():
    t=time.time()
    with rio.Env(GDAL_CACHEMAX=384*1024**2):
        sources=open_all()
        for j,(key,x,y,name)in enumerate(samples()):
            dest=TILES/(key+'.npy')
            if dest.exists():continue
            a=extract(x,y,sources[name])
            np.save(dest,a)
            if j%10==0:print(key,j,round(time.time()-t,2),flush=True)
if __name__=='__main__':main()
