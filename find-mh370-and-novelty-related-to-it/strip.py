"""Sample Go Phoenix in coordinates along and across the R10 reference line."""
import numpy as np
import rasterio as rio
from pyproj import Transformer
from rasterio.windows import Window
from check_flat import axis
from fetch_sonar import paths
from sources import DATA
from terrain import bathy

PATH=DATA/'strip'
LO,HI=-200,180
STEP=5

def strip_centers():
    return (np.arange(LO*1000,HI*1000,STEP)+STEP/2,np.arange(-1500,1500,STEP)+STEP/2)

def sample(ds,fwd,utmx,utmy,fill):
    x,y=fwd.transform(utmx,utmy)
    c,r=(~ds.transform)*(x,y)
    i,j=np.floor(c).astype(int),np.floor(r).astype(int)
    win=Window(i.min(),j.min(),i.max()-i.min()+1,j.max()-j.min()+1)
    zs=ds.read(1,window=win,boundless=True,fill_value=fill)
    return zs[j-win.row_off,i-win.col_off]

def extract():
    PATH.mkdir(exist_ok=True)
    start,d=axis()
    q=np.array([d[1],-d[0]])
    along,cross=strip_centers()
    with rio.open(paths()[-1]) as ds,bathy() as ground:
        f=Transformer.from_crs(32746,ds.crs,always_xy=True)
        g=Transformer.from_crs(32746,ground.crs,always_xy=True)
        z=np.empty((len(along),len(cross)),dtype=np.uint8)
        # Bathymetry needs fewer samples. Downsample only after the sonar read.
        depth=np.empty((len(along)//5,len(cross)//5),dtype=np.float32)
        for j in range(0,len(along),1000):
            a=along[j:j+1000,None]
            x=start[0]+d[0]*a+q[0]*cross
            y=start[1]+d[1]*a+q[1]*cross
            z[j:j+len(a)]=sample(ds,f,x,y,0)
            depth[j//5:(j+len(a))//5]=sample(ground,g,x[2::5,2::5],y[2::5,2::5],np.nan)
        depth[(depth>0)|(depth< -9000)]=np.nan
        np.save(PATH/'phoenix.npy',z)
        np.save(PATH/'relief.npy',depth)
        print('shape',z.shape,'nonzero',np.count_nonzero(z),'243',np.sum(z==243))

if __name__=='__main__':
    extract()
