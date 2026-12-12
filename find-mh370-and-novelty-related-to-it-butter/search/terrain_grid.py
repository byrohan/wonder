"""Work on the native bathymetry grid. Record support in distinct display products."""
from .spots import D,R,ROOT
from terrain_context import terrain
from grid import open_all,GEOD
from survey_arc import ga
from contacts import arc
import numpy as np
from scipy.interpolate import CubicSpline
from pyproj import Transformer
from rasterio.windows import Window
# Fixed survey-region crop in the public 150 m Web Mercator dataset.
R0,C0,NR,NC=16900,1200,9800,12500
F=Transformer.from_crs(4326,3857,always_xy=True)
B=Transformer.from_crs(3857,4326,always_xy=True)
X0=8835300+150*(C0+.5)
Y0=-1065000-150*(R0+.5)
KEYS=['tow','gp','dhj','auv']
def geo(i,j):
    return B.transform(X0+150.*j,Y0-150.*i)
def pix(x,y):
    u,v=F.transform(x,y)
    return (Y0-v)/150,(u-X0)/150
def gc():
    return np.load(D/'rows.npy')
def dem():return np.load(D/'floor.npy',mmap_mode='r')
def make_floor():
    with terrain() as t:
        assert t.crs.to_epsg()==3857
        assert np.allclose(t.xy(R0,C0),[X0,Y0])
        z=t.read(1,window=Window(C0,R0,NC,NR),masked=True).filled(np.nan)
        assert z.shape==(NR,NC)
        z[(z>0)|(z< -11000)]=np.nan
        np.save(D/'floor.npy',z)
        print('valid bathy points',np.isfinite(z).sum(),flush=True)
def make_rows():
    _,lat=geo(np.arange(NR),np.zeros(NR))
    c=ga();c=c[(c[:,0]>70)&(c[:,1]<-25)]
    c=c[np.argsort(c[:,1])]
    assert lat.min()>=c[0,1] and lat.max()<=c[-1,1]
    lon=CubicSpline(c[:,1],c[:,0])(lat)
    a=arc();l2=np.interp(lat,a[:,1],a[:,0])
    # Local axes use the slope of the smooth GA line, and exact grid spacings.
    c1=F.transform(lon,lat)[0];c2=F.transform(l2,lat)[0]
    mx=GEOD.inv(lon,lat,lon+150./111319.49079327358,lat)[2]
    my=GEOD.inv(lon,lat,lon,B.transform(c1,F.transform(lon,lat)[1]+150.)[1])[2]
    theta=np.arctan2(-np.gradient(c1)*mx/150.,my)
    rows=np.c_[lat,mx,my,theta,(c1-X0)/150.,(c2-X0)/150.]
    np.save(D/'rows.npy',rows)
    print('columns lat dx dy theta arc_col ref_col',np.round(rows[::2000],3))
def coverage():
    # Sample the native cell containing each bathymetry centre, in bounded windows.
    rows=gc()
    m=np.zeros((NR,NC),np.uint8);values={}
    import rasterio as rio
    from grid import take
    with rio.Env(GDAL_CACHEMAX=384*1024**2):
        layers=open_all()
        for idx,k in enumerate(KEYS):
            s=layers[k]
            for i in range(0,NR,96):
                stop=min(NR,i+96)
                # Only work within 80 km across the local arc. The full campaign
                # mask and any cut edge effects are audited separately.
                ref=rows[i:stop,4]
                ext=np.max(80000/(rows[i:stop,1]*np.cos(rows[i:stop,3])))
                start=max(0,int(ref.min()-ext));end=min(NC,int(ref.max()+ext)+1)
                for j in range(start,end,96):
                    j1=min(end,j+96)
                    lon,lat=geo(np.arange(i,stop)[:,None]+np.zeros((1,j1-j)),np.arange(j,j1)[None,:]+np.zeros((stop-i,1)))
                    z=take(s,lon,lat)
                    m[i:stop,j:j1]|=((z>0)&(z<256)).astype('u1')<<idx
            values[k]=int(((m&(1<<idx))>0).sum())
            print(k,values[k],flush=True)
    np.save(D/'layer.npy',m)
    counts=np.bincount(m.ravel(),minlength=16)
    print('mask',counts)
    with (R/'support_mask.csv').open('w') as f:
        print('bits,tow,gp,dhj,auv,centres',file=f)
        for i in range(1,16): print(i,*[(i>>j)&1 for j in range(4)],counts[i],sep=',',file=f)
if __name__=='__main__':
    make_rows();make_floor();coverage()
