"""A fixed benchmark and a local contrast scan for 5m *display* data."""
import numpy as np, pandas as pd, rasterio as rio
from pyproj import Transformer, Geod
from visibility import D,R,ROOT
P=Transformer.from_crs(4326,32746,always_xy=True).transform
B=Transformer.from_crs(32746,4326,always_xy=True).transform
G=Geod(ellps='WGS84')
# Existing R22 fit, using the separately generated contact chart estimates.
theta=np.radians(45.432001)
NE=np.array([np.sin(theta),np.cos(theta)])
NW=NE[::-1]*[-1,1]
O=P(94.45410,-33.87390)-NW*27.644
def project(x,y):
    u,v=P(x,y)
    a,b=u-O[0],v-O[1]
    return a*NE[0]+b*NE[1], a*NW[0]+b*NW[1]
def inv(s,t):
    return B(O[0]+NE[0]*s+NW[0]*t,O[1]+NE[1]*s+NW[1]*t)
# Four segments from Pink R6, conditional on those readings of GA 2022 Figure 3.
segments=np.array([(94.646917,-33.530225,95.015396,-33.217168),
(95.051627,-33.184621,95.093670,-33.147129),
(95.108843,-33.133314,95.377747,-32.902052),
(95.453160,-32.836722,95.500676,-32.796112)])
def features(k,offset=0):
    a=np.load(D/f'{k}_20_{offset}.npy')
    y,x,n,d,m,mode,l,h,avg,sd,diff,eq=a.T
    with rio.open(ROOT/f'{k}.tif') as ds:
        lon,lat=ds.transform*(x.astype(float)*20+10+offset,y.astype(float)*20+10+offset)
    return pd.DataFrame(dict(row=y.astype(int),col=x.astype(int),lon=lon,lat=lat,valid=n,unique=d,mode_count=m,mode=mode,span=h-l,avg=avg,sd=sd,gradient=diff,same=eq))
def dist_r6(s,t):
    # Distances on a UTM grid to four endpoint chords
    dist=np.full(len(s),np.inf)
    for a,b,c,d in segments:
        u,v=project(a,b);e,f=project(c,d); du,dv=e-u,f-v
        w=np.clip(((s-u)*du+(t-v)*dv)/(du**2+dv**2),0,1)
        dist=np.minimum(dist,np.hypot(s-u-w*du,t-v-w*dv))
    return dist
