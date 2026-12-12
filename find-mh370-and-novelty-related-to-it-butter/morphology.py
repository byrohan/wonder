"""Compare the shape of the 0.864 km² hole with other enclosed image holes."""
from grid import RESULTS,open_all,local,GEOD
from rasterio.windows import Window
from scipy.ndimage import label,find_objects,binary_erosion
from scipy.spatial import ConvexHull
from contacts import arc
from profiles import frame
from lines import write
import numpy as np, shapely,pandas as pd
def recover(d,q):
    # Only use the aggregate centre as the starting point. It need not fall inside.
    u,v=d.index(q.lon,q.lat)
    for r in [380,800,1600,3200,6400]:
        w=Window(v-r,u-r,2*r,2*r)
        a=d.read(1,window=w,boundless=True,fill_value=1)
        z,n=label(a==0,np.ones((3,3)))
        for k in np.flatnonzero(np.bincount(z.ravel())==q.pixels):
            if not k:continue
            y,x=np.where(z==k)
            if min(x.min(),y.min(),2*r-1-x.max(),2*r-1-y.max())<1:continue
            lon,lat=d.transform*(x+v-r+.5,y+u-r+.5)
            if abs(lon.mean()-q.lon)+abs(lat.mean()-q.lat)>2e-8:continue
            return lon,lat
    raise ValueError(q)
def metrics(d,q):
    lon,lat=recover(d,q)
    t,ne,nw,p=frame((q.lon,q.lat))
    z=np.c_[*t.transform(lon,lat)]
    hull=ConvexHull(z)
    h=z[hull.vertices]
    # Half-cell expansion, all four corners of each hull vertex.
    x0,y0=t.transform(q.lon+d.transform.a*.5,q.lat+d.transform.e*.5)
    points=np.concatenate([h+[i*x0,j*y0] for i in [-1,1] for j in [-1,1]])
    hull=ConvexHull(points)
    m=points[hull.vertices]
    g=shapely.Polygon(m).minimum_rotated_rectangle
    dx=np.diff(np.array(g.exterior.coords)[:3],axis=0)
    axes=np.linalg.norm(dx,axis=1)
    b=np.degrees(np.arctan2(*dx[axes.argmax()]))%180
    direction=np.degrees(np.arctan2(*ne))%180
    along,cross=np.ptp(m@np.c_[ne,nw],axis=0)
    return dict(rank=q.area_order,km2=q.km2,unfilled=round(q.none/q.pixels,6),
          long_m=round(axes.max(),2),short_m=round(axes.min(),2),along_m=round(along,2),cross_m=round(cross,2),
          fill=round(q.km2*1e6/g.area,5),convex_fill=round(q.km2*1e6/hull.volume,5),
          tangent_fill=round(q.km2*1e6/(along*cross),5),bearing=round(b,3),
          local_tangent=round(direction,3),obliquity=round(abs((b-direction+45)%90-45),3))
def run():
    df=pd.read_csv(RESULTS/'native.csv')
    ds=open_all()['tow']
    rows=[]
    for q in df.itertuples():
        if q.area_order==1:continue # 689 km² region too large for this local window method
        rows.append(metrics(ds,q))
    write('geometry',rows)
    a=pd.DataFrame(rows)
    print(a.sort_values('fill',ascending=False).head(10).to_string(index=False))
    print(a[a['rank']==7].to_string(index=False))
if __name__=='__main__':run()
