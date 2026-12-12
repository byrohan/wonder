"""Measure disk support in native sonar, including every pixel centre, and clearance."""
import numpy as np,pandas as pd
from grid import local,open_all
from .terrain_grid import R,D,KEYS,gc,dem
from rasterio.windows import Window
from .fields import cases
from pyproj.enums import TransformDirection
def data(lon,lat,s,r=1500):
    # Independent of DEM. ±0.022° suffices at latitudes <41°S.
    y0,x0=s.index(lon-.022,lat+.022);y1,x1=s.index(lon+.022,lat-.022)
    if y1<0 or x1<0 or y0>=s.height or x0>=s.width:return
    y0=max(y0,0);x0=max(x0,0)
    y1=min(y1+1,s.height);x1=min(x1+1,s.width)
    z=s.read(1,window=Window(x0,y0,x1-x0,y1-y0))
    xx,yy=s.transform*(np.arange(x0,x1)+.5,np.arange(y0,y1)[:,None]+.5)
    return xx,yy,z
def measure(lon,lat,layers):
    xy=local(lon,lat)
    values={}
    for k in KEYS:
        cols={f'{k}_nearest':1500.,f'{k}_missing':0.}
        for r in [150,250,500,1000]:cols.update({f'{k}_n{r}':0,f'{k}_pos{r}':0})
        d=data(lon,lat,layers[k])
        if d:
            lon2,lat2,z=d
            ok=(z>0)&(z<256)
            x,y=xy.transform(lon2,lat2)
            dist=np.hypot(x,y)
            if np.any(ok):
                cols[k+'_nearest']=min(1500.,dist[ok].min())
                cols[k+'_missing']=min(1500.,dist[~ok].min(initial=np.inf))
                for r in [150,250,500,1000]:
                    m=dist<=r
                    cols[f'{k}_n{r}']=m.sum();cols[f'{k}_pos{r}']=(m&ok).sum()
                knots=z[ok&(dist<250)]
                if len(knots):
                    cols[k+'_median']=np.median(knots)
                    cols[k+'_sd']=np.std(knots)
                    cols[k+'_lo'],cols[k+'_hi']=np.percentile(knots,[5,95])
        values.update(cols)
    return values
def main():
    layers=open_all();rows=[]
    for j,(name,lon,lat) in enumerate(cases()):
        rows.append(dict(key=name,**measure(lon,lat,layers)))
        if j%25==0:print(j,flush=True)
    df=pd.DataFrame(rows)
    df.to_csv(R/'native.csv',index=False,float_format='%.4f')
    print(df[['key','tow_nearest','gp_nearest','dhj_nearest','auv_nearest','tow_missing','gp_missing']].round(0).head(15))
if __name__=='__main__':main()
