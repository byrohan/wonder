"""Counterevidence for the top two exploratory loss associations."""
import re
import numpy as np
import pandas as pd

from navigation import association
from inventories import gsi,ukho
from fetch import CACHE,get,download,catalog
from grids import projection,members,open_member
from scipy.ndimage import map_coordinates,label,uniform_filter
from rasterio.windows import Window
import geopandas as gpd
from shapely.geometry import Point
from scan import run

CSO=('https://services-eu1.arcgis.com/BuS9rtTsYEV5C0xh/arcgis/rest/services/'
     'CSO_Local_Electoral_Areas_National_Statistical_Boundaries_2022_Ungeneralised_view/'
     'FeatureServer/3/query')


def chip(r,x,y,radius=225):
    assert projection(r)==32629
    i,j=r.index(x,y)
    if not (0<=i<r.height and 0<=j<r.width):
        return None
    cell=np.mean(r.res)
    k=round(radius/cell)
    z=r.read(1,window=Window(j-k,i-k,2*k+1,2*k+1),boundless=True,fill_value=0,
             out_dtype='float32')
    z[(z==r.nodata)|(z>=-.2)|(z<=-500)]=np.nan
    return z


def profile(z,cell,angle,band):
    n,m=z.shape
    a=np.deg2rad(angle)
    x,y=np.arange(-80,81),np.arange(-60,61)
    X,Y=np.meshgrid(x,y)
    xx=(X*np.cos(a)-Y*np.sin(a))/cell+(m-1)*.5
    yy=(Y*np.cos(a)+X*np.sin(a))/cell+(n-1)*.5
    v=map_coordinates(z,[yy,xx],order=1,cval=np.nan)
    h=np.nanmax(v[np.abs(y)<=5],axis=0)
    b=np.mean([np.nanmedian(v[(y*s>=band[0])&(y*s<=band[1])],axis=0) for s in (-1,1)],0)
    return x,h-b


def span(x,h,t):
    labels,n=label(h>=t)
    if n==0:
        return 0
    k=np.nanargmax(np.where(abs(x)<18,h,-np.inf))
    if labels[k]==0:
        return 0
    return int((labels==labels[k]).sum())


def osage(g,u,legs):
    t,b,h=association('OSAGE',g,u)
    s=t.survey_id
    print('Osage, metres from modern and earlier positions',round(np.hypot(t.x-b.x,t.y-b.y)),
          np.rint(np.hypot(h.x-t.x,h.y-t.y)).astype(int).tolist())
    path=download(legs,'GRID_URL',s)
    run(s)
    f=pd.read_csv(CACHE/(s+'.csv')).sort_values('score',ascending=False,kind='stable')
    q=f[np.hypot(f.x-t.x,f.y-t.y)<120].iloc[0]
    d=np.hypot(u.x-q.x,u.y-q.y)
    near=u.iloc[d.argmin()]
    print('distance to UKHO, UKHO sonar length, GSI length, historical length',
          round(d.min()),near.sonar_length,t.wrecklen_m,b.L)
    angle=float(re.search(r'LIES (\d+)/\d+ DEGS',near.surveying_details)[1])-90
    for name in members(path):
        with open_member(path,name) as r:
            z=chip(r,q.x,q.y)
            if z is None or not np.isfinite(z).any():
                continue
            print('Sheet',name,'pixel size',r.res)
            for rot in [0,-5,5]:
                results=[]
                for band in [(12,22),(18,30),(25,40)]:
                    x,height=profile(z,np.mean(r.res),angle+rot,band)
                    results.append([span(x,height,a) for a in [.5,1,1.5,2]])
                print('rotation',rot,'spans',results)


def jimmy(g,u,legs):
    t,b,h=association('JIMMY',g,u)
    assert len(h)==6
    path=get('county.json',CSO,dict(where="UPPER(COUNTY) LIKE '%WEXFORD%'",
             outFields='LEA_OFFICIAL',returnGeometry='true',outSR=4326,
             maxAllowableOffset=.00002,f='geojson'))
    county=gpd.read_file(path).to_crs(32629)
    for key,site,s in [('early',h.iloc[1],None),('filing',h.iloc[3],'GEO17_02'),
                       ('unnamed',t,t.survey_id)]:
        print(key,'county proxy (m), distance to candidate (m)',
              round(county.distance(Point(site.x,site.y)).min()),
              round(np.hypot(t.x-site.x,t.y-site.y)))
        if not s:
            continue
        source=download(legs,'GRID_URL',s)
        for name in members(source):
            with open_member(source,name) as r:
                z=chip(r,site.x,site.y)
                if z is None or not np.isfinite(z).any():
                    continue
                valid=np.isfinite(z)
                base=uniform_filter(np.where(valid,z,0.),11)
                base/=np.maximum(.001,uniform_filter(valid.astype('f'),11))
                yy,xx=np.indices(z.shape)-len(z)//2
                mask=np.hypot(yy,xx)*np.mean(r.res)<=100
                print(s,'cell, coverage, median depth, maximum high-pass relief',
                      np.round([np.mean(r.res),valid[mask].mean(),
                                np.nanmedian(-z[mask]),np.nanmax((z-base)[mask])],3))


if __name__=='__main__':
    g,u,legs=gsi(),ukho(),catalog()
    osage(g,u,legs)
    jimmy(g,u,legs)
