"""Audit the twelve highest scoring CE20_02 components against acquisition geometry
and matched backscatter samples. Output only group ranges, no site identifiers.
"""
import json

import geopandas as gpd
import numpy as np
import pandas as pd
from rasterio.windows import Window
import shapely as sh

from fetch import CACHE, catalog, get, download, NMS, UKHO, QUERY, WRECK
from grids import archive, change, members, open_member
from infrastructure import wells
from inventories import gsi, nms, ukho, xy, nearest
import scan

SURVEY='CE20_02'
BASE='https://infomar.marine.ie/arcgis/rest/services/INFOMAR/'
LINES=BASE+'TracklinesFeatureService/MapServer/11/query'
AREAS=BASE+'SurveyPolygons/FeatureServer/0/query'


def auxiliary():
    a=get('ce-tracks.json',LINES,dict(where="SURVEY='CE20_02'",
          outFields='SURVEY,LINE,LINETYPE,DAY,HEADING,MAXTIME,MINTIME',
          returnGeometry='true',outSR=32629,f='json',maxAllowableOffset=2))
    b=get('footprints.json',AREAS,dict(where='1=1',outFields='SURVEY_ID,YEAR',
          returnGeometry='true',f='geojson',outSR=4326,maxAllowableOffset=.001))
    lines=json.loads(a.read_bytes())['features']
    paths=[sh.MultiLineString(i['geometry']['paths']) for i in lines]
    fp=gpd.read_file(b).to_crs(32629)
    other=fp.loc[fp.SURVEY_ID!=SURVEY,'geometry'].to_numpy()
    return paths,other


def depths(r,x,y):
    ri,ci=r.index(x,y)
    size=40
    a=r.read(1,window=Window(ci-size,ri-size,2*size+1,2*size+1),
             boundless=True,masked=True).filled(np.nan)
    row,col=np.indices(a.shape)
    X,Y=r.transform*(col+ci-size+.5,row+ri-size+.5)
    dx,dy=X-x,Y-y
    distance=np.hypot(dx,dy)
    valid=np.isfinite(a)&(a<-.2)&(a>-500)
    ring=(distance>=95)&(distance<=175)&valid
    A=np.column_stack((np.ones(ring.sum()),dx[ring],dy[ring]))
    k,b,c=np.linalg.lstsq(A,a[ring],rcond=None)[0]
    h=a-(k+b*dx+c*dy)
    lifted=(distance<75)&valid&(h>=1)
    return -k,h[lifted].max(),X[lifted],Y[lifted]


def sample(r,x,y):
    a,b=change(32629,4326,x,y)
    z=np.array([k[0] for k in r.sample(np.column_stack((a,b)))])
    z[(z==0)|(z==r.nodata)]=np.nan
    return z


def measurements(frame,dbs):
    tracks,other=auxiliary()
    d=np.minimum.reduce([nearest(frame,db)[0] for db in dbs])
    dw=nearest(frame,wells())[0]
    obs=[]
    with open_member(archive(SURVEY),frame.grid.iloc[0]) as r:
        for j,(x,y) in enumerate(xy(frame)):
            origin=sh.Point(x,y)
            distances=sh.distance(tracks,origin)
            path=tracks[distances.argmin()]
            s=path.project(origin)
            p=path.interpolate(max(s-40,0))
            q=path.interpolate(min(s+40,path.length))
            bearing=np.arctan2(q.y-p.y,q.x-p.x)
            base,height,X,Y=depths(r,x,y)
            obs.append(dict(group='listed' if d[j]<=100 else 'unmatched',
                dmin_km=d[j]/1000,well_km=dw[j]/1000,
                other_sheet_km=sh.distance(other,origin).min()/1000,
                lines100=(distances<=100).sum(),lines250=(distances<=250).sum(),
                offset_m=distances.min(),proxy_deg=np.degrees(np.arctan2(distances.min(),base)),
                height_m=height,center_depth_m=base,heading=bearing,X=X,Y=Y))
    source=archive(SURVEY,'BS')
    name=next(n for n in members(source) if '_2m_' in n)
    with open_member(source,name) as r:
        assert r.crs.to_epsg()==4326
        for rec in obs:
            X,Y,h=rec.pop('X'),rec.pop('Y'),rec.pop('heading')
            target=sample(r,X,Y)
            rec['core']=np.nanmedian(target)
            rec['frac_weak']=np.nanmean(target[np.isfinite(target)] < -30)
            for offset in (100,150,200):
                bg=np.concatenate([sample(r,X+step*np.cos(h),Y+step*np.sin(h))
                                   for step in (-offset,offset)])
                rec[f'delta{offset}']=np.nanmedian(target)-np.nanmedian(bg)
    return pd.DataFrame(obs)


def run():
    legs=catalog()
    get('gsi.zip',WRECK)
    get('nms.json',NMS,dict(QUERY,orderByFields='OBJECTID',resultRecordCount=4000))
    get('wrecks.raw',UKHO)
    download(legs,'GRID_URL',SURVEY)
    download(legs,'BS_URL',SURVEY)
    scan.run(SURVEY)
    f=pd.read_csv(CACHE/(SURVEY+'.csv')).sort_values('score',ascending=False,kind='stable').head(12)
    assert f.grid.nunique()==1
    out=measurements(f,[gsi(),nms(),ukho()])
    group=out.groupby('group')
    print(group.size().to_string())
    stats=group.agg(['min','median','max']).astype(float).round(3).T
    print(stats.to_string())
    return stats


if __name__=='__main__':
    run()
