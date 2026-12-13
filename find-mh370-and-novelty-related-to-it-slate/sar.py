"""Independent check with the public AMSA search areas hosted by Geoscience Australia.
Fetch only the public GeoJSON. Retain no geometry in the results directory.
"""
from collections import defaultdict
from functools import lru_cache
import json
import re

import numpy as np
import pandas as pd
from pyproj import Transformer
import shapely as sh

from acquire import fetch,R,sha
from footprints import records
from bran import FILES,sample,local
from register import X,Y,invert
from transect import CAMERA
from swaths import margin_map,ZOOM
from overflight import origin,places,exposures,HOURS

URL='https://services1.arcgis.com/wfNKYeHsOyaFyPw3/ArcGIS/rest/services/Search_And_Rescue_Search_Area2014/FeatureServer/0/query?where=1%3D1&outFields=%2A&outSR=4326&f=geojson'
DIGEST='6989fa7171a092bbcf385ff6da1fc125714a57dff884670a7546c294db675dc1'
EA=Transformer.from_crs(4326,'+proj=laea +lon_0=97 +lat_0=-31 +ellps=WGS84 +units=km',always_xy=True)
CAL=np.datetime64('2014-03-07')


def dense(g):
    # Densify edges explicitly. Some extremely short segments of polygon
    # differences make GEOS segmentize lose vertices in this dataset.
    def ring(coords):
        a=np.array(coords)
        diff=np.diff(a,axis=0)
        n=np.maximum(1,np.ceil(np.linalg.norm(diff,axis=1)/.01).astype(int))
        row=np.repeat(np.arange(len(n)),n)
        frac=(np.arange(len(row))-np.repeat(n.cumsum()-n,n))/n[row]
        return a[row]+diff[row]*frac[:,None]
    if g.is_empty:return g
    if g.geom_type=='Polygon':
        q=sh.Polygon(ring(g.exterior.coords),[ring(k.coords) for k in g.interiors])
    else:
        q=sh.MultiPolygon([dense(p) for p in g.geoms if p.geom_type=='Polygon'])
    assert abs(q.area-g.area)<1e-8
    return q


def area(g):
    return sh.transform(dense(g),EA.transform,interleaved=False).area


@lru_cache(None)
def layers():
    blob=fetch('sar_all.json',URL)
    z=json.loads(blob)['features']
    print(len(z),'features',sha(blob))
    if sha(blob)!=DIGEST:
        print('Service response changed. Verify dates, counts, IDs and geometry before comparing.')
    assert len(z)==387
    a=defaultdict(list)
    for f in z:
        p=f['properties']
        day=int(re.match('D([0-9]+)',p['Name']).group(1))
        g=sh.geometry.shape(f['geometry'])
        assert g.is_valid
        a[day].append((p['FID'],g))
    assert set(a)==set(range(11,53))-{14,18,51}
    return a


@lru_cache(None)
def merged():
    by_day=layers()
    seen={}
    out={}
    audit=[]
    repeated=[]
    for d in sorted(by_day):
        all_rows=by_day[d]
        fresh=[]
        for fid,g in all_rows:
            n=sh.normalize(g)
            if n in seen:
                k,old=seen[n]
                repeated.append(dict(first_label=k,first_fid=old,repeated_label=d,repeated_fid=fid,km2=area(g)))
            else:
                seen[n]=d,fid
                fresh.append(g)
        raw=sh.union_all([g for _,g in all_rows])
        uniq=sh.union_all(fresh)
        out[d]=(raw,uniq)
        assert raw.is_valid and uniq.is_valid
        audit.append(dict(day=d,date=str(CAL+np.timedelta64(d,'D')),rows=len(all_rows),new_rows=len(fresh),
                     raw_km2=area(raw),first_only_km2=area(uniq),extra_km2=area(raw.difference(uniq))))
    return out,pd.DataFrame(audit),pd.DataFrame(repeated)


def charts():
    p=CAMERA().loc['pooled'].to_numpy()
    xy=invert(np.stack([X,Y],axis=-1),p)
    rows=[]
    shapes=merged()[0]
    for j in range(5):
        # Compare in whole display pixels. Refer to the visible chart area only.
        from scipy.ndimage import map_coordinates
        grid=(np.stack([Y,X],axis=0)+.5)*ZOOM-.5
        ref=map_coordinates(margin_map(j),grid,order=1)>=0
        for day,(u,_) in shapes.items():
            v=sh.transform(dense(u),local)
            sh.prepare(v)
            sar=sh.contains_xy(v,xy[...,0],xy[...,1])
            both=(ref&sar).sum()
            rows.append(dict(panel=j,day=day,chart=int(ref.sum()),layer=int(sar.sum()),overlap=both,
                             iou=both/(ref|sar).sum()))
    q=pd.DataFrame(rows)
    q.to_csv(R/'sar_chart.csv',index=False,float_format='%.7f')
    print(q.loc[q.groupby('panel').iou.idxmax()].round(4).to_string(index=False))


def check_anchors():
    obs=records().dropna(subset=['lon','lat'])
    rows=[]
    for day,group in obs.groupby(obs.day.astype(int)+1):
        for lag in [-1,0,1]:
            g=merged()[0].get(day+lag)
            if g is None:continue
            xy=local(group[['lon','lat']].to_numpy())
            a=sh.transform(dense(g[0]),local)
            z=sh.points(xy)
            h=sh.covers(a,z)
            m=sh.distance(z,a.boundary)*np.where(h,1,-1)
            for ph,margin,hit in zip(group.photo,m,h):
                rows.append(dict(day=day,lag=lag,photo=ph,km=margin,inside=int(hit)))
    q=pd.DataFrame(rows)
    q.to_csv(R/'sar_photos.csv',index=False,float_format='%.7f')
    print('Dated anchors',q[q.lag==0].groupby('day').inside.agg(['size','sum']))


def check_bran():
    g=merged()[0]
    rows=[]
    paths=[]
    where={k:places(*k) for k in FILES}
    layer=[sh.transform(dense(g[j][0]),local) for j in range(21,26)]
    t=origin()
    for (m,w),xy in where.items():
        z=[]
        for j,v in enumerate(layer):
            sh.prepare(v)
            h=sh.contains_xy(v,xy[j,...,0],xy[j,...,1])
            d=sh.distance(v.boundary,sh.points(xy[j]))
            z.append(np.where(h,d,-d))
        z=np.stack(z)
        b=t[['path','ring']].copy()
        b['model']=m
        b['wind']=w
        for j in range(5):b['d'+str(j)]=z[j,24]
        paths.append(b)
        for delta in (-13.2,-5.28,0,5.28,13.2):
            a=z>=delta
            q=a.sum(axis=2)
            for hr in (0,6,12):
                row=dict(model=m,wind=w,hour=hr,erode_km=delta,day_min=q.min(1).sum(),
                   day_max=q.max(1).sum(),item_min=a.all(axis=1).sum(),item_max=a.any(axis=1).sum(),
                   robust=a.all(axis=1).any(axis=0).sum())
                rows.append(exposures(a[:,4*hr],row))
    q=pd.DataFrame(rows)
    q.to_csv(R/'sar_bran.csv',index=False,float_format='%.7f')
    pd.concat(paths).to_csv(R/'sar_margin.csv',index=False,float_format='%.7f')
    print(q.query('erode_km==0 and hour==6').round(3).to_string(index=False))


if __name__=='__main__':
    _,table,dups=merged()
    table.to_csv(R/'sar_daily.csv',index=False,float_format='%.6f')
    dups.to_csv(R/'sar_repeats.csv',index=False,float_format='%.6f')
    print(table[table.rows!=table.new_rows].round(1).to_string(index=False))
    charts()
    check_anchors()
    check_bran()
