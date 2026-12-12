"""Rebuild WorldView-2 footprints from NASA CMR, compare aircraft photo metadata."""
import datetime as dt
from io import BytesIO
import json
import re
from collections import defaultdict

import numpy as np
import pandas as pd
import pyproj
import shapely as sh
from openpyxl import load_workbook
from scipy.optimize import minimize_scalar

from acquire import R, fetch, sha

EXCEL='https://www.dropbox.com/s/fynm1exhhcbvger/2017-11-26%20RNZAF%20Image%20Data.xlsx?dl=1'
HASH='29b45a26480810c4623a6861d133cfa9413a9275461c53cdf47948185804f783'
BASE='https://cmr.earthdata.nasa.gov/search/granules.umm_json?collection_concept_id='
Q='&temporal=2014-03-08T00:00:00Z,2014-04-05T23:59:59Z&bounding_box=75,-52,110,-24&page_size=100'
COLLECTIONS={'pan':'C2497398128-CSDA','ms':'C2497404794-CSDA'}
GEOD = pyproj.Geod(ellps='WGS84')
LAEA = pyproj.Transformer.from_crs(4326, '+proj=laea +lon_0=96 +lat_0=-28 +datum=WGS84',always_xy=True)
START = dt.datetime(2014,3,8)


def records():
    b=fetch('nz.xlsx',EXCEL,expected=HASH)
    sheet=load_workbook(BytesIO(b),data_only=True,read_only=True).active
    out=[]
    for fn,la,lo,stamp in list(sheet.values)[1:]:
        if not (la and lo):
            continue
        # Only the direction letters in six rows appear transposed.
        flags=la.strip()[-1]+lo.strip()[-1]
        assert flags in ('SE','ES')
        y,x=[float(re.sub(r'\s','',v.strip()[:-1])) for v in (la,lo)]
        assert 0<y<50 and 90<x<100
        tm=dt.datetime.strptime(stamp,'%Y:%m:%d %H:%M:%S:%f')
        out.append(dict(photo=int(fn[-10:-4]),stamp=tm,day=(tm-START).total_seconds()/86400,
                        lon=x,lat=-y,labels=flags))
    return pd.DataFrame(out)


def catalogue(kind):
    entries=json.loads(fetch(kind+'.json',BASE+COLLECTIONS[kind]+Q))
    assert entries['hits']==len(entries['items'])
    parts=[]
    for item in entries['items']:
        doc=item['umm']
        props={p['Name']:p['Values'][0] for p in doc['AdditionalAttributes']}
        time=dt.datetime.fromisoformat(doc['TemporalExtent']['SingleDateTime'].replace('Z',''))
        poly,=doc['SpatialExtent']['HorizontalSpatialDomain']['Geometry']['GPolygons']
        xy=[(p['Longitude'],p['Latitude']) for p in poly['Boundary']['Points']]
        assert xy[0]==xy[-1] and len(xy)==5
        name=doc['GranuleUR']
        parts.append(dict(date=str(time.date()),time=time,mode=kind,id=item['meta']['concept-id'],
                          strip=name.split('_')[2],part=name[-4:],gsd=float(props['Mean Ground Sample Distance']),
                          polygon=sh.Polygon(xy)))
    return pd.DataFrame(parts).sort_values(['time','part'])


def project(p):
    return sh.transform(p,LAEA.transform,interleaved=False)


def strip_polys(cat):
    return [sh.union_all(g.polygon.to_list()) for _,g in cat.groupby('date')]


def projected_area(poly):
    # Preserve the geographic straight-edge convention while changing CRS.
    return project(sh.segmentize(poly,0.001)).area*1e-6


def near(lon,lat,poly):
    # Independent minimization per edge, lon/lat-linear, WGS84 distances.
    if sh.contains_xy(poly,lon,lat):
        return 0.
    def distance(a,b):
        def f(t):
            return GEOD.inv(lon,lat,a[0]+t*(b[0]-a[0]),a[1]+t*(b[1]-a[1]))[2]
        return min(f(0),f(1),minimize_scalar(f,method='bounded',bounds=(0,1)).fun)
    return min(distance(a,b) for g in sh.get_parts(poly) for line in sh.get_rings(g)
               for a,b in zip(line.coords,list(line.coords)[1:]))/1000


def compute():
    photos=records()
    print('Located entries',len(photos),'reversed labels',photos.loc[photos.labels=='ES','photo'].tolist())
    print(photos.groupby(photos.stamp.dt.date).size())
    out=[]
    for kind in COLLECTIONS:
        c=catalogue(kind)
        assert c.groupby('strip').size().tolist()==[10,10]
        a,b=strip_polys(c)
        overlap=a.intersection(b)
        geod_area=abs(GEOD.geometry_area_perimeter(sh.orient_polygons(overlap))[0])/1e6
        areas=[projected_area(p) for p in (a,b,overlap)]
        print(kind,areas,geod_area,c.gsd.min(),c.gsd.max())
        out.append(dict(mode=kind,mar29_km2=areas[0],apr01_km2=areas[1],
                        common_km2=areas[2],geod_common_km2=geod_area,
                        min_gsd=c.gsd.min(),max_gsd=c.gsd.max()))
        path=R/f'{kind}_inventory.csv'
        c.assign(polygon=c.polygon.map(lambda p: sh.to_wkt(p,rounding_precision=9))).to_csv(path,index=False)
        if kind=='pan':
            assert abs(areas[2]-2136.16)<1
            for label,poly in [('mar29',a),('apr01',b)]:
                photos[label+'_km']=[near(x,y,poly) for x,y in zip(photos.lon,photos.lat)]
    pd.DataFrame(out).to_csv(R/'overlap.csv',index=False,float_format='%.6f')
    photos.to_csv(R/'sightings.csv',index=False,float_format='%.8f')
    print(photos[photos.day.between(21,22)].to_string(index=False))


if __name__=='__main__':
    compute()
