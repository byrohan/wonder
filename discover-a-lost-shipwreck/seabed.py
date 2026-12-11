"""Test alternative places reported for Vedamore against modern survey data."""
from hashlib import sha256
import json
import time
import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import Window
from scipy.ndimage import label
from scipy.spatial.distance import pdist
from shapely import Point,MultiLineString

from navigation import LIGHTS,variation,forecasts,association
from fetch import CACHE,session,get,catalog,download
from grids import archive,members,open_member,projection
from inventories import gsi,ukho,xy
from scan import scan,run

API='https://infomar.marine.ie/arcgis/rest/services/INFOMAR/'
SERVICE=API+'AllBathymetry/ImageServer/exportImage'
TRACKS=API+'TracklinesFeatureService/MapServer/10/query'
MAL='MAL21_01'
KRY='KRY21_03'


def cases():
    g,u=gsi(),ukho()
    t,_,w=association('VEDAMORE',g,u)
    assert len(w)==4
    mid=forecasts([variation(x,y) for _,x,y,_ in LIGHTS]).mean(axis=0)
    q=u.iloc[np.linalg.norm(xy(u)-mid,axis=1).argmin()]
    assert q['name']==''
    return dict(zip(['unnamed','contact','1953','1969','1983','1985'],
                    [(t.x,t.y),(q.x,q.y),*xy(w)]))


def tracklines(x,y):
    params=dict(where="SURVEYID IN ('MAL21_01','KRY21_03')",
                outFields='SURVEYID,LINEID,LINETYPE,DAY,HEADING',
                returnGeometry='true',outSR=32629,f='json',maxAllowableOffset=2)
    rows=json.loads(get('tracks21.json',TRACKS,params).read_bytes())['features']
    p=Point(x,y)
    for s in [MAL,KRY]:
        paths=[r for r in rows if r['attributes']['SURVEYID']==s]
        close=[r for r in paths if MultiLineString(r['geometry']['paths']).distance(p)<=60]
        print(s,'lines within 60 m / total',len(close),len(paths),
              'days',sorted(set(r['attributes']['DAY'] for r in close)))


def cutout(r,x,y,radius):
    i,j=r.index(x,y)
    k=int(round(radius/5))
    assert np.allclose(r.res,(5,5)) and projection(r)==32629
    z=r.read(1,window=Window(j-k,i-k,2*k+1,2*k+1),boundless=True,
             fill_value=0,out_dtype='float32')
    z[(z<=-500)|(z>=-.2)|(z==r.nodata)]=np.nan
    ri,ci=np.indices(z.shape)
    X,Y=r.transform*(ci+j-k+.5,ri+i-k+.5)
    return z,X-x,Y-y


def plane(z,dx,dy):
    radius=np.hypot(dx,dy)
    mask=(radius>=95)&(radius<=175)&np.isfinite(z)
    assert mask.sum()>1500
    A=np.column_stack((np.ones(mask.sum()),dx[mask],dy[mask]))
    a,b,c=np.linalg.lstsq(A,z[mask],rcond=None)[0]
    return z-(a+dx*b+dy*c),-a


def extent(z,dx,dy):
    h,base=plane(z,dx,dy)
    radius=np.hypot(dx,dy)
    ring=h[(radius>=95)&(radius<=175)]
    print('Base depth, maximum relief and ring p99 (m)',
          np.round([base,np.nanmax(h[radius<100]),np.nanpercentile(ring,99)],2))
    for q in [.4,.5,.6,.7,.8,1,1.5,2]:
        labels,_=label((radius<100)&(h>=q),np.ones((3,3)))
        ids,count=np.unique(labels[labels>0],return_counts=True)
        good=ids[count>=2]
        mask=np.isin(labels,good)
        pts=np.column_stack([dx[mask],dy[mask]])
        print('Threshold, patches, max centre separation',q,len(good),
              round(pdist(pts).max(),1) if len(pts)>1 else 0)


def original(p):
    x,y=p['unnamed']
    legs=catalog()
    assert KRY==association('VEDAMORE',gsi(),ukho())[0].survey_id
    for s in [MAL,KRY]:
        path=download(legs,'GRID_URL',s)
        hits=0
        for name in members(path):
            with open_member(path,name) as r:
                assert projection(r)==32629
                i,j=r.index(x,y)
                if 0<=i<r.height and 0<=j<r.width:
                    hits+=1
                    if s==MAL:
                        extent(*cutout(r,x,y,300))
        print(s,'sheets containing catalogue position',hits)
    run(MAL)
    f=pd.read_csv(CACHE/(MAL+'.csv')).sort_values('score',ascending=False,kind='stable')
    d=np.hypot(f.x-x,f.y-y).to_numpy()
    print(MAL,'proposals / nearest rank / distance (m)',len(f),1+np.argmin(d),round(d.min(),1))
    tracklines(x,y)


def mosaic(which,p):
    # Coarse windows only. The second sheet checks the outlying 1969 report.
    key,step,radius=('unnamed',20000,10000) if which==0 else ('1969',5000,4000)
    size=2*radius//5
    x,y=[round(a/step)*step for a in p[key]]
    bounds=x-radius,y-radius,x+radius,y+radius
    path=CACHE/f'mosaic{which}_4000.tif'
    if not path.exists():
        params=dict(f='image',bbox=','.join(map(str,bounds)),bboxSR=32629,imageSR=32629,
                    size=f'{size},{size}',pixelType='F32',format='tiff',
                    interpolation='RSP_NearestNeighbor',compression='LZ77',
                    adjustAspectRatio='false')
        time.sleep(5)
        r=session.get(SERVICE,params=params,timeout=180)
        r.raise_for_status()
        if r.content[:2] not in (b'II',b'MM'):
            raise ValueError('Expected a TIFF')
        path.write_bytes(r.content)
    with rasterio.open(path) as r:
        assert np.allclose(r.bounds,bounds,rtol=0,atol=.1) and r.shape==(size,size)
    return path


def evaluate(p):
    rows=[]
    for j in [0,1]:
        path=mosaic(j,p)
        print('Mosaic',j,sha256(path.read_bytes()).hexdigest())
        with rasterio.open(path) as r:
            detections,meta=scan(r,'composite','blend')
            print('area km² / detections',round(meta['km2'],3),len(detections))
            f=pd.DataFrame(detections).sort_values('score',ascending=False,kind='stable')
            for key,(x,y) in p.items():
                if (key=='1969')!=bool(j):
                    continue
                z,dx,dy=cutout(r,x,y,1010)
                inside=np.hypot(dx,dy)<=1000
                cover=np.isfinite(z[inside]).mean()
                d=np.hypot(f.x-x,f.y-y).to_numpy()
                near=f[d<=1000]
                rows.append(dict(case=key,coverage_pct=100*cover,proposals=len(near),
                                 nearest_m=d.min(),nearest_rank=1+np.argmin(d),
                                 max_score=near.score.max(),max_local_relief=near.hi.max()))
    return pd.DataFrame(rows)


if __name__=='__main__':
    p=cases()
    original(p)
    print(evaluate(p).round(3).to_string(index=False))
