"""Compare a nearby 1945 record with discrepancies in the same UKHO file series.

No report in this series supplies an identity for the unnamed candidate.
Distances are WGS84 approximations. Keep site-level records local.
"""
from hashlib import sha256
import re
import numpy as np
import pandas as pd
import cv2
from scipy.ndimage import label

from fetch import CACHE, GSI, catalog, download, session
from grids import members,open_member
from inventories import gsi,ukho
from losses import FIX,parse
from navigation import GEOD,association
from seabed import cutout,plane,MAL
from salvage import DATE

FILE=re.compile(r'\bH0*109/45\b')
LENGTH=re.compile(r'\bL(?:ENGTH|EN)?[. ]*(\d{2,3}) *F(?:T|EET)\b')
AXIS=re.compile(r'\b(?:D(?:IR(?:ECTION)?)?|LYING|LIES|ORIENTATION)[. ]*(\d{1,3}) */ *(\d{1,3})')
FOOT=.3048


def records(u):
    """Use the first H109/45 file marker and the first point following it.

    Stop at an explicit post-1945 date or a different file. Retain only
    nearby notes, and drop malformed reciprocal angles.
    """
    rows=[]
    for t in u.itertuples():
        marker=FILE.search(t.surveying_details)
        if not marker:
            continue
        z=t.surveying_details[marker.end():marker.end()+330]
        for m in DATE.finditer(z):
            y=int(m[3])
            if y>1945 or 45<y<100 or y<30:
                z=z[:m.start()]
                break
        z=re.split(r'\bH(?!0*109/45\b)\d{2,6}/\d{2}\b',z)[0]
        p=FIX.search(z)
        if not p or p.start()>200:
            continue
        more=FIX.search(z,p.end())
        if more:
            z=z[:more.start()]
        lat,lon=parse(p[1]),-parse(p[2])
        if not (48<lat<57 and -16<lon<-3):
            continue
        length=LENGTH.search(z)
        axis=AXIS.search(z)
        valid_angle=axis and abs(int(axis[2])-int(axis[1]))==180 and max(map(int,axis.groups()))<=360
        old_axis=int(axis[1])%180 if valid_angle else np.nan
        old_length=int(length[1])*FOOT if length else np.nan
        modern=('Global Positioning' in t.position_method and t.last_sensor=='acoustic sensor'
                and int(t.last_detection_year or 0)>=1990 and 'dead' not in t.status
                and 'lifted' not in t.status)
        km=GEOD.inv(t.longitude,t.latitude,lon,lat)[2]/1000
        rows.append(dict(uid=t.wreck_id,modern=modern,distance_km=km,offset=p.start(),
            old_length=old_length,old_axis=old_axis,sonar_length=t.sonar_length,
            orientation=t.orientation,longitude=lon,latitude=lat,approx='APPROX' in z))
    d=pd.DataFrame(rows)
    for name in ['sonar_length','orientation']:
        d[name]=pd.to_numeric(d[name],errors='coerce')
    d['ratio']=d.sonar_length/d.old_length
    d['axis_difference']=abs((d.orientation-d.old_axis+90)%180-90)
    return d


def geometry(X,Y,mask):
    idx,_=label(mask,np.ones((3,3)))
    keep=(idx>0)&(np.bincount(idx.ravel())[idx]>=2)
    a=np.column_stack((X[keep],Y[keep]))
    _,axes=np.linalg.eigh(np.cov(a.T))
    angle=np.rad2deg(np.arctan2(*axes[:,-1]))%180
    span=np.ptp(a@axes[:,-1])
    return int(keep.sum()),angle,span


def comparison(t):
    path=download(catalog(),'GRID_URL',MAL)
    for name in members(path):
        with open_member(path,name) as src:
            z,X,Y=cutout(src,t.x,t.y,300)
            h,base=plane(z,X,Y)
            print('relief, cells, grid axis and span along it')
            for q in [.4,.5,.6,.7,.8,1,1.5,2]:
                n,ang,span=geometry(X,Y,(np.hypot(X,Y)<100)&(h>=q))
                print(q,n,round(ang,2),round(span,2))


def preview(site):
    """Summarise the colour classes in an official graphic, never infer depths."""
    path=CACHE/'contact-preview.jpg'
    if not path.is_file():
        assert site.url_image.startswith(GSI+'/downloads/Marine/Data/Shipwrecks/Image/')
        r=session.get(site.url_image,timeout=90)
        r.raise_for_status()
        path.write_bytes(r.content)
    raw=path.read_bytes()
    print('preview SHA256',sha256(raw).hexdigest())
    if sha256(raw).hexdigest()!='902a0271f991fe2541d34541f5a9a4d75d48e994d7c5bd44f82e120a44dac25a':
        raise ValueError('Preview changed. Check the scale, window and colour ramp again.')
    a=cv2.imdecode(np.frombuffer(raw,np.uint8),cv2.IMREAD_COLOR)
    B,G,R=np.moveaxis(a.astype(float),-1,0)
    Y,X=np.indices(G.shape)
    region=(X>194)&(X<537)&(Y>300)&(Y<510)&(G>B+10)&(G>65)
    print('preview cutoff, pixels, grid axis and span along it')
    for c in [-70,-40,-10,0,10,20,30,40]:
        mask=region&(R>B+c)
        mark,_=label(mask,np.ones((3,3)))
        mask&=np.bincount(mark.ravel())[mark]>=8
        n,ang,pix=geometry(X,-Y,mask)
        print(c,n,round(ang,2),round(pix*450/609,2))


def summary(c):
    t=c[c.modern].copy()
    print('extracted, modern',len(c),len(t))
    for key,a in [('all',t),('offset under 100',t[t.offset<100]),
                  ('no APPROX',t[~t.approx]),('lengths',t[t.ratio>0])]:
        print(key,len(a),'gap percentiles (10 25 50 75 90)',
              np.round(a.distance_km.quantile([.1,.25,.5,.75,.9]).values,3))
    for key in ['ratio','axis_difference']:
        arr=t[key].dropna()
        print(key,len(arr),'percentiles',np.round(arr.quantile([.1,.25,.5,.75,.9]).values,3))
    return t


def main():
    u=ukho()
    site,_,_=association('VEDAMORE',gsi(),u)
    near=u.iloc[np.hypot(u.x-site.x,u.y-site.y).argmin()]
    assert not near['name']
    c=records(u)
    row=c[c.uid.eq(near.wreck_id)].iloc[0]
    distance=GEOD.inv(site.longitude,site.latitude,row.longitude,row.latitude)[2]/1000
    print('file markers, present contact gap km',u.surveying_details.str.contains(FILE).sum(),
          round(GEOD.inv(site.longitude,site.latitude,near.longitude,near.latitude)[2]/1000,3))
    print('nearest contact, old length and axis, modern/old length, separation km',
          np.round([row.old_length,row.old_axis,site.wrecklen_m/row.old_length,distance],3))
    t=summary(c)
    print('gaps at least that large',int((t.distance_km>=distance).sum()))
    comparison(site)
    preview(site)


if __name__=='__main__':
    main()
