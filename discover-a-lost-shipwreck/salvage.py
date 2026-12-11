"""How far are salvor-related positions from later acoustic positions?

The extraction is a diagnostic on note text. It does not assert that a
given coordinate is a fix made by the company named in the same clause.
"""
import re
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from fetch import CACHE
from inventories import gsi,ukho,decimal
from losses import parse
from navigation import GEOD,association

DATE=re.compile(r'(?<![\d\.])(\d{1,2})\.(\d{1,2})\.(\d{2}(?:\d{2})?)(?!\d)')
CREDIT=re.compile(r'\bBEA[ZS]LEY\b',re.I)
PT=re.compile(r'(?<![\d.])(\d{4}(?:\d{2})?(?:\.\d+)?)\s*N[,\s]+(\d{4,7}(?:\.\d+)?)\s*([WE])\b')


def load():
    # Retain the full UKHO extract here, including sites outside the pilot.
    w=pd.read_csv(CACHE/'wrecks.raw',compression='zip',sep='\t',quoting=3,
                  dtype=str,keep_default_na=False)
    w=w[w.surveying_details.str.contains(CREDIT)].copy()
    for k in ['latitude','longitude']:
        w[k]=decimal(w[k].str.strip('"'))
    for k in w.columns.difference(['latitude','longitude']):
        w[k]=w[k].str.slice(1,-1).str.strip()
    return w


def parse_lon(s):
    if len(s.split('.')[0]) in [5,7]:
        return int(s[0])*100+parse(s[1:])
    return parse(s)


def extract(w):
    rows=[]
    for u in w.itertuples():
        for i,m in enumerate(CREDIT.finditer(u.surveying_details)):
            lead=u.surveying_details[:m.start()]
            pts=list(PT.finditer(lead))
            if not pts:
                continue
            p=pts[-1]
            gap=lead[p.end():]
            if len(gap)>290 or CREDIT.search(gap) or DATE.search(gap):
                continue
            ds=list(DATE.finditer(lead[:p.start()]))
            if not ds:
                continue
            h=ds[-1]
            n=int(h[3])
            y=n if n>100 else (2000+n if n<25 else 1900+n)
            if y<1930 or y>=1995:
                continue
            lat=parse(p[1])
            lon=parse_lon(p[2])*(-1 if p[3]=='W' else 1)
            distance=GEOD.inv(lon,lat,u.longitude,u.latitude)[2]
            if not np.isfinite(distance):
                continue
            modern=('Global Positioning' in u.position_method and u.last_sensor=='acoustic sensor'
                    and int(u.last_detection_year or 0)>=1990 and 'dead' not in u.status
                    and 'lifted' not in u.status)
            text=lead[h.end():]
            whole=all(abs(x*60-round(x*60))<1e-7 for x in (lat,lon))
            rows.append(dict(uid=u.wreck_id,seq=i,year=y,modern=modern,whole=whole,
                        distance=distance/1000,gap=len(gap),span=len(text),decca='DECCA' in text,
                        specific=bool(re.search(r'LOCATED|FOUND|WRECK|SALV|SURVEY|\bWK\b',text))))
    return pd.DataFrame(rows)


def rounding_km(x,y,lon,lat):
    """Geodesic distance to a half-minute rounding box, checking all edges."""
    d=1/120
    if abs(x-lon)<=d and abs(y-lat)<=d:
        return 0.
    def distance(a,b):
        return GEOD.inv(x,y,a,b)[2]/1000
    values=[]
    for sign in [-1,1]:
        values.extend([distance(lon+sign*d,lat+side*d) for side in [-1,1]])
        for fun in [lambda t:distance(lon+sign*d,lat+t),lambda t:distance(lon+t,lat+sign*d)]:
            values.append(minimize_scalar(fun,bounds=(-d,d),method='bounded',
                                          options=dict(xatol=1e-12)).fun)
    return min(values)


def report():
    a,b,fixes=association('VEDAMORE',gsi(),ukho())
    x,y=a.longitude,a.latitude
    distances=[]
    for f in fixes.iloc[:2].itertuples():
        dist=GEOD.inv(x,y,f.lon,f.lat)[2]/1000
        distances.append(dist)
        print('Geodesic km, minimum allowing half a minute per axis',
              round(dist,3),round(rounding_km(x,y,f.lon,f.lat),3))
    w=load()
    f=extract(w)
    print('records mentioning salvor, mentions selected, modern mentions',
          len(w),len(f),int(f.modern.sum()))
    d=f[f.modern].sort_values(['year','seq']).drop_duplicates('uid')
    assert b.wreck_id not in d.uid.values
    early=d[d.year<1960]
    print('early notes by year',early.year.value_counts().to_dict(),
          'mentioning Decca',early.decca.sum())
    rows=[]
    for label,s in [('all',d),('before 1960',early),('whole minute',d[d.whole]),
                    ('other precision',d[~d.whole]),('short clauses',d[(d.span<150)&(d.gap<120)]),
                    ('specific wording',d[d.specific]),('below 10 km',d[d.distance<10])]:
        q=s.distance.quantile([.1,.5,.9])
        rows.append(dict(sample=label,n=len(s),whole=s.whole.sum(),
                         p10=q[.1],median=q[.5],p90=q[.9],maximum=s.distance.max(),
                         at_least_first=(s.distance>=distances[0]).sum(),
                         at_least_second=(s.distance>=distances[1]).sum()))
    return pd.DataFrame(rows).round(3)


if __name__=='__main__':
    print(report().to_string(index=False))
