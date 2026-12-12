"""Independent track reconstruction from MH370-CAPTION's public ship positions.

Inputs are snapshots in F. Lilani's map repo at the pinned revision in sources.py.
Report only aggregates. Do not treat support-vessel AIS as vehicle telemetry.
"""
from functools import lru_cache
import json
import numpy as np
import pandas as pd
from pyproj import Geod
import shapely as sh
from shapely.geometry import Point
from scipy.optimize import brentq
from geo import fwd,write_csv
from sources import digest
from later_sources import source
from context import first

SPHERE=Geod(a=6371008.8,f=0)
WGS=Geod(ellps='WGS84')
CENTERS={'north':(94.45410,-33.87390),'south':(87.82790,-37.94154)}
SITES={k:Point(*fwd.transform(*p)) for k,p in CENTERS.items()}
TOTAL=7571.
DIGESTS={'caption-phases.json':'f9b9271da2a52400f8ec4c2b5150454d32a45ffb79de80aed3ad1fb0c470415b',
         'caption-positions.json':'072ff7a3f7e35ebd586dbfec2decc631e5cf225202e69e3a9a587f4534101e8d'}

def trips():
    for name,sha in DIGESTS.items():
        p=source(name)
        assert digest(p)==sha
        book=json.loads(p.read_text())
        if 'trips' in book:
            for g in book['trips']:
                if g['ship']=='SEABED CONSTRUCTOR':
                    yield '2018',g['phase'],g['points']
                elif g['ship'].startswith('ARMADA'):
                    yield '2025-26',g['phase'],g['points']
        else:
            df=pd.DataFrame(book['positions'])
            for ship,g in df.groupby('ship'):
                yield 'Dec2026',ship,g.to_dict('records')

@lru_cache(maxsize=1)
def all_segments():
    tables=[]
    for season,phase,obs in trips():
        d=pd.DataFrame(obs)
        d.utc=pd.to_datetime(d.utc)
        a=d.iloc[:-1].reset_index(drop=True)
        b=d.iloc[1:].reset_index(drop=True)
        dt=(b.utc-a.utc)/pd.Timedelta(hours=1)
        assert (dt>0).all()
        t=a.utc+(b.utc-a.utc)/2
        q=pd.DataFrame(dict(season=season,phase=phase,start=a.utc,end=b.utc,hours=dt,mid=t,
                            x=a.lon,y=a.lat,x2=b.lon,y2=b.lat))
        q['inside']=True
        for k in [a,b]:
            q['inside'] &= k.lon.between(88,100,inclusive='neither')&k.lat.between(-40,-30,inclusive='neither')
        for name,g in [('sph',SPHERE),('ell',WGS)]:
            q[name]=g.inv(a.lon,a.lat,b.lon,b.lat)[2]/1852/dt
        tables.append(q)
    return pd.concat(tables,ignore_index=True)

def scheduled(t,offset):
    # Date-only boundaries, classified by interval midpoint. Test UTC to MYT.
    local=t+pd.Timedelta(hours=offset)
    return ((local>='2025-03-25')&(local<'2025-03-29'))|((local>='2025-12-31')&(local<'2026-01-24'))

def in_region(season,gap=2.5):
    d=all_segments()
    return d[(d.season==season)&d.inside&(d.hours<=gap)].copy()

def geoms(d,transform=fwd):
    x,y=transform.transform(d.x,d.y)
    x2,y2=transform.transform(d.x2,d.y2)
    a=np.column_stack((x,y))
    b=np.column_stack((x2,y2))
    return sh.linestrings(np.stack((a,b),axis=1))

def ring(lines,km):
    # Exact planar polyline buffers, with arcs approximated by 128 sides.
    return sh.union_all(sh.buffer(lines,1000*km,quad_segs=32))

def km2(g):
    return g.area/1e6

def fit(lines):
    return brentq(lambda k:km2(ring(lines,k))-TOTAL,.1,30,xtol=.00001)

def metrics(d,g):
    return dict(n=len(d),hours=round(d.hours.sum(),2),start=str(d.start.min()),end=str(d.end.max()),
                km2=round(km2(g),2),**{k+'_km':round(g.distance(v)/1e3,3) for k,v in SITES.items()})

def calibration():
    reference=first('oi-2025-ship')
    scores=[]
    fits=[]
    for gap in [2.5,1]:
        all_=in_region('2025-26',gap)
        for metric in ['sph','ell']:
            for threshold in [5,3,7]:
                if (gap!=2.5 or metric!='sph') and threshold!=5:
                    continue
                d=all_[all_[metric]<threshold]
                lines=geoms(d)
                full=ring(lines,2.5)
                settings=dict(gap=gap,speed=threshold,metric=metric)
                for offset in [0,6,8]:
                    active=scheduled(d.mid,offset)
                    a=d[active]
                    b=d[~active]
                    window=ring(geoms(a),2.5)
                    outside=ring(geoms(b),2.5)
                    scores.append(dict(**settings,offset=offset,segments=len(d),active=len(a),
                       extra=len(b),active_hours=a.hours.sum(),extra_hours=b.hours.sum(),
                       before_first=int((b.mid+pd.Timedelta(hours=offset)<'2025-03-25').sum()),
                       all_km2=round(km2(full),2),active_km2=round(km2(window),2),
                       outside_only_km2=round(km2(full.difference(window)),2),
                       active_only_km2=round(km2(full.difference(outside)),2),
                       common_km2=round(km2(window.intersection(outside)),2),
                       supplied_map_km2=round(km2(reference),2),
                       supplied_map_iou=round(km2(full.intersection(reference))/km2(full.union(reference)),4)))
                    if gap==2.5 and metric=='sph' and offset==0:
                        k=fit(lines)
                        subset=geoms(a)
                        h=fit(subset)
                        combined,proper=ring(lines,k),ring(subset,h)
                        joint=km2(combined.intersection(proper))
                        fits.append(dict(**settings,all_width_km=round(k,5),scheduled_width_km=round(h,5),
                                         intersect_km2=round(joint,2),iou=round(joint/(2*TOTAL-joint),5),
                                         exchanged_km2=round(TOTAL-joint,2),
                                         north_all_km=round(combined.distance(SITES['north'])/1000,2),
                                         north_scheduled_km=round(proper.distance(SITES['north'])/1000,2)))
    write_csv('ship_calibration.csv',scores)
    write_csv('ship_fit.csv',fits)
    print(scores[0])
    print(fits[0])

def distances():
    out=[]
    for season in ['2018','2025-26','Dec2026']:
        for gap in [1,2.5]:
            d=in_region(season,gap)
            for selection in ['all','schedule'] if season=='2025-26' else ['all']:
                if selection=='schedule':
                    d=d[scheduled(d.mid,0)]
                for speed in [3,5,7,10,99]:
                    a=d[d.sph<speed]
                    lines=geoms(a)
                    for label,point in SITES.items():
                        sep=sh.distance(lines,point)
                        if not len(sep):
                            continue
                        i=int(sep.argmin())
                        b=a.iloc[i]
                        out.append(dict(season=season,span=selection,gap=gap,max_kn=speed,site=label,
                            intervals=len(a),hours=a.hours.sum(),min_km=round(sep[i]/1000,3),
                            nearest_start=str(b.start),nearest_end=str(b.end),speed=round(b.sph,2),
                            phase=b.phase))
    write_csv('ship_distances.csv',out)

if __name__=='__main__':
    distances()
    calibration()
