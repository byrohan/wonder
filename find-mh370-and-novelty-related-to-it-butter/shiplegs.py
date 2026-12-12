"""Distance of public surface track segments to three records lookups, including Dec 2026."""
from datetime import datetime,timedelta
import numpy as np,json,shapely,pandas as pd
from grid import SITES,shapes,local,GEOD,ROOT,RESULTS
from stripcheck import P,BACK,BOX,A,B,L
from contacts import public
from shipcheck import CAP,H
from stripcheck import uv,distance

TRACK='https://raw.githubusercontent.com/trise5631/trise5631.github.io/0717e3541986280d1177bcb99ccef4be630c0a0e/tracking.js'
SHA='61b4d47964ddb8dd25749e4db39d84d9c52dbdeab7fc0017ef17dc7ad398bac6'

def segments():
    (ROOT/'night').mkdir(exist_ok=True,parents=True)
    trips=json.loads(public('night/captions.json',CAP,H).read_text())['trips']
    # The public tracker wraps a single JSON object. Read it solely as data.
    s=public('dec2026.txt',TRACK,SHA).read_text().strip()
    assert s.startswith('parse(') and s.endswith(')')
    raw=json.loads(s[6:-1])['data']['ARMADA 86 05']
    entries=[dict(utc=a[:16],lon=x,lat=y) for a,y,x,*_ in raw if a>='2026-12-05']
    trips.append(dict(ship='ARMADA 86 05',phase='ARMADA 86 05 P4',points=entries))
    for trip in trips:
        if trip['phase']=='TSYH':continue
        d=trip['points']
        times=np.array([datetime.fromisoformat(p['utc'])for p in d])
        coords=np.array([(q['lon'],q['lat'])for q in d])
        hours=np.array([z.total_seconds()/3600 for z in np.diff(times)])
        assert np.min(hours)>0
        kn=GEOD.inv(*coords[:-1].T,*coords[1:].T)[2]/1852/hours
        normal=(hours<=(.5 if trip['phase'].endswith('05 P4') else 1.))&(kn<25)
        yield trip['phase'],times,coords,hours,kn,normal

def sites():
    outlines=shapes('records')
    for site,pt in SITES.items():
        t=local(*pt)
        yield {6:'Z2L6',7:'22NW'}[site],t.transform,shapely.transform(outlines[site],t.transform,interleaved=False)
    yield 'R38',P.transform,shapely.Polygon(BOX)
def events():
    url='https://raw.githubusercontent.com/lilani-dk/mh370-open-search-map/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/layers/oi-2018-ship.geojson'
    q=public('events.geojson',url,'9f7673ff191776e068b3ea25973158336a043a3b06f384dd031f0726a9166d99')
    rows=[]
    for f in json.loads(q.read_text())['features']:
        r=f['properties']
        if r['after_official_end']:continue
        x,y=P.transform(*f['geometry']['coordinates'])
        km=distance(np.asarray(x),np.asarray(y),True)/1000
        rows.append(dict(from_utc=r['from_utc'],to_utc=r['to_utc'],km=round(km,4)))
    rows=sorted(rows,key=lambda z:z['km'])
    print('events',len(rows),rows[:2])
    pd.DataFrame(rows[:2]).to_csv(RESULTS/'ship_stops.csv',index=False)

def analyse():
    events()
    out=[];daily=[];samples={};windows=[];crossings=[]
    for site,project,mask in sites():
        for name,t,coords,hours,speed,normal in segments():
            pts=np.c_[*project(*coords.T)]
            lines=shapely.linestrings(np.stack([pts[:-1],pts[1:]],axis=1))
            # Distance to the actual polygon. Repeated position pairs count as points.
            d=np.minimum(shapely.distance(lines,mask),shapely.distance(shapely.points(pts[:-1]),mask))*.001
            for mode,select in [('all',normal),('slow',normal&(speed<=5))]:
                if not select.any():continue
                i=np.where(select,d,np.inf).argmin()
                out.append(dict(site=site,trip=name,mode=mode,total=len(lines),usable=select.sum(),excluded_jump=(~normal).sum(),
                    km=round(d[i],4),utc_start=t[i],utc_end=t[i+1],net_kn=round(speed[i],3),
                    h_under_5km=hours[select&(d<5)].sum(),h_under_10km=hours[select&(d<10)].sum(),
                    h_under_20km=hours[select&(d<20)].sum()))
            if site=='R38':
                grid=np.linspace(A,B,701)
                u,v=uv(*pts.T)
                for along in (0,L):
                    cand=((u[:-1]-along)*(u[1:]-along)<=0)&normal&(abs(v[:-1])<30000)&(np.diff(u)!=0)
                    for k in np.flatnonzero(cand):
                        f=(along-u[k])/(u[k+1]-u[k])
                        crossings.append(dict(phase=name,end='SW' if along==0 else 'NE',
                                      time_utc=(t[k]+(t[k+1]-t[k])*f).isoformat(timespec='minutes'),
                                      offset_NW_km=round(((1-f)*v[k]+f*v[k+1])/1000,3)))
                for mode,sel in [('slow',normal&(speed<=5)),('all',normal)]:
                    tree=shapely.STRtree(lines[sel])
                    loc=shapely.points(grid)
                    dst=shapely.distance(loc,lines[sel][tree.nearest(loc)])*.001
                    samples[name+' '+mode]=dst
                    # Repeat with only discrete positions, without joining them.
                    idx=np.flatnonzero(sel)[tree.nearest(loc)]
                    fixes=shapely.points(pts[np.r_[sel,False]|np.r_[False,sel]])
                    nearest=shapely.distance(loc,fixes[shapely.STRtree(fixes).nearest(loc)])*.001
                    windows.append(dict(trip=name,mode=mode,t0=min(t[idx]),t1=max(t[idx+1]),
                        nearest_axis_km=round(dst.min(),4),farthest_axis_km=round(dst.max(),4),
                        max_whole_km=round(dst.max()+.276,4),fix_only_max_whole_km=round(nearest.max()+.276,4),
                        kn_low=round(speed[idx].min(),3),kn_high=round(speed[idx].max(),3)))
                if name.endswith('05 P4'):
                    for day in sorted(set(k.date()for k in t[:-1])):
                        idx=np.array([k.date()==day for k in t[:-1]])&normal
                        i=np.where(idx,d,np.inf).argmin()
                        use=idx&(d<20.)
                        daily.append(dict(date=day,n=idx.sum(),min_km=round(d[i],4),utc=t[i],net_kn=round(speed[i],3),
                            under20_start=t[:-1][use][0] if use.any() else '',under20_end=t[1:][use][-1] if use.any() else ''))
    pd.DataFrame(windows).to_csv(RESULTS/'ship_windows.csv',index=False)
    pd.DataFrame(crossings).to_csv(RESULTS/'ship_ends.csv',index=False)
    table=pd.DataFrame(out)
    print(table[(table['mode']=='all')|((table['mode']=='slow')&(table.km<30))][['site','trip','mode','km','utc_start','net_kn','h_under_20km']].to_string(index=False))
    table.to_csv(RESULTS/'shiplegs.csv',index=False)
    pd.DataFrame(daily).to_csv(RESULTS/'december.csv',index=False)
    df=pd.DataFrame(samples)
    df.insert(0,'station_km',np.linspace(0,L,701)/1000)
    df.round(5).to_csv(RESULTS/'axis_ship.csv',index=False)
    for label in ['SEABED','ARMADA 78','ARMADA 86 05 P3','ARMADA 86 05 P4','']:
        v=df[[k for k in samples if k.startswith(label) and k.endswith(' all')]].min(axis=1)
        print(label,np.round([v.min(),v.max()],2),[sum(v<=r)for r in [5,10,15,20]])
from evidence import export
def bound():
    rows=[]
    for name,t,q,h,v,normal in segments():
        distances=GEOD.inv(*q.T,*np.tile(SITES[7],(len(q),1)).T)[2]*.001
        for limit in (30,40,60):
            # Scenario giving every point 10 km position freedom and 2 km to the full polygon.
            possible=(distances[1:]+distances[:-1]-1.852*limit*h)/2-12
            others=possible[h<79]
            rows.append(dict(trip=name,speed_kn=limit,segments=len(h),below_100km=(possible<100).sum(),
                   lowest_other_km=round(others.min(),4),record_max_kn=round(v.max(),3)))
    print(pd.DataFrame(rows).groupby('speed_kn').agg({'segments':'sum','below_100km':'sum','lowest_other_km':'min'}))
    export('ship_bounds',rows)

if __name__=='__main__':
    analyse()
    bound()
