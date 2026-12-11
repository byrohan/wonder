"""Check directional conventions in other Irish wartime loss records."""
import hashlib
import re
import numpy as np
import pandas as pd
import ppigrf

from fetch import session,CACHE
from inventories import gsi
from losses import canonical
from navigation import GEOD,NM

WIID='https://www.arcgis.com/sharing/rest/content/items/d4b084c880b546fabe38345461b563d2/data'
# Modern reference proxies. Irish Lights AIS 2019, plus two Irish Lights
# station pages. (latitude degrees, minutes, west longitude degrees, minutes)
LIGHTS={
    'Rockabill':(53,35.811,6,.297),'Kish':(53,18.650,5,55.542),
    'NArklow':(52,53.862,5,55.263),'SArklow':(52,40.196,5,58.886),
    'Tuskar':(52,12.175,6,12.445),'Coningbeg':(52,3.198,6,38.567),
    'Hook':(52,7.424,6,55.770),'Daunt':(51,43.531,8,17.503),
    'Kinsale':(51,36.287,8,32.018),'Fastnet':(51,23.358,9,36.178),
    'Eagle':(54,17.022,10,5.564),'Tory':(55,16.357,8,14.964),
    'Fanad':(55,16.575,7,37.921),'Inishtrahull':(55,25.864,7,14.628),
    'Galley':(51,31.798,8,57.210),'Mine':(51,59.556,7,35.225)
}
MOBILE={'Kish','NArklow','SArklow','Coningbeg','Daunt'}
# Manual transcription from WIID place-of-loss fields. First direction/range
# if more than one, except where the reference is unavailable. No choosing
# the description closest to the surveyed point. Units are 32-point compass
# steps clockwise from north. Preserve fractional points.
OBS=[
    ('W01996','Rockabill',5.5,6),('W02024','Kish',7,8),
    ('W02039','Kish',5,8),('W02067','Rockabill',6,9.5),
    ('W02082','Rockabill',13.5,6),('W02101','Kish',7,8),
    ('W02803','NArklow',6,11),('W02830','SArklow',4,4),
    ('W02843','NArklow',4,12),('W03284','Coningbeg',13,12),
    ('W03324','Tuskar',21,7.75),('W03368','Hook',14,16),
    ('W03376','Tuskar',13,13),('W04192','Tuskar',15,20),
    ('W04206','Coningbeg',7,24),('W04719','Tuskar',17,4),
    ('W04904','Mine',8,12),('W05038','Coningbeg',20,23),
    ('W05119','Mine',15,16),('W05158','Mine',6,11),
    ('W06682','Eagle',15,28),('W07145','Inishtrahull',7,0),
    ('W07330','Tory',30,29),('W07428','Fanad',2,0),
    ('W07981','Daunt',30,12),('W08183','Daunt',8,20),
    ('W08300','Kinsale',10,12.5),('W08561','Kinsale',11.8,16),
    ('W08649','Fastnet',12,12),('W08735','Galley',7,12),
    ('W08855','Fastnet',10,18)
]


def inventory():
    p=CACHE/'wiid.csv'
    if not p.exists():
        CACHE.mkdir(parents=True,exist_ok=True)
        r=session.get(WIID,timeout=90)
        r.raise_for_status()
        assert b'Wreck Name' in r.content[:120]
        p.write_bytes(r.content)
    print('WIID',hashlib.sha256(p.read_bytes()).hexdigest())
    return pd.read_csv(p,encoding='utf-8-sig',dtype=str,keep_default_na=False).set_index('Wreck No')


def residuals():
    w=inventory()
    g=gsi()
    g['key']=g.vesselname.fillna('').map(canonical)
    rows=[]
    for ref,station,miles,points in OBS:
        row=w.loc[ref]
        year=int(row['Date_of_Loss_Year_Only'])
        key=canonical(row['Wreck Name'])
        match=g[(g.key==key)&(g.date_loss.dt.year==year)]
        if len(match)!=1:
            raise ValueError('Check match '+ref)
        t=match.iloc[0]
        tentative=bool(re.search('POSSIB|PROBAB|THOUGHT|MAY BE|[?]',
                                  (t.vesselname+' '+row['Wreck Name']).upper()))
        la,a,lo,b=LIGHTS[station]
        x,y=-lo-b/60,la+a/60
        az,_,distance=GEOD.inv(x,y,t.longitude,t.latitude)
        e,n,_=ppigrf.igrf(x,y,0,t.date_loss.to_pydatetime())
        dec=float(np.rad2deg(np.arctan2(e,n))[0])
        true=(az-11.25*points+180)%360-180
        mag=(true-dec+180)%360-180
        rows.append(dict(ref=ref,station=station,year=year,fixed=station not in MOBILE,
                         exact=row['Date of Loss']==t.date_loss.strftime('%d/%m/%Y'),
                         firm=not tentative,cardinal=(points%8)==0,nominal=miles,
                         nm=distance/NM,statute=distance/1609.344,
                         true=true,mag=mag,dec=dec))
    return pd.DataFrame(rows)


def summarize(d):
    records=[]
    fixed=d.fixed&d.firm
    for name,s in [('all',d),('fixed',d[d.fixed]),('fixed without tentative names',d[fixed]),
                   ('fixed firm at least 10 mi',d[fixed&(d.nominal>=10)]),
                   ('cardinal',d[d.cardinal]),('fixed firm cardinal',d[fixed&d.cardinal]),
                   ('fixed firm date match',d[fixed&d.exact]),
                   ('fixed firm 1917',d[fixed&(d.year==1917)]),
                   ('fixed firm date match 1917',d[fixed&d.exact&(d.year==1917)])]:
        records.append(dict(group=name,N=len(s),true_closer=(s.true.abs()<s.mag.abs()).sum(),
                        true_median=s.true.abs().median(),mag_median=s.mag.abs().median(),
                        median_signed=s.true.median(),nm_error=(s.nm-s.nominal).abs().median(),
                        statute_error=(s.statute-s.nominal).abs().median()))
    return pd.DataFrame(records)


def contrasts(d):
    """Compare within-record angular differences in the full and focal groups."""
    for key,a in [('all',d),('fixed firm',d[d.fixed&d.firm]),
                  ('fixed firm 1917',d[d.fixed&d.firm&(d.year==1917)])]:
        delta=a.true.abs()-a.mag.abs()
        sites=a.station.unique()
        loo=[np.median(delta[a.station!=s]) for s in sites]
        print(key,'stations',len(sites),'median paired improvement (deg), leave-one-station range',
              np.round([delta.median(),min(loo),max(loo)],2).tolist())


if __name__=='__main__':
    d=residuals()
    print(summarize(d).round(3).to_string(index=False))
    contrasts(d)
