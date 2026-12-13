"""Bridge wind observations during the carrier search, in Greenwich time.

Wind vectors point downwind, Cartesian east and north, in knots. Compare
the 20CRv3 surface ensemble mean at each observation's own space and time.
"""
from dataclasses import dataclass
from functools import lru_cache
import re
from datetime import datetime,timedelta
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator
import pymupdf
from ocean_logs import NAV,FILES,get
from reanalysis import load
from tracks import unit
from drifters import SITES,DURATION
from gaps import CLOCK,definition

ARCHIVE=NAV.replace('NAVIG/','WEATHER/')
FILES['WX']=('WEATHER.pdf',ARCHIVE+'WEATHER.PDF','605ec808f57aaa51fb732e3308bb1b7e7b4003f309f4d03ffbcfa62962a7fe7f')
FILES['EXPLAIN']=('WXEXPLAN.pdf',ARCHIVE+'WXEXPLAN.PDF','15b546efadec19e40a781b33b6348d29b04402b2c23a5a5bb109ff4586d0b970')
COMPASS='n nxe nne nexn ne nexe ene exn e exs ese sexe se sexs sse sxe s sxw ssw swxs sw swxw wsw wxs w wxn wnw nwxw nw nwxn nnw nxw'.split()
REF=np.datetime64('1937-07-13T11:30')
SEC=int(REF.astype('datetime64[s]').astype('int64'))
END=float(CLOCK['18pm'][1])
CARRIER=('LEX','LAMSON','DRAYTON','CUSHING')
SAMPLE=('east','rain14','rain15')


@lru_cache(maxsize=6)
def field(year=1937,spread=False):
    zero,lat,lon,_,data=load(year,spread=spread)
    base=int(zero.astype('datetime64[s]').astype('int64'))
    return RegularGridInterpolator((base+10800*np.arange(len(data)),lat,lon),data)


def at(sec,xy,year=1937,spread=False):
    x,y=np.moveaxis(np.asarray(xy),-1,0)
    return field(year,spread)((sec,y/60,x/60+180))


@dataclass
class Reading:
    ship: str
    page: int
    stamp: str
    hour: float
    xy: np.ndarray
    wind: np.ndarray
    speed: int
    code: str
    weather: str
    vis: int
    sea: int


@lru_cache(maxsize=1)
def bridge():
    get('EXPLAIN')
    records=[]
    with pymupdf.open(get('WX')) as pdf:
        for page in pdf:
            for r in page.get_text().splitlines():
                if not re.match(r'^[A-Z ]{8}193707\d{6}',r):
                    continue
                stamp=r[8:20]
                if r[:8].strip() not in CARRIER+('ITASCA','ONTARIO'):
                    continue
                hh,mm=int(stamp[8:10]),int(stamp[10:])
                assert (hh<24 or (hh==24 and mm==0)) and mm<60
                point=datetime.strptime(stamp[:8],'%Y%m%d')+timedelta(hours=hh,minutes=mm)
                t=(point-datetime(1937,7,13,11,30)).total_seconds()/3600
                if not -300<=t<=END+10:
                    continue
                assert re.match(r'^\d{12}$',r[44:56]),r
                a,b=map(float,r[56:77].split())
                code=r[77:85].strip()
                v=int(r[85:91])
                if code.isdigit():
                    direction=float(code)
                elif code in COMPASS:
                    direction=11.25*COMPASS.index(code)
                else:
                    # Missing direction or unusual transcription, no imputation.
                    continue
                xy=np.array([b-180,a])*60
                records.append(Reading(r[:8].strip(),page.number+1,stamp,t,xy,
                                       -v*unit(direction),v,code,r[124:133].strip(),
                                       int(r[155:164]),int(r[164:175])))
    return records


def observed(ship):
    q=[r for r in bridge() if r.ship==ship and -6<=r.hour<=END+8]
    assert len(q)>0
    t=np.array([r.hour for r in q])
    assert np.all(np.diff(t)>0)
    wind=np.array([r.wind for r in q])
    xy=np.array([r.xy for r in q])
    return t,wind,xy


def interp(times,t,y):
    return np.stack([np.interp(times,t,z) for z in y.T],axis=-1)


def bearing(w):
    return round(float(np.degrees(np.arctan2(*-w))%360),1)


def describe(v):
    w=np.mean(v,axis=0)
    return np.round(w,2).tolist(),float(np.linalg.norm(w).round(2)),bearing(w)


def report():
    print('UTC times via TIMEZ. Speed of mean vector and meteorological source direction')
    for k in CARRIER:
        t,obs,xy=observed(k)
        print(k,'limits and maximum gap in hours',t[0],t[-1],np.max(np.diff(t)))
        good=(t>=definition('east')[1])&(t<=END)
        z=at(SEC+t[good]*3600,xy[good])
        v=obs[good]
        print(k,len(v),'bridge',describe(v),'20CR',describe(z),'bias',np.round((z-v).mean(axis=0),2),
              'rms',np.sqrt(np.mean(np.sum((z-v)**2,axis=1))).round(2))
        for case in SAMPLE:
            origin=definition(case)[1]
            select=(t>=origin)&(t<=END)
            d=np.linalg.norm(xy[select]-SITES[case],axis=-1)
            print('  ',case,'distance to centroid p10,50,90 NM',np.round(np.percentile(d,[10,50,90]),1))
    print('LEX by local date. Number, observed vs reanalysis and difference in mean vectors')
    t,v,xy=observed('LEX')
    for i in range(6):
        m=(t>=i*24)&(t<(i+1)*24)&(t<=END)
        z=at(SEC+t[m]*3600,xy[m])
        print(13+i,int(sum(m)),describe(v[m]),describe(z),np.round((z-v[m]).mean(axis=0),2))
    print('Exposure at each polygon centroid from its own start to last flight')
    for key in SAMPLE:
        a=definition(key)[1]
        ts=np.linspace(a,END,2001)
        ws=at(SEC+3600*ts,SITES[key])
        obs=interp(ts,t,v)
        sigma=at(SEC+3600*ts,SITES[key],spread=True)
        print(key,'20CR',describe(ws),'component spreads',np.round(sigma.mean(axis=0),2),
              'LEX',describe(obs),'hours',round(END-a,3))


if __name__=='__main__':
    report()
