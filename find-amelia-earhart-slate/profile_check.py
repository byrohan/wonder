"""Can an hourly surface observation constrain local motion at 1,000 feet?

Validate out of station. No wind in these soundings is from Earhart's flight.
"""
import numpy as np
from soundings import EPOCH,DIR,IDS,LEVELS,load,values,ROT
import re

# Times in UTC. Last surface value here is from the ship at 21:30.
# Noon island launches are a separate check, not a measurement at 19:30.
ITASCA=np.array([[17.5,90,11],[18.5,90,7],[19.5,90,7],[20.5,90,11],[21.5,112.5,11]])
BLACK=np.array([[112.5,16],[112.5,15],[90.,17]])
SCAN=('https://www.archives.gov/files3/research/ameliaearhart/releases/2025/1114/'
      '040_NC54_1_Box591_File_83272_126_Information_on_Amelia_Earharts_flight_from_New_Guinea_to_Howland_Island.pdf')


def verify():
    import pymupdf
    from predawn import source
    from sources import fetch
    with pymupdf.open(fetch('weather.pdf')) as doc:
        text=' '.join(' '.join(page.get_text() for page in doc).split())
    for h,d,kt in ITASCA:
        key='e' if d==90 else 'ese'
        stamp=f'ITASCA 19370702{int(h)}30'
        assert re.search(stamp+rf' 0.0 0 [0-9]+ 0.0000 0.0000 {key} {int(kt)} ',text)
    print('Noon reports',source(DIR/'black.pdf',SCAN,'f5abe643b0fa449b76f5bf16b15bd2ba19a3780f3957bec41f2767c766a726b9',25000000),'PDF page 7')


def en(d):
    t=np.deg2rad(d[...,0])
    return -d[...,1,None]*np.stack([np.sin(t),np.cos(t)],axis=-1)


def station(site,high=None):
    a,sig=load(site)
    p,v=values(a)
    d=abs(p[:,1,0]-LEVELS[1])<=30
    e=(abs(p[:,4:,0]-LEVELS[1])<=175).all(1)
    mark=(p[:,0,2]>=0)&(d|e)
    # Interpolate in vector components, never in meteorological angle.
    pair=mark&~d
    w=(LEVELS[1]-p[pair,4,0])/(p[pair,5,0]-p[pair,4,0])
    assert np.all((w>0)&(w<1))
    v[pair,1]=v[pair,4]+w[:,None]*(v[pair,5]-v[pair,4])
    assert np.isfinite(v[mark,:2]).all()
    if high is not None:mark&=abs(p[:,3,0]-LEVELS[3])<=high
    b=np.column_stack([a[mark,0],a[mark,3:5],pair[mark],v[mark,0],v[mark,1]])
    return b if high is None else np.column_stack([b,v[mark,3]])


def angular_drift():
    for site in IDS:
        v=station(site)
        print(site,'all bracketing',len(v),'interpolated',int(v[:,3].sum()))
        if len(v)==0:continue
        for key in ([-7,0],[-11,0],en(BLACK[0])):
            filt=np.linalg.norm(v[:,4:6]-key,axis=1)<=3.
            z=v[filt]
            if len(z)<3:continue
            y=z[:,6:8]@ROT.T
            print('  near',np.round(key,1),'n',len(z),'s,b means std',y.mean(0).round(2),y.std(0).round(2),
                  'b 10/50/90',np.percentile(y[:,1],[10,50,90]).round(2))
    # Short-lag pairs check transportability of the later noon report.
    v=station('Kanton')
    v=v[np.argsort(v[:,0])]
    dt=np.diff(v[:,0])/60.
    ok=(dt>=4)&(dt<=7)
    pairs=np.column_stack((v[:-1][ok,4:8],v[1:][ok,4:8]))
    print('Kanton short lags n',len(pairs),'durations',np.percentile(dt[ok],[10,50,90]))
    s,t,u,z=np.split(pairs,4,axis=1)
    for k,v in [('earlier surface',s),('later aloft',z),('mix',(s+z)/2)]:
        print(k,'RMS s b kt vs earlier aloft',np.sqrt((((v-t)@ROT.T)**2).mean(0)).round(2))


if __name__=='__main__':
    verify()
    angular_drift()
