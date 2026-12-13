"""Lines near twilight on the inbound flight, 1937-07-02, Greenwich time.

Work in local EN nautical miles. A one-minute altitude difference
is one NM in the direction of the body's azimuth. First-order model.
"""
from pathlib import Path
from functools import lru_cache
import subprocess,hashlib
import numpy as np
import ephem
from sea import ROT
ROOT=Path('sources/night')
PLANETS={'Sun':'sun','Moon':'moon','Venus':'venus','Jupiter':'jupiter barycenter'}
STARS=['Fomalhaut','Achernar','Deneb','Altair','Vega','Aldebaran','Rigel','Capella','Sirius']
DE421='https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de421.bsp'
DOC='https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/ThompsonTranscripts.pdf'


def source(name,url,sha,limit):
    p=Path(name)
    if not p.exists():
        p.parent.mkdir(exist_ok=True,parents=True)
        tmp=p.with_suffix('.part')
        subprocess.run(['curl','--proto','=https','--proto-redir','=https','-fsSL','--max-time','300',
                        '--max-filesize',str(limit),url,'-o',str(tmp)],check=True)
        tmp.replace(p)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    return str(p)


def documents():
    import sources,pymupdf
    sources.HASH['radio/MSG9.PDF']='df1af647f43c2e6de5f65cfa080d306608fa513ff6c37bdbae9fab34b1f27164'
    with pymupdf.open(sources.fetch('radio/MSG9.PDF')) as doc:
        t=' '.join(doc[80].get_text().split())
        assert 'PLANNING TO TAKE FIX JUST BEFORE DAWN' in t
        print('Jacobson MSG9 p.81 COMFRANDIV 193707070752')
    p=source('sources/consult.pdf',DOC,'e96c39c5bbca95f704f82537ab5c20d8e2cb222762dbb712cb0d579c3512aaf5',151000000)
    print('Check',p,'page 85, printed 84, message 8006 from Com SF Div and following comments.')


def observer(x,y,hr):
    o=ephem.Observer()
    o.lon=np.deg2rad(x)
    o.lat=np.deg2rad(y)
    o.date=ephem.Date('1937/7/2 00:00')+hr/24
    o.elevation=2438.4
    o.pressure=0
    return o


def body(k):
    return getattr(ephem,k)() if k in PLANETS else ephem.star(k)


@lru_cache(None)
def coefficients(k,hr):
    o=observer(0.,0.,hr)
    star=body(k);star.compute(o)
    return float(o.sidereal_time()-star.g_ra),float(star.g_dec)


def gradient(k,hr,lonlat):
    gha,decl=coefficients(k,hr)
    lon,lat=np.deg2rad(lonlat).T
    h=gha+lon
    east=-np.cos(decl)*np.sin(h)
    north=np.sin(decl)*np.cos(lat)-np.cos(decl)*np.sin(lat)*np.cos(h)
    # Azimuth is nearly unchanged by parallax. Actual height, in
    # particular lunar height, must instead be calculated topocentrically.
    return np.column_stack((east,north))/np.hypot(east,north)[:,None]


def angles(lon,lat,t):
    o=observer(lon,lat,t)
    for k in [*PLANETS,*STARS]:
        obj=body(k)
        obj.compute(o)
        yield k,np.array([np.degrees(float(obj.alt)),np.degrees(float(obj.az))])


def intersection(A):
    # Multiplier on sight standard deviation for the s coordinate.
    gram=A.T@A
    return np.sqrt(ROT[0]@np.linalg.inv(gram)@ROT[0])


def spotcheck():
    from skyfield.api import load_file,load,wgs84
    f=source(ROOT/'de421.bsp',DE421,'a20a7139da04cbc462454634918e9a9ca69127044e2cc9d4f9c16e238d2deedc',21000000)
    e=load_file(f)
    ts=load.timescale(builtin=True)
    d=[];limit={}
    for x in [177.,179.,181.,183.4]:
        for y in [-1.,0.,1.5]:
            for hr in [16.5,17.1,17.2,17.5,18.25,18.75]:
                z=dict(angles(x,y,hr))
                site=(e['earth']+wgs84.latlon(y,x,elevation_m=2438.4)).at(ts.ut1(1937,7,2,hour=hr))
                for k,name in PLANETS.items():
                    alt,az,_=site.observe(e[name]).apparent().altaz()
                    d.append(z[k]-[alt.degrees,az.degrees])
                for k,(alt,az) in z.items():
                    g=gradient(k,hr,np.array([[x,y]]))[0]
                    theta=np.rad2deg(np.arctan2(*g))
                    limit[k]=max(abs((theta-az+180)%360-180),limit.get(k,0.))
    print('JPL vs PyEphem Sun/Moon/Venus/Jupiter',len(d),'max abs arcmin alt az',
          np.round(60*np.abs((np.array(d)+180)%360-180).max(0),4))
    print('gradient vs topo azimuth max deg',max(limit.values()))
    assert max(limit.values())<.01


def route(t):
    return np.array([183.3833,.8067])+(t-19)*np.array([122.,23.])/60


def demo():
    for hr in [16.5,17.,17.2,17.5,17.75,18.25,18.5]:
        u=route(hr)
        a=dict(angles(*u,hr))
        print('reference UTC hour and position',hr,u.round(4),'alt/az',
              {k:v.round(1).tolist() for k,v in a.items() if k=='Sun' or v[0]>10})
        for star in ['Jupiter','Moon','Achernar','Deneb','Fomalhaut','Altair']:
            A=np.vstack([gradient(star,hr-.1,route(hr-.1)[None]),gradient('Venus',hr,u[None])])
            sep=np.rad2deg(np.arccos(np.clip(abs(A[0]@A[1]),0.,1.)))
            print(' ',star,'to Venus, six minutes later, angle, along-line SD multiplier',
                  np.round([sep,intersection(A)],3))


if __name__=='__main__':
    documents()
    spotcheck()
    demo()
