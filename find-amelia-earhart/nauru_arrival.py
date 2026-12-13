"""Conditional two-leg timing check of proposed ship positions near Nauru.

Inputs from Jacobson, Lexington Group 1937 and directly decoded ICOADS
supplemental cards, with WGS84 positions and an explicit morning clock.
"""
from datetime import datetime, timedelta
from math import cos,sin,sqrt,radians
import argparse
import gzip
import numpy as np
import ephem
from pyproj import Geod
from scipy.optimize import minimize_scalar,brentq
from ocean_logs import get,FILES,NOAA

G=Geod(ellps='WGS84')
NAURU=(166+55/60,-32/60)
NAVY=(166+45/60,-1-40/60)
BOX=(167+10/60,-2-20/60)
RADIUS=sqrt(10**2+5**2)
START=(159+7/60,-4-33/60)
HOWLAND=(183.3833,.8067)
OBS=10.5
ORIGIN=datetime(1937,7,2)
EXTRA={'08':'0138a7f68ed6e7894d2a9d2cc84b7ad7919089f90cc47d3e498c01196223279f',
       '09':'0140533f39248a6754eb06b2d98ac597835d25d349b09a960c44ffd3c33f1d1d'}
for m,h in EXTRA.items():
    FILES[m]=('ocean'+m+'.gz',NOAA+'IMMA1_R3.1.0_1937-'+m+'.gz',h)


def cards(full):
    out={}
    for m in (['07','08','09'] if full else ['07']):
        with gzip.open(get(m),'rt',encoding='latin1') as f:
            for s in f:
                if s[118:124]!='216 93':
                    continue
                uid=s[177:183]
                if uid not in ('0K8BQ9','0K8CCP','0K8GA2','0KAEP6','0KAIHU','0KCDIH','0KCHA1'):
                    continue
                # Parse at the original attachment, preserving minute fields.
                raw=s[s.index('2'+s[34:39],200):]
                assert raw[0]=='2' and raw[22]=='S' and raw[28]=='E'
                date=datetime.strptime('19'+raw[7:13]+raw[16:18],'%Y%m%d%H')
                pt=(int(raw[23:26])+int(raw[26:28])/60,-int(raw[18:20])-int(raw[20:22])/60)
                val=(date,pt,int(raw[29:33]),int(raw[33:35]))
                out[uid]=val
                print(uid,raw[:35])
    return out


def inv(p,q):
    az,_,d=G.inv(*p,*q)
    return d/1852,az%360


def move(p,az,nm):
    return G.fwd(*p,az,1852*nm)[:2]


def crossing(p):
    length,course=inv(START,HOWLAND)
    f=lambda t:inv(move(START,course,t),p)[0]
    res=minimize_scalar(f,bounds=(0,length),method='bounded')
    return res.x,res.fun


def solar(t):
    o=ephem.Observer()
    o.pressure=0.
    o.lat=radians(NAURU[1])
    o.lon=radians(NAURU[0])
    o.date=ORIGIN+timedelta(hours=t)
    return np.degrees(float(ephem.Sun(o).alt))


def rise(h=-.8333):
    return brentq(lambda t:solar(t)-h,17.,21.)


def clock(t):
    return (ORIGIN+timedelta(hours=t)).strftime('%H:%M:%S')


def edge(p):
    # Numerical check of the actual rectangle, separate from the disk bound.
    a,b=np.meshgrid(np.linspace(-10,10,401),[-5,5])
    c,d=np.meshgrid([-10,10],np.linspace(-5,5,201))
    x=np.r_[a.ravel(),c.ravel()]
    y=np.r_[b.ravel(),d.ravel()]
    az=350+np.degrees(np.arctan2(y,x))
    r=np.hypot(x,y)
    lon,lat,_=G.fwd(np.full_like(x,BOX[0]),np.full_like(x,BOX[1]),az,r*1852)
    dist=G.inv(lon,lat,np.full_like(x,p[0]),np.full_like(x,p[1]))[2]/1852
    return np.array([dist.min(),dist.max()])


def envelope():
    # The distance to Nauru is 1-Lipschitz along any path parametrized by
    # length. A uniform mesh gives a lower bound with no unimodality assumption.
    length,az=inv(START,HOWLAND)
    t=np.linspace(0,length,1+int(np.ceil(length/.02)))
    x,y,_=G.fwd(np.full_like(t,START[0]),np.full_like(t,START[1]),
                np.full_like(t,az),t*1852)
    sample=G.inv(x,y,np.full_like(t,NAURU[0]),np.full_like(t,NAURU[1]))[2]/1852
    low=sample.min()-t[1]/2
    refined=crossing(NAURU)[1]
    assert low<=refined<=sample.min()+1.e-7
    print('distance from Nauru to entire geodesic, NM',low,refined,sample.min())
    print('Lower bounds on deviation, assuming arrival within 3 NM and a 12 NM sighting')
    for v in (10.,11.,12.,13.):
        print(v,'kt by civil dawn, sunrise, sunrise+30 min',np.round(
            [max(0,low-3-12-v*(t-OBS)) for t in (rise(-6),rise(),rise()+.5)],3))
    print('Minimum sight range if on track, 11 kt cap by sunrise',low-3-11*(rise()-OBS))
    print('Minimum ship speed if on track, 12 NM sight range',(low-3-12)/(rise()-OBS))
    print('Earliest arrival on track, 12 NM sight range at 11 kt',clock(OBS+(low-3-12)/11))
    print('Relaxed case (1015, 12 kt, 30 min after sunrise, arrival 5 NM, range 12 NM)',
          low-5-12-12*(rise()+.5-10.25))
    print('Looser case (1015, 13 kt, 30 min after sunrise, arrival 5 NM, range 20 NM)',
          max(0.,low-5-20-13*(rise()+.5-10.25)))


def run(full=False):
    envelope()
    z=cards(full)
    for a,b in [('0K8CCP','0K8GA2'),('0KAEP6','0KAIHU'),('0KCDIH','0KCHA1')]:
        if a not in z:
            continue
        t,p,az,k=z[b]
        d,theta=inv(BOX,p)
        xy=[d*cos(radians(theta-350)),d*sin(radians(theta-350))]
        print('outbound',b,np.round(xy,3),'hours between reports',(t-z[a][0]).total_seconds()/3600)
        assert abs(xy[0])<=10 and abs(xy[1])<=5
    stamp,anchor,course,speed=z['0K8CCP']
    assert stamp==ORIGIN and z['0K8BQ9'][2:]==(course,speed)
    card=move(anchor,course,speed*OBS)
    print('July 2 GMT',[(h,clock(rise(h))) for h in (-12.,-6.,-.8333,0.)])
    print('Point | lon, lat | distance + course from midnight | distance to Nauru | mean speeds to 1030 then sunrise | Nukumanu along, cross NM')
    for name,q in [('R54',card),('Navy',NAVY),('Jacobson',BOX)]:
        first,angle=inv(anchor,q)
        last=inv(q,NAURU)[0]
        print(name,np.round(q,5),round(first,3),round(angle,2),round(last,3),
              np.round([first/OBS,last/(rise()-OBS)],3),np.round(crossing(q),3))
    print('Navy to R54 NM and degrees',inv(NAVY,card))
    print('Separation along and across the route, NM',np.subtract(crossing(card),crossing(NAVY)))
    print('Box edge distance range from 00 and to Nauru',edge(anchor),edge(NAURU))
    # Every point of the specified rectangle is in this disk, by construction.
    maximum=inv(anchor,BOX)[0]+RADIUS
    minimum=inv(BOX,NAURU)[0]-RADIUS
    assert edge(anchor)[1]<maximum and edge(NAURU)[0]>minimum
    print('Whole disk 00 leg <=',round(maximum,3),'NM. Next leg >=',round(minimum,3),'NM')
    print('If 11 kt speed cap, earliest arrival for 0/3/5 NM approach',
          *(clock(OBS+(minimum-r)/11.) for r in (0,3,5)))
    print('Before 1030 at most',round(maximum/OBS,3),'kt straight displacement')
    for minute in [-30,0,30,60]:
        end=rise()+minute/60
        print('by',clock(end),'minimum speed 0/3/5 NM approach',
              np.round([(minimum-r)/(end-OBS) for r in (0,3,5)],3))
    print('minimum speed to 3 NM of Nauru by sunrise if observation time varies')
    for t in (10.25,10.5,10.75,11.0,11.25):
        print(clock(t),round((minimum-3)/(rise()-t),3))
    print('latest overlap with disk at 11 kt to 3 NM by sunrise',
          clock(rise()-(minimum-3)/11.))
    if full:
        print('Aug inbound to R54, NM',inv(card,z['0KAEP6'][1])[0])


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--full',action='store_true')
    run(p.parse_args().full)
