"""Read the scale of the chart from an earlier ocean leg of the world flight.

Digitizations are in pixels on the restored PDF page at scale 1.70.
Do not confuse a planning scale with a measured groundspeed or a
mandatory convention for spoken distances during a different flight.
"""
import numpy as np
import pymupdf
import ephem
from pyproj import Geod
from scipy.ndimage import map_coordinates
from predawn import source
import argparse,csv

URL='https://tighar.org/Publications/Books/FindingAmeliaNotes/Maps/SouthAtlantic.pdf'
HASH='1b259f9033d083354574a91808b9ff204af7ede2af55656a2c988c168f7eb68f'
# Modern field reference points for scale checking only. Longitude, latitude.
NATAL=np.array([-35-14/60.-57/3600.,-5-54/60.-30/3600.])
DAKAR=np.array([-17-28/60.-46/3600.,14+44/60.+38/3600.])
GEOD=Geod(ellps='WGS84')
# Approximate centres of the transverse strokes on the baseline.
TICKS=np.array([[337,1725],[474,1570],[614,1411],[753,1250],[893,1093],
                [1033,931],[1169,771],[1311,611],[1449,454]],float)
HOURS=np.arange(4,13)
# Labels we can match by extending the cross strokes. Do not need
# the first and last hours for the spacing or total distance check.
LABELS={5:(750,1121),6:(900,971),7:(1050,821),8:(1200,671),
        9:(1350,521),10:(1500,371),11:(1650,221)}
# Two circled points, a nearby crossing of the 13:41 line, and
# approximate points along the steep line through the 17:00 mark.
A=np.array([618.,971.])
B=np.array([1292.,704.])
C=np.array([554.,1078.])
LOP=np.array([[1155,1032],[1181,970],[1233,843],[1292,704],[1344,560],[1365,505],[1409,393]],float)


def chart():
    path=source('sources/aloft/atlantic.pdf',URL,HASH,20000000)
    with pymupdf.open(path) as doc:
        assert 'Natal' in doc[0].get_text()
        p=doc[1].get_pixmap(matrix=pymupdf.Matrix(1.7,1.7),colorspace=pymupdf.csGRAY)
    return (255-np.frombuffer(p.samples,dtype=np.uint8).reshape(p.height,p.width)).astype(float)/255


def axes(gray):
    # Determine graticule centres using long dark runs. Approximate
    # equidistant mapping over this clipped part of the original map.
    def find(s,mark):
        pos=mark-14+np.argmax(s[mark-14:mark+15])
        ids=np.arange(pos-3,pos+4)
        return np.average(ids,weights=s[ids])
    x=np.array([find(gray.sum(0),k) for k in (768,1258,1748)])
    y=np.array([find(gray.sum(1),k) for k in (354,843,1333,1822)])
    print('grid',x.round(2),y.round(2))
    assert np.ptp(np.diff(x))<4 and np.ptp(np.diff(y))<4
    return np.polyfit(x,[-25.,-20.,-15.],1),np.polyfit(y,[15.,10.,5.,0.],1)


def ll(p,k):
    return np.stack([np.polyval(k[j],p[...,j]) for j in (0,1)],axis=-1)


def locate(gray):
    # Scan across each pen stroke, on both sides of the baseline.
    # This step does not assume a spacing or units.
    u=TICKS[-1]-TICKS[0];u/=np.linalg.norm(u)
    v=np.array([-u[1],u[0]])
    dx=np.arange(-14.,14.01,.25)
    dy=np.r_[-37:-6,7:38]
    angle=np.linspace(-.16,.16,33)
    offset=(dx[:,None,None,None]*u+
            (v+angle[None,:,None,None]*u)*dy[None,None,:,None])
    z=[]
    for xy in TICKS:
        pts=xy+offset
        dark=map_coordinates(gray,pts[...,::-1].reshape(-1,2).T,order=1)
        scores=dark.reshape(*pts.shape[:-1]).mean(2).max(1)
        best=dx[np.argmax(scores)]
        near=abs(dx-best)<3.
        z.append(xy+u*np.average(dx[near],weights=scores[near]**3))
    a=np.stack(z)
    assert np.max(np.linalg.norm(a-TICKS,axis=1))<9.
    return a


def dist(a,b):
    a,b=np.broadcast_arrays(a,b)
    return GEOD.inv(*np.moveaxis(a,-1,0),*np.moveaxis(b,-1,0))[2]/1852.


def audit(path=None):
    gray=chart();k=axes(gray);px=locate(gray)
    p=ll(px,k)
    delta=dist(p[:-1],p[1:])
    statute=1852/1609.344
    print('hour,stroke,latitude,longitude,mi from reference,mi left')
    rows=[]
    for j,h in enumerate(HOURS):
        q=ll(px[j],k)
        a=dist(NATAL,q);b=dist(DAKAR,q)
        print(h,px[j].round(2),q[::-1].round(3),np.round(np.r_[a,b]*statute,2))
        rows.append([h,*px[j],*q[::-1],*LABELS.get(h,('','')),a,b,a*statute,b*statute])
    print('hour steps in NM',delta.round(2))
    print('per hour in NM / mi',delta.mean(),delta.mean()*statute)
    print('inner six',delta[1:-1].mean(),delta[1:-1].mean()*statute)
    L=dist(NATAL,DAKAR)
    print('reference total NM / mi',L,L*statute)
    assert np.allclose(np.array(list(LABELS.values())).sum(1),1871)
    assert np.all(abs(delta*statute-150)<abs(delta-150))
    # Uniform independent displacement as digitization stress only.
    rng=np.random.default_rng(1987)
    r=px[None]+rng.uniform(-10,10,(3000,*px.shape))
    pairs=ll(r,k)
    avg=dist(pairs[:,0],pairs[:,-1])/8
    print('endpoint jitter NM / h, min & max',avg.min(),avg.max())
    for name,q in [('first circle',A),('13:41 intersection',C),('second circle',B)]:
        loc=ll(q,k);d=dist(NATAL,loc)
        print(name,loc.round(3),'NM, mi',round(d,2),round(d*statute,2))
    for name,tick in [('circle',A),('crossing',C)]:
        jitter=tick+rng.uniform(-10,10,(3000,2))
        d=dist(NATAL,ll(jitter,k))
        print(name,'jitter distance NM',d.min(),d.max())
    # Compare the 147 mph in the reproduced note to the chart, independently
    # of reading the distance annotation or deciding what its "Mi" means.
    for name,tick,mins in [('13:41',C,446),('14:15',A,480)]:
        q=ll(tick,k)
        d=dist(NATAL,q)
        print(name,'straight distance, average mph, residual vs 147 mph',
             d,d*statute*60/mins,d*statute-147.*mins/60)
    L=dist(ll(C,k),ll(A,k))
    print('crossing to circle distance NM, 34-minute mph',L,L*statute*60./34)
    # Check the slope near 17:00 independently against the Sun.
    deg=np.rad2deg(np.arctan(np.polyfit(-LOP[:,1],LOP[:,0],1)[0]))
    u=ephem.Observer();u.pressure=0.;lon,lat=ll(B,k)
    u.lat=np.deg2rad(lat);u.lon=np.deg2rad(lon);u.date='1937/6/7 17:00'
    az=float(ephem.Sun(u).az)*180/np.pi
    print('17 UTC measured, Sun line, Sun azimuth',deg,(az+90)%180,az)
    print('distance between circles NM',dist(ll(A,k),ll(B,k)))
    if path:
        with open(path,'w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['hour','x','y','lat','lon','label_out','label_left','nm_out','nm_left','mi_out','mi_left'])
            w.writerows(rows)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--csv')
    audit(p.parse_args().csv)
