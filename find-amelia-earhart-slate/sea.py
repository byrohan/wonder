"""Locations, ship tracks and Lexington flight polygons in a common July UTC frame."""
from functools import lru_cache
from pathlib import Path
import json
import csv
import numpy as np
from shapely.geometry import Polygon
from ships import nav, EARTH
import tracks

# s along 337, b along 067, half-width (NM)
BOXES={'A':(85,-15,5),'B':(75,-25,5),'N':(90,-10,10),'E':(0,16,10),'E2':(8,20,10)}
T0=2*24+20+13/60
END=19*24+4+18/60-T0
H=np.array([183.3833,.8067]) # longitude and latitude in unwrapped degrees
ROT=tracks.unit([337,67])
SHIPS=['ITASCA','SWAN','COLORADO','LEX','LAMSON','CUSHING','DRAYTON']
ROOT=Path(__file__).parent


def geo(lonlat,wgs=False):
    if not wgs:
        return (lonlat-H)*60
    x,y=np.asarray(lonlat).T
    az,_,dist=EARTH.inv(np.full_like(x,H[0]),np.full_like(y,H[1]),x,y)
    return tracks.unit(az)*(np.asarray(dist)/1852)[...,None]


def tiles(n=1):
    off=(np.arange(n)+.5)*2/n-1
    delta=np.array(np.meshgrid(off,off)).reshape(2,-1).T
    return np.stack([([s,b]+h*delta)@ROT for s,b,h in BOXES.values()])


def boxes():
    return {k:Polygon(([s,b]+np.array([[-h,-h],[h,-h],[h,h],[-h,h]]))@ROT)
            for k,(s,b,h) in BOXES.items()}


@lru_cache(None)
def ship(k,wgs=False,mode='jac'):
    a=nav(k)
    t=a[:,0]-T0
    xy=a[:,[2,1]]
    if k=='ITASCA':
        # R4 log28 to the first fix at 23:30, or use the R4 scenario to its end.
        fit=tracks.models()['log28' if mode=='jac' else mode]
        u=fit[:,0]+2*24+11.5-T0
        first=u<t[0]-1e-6 if mode=='jac' else np.ones_like(u,dtype=bool)
        last=t>u[first][-1]+1e-6
        orig=np.array([360+tracks.ORIGIN[1],tracks.ORIGIN[0]])
        xy=np.vstack([orig+fit[first,1:]/60,xy[last]])
        t=np.r_[u[first],t[last]]
    assert np.all(np.diff(t)>0)
    solar=t+T0+(xy[:,0]-360)/15
    return np.c_[t,geo(xy,wgs),solar]


def legs(p,lo=0,hi=END,day=True):
    """Each row is a start (hours, E, N) followed by its end. No overnight chords."""
    t=p[:,0]
    a=max(lo,t[0])
    b=min(hi,t[-1])
    if a>=b:return np.empty((0,6))
    solar=p[:,3]
    assert np.all(np.diff(solar)>0)
    marks=np.r_[np.arange(6,24*23,12)]
    cross=np.interp(marks,solar,t)
    u=np.unique(np.r_[a,b,t[(t>a)&(t<b)],cross[(cross>a)&(cross<b)]])
    z=np.c_[u,tracks.interp(p[:,:3],u)]
    mask=(np.interp((u[1:]+u[:-1])/2,t,solar)%24)
    keep=(mask>=6)&(mask<=18) if day else np.full(len(mask),True)
    return np.c_[z[:-1],z[1:]][keep]


# Control points and procedure from Pink's lexington.py, calibrated on the chart grid.
CONTROL = np.vstack([
    [[x,70,60*(i-5)] for i,x in enumerate([89,298,510,722,935,1148,1359,1572,1785])],
    [[x,1720,60*(i-5)] for i,x in enumerate([82,295,504,717,928,1142,1353,1567,1777])],
])
PARALLELS = np.vstack([
    [[60,y,60*(6-i)] for i,y in enumerate([73,282,496,710,921,1129,1341,1551,1764])],
    [[1945,y,60*(6-i)] for i,y in enumerate([81,288,503,717,925,1135,1346,1555,1770])],
])


def flights():
    affine=np.stack([np.linalg.lstsq(np.c_[p[:,:2],np.ones(len(p))],p[:,2],rcond=None)[0]
                     for p in (CONTROL,PARALLELS)],axis=1)
    masks=json.loads((ROOT/'masks.json').read_text())
    out={}
    with (ROOT/'flights.csv').open() as f:
        for row in csv.DictReader(f):
            k=row['key']
            uv=np.asarray(masks[k])
            poly=Polygon(np.c_[uv,np.ones(len(uv))]@affine-(H-[180,0])*60)
            h=int(k[:2])*24+11.5-T0
            def hour(x):
                j,m=divmod(int(row[x]),100)
                return h+j+m/60
            out[k]=(hour('start'),hour('end'),poly)
            assert poly.is_valid
    assert abs(out['18pm'][1]-END)<1e-5
    return out
