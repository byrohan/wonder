"""Reconstruct the two directions in the 1917 Vedamore cable.

Only reference lights and summary distances are output. Do not turn these
exploratory comparisons into coordinates for navigation or intervention.
"""
from datetime import datetime
from hashlib import sha256
from math import factorial
import numpy as np
import pandas as pd
import ppigrf
from pyproj import Geod
from scipy.special import lpmv
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

from fetch import CACHE,session
from inventories import gsi,ukho,to_utm,xy
from losses import sets,pairs,values,history

FIELD='https://www.ngdc.noaa.gov/IAGA/vmod/coeffs/igrf14coeffs.txt'
DATE=datetime(1917,2,7)
GEOD=Geod(ellps='WGS84')
# Commissioners of Irish Lights, 2019 AIS list (WGS84 degrees & decimal minutes).
LIGHTS=[('Fastnet',-9-36.178/60,51+23.358/60,270),
        ('Bull Rock',-10-18.073/60,51+35.521/60,180)]
NM=1852.


def association(name,g,u):
    """Look up the lowest-penalty R4 pairing for this named historical loss."""
    a,b=sets(g,u)
    p=pairs(a,b)
    score=values(a,b,p)
    order=np.argsort(score)
    for k in order:
        row=p.iloc[k]
        bb=b.iloc[int(row.j)]
        if bb['key']==name:
            return a.iloc[int(row.i)],bb,history(b.iloc[[int(row.j)]])
    raise ValueError('Source changed or pair absent')


def model():
    path=CACHE/'igrf14coeffs.txt'
    if not path.exists():
        CACHE.mkdir(parents=True,exist_ok=True)
        r=session.get(FIELD,timeout=60)
        r.raise_for_status()
        assert b'IGRF' in r.content[:1800]
        path.write_bytes(r.content)
    print('IGRF file',sha256(path.read_bytes()).hexdigest())
    years=path.read_text().splitlines()[3].split()
    assert years[6:8]==['1915.0','1920.0']
    f=(DATE-datetime(1915,1,1))/(datetime(1920,1,1)-datetime(1915,1,1))
    coef={}
    for line in path.read_text().splitlines()[4:]:
        t=line.split()
        if not t:
            continue
        coef[t[0],int(t[1]),int(t[2])]=(1-f)*float(t[6])+f*float(t[7])
    return coef


def independent_declination(lon,lat,c):
    """Differentiate the scalar potential numerically in geodetic space.

    Schmidt quasi-normalised associated Legendre functions, no
    Condon-Shortley phase. Degrees 1..10 for the 1915 and 1920 models.
    """
    def potential(lon,lat):
        phi,lam=np.deg2rad([lat,lon])
        e2=GEOD.es
        N=GEOD.a/1000/np.sqrt(1-e2*np.sin(phi)**2)
        x,z=N*np.cos(phi),N*(1-e2)*np.sin(phi)
        r=np.hypot(x,z)
        a=6371.2
        v=0.
        for n in range(1,11):
            for m in range(n+1):
                norm=np.sqrt((1+(m!=0))*factorial(n-m)/factorial(n+m))
                P=(-1)**m*norm*lpmv(m,n,z/r)
                t=c['g',n,m]*np.cos(m*lam)+c.get(('h',n,m),0)*np.sin(m*lam)
                v+=a*(a/r)**(n+1)*t*P
        return v
    vs=[potential(*GEOD.fwd(lon,lat,h,20)[:2]) for h in [0,90,180,270]]
    return np.rad2deg(np.arctan2(vs[3]-vs[1],vs[2]-vs[0]))


def variation(lon,lat):
    east,north,_=ppigrf.igrf(lon,lat,0,DATE)
    return float(np.rad2deg(np.arctan2(east,north))[0])


def forecasts(offsets,unit=NM):
    return np.array([to_utm.transform(*GEOD.fwd(x,y,b+d,20*unit)[:2])
                     for (_,x,y,b),d in zip(LIGHTS,offsets)])


def angle_error(pt,offsets,reverse=False):
    diff=[]
    for (_,x,y,b),d in zip(LIGHTS,offsets):
        az,back,_=GEOD.inv(x,y,*pt)
        diff.append(((back-180 if reverse else az)-b-d+180)%360-180)
    return np.array(diff)


def intersection(offsets,reverse=False):
    q=least_squares(angle_error,[-10,51.4],args=(offsets,reverse))
    assert q.success and abs(q.fun).max()<1e-6
    return q.x


def describe(g,u):
    cand,record,fixes=association('VEDAMORE',g,u)
    point=np.array([cand.x,cand.y])
    pt=(cand.longitude,cand.latitude)
    coeff=model()
    decl=[variation(x,y) for _,x,y,_ in LIGHTS]
    second=[independent_declination(x,y,coeff) for _,x,y,_ in LIGHTS]
    print('ppigrf / potential, degrees east',np.round([decl,second],5).tolist())
    assert np.allclose(decl,second,rtol=0,atol=.003)
    print('Candidate ranges in nautical miles',
          np.round([GEOD.inv(x,y,*pt)[2]/NM for _,x,y,_ in LIGHTS],2))
    print('Distance to each archival mention (km)',np.round(np.linalg.norm(xy(fixes)-point,axis=1)/1e3,2))
    print('Measured footprint vs historical ship (m)',cand.wrecklen_m,cand.wreckwid_m,record.L,record.B)
    # Compare the unconstrained common rotation that closes the two fixes
    # to the predicted field. This is a diagnostic fitted to the account.
    fit=least_squares(lambda d:np.diff(forecasts([d[0]]*2),axis=0).ravel(),[0.]).x[0]
    print('Optimal common rotation, degrees east',round(fit,2))
    c=cKDTree(xy(g))
    records=[]
    for mode,off in [('true',[0,0]),('1917 magnetic',decl)]:
        q=intersection(off)
        rev=intersection(off,True)
        print(mode,'ray distances (nmi)',np.round([GEOD.inv(x,y,*q)[2]/NM for _,x,y,_ in LIGHTS],2))
        ray=np.linalg.norm(to_utm.transform(*q)-point)/1e3
        inverse=np.linalg.norm(to_utm.transform(*rev)-point)/1e3
        rms=np.sqrt(np.mean(angle_error(pt,off)**2))
        for label,unit in [('nautical',NM),('statute',1609.344)]:
            ends=forecasts(off,unit)
            mid=ends.mean(axis=0)
            gap=np.linalg.norm(ends[1]-ends[0])/1e3
            records.append(dict(convention=mode,mile=label,gap_km=gap,
                midpoint_km=np.linalg.norm(mid-point)/1e3,
                second_GSI_km=c.query(mid,2)[0][1]/1e3,
                ray_km=ray,reciprocal_km=inverse,rms_deg=rms))
    print(pd.DataFrame(records).round(3).to_string(index=False))
    midpoint=forecasts(decl).mean(axis=0)
    print('Nearest UKHO entry to magnetic midpoint (km)',round(cKDTree(xy(u)).query(midpoint)[0]/1e3,2))
    return pd.DataFrame(records),decl


def sensitivity(g,u,decl,n=100000):
    """Sensitivity to illustrative rounding rules, conditional on catalogues."""
    cand,_,_=association('VEDAMORE',g,u)
    tree=cKDTree(xy(g))
    goal=tree.query([cand.x,cand.y])[1]
    gen=np.random.default_rng(19170207)
    errors=gen.uniform(-1,1,(5,n))
    rows=[]
    for mode,off in [('true',[0,0]),('1917 magnetic',decl)]:
        for half,dr,shared in [(5.625,2.5,0),(11.25,2.5,3),(22.5,5,5),(45,5,5)]:
            coords=[]
            for i,((_,x,y,b),delta) in enumerate(zip(LIGHTS,off)):
                az=b+delta+errors[i]*half+shared*errors[4]
                r=(20+dr*errors[i+2])*NM
                xx,yy,_=GEOD.fwd(np.full(n,x),np.full(n,y),az,r)
                coords.append(np.column_stack(to_utm.transform(xx,yy)))
            p=np.mean(coords,axis=0)
            d=np.linalg.norm(p-[cand.x,cand.y],axis=1)
            ids=tree.query(p)[1]
            rows.append(dict(convention=mode,direction_deg=half,range_nmi=dr,common_deg=shared,
                             closest_pct=100*np.mean(ids==goal),within5km_pct=100*np.mean(d<=5000),
                             median_km=np.median(d)/1000))
    return pd.DataFrame(rows)


if __name__=='__main__':
    g,u=gsi(),ukho()
    out,decl=describe(g,u)
    print(sensitivity(g,u,decl).round(3).to_string(index=False))
