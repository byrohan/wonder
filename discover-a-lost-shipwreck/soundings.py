"""Examine individual soundings on the nearest 2013 survey line.

A purpose-specific reader for the D and P datagrams in this NOAA archive.
Local coordinates and file identity are derived from the public surveys.
Only anonymous summary values are printed. Not for navigation.
"""
import gzip
import hashlib
import re
import struct
import numpy as np
import pandas as pd
import shapely as sh
from pyproj import Proj
from scipy.stats import binned_statistic_2d

from cork import KEY,tracks,tag,CACHE,gsi,nms,ukho
from inventories import to_utm,to_ll
from fetch import session

INDEX='https://www.ngdc.noaa.gov/ships/celtic_voyager/CV13_02_mb.html'


def source(t):
    import json
    lines,_=tracks()
    fid=int(np.argmin(sh.distance(lines,sh.Point(t.x,t.y))))
    data=json.loads((CACHE/'lines-cork.json').read_bytes())
    num=int(data['features'][fid]['attributes']['Simrad_No'])
    p=CACHE/'nceicruise.html'
    if not p.exists():
        a=session.get(INDEX,timeout=60)
        a.raise_for_status()
        p.write_bytes(a.content)
    s=p.read_text()
    base='data.ngdc.noaa.gov/platforms/ocean/ships/celtic_voyager/CV13_02/multibeam/data/version1/MB/em3002/'
    files=set(re.findall(re.escape(base+f'{num:04d}_')+r'[a-z0-9_]+\.all\.mb56\.gz',s))
    assert len(files)==1
    path=CACHE/'cork.mb56.gz'
    if not path.exists():
        tmp=path.with_suffix('.part')
        with session.get('https://'+files.pop(),stream=True,timeout=150) as a:
            a.raise_for_status()
            with tmp.open('wb') as f:
                for b in a.iter_content(1<<20):
                    f.write(b)
                    if f.tell()>600e6:
                        raise ValueError('Unexpected archive size')
        tmp.rename(path)
    with path.open('rb') as f:
        digest=hashlib.file_digest(f,'sha256').hexdigest()
    if digest!='6bec535bc4447e4c33cff2ffb69a297bffa26e5f9f177c8f421033bf29001ddb':
        raise ValueError('Archive changed. Verify format before reading.')
    print('line archive',path.stat().st_size,digest)
    return path


def records(path):
    nav=[]
    pings=[]
    with gzip.open(path,'rb') as f:
        while head:=f.read(4):
            count=struct.unpack('<I',head)[0]
            if not 12<=count<=10000000:
                raise ValueError('Unexpected datagram size')
            r=f.read(count)
            assert len(r)==count and r[0]==2
            if r[1]==80:
                ms,_,_,lat,lon=struct.unpack_from('<IHHii',r,8)
                nav.append((ms,lon/1e7,lat/2e7))
            elif r[1]==68:
                ms,_,serial,heading,_,draft=struct.unpack_from('<IHHHHH',r,8)
                n=r[23]
                assert count==32+n*16 and r[-3]==3 and r[-4]==0
                pings.append((ms,serial,heading/100,draft/100,r[24],r[25],r[28:-4]))
    return np.array(nav),pings


def cloud(t):
    nav,pings=records(source(t))
    print('fixes, depth datagrams, beams',len(nav),len(pings),sum(len(p[-1])//16 for p in pings))
    assert np.min(np.diff(nav[:,0]))>=0
    east,north=to_utm.transform(nav[:,1],nav[:,2])
    ms=[p[0] for p in pings]
    dx=np.interp(ms,nav[:,0],east)-t.x
    dy=np.interp(ms,nav[:,0],north)-t.y
    conv=Proj(32629).get_factors(*to_ll.transform(t.x,t.y)).meridian_convergence
    rows=[]
    print('nearest vessel approach',round(np.min(np.hypot(dx,dy)),2))
    for i in np.where(np.hypot(dx,dy)<230)[0]:
        stamp,serial,heading,draft,dr,hr,data=pings[i]
        vals=np.frombuffer(data,dtype='i1').reshape(-1,16)
        d,right,forward=vals[:,:6].copy().view('<i2').astype(float).T
        d=draft+d*dr/100
        a=np.deg2rad(heading-conv)
        x=dx[i]+(right*np.cos(a)+forward*np.sin(a))*hr/100
        y=dy[i]+(-right*np.sin(a)+forward*np.cos(a))*hr/100
        amp=vals[:,14].astype(float)/2
        rows.append(np.column_stack((x,y,d,np.full(len(d),serial),amp,np.full(len(d),i))))
    pts=np.concatenate(rows)
    keep=(np.hypot(*pts[:,:2].T)<160)&(pts[:,2]>20)&(pts[:,2]<85)
    pts=pts[keep]
    np.save(CACHE/'cork-points.npy',pts)
    return pts


def surface(pts,step=1):
    x,y,d=pts[:,:3].T
    r=np.hypot(x,y)
    mask=(r>90)&(r<150)
    A=np.column_stack((np.ones(len(x)),x,y))
    beta=np.linalg.lstsq(A[mask],d[mask],rcond=None)[0]
    h=A@beta-d
    edges=np.arange(-120,120+step*.1,step)
    z=binned_statistic_2d(y,x,h,statistic='median',bins=(edges,edges)).statistic
    return z,h


def main():
    f=tag(pd.read_csv(CACHE/(KEY+'.csv')),(gsi(),nms(),ukho()))
    t=f[f.dm>200].iloc[0]
    pts=cloud(t)
    z,h=surface(pts)
    print('local beams, populated metres, maximum median height',len(pts),
          np.isfinite(z).sum(),round(np.nanmax(z),2))
    for k,v in enumerate(np.unique(pts[:,3])):
        mask=pts[:,3]==v
        near=mask&(np.hypot(*pts[:,:2].T)<55)
        print('head',k+1,'beams, near, elevated, distinct elevated datagrams',
              mask.sum(),near.sum(),int((near&(h>2)).sum()),
              len(np.unique(pts[near&(h>2),5])))
    check(pts)
    return pts


def check(pts):
    from scipy.ndimage import label
    for step in [1,2,3]:
        z,h=surface(pts,step)
        yy,xx=(np.indices(z.shape)+.5-len(z)/2)*step
        grids=[]
        for serial in np.unique(pts[:,3]):
            m=pts[:,3]==serial
            edges=np.arange(-120,120+.1,step)
            g=binned_statistic_2d(pts[m,1],pts[m,0],h[m],statistic='median',
                                  bins=[edges,edges]).statistic
            grids.append(g)
        a,b=grids
        valid=(np.hypot(xx,yy)<55)&np.isfinite(a+b)
        print('step, shared cells, correlation, median absolute difference, both above 2 m',
              step,int(valid.sum()),round(np.corrcoef(a[valid],b[valid])[0,1],4),
              round(np.median(abs(a[valid]-b[valid])),3),int(((a>2)&(b>2)&valid).sum()))
        for t in [1,1.5,2,3]:
            l,n=label((z>=t)&(np.hypot(xx,yy)<70),np.ones((3,3)))
            mask=l==1+np.argmax(np.bincount(l.ravel())[1:])
            x,y=xx[mask],yy[mask]
            _,v=np.linalg.eigh(np.cov(np.stack([x,y])))
            spans=np.ptp(np.column_stack([x,y])@v,axis=0)+step
            print('cut, count, axes, p99',t,len(x),np.round(spans,1),
                  round(np.nanpercentile(z[mask],99),2))
    r=np.hypot(*pts[:,:2].T)
    print('above 5 m within 160 and 55 m',int((h>5).sum()),int(((r<55)&(h>5)).sum()))


if __name__=='__main__':
    main()
