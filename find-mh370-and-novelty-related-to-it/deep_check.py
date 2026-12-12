"""Second check of large deep-tow blanks using TIFF tile data and local flood fills."""
import math
from pathlib import Path
import zlib
import tifffile
import numpy as np
import pandas as pd
from scipy.ndimage import label
from pyproj import Geod
from sources import OUT,DATA

GEOD=Geod(ellps='WGS84')

def tile(tf,k):
    p=tf.pages[0]
    assert p.compression.name=='ADOBE_DEFLATE' and p.predictor.name=='NONE' and p.dtype==np.uint8
    if p.databytecounts[k]==0:
        return np.zeros((p.tilelength,p.tilewidth),np.uint8)
    tf.filehandle.seek(p.dataoffsets[k])
    raw=zlib.decompress(tf.filehandle.read(p.databytecounts[k]))
    return np.frombuffer(raw,dtype=p.dtype).reshape(p.tilelength,p.tilewidth)

def params(tf):
    p=tf.pages[0]
    sx,sy,_=p.tags[33550].value
    _,_,_,ox,oy,_=p.tags[33922].value
    return ox,oy,sx,sy,p.tilewidth,p.tilelength,math.ceil(p.imagewidth/p.tilewidth)

def read(tf,lon,lat,r):
    ox,oy,sx,sy,tw,th,nx=params(tf)
    cx,cy=int((lon-ox)/sx),int((oy-lat)/sy)
    a,b=(cx-r)//tw,(cx+r)//tw
    c,d=(cy-r)//th,(cy+r)//th
    assert min(a,c)>=0 and b<nx and d<math.ceil(tf.pages[0].imagelength/th)
    image=np.block([[tile(tf,y*nx+x) for x in range(a,b+1)] for y in range(c,d+1)])
    return image,ox+a*tw*sx,oy-c*th*sy,sx,sy

def inner(fugro,auv,z):
    r=math.ceil(z.length_m/4.5)+60
    a,x,y,u,v=read(fugro,z.lon,z.lat,r)
    blob,n=label(a==0,np.ones((3,3)))
    labels=np.flatnonzero(np.bincount(blob.ravel())==z.pixels)
    assert len(labels)==1 and labels[0]>0
    j,i=np.where(blob==labels[0])
    assert min(j.min(),i.min(),len(blob)-1-j.max(),blob.shape[1]-1-i.max())>0
    lons=x+(i+.5)*u
    lats=y-(j+.5)*v
    q,x,y,u,v=read(auv,z.lon,z.lat,r)
    a=np.floor((lons-x)/u).astype(int)
    b=np.floor((y-lats)/v).astype(int)
    assert min(a.min(),b.min())>=0 and a.max()<q.shape[1] and b.max()<len(q)
    union=np.count_nonzero(q[b,a])
    assert union==z.auv
    offsets=[]
    for dx in [-5,-1,0,1,5]:
        for dy in [-5,-1,0,1,5]:
            offsets.append(np.mean(q[b+dy,a+dx]>0))
    return dict(native_rank=z.native_rank,pixels=len(j),auv=union,
                min_fraction=min(offsets),max_fraction=max(offsets))

def nearest(tf,lon,lat,check_zero=False,limit=50000):
    ox,oy,sx,sy,tw,th,nx=params(tf)
    best=limit
    rec={}
    i0=int((lon-ox)/sx/tw)
    j0=int((oy-lat)/sy/th)
    # The test positions are near 38 S. Use a conservative longitude bound.
    for k in range(0,math.ceil(limit/min(sx*tw*80000,sy*th*100000))+2):
        for dy in range(-k,k+1):
            for dx in (range(-k,k+1) if abs(dy)==k else [-k,k]):
                col,row=i0+dx,j0+dy
                if col<0 or row<0 or col>=nx or row*th>=tf.pages[0].imagelength: continue
                x,y=ox+sx*col*tw,oy-sy*row*th
                if max(0,x-lon,lon-x-sx*tw)*80000>best or max(0,lat-y,y-sy*th-lat)*100000>best:
                    continue
                a=tile(tf,row*nx+col)
                j,i=np.where(a==0 if check_zero else a>0)
                if not len(i): continue
                xx=x+(i+.5)*sx
                yy=y-(j+.5)*sy
                proxy=np.hypot((xx-lon)*88000,(yy-lat)*111000)
                ok=proxy<best*1.05
                if check_zero:
                    # The isolated southern component fits inside 1 km.
                    ok&=proxy>1000
                if not ok.any(): continue
                xx,yy=xx[ok],yy[ok]
                d=GEOD.inv(np.full(len(xx),lon),np.full(len(xx),lat),xx,yy)[2]
                if d.min()<best:
                    best=d.min()
                    rec=dict(metres=best,lon=xx[d.argmin()],lat=yy[d.argmin()])
    assert rec
    return rec

def main():
    df=pd.read_csv(OUT/'deep_fill.csv')
    site=df[df.is_south==1].iloc[0]
    with tifffile.TiffFile(DATA/'deeptow.tif') as d,tifffile.TiffFile(DATA/'auv.tif') as auv:
        rows=[inner(d,auv,z) for z in df.iloc[1:17].itertuples()]
        result=pd.DataFrame(rows)
        result.to_csv(OUT/'deep_shift.csv',index=False,float_format='%.8f')
        print(result.round(4).to_string(index=False),flush=True)
        dist=[]
        for origin,lon,lat in [('centroid',site.lon,site.lat),('R4',87.82790,-37.94154)]:
            for what,src,zero in [('other_zero',d,True),('auv',auv,False)]:
                z=nearest(src,lon,lat,zero)
                print(origin,what,z,flush=True)
                dist.append(dict(origin=origin,target=what,**z))
        pd.DataFrame(dist).to_csv(OUT/'deep_nearest.csv',index=False,float_format='%.9f')
        assert abs(dist[0]['metres']-site.nearest_other_zero_m)<.02

if __name__=='__main__':
    main()
