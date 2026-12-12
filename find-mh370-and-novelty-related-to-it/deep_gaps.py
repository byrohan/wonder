"""Which rectangular blanks occur in the full native deep-tow side-scan image?"""
from pathlib import Path
import time
import numpy as np
import rasterio
from rasterio.windows import Window
from pyproj import Geod,Transformer
from shapely.geometry import MultiPoint
from scipy.spatial import ConvexHull
import pandas as pd
from sources import DATA,OUT
from sonar import absent_runs,components

CACHE=DATA/'native-deep-runs.npz'
TARGET=(87.8279,-37.94154)
GEOD=Geod(ellps='WGS84')

def scan(ds):
    # Include an explicit one-cell border for the exterior.
    start=[]
    stop=[]
    width=ds.width+2
    start.append(np.array([0]))
    stop.append(np.array([width]))
    now=time.monotonic()
    for y in range(0,ds.height,512):
        count=min(512,ds.height-y)
        im=np.zeros((count,width),np.uint8)
        im[:,1:-1]=ds.read(1,window=Window(0,y,ds.width,count))
        a,b=absent_runs(im,first=y+1)
        start.append(a)
        stop.append(b)
        if y%10240==0: print(y,round(time.monotonic()-now,1),flush=True)
    start.append(np.array([(ds.height+1)*width]))
    stop.append(np.array([(ds.height+2)*width]))
    a,b=np.concatenate(start),np.concatenate(stop)
    assert a[0]==0 and b[-1]==(ds.height+2)*width and np.all(a<b)
    labels=components(a,b,width)
    assert labels[0]==labels[-1]==0
    np.savez_compressed(CACHE,a=a,b=b,labels=labels)
    return a,b,labels

def native(ds):
    if CACHE.is_file():
        with np.load(CACHE) as g:
            return g['a'],g['b'],g['labels']
    return scan(ds)

if __name__=='__main__':
    with rasterio.open(DATA/'deeptow.tif') as ds:
        a,b,label=native(ds)
        print('zero runs',len(a),'interior components',max(label))

def analyze(ds):
    a,b,label=native(ds)
    w=ds.width+2
    # Native rows and half-open columns unpadded.
    row=a//w-1
    lo=a%w-1
    hi=lo+b-a
    cx,cy=ds.index(*TARGET)[::-1]
    k=np.searchsorted(a,(cy+1)*w+cx+1,side='right')-1
    target=label[k]
    assert target>0 and row[k]==cy and lo[k]<=cx<hi[k]
    side=components(a,b,w,False)
    size4=np.bincount(side,b-a)
    assert np.array_equal(side==side[k],label==target)
    print('side-only components',len(size4)-1,'same southern support',int(size4[side[k]]))
    order=np.argsort(label)
    count=np.bincount(label,weights=b-a)
    offsets=np.r_[0,np.cumsum(np.bincount(label))]
    output=[]
    for lab in np.argsort(-count):
        if lab==0 or count[lab]<400:
            continue
        sel=order[offsets[lab]:offsets[lab+1]]
        # Use the area of each WGS84 latitude strip.
        y,L,R=row[sel],lo[sel],hi[sel]
        mx=np.average((L+R)/2,weights=R-L)
        my=np.average(y+.5,weights=R-L)
        lon,lat=ds.transform*(mx,my)
        crs=f'+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m'
        f=Transformer.from_crs(4326,crs,always_xy=True)
        # All four pixel corners of each row's support.
        x,y1=f.transform(*(ds.transform*(np.r_[L,L,R,R],np.r_[y,y+1,y,y+1])))
        corners=np.column_stack([x,y1])
        box=MultiPoint(corners[ConvexHull(corners).vertices]).minimum_rotated_rectangle
        vec=np.diff(np.array(box.exterior.coords),axis=0)
        lengths=np.linalg.norm(vec,axis=1)
        bearing=np.rad2deg(np.arctan2(*vec[lengths.argmax()]))%180
        # Row-area integration uses the WGS84 ellipsoid.
        ecc=np.sqrt(1-(GEOD.b/GEOD.a)**2)
        def integral(r):
            u=np.sin(np.deg2rad(ds.transform.f+r*ds.transform.e))
            return .5*(u/(1-(ecc*u)**2)+np.arctanh(ecc*u)/ecc)
        rowareas=GEOD.a**2*(1-ecc**2)*np.deg2rad(ds.transform.a)*(integral(y)-integral(y+1))
        sqm=np.sum((R-L)*rowareas)
        # Centre distance to other blank pixels, including the exterior.
        # Find candidates by a cheap equirectangular metric and refine on the ellipsoid.
        x=np.clip(mx,lo+.5,hi-.5)
        d2=((x-mx)*ds.transform.a*np.cos(np.deg2rad(lat)))**2+((row+.5-my)*ds.transform.e)**2
        d2[label==lab]=np.inf
        j=np.flatnonzero(d2<d2.min()*1.1)
        x0,y0=ds.transform*(x[j],row[j]+.5)
        _,_,d=GEOD.inv(np.full(len(j),lon),np.full(len(j),lat),x0,y0)
        i=j[d.argmin()]
        output.append(dict(native_id=lab,is_south=int(lab==target),pixels=int(count[lab]),km2=sqm/1e6,
            lon=lon,lat=lat,length_m=lengths.max(),width_m=lengths.min(),fill=sqm/box.area,
            long_bearing=bearing,nearest_other_zero_m=d.min(),other_id=label[i],
            other_lon=x0[d.argmin()],other_lat=y0[d.argmin()]))
    f=pd.DataFrame(output).sort_values('km2',ascending=False).reset_index(drop=True)
    f.insert(0,'native_rank',np.arange(1,len(f)+1))
    from geo import fwd,arc
    import shapely as shp
    X,Y=fwd.transform(f.lon.to_numpy(),f.lat.to_numpy())
    f['arc_nm']=shp.distance(shp.points(X,Y),arc())/1852
    f.to_csv(OUT/'deep_gaps.csv',index=False,float_format='%.7f')
    print('target',f[f.is_south==1].to_string(index=False))
    print(f.nlargest(6,'fill')[['native_rank','km2','fill','nearest_other_zero_m','long_bearing']].round(3).to_string(index=False))
    print(f.nlargest(6,'nearest_other_zero_m')[['native_rank','km2','fill','nearest_other_zero_m']].round(3).to_string(index=False))

if __name__=='__main__':
    with rasterio.open(DATA/'deeptow.tif') as ds:
        analyze(ds)
