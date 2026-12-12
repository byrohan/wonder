"""R6 cross-check at Pink's four reported line segments, independent pixel read."""
from pyproj import Geod
import numpy as np
import rasterio
from rasterio.windows import Window
from geo import write_csv
from sources import DATA

# Transcribed endpoints only. The underlying figure registration remains unverified here.
SEGMENTS=[
 (94.646917,-33.530225,95.015396,-33.217168),
 (95.051627,-33.184621,95.093670,-33.147129),
 (95.108843,-33.133314,95.377747,-32.902052),
 (95.453160,-32.836722,95.500676,-32.796112)]
G=Geod(ellps="WGS84")

def transect(ds,seg,offset):
    a,b,c,d=seg
    heading,_,length=G.inv(*seg)
    n=int(np.ceil(length/5))
    # Straight interpolation in lon,lat matches the posted vertices. Move
    # across each line by ellipsoidal direct geodesic, 5 m between samples.
    t=(np.arange(n)+.5)/n
    delta=np.arange(-100,101,5)+offset
    x,y,distance=np.broadcast_arrays((a+(c-a)*t)[:,None],(b+(d-b)*t)[:,None],delta[None,:])
    x,y,_=G.fwd(x.ravel(),y.ravel(),np.full(x.size,heading+90),distance.ravel())
    u=np.floor((x-ds.transform.c)/ds.transform.a).astype(int)
    v=np.floor((y-ds.transform.f)/ds.transform.e).astype(int)
    assert u.min()>=0 and u.max()<ds.width and v.min()>=0 and v.max()<ds.height
    # Limit each local read to a small set of nearby scan lines.
    values=[]
    for start in range(0,len(v),41000):
        i,j=u[start:start+41000],v[start:start+41000]
        chunk=ds.read(1,window=Window(i.min(),j.min(),np.ptp(i)+1,np.ptp(j)+1))
        values.append(chunk[j-j.min(),i-i.min()])
    z=np.concatenate(values)
    return length,len(z),np.count_nonzero((z>0)&(z<256))

if __name__=="__main__":
    rows=[]
    with rasterio.open(DATA/"gophoenix.tif") as ds:
        for off in [-300,-150,0,150,300]:
            terms=np.array([transect(ds,s,off) for s in SEGMENTS])
            length,n,ok=terms.sum(axis=0)
            print(off,round(length/1000,3),int(n),round(100*ok/n,5))
            for i,(length,n,ok) in enumerate(terms,1):
                rows.append(dict(line=i,offset_m=off,length_m=round(length,3),
                                 total=int(n),nonblank=int(ok),pct=round(100*ok/n,5)))
    write_csv('lpd.csv',rows)
