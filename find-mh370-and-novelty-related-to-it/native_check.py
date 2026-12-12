"""Independent spot checks via TIFF directory, zlib and ellipsoidal geodesics.

No GDAL, affine resampling, component labelling, or code from the grid pass.
"""
from contextlib import ExitStack
import csv
import math
import zlib
import numpy as np
from pyproj import Geod
import tifffile
from sources import OUT, DATA

GEOD=Geod(ellps="WGS84")

def nearest(tf,x,y,limit,sensor):
    p=tf.pages[0]
    sx,sy,_=p.tags[33550].value
    _,_,_,ox,oy,_=p.tags[33922].value
    tw,th=p.tilewidth,p.tilelength
    assert p.compression.name=="ADOBE_DEFLATE" and p.predictor.name=="NONE"
    assert tf.byteorder=='<'
    nx=math.ceil(p.imagewidth/tw)
    ny=math.ceil(p.imagelength/th)
    # Evaluate complete tiles spanning at least 'limit' metres on all sides.
    a=math.floor((x-ox-limit/80000)/sx/tw)
    b=math.floor((x-ox+limit/80000)/sx/tw)
    c=math.floor((oy-y-limit/100000)/sy/th)
    d=math.floor((oy-y+limit/100000)/sy/th)
    dmin,dmin_with_zero=limit,limit
    for j in range(max(0,c),min(ny,d+1)):
        for i in range(max(0,a),min(nx,b+1)):
            k=j*nx+i
            if p.databytecounts[k]==0:
                continue
            tf.filehandle.seek(p.dataoffsets[k])
            raw=zlib.decompress(tf.filehandle.read(p.databytecounts[k]))
            z=np.frombuffer(raw,dtype=p.dtype).reshape(th,tw)
            xx=ox+sx*(i*tw+.5+np.arange(tw))
            yy=oy-sy*(j*th+.5+np.arange(th))
            keep=(abs(xx-x)*80000<limit)[None,:]&(abs(yy-y)*100000<limit)[:,None]
            keep &= z!=256 if sensor=='dhj' else z!=0
            r,q=np.where(keep)
            if not len(r):
                continue
            dist=GEOD.inv(np.full(len(r),x),np.full(len(r),y),xx[q],yy[r])[2]
            dmin_with_zero=min(dmin_with_zero,float(dist.min()))
            dmin=min(dmin,float(dist[z[r,q]!=0].min(initial=limit)))
    return dmin,dmin_with_zero

def check():
    with (OUT/'clearance.csv').open() as f:
        sites=list(csv.DictReader(f))
    checked=[]
    with ExitStack() as stack:
        datasets={name:stack.enter_context(tifffile.TiffFile(DATA/(name+".tif"))) for name in ['auv','deeptow','dhj','gophoenix']}
        for rec in sites:
            lon,lat=float(rec['lon']),float(rec['lat'])
            r=float(rec['native_lower_radius_m'])
            values=[nearest(f,lon,lat,r+150,name) for name,f in datasets.items()]
            best,alt=np.min(values,axis=0)
            assert abs(best-5-r)<.01, (rec['rank'],best-5,r)
            checked.append(dict(rank=int(float(rec['rank'])),centre_m=round(best,3),dhj_zero_as_data_m=round(alt,3)))
    with (OUT/'native_check.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(checked[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(checked)
    print(len(checked),"nearest distances agree to 1 cm on the fixed rasters")
    print("DHJ fill sensitivity", [r['rank'] for r in checked if r['centre_m']!=r['dhj_zero_as_data_m']])

if __name__=='__main__':
    check()
