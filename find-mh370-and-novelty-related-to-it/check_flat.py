"""Follow-up to Pink's R9 and R10. Fixed centres from the public challenge log."""
import numpy as np
from contextlib import ExitStack
import rasterio as rio
from rasterio.windows import Window
from pyproj import Transformer,Geod
from clearance import native_patch
from fetch_sonar import paths,NAMES
from sonar import native_valid
from geo import write_csv

SITES=np.array([(94.695547,-33.659220),(94.473992,-33.867942),(94.461539,-33.857619),
                (94.40328,-33.928079),(94.390394,-33.917485),(93.404308,-35.228636),
                (90.1907,-36.373379)])
HOLE=[94.45410,-33.87390]
PROJ=Transformer.from_crs(4326,32746,always_xy=True)

def metric(xy):
    return np.column_stack(PROJ.transform(*np.asarray(xy).T))

def axis():
    p=metric(SITES[:5])
    start=np.mean(p[3:5],axis=0)
    v=np.mean(p[1:3],axis=0)-start
    return start,v/np.linalg.norm(v)

def relative(xy):
    start,unit=axis()
    delta=metric(xy)-start
    return delta@unit,delta@np.array([unit[1],-unit[0]])

def native_counts():
    geod=Geod(ellps="WGS84")
    rows=[]
    with ExitStack() as stack:
        src=[stack.enter_context(rio.open(f)) for f in paths()]
        for i,(lon,lat) in enumerate(SITES):
            target,expected=("gophoenix",243) if i<5 else ("deeptow",254)
            nearest=600.
            n=0
            for ds,name in zip(src,NAMES):
                patch=native_patch(ds,lon,lat,600)
                if patch is None:
                    continue
                z,x,y=patch
                different=z!=expected if name==target else native_valid(z,name)
                py,px=np.where(different)
                if len(py):
                    d=geod.inv(np.full(len(px),lon),np.full(len(px),lat),x[px],y[py])[2]
                    nearest=min(nearest,d.min())
                if name==target:
                    n=int((z==expected).sum())
            assert n>0
            rows.append(dict(rank=i+1,lon=lon,lat=lat,sensor=target,level=expected,
                             nearest_other_m=round(float(nearest),3),
                             radius_less_5m=round(float(nearest-5),3)))
    write_csv("flat_checks.csv",rows)
    print([r["radius_less_5m"] for r in rows])

def blocks(size,shift):
    # Independent implementation: min/max reductions on full-resolution row
    # panels followed by map projection. Blocks clipped at the edge are excluded.
    with rio.open(paths()[-1]) as ds:
        m=(ds.width-shift)//size
        for top in range(shift,ds.height-size+1,1024):
            n=min(1024,ds.height-top)//size
            z=ds.read(1,window=Window(shift,top,m*size,n*size))
            # pairwise reduction over strided views, no interpolation
            lo=hi=z
            for dim in [1,0]:
                for _ in range(int(np.log2(size))):
                    if dim==1:
                        lo=np.minimum(lo[:,0::2],lo[:,1::2])
                        hi=np.maximum(hi[:,0::2],hi[:,1::2])
                    else:
                        lo=np.minimum(lo[0::2],lo[1::2])
                        hi=np.maximum(hi[0::2],hi[1::2])
            r,c=np.where((lo>0)&(lo==hi)&(hi<=255))
            if len(c):
                x=ds.transform.c+ds.transform.a*(shift+size*(c+.5))
                y=ds.transform.f+ds.transform.e*(top+size*(r+.5))
                yield np.column_stack((x,y,lo[r,c]))

def assess():
    print("axis origin, vector",axis(),"R4 north cross-track",relative([HOLE])[1])
    out=[]
    for size,shift in [(4,0),(4,2),(8,0)]:
        b=np.concatenate(list(blocks(size,shift)))
        along,cross=relative(b[:,:2])
        for which in ["243","other"]:
            chosen=(b[:,2]==243) if which=="243" else b[:,2]!=243
            for condition in [False,True]:
                keep=chosen&(along>=15000 if condition else True)
                count=int(keep.sum())
                hit=int(np.sum(keep&(abs(cross)<1000)))
                out.append(dict(px=size,shift=shift,value=which,NE15=int(condition),
                                blocks=count,within_km=hit,percent=round(100*hit/count,5) if count else None))
                print(size,shift,which,condition,count,hit,flush=True)
    write_csv('flat_axis.csv',out)

if __name__=="__main__":
    native_counts()
    assess()
