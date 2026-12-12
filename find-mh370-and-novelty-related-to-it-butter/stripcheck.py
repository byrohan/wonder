"""Direct all-layer tests of Wonder R38 and R48. No map outlines or resampling."""
from grid import open_all,local,GEOD
from contacts import contacts
from evidence import export
from pyproj import Transformer
from rasterio.windows import Window
import numpy as np
P=Transformer.from_crs(4326,32746,always_xy=True)
BACK=Transformer.from_crs(32746,4326,always_xy=True)
AB=np.array([[92.40173,-34.97342],[92.68169,-34.76112]])
A,B=np.array(P.transform(*AB.T)).T
L=np.linalg.norm(B-A)
DIR=(B-A)/L
LEFT=np.array([-DIR[1],DIR[0]])
BOX=np.array([A+250*LEFT,B+250*LEFT,B-250*LEFT,A-250*LEFT])
def uv(x,y):
    return (x-A[0])*DIR[0]+(y-A[1])*DIR[1],(x-A[0])*LEFT[0]+(y-A[1])*LEFT[1]
def distance(x,y,rectangle):
    u,v=uv(x,y)
    return np.hypot(np.maximum(-u,u-L).clip(min=0),np.maximum(abs(v)-(250 if rectangle else 0),0))
def point_values(ds,locs):
    result=[]
    for lon,lat in locs:
        row,col=ds.index(lon,lat)
        if 0<=row<ds.height and 0<=col<ds.width:
            a=int(ds.read(1,window=Window(col,row,1,1))[0,0])
            result.append(a if 0<a<256 else 0)
        else:result.append(0)
    return result
def candidate_tiles(ds,lon,lat,pad):
    # Here 1 degree is >85 km in longitude and >109 km in latitude.
    # Use 75 km for both, plus two cells around a dense sequence of axis points.
    margin=pad/75000
    top,left=ds.index(lon.min()-margin,lat.max()+margin)
    bottom,right=ds.index(lon.max()+margin,lat.min()-margin)
    for r in range(max(0,top-2),min(ds.height,bottom+3),512):
        for c in range(max(0,left-2),min(ds.width,right+3),512):
            yield Window(c,r,min(ds.width-c,512),min(ds.height-r,512))
def nearest(ds,contact=None,limit=2500):
    if contact is None:
        x,y=np.linspace(A,B,501).T
        lon,lat=BACK.transform(x,y)
        metrics=['axis','rectangle']
        fn=lambda a,b:{m:distance(*P.transform(a,b),m=='rectangle') for m in metrics}
    else:
        lon,lat=np.array(contact)[:,None]
        metrics=['FE0194']
        project=local(*contact)
        fn=lambda a,b:{'FE0194':np.hypot(*project.transform(a,b))}
    best={m:(limit,None,None,None) for m in metrics}
    for win in candidate_tiles(ds,lon,lat,limit+300):
        # The farthest corner is at most ~2.2 km from the centre of these native tiles.
        centre=ds.transform*(win.col_off+win.width/2,win.row_off+win.height/2)
        corner=ds.transform*(win.col_off,win.row_off)
        radius=GEOD.inv(*centre,*corner)[2]*1.1+20
        if all(v>radius+best[m][0] for m,v in fn(*centre).items()):continue
        z=ds.read(1,window=win)
        r,c=np.nonzero((z>0)&(z<=255))
        if not len(c):continue
        x,y=ds.transform*(c+win.col_off+.5,r+win.row_off+.5)
        for m,d in fn(x,y).items():
            j=np.argmin(d)
            if d[j]<best[m][0]:best[m]=(float(d[j]),float(x[j]),float(y[j]),int(z[r[j],c[j]]))
    return [dict(query=m,min_or_bound_m=round(v[0],3),censored=v[1] is None,lon=v[1],lat=v[2],value=v[3]) for m,v in best.items()]
def run():
    data=list(contacts())
    sites=[d['lonlat'] for d in data]
    id=[d['CONTACT_RE'] for d in data]
    pos=sites[id.index('FE0194')]
    layers=open_all()
    samples=np.array([point_values(ds,sites) for ds in layers.values()]).T
    empty=np.flatnonzero(samples.max(1)==0)
    print('blank',[(id[i],sites[i]) for i in empty],flush=True)
    print('axis',L,'area km²',L*.0005,'FE0194 to box',distance(*P.transform(*pos),True),flush=True)
    export('strip_contacts',[dict(ref=k,**dict(zip(layers,row))) for k,row in zip(id,samples)])
    rows=[]
    for name,ds in layers.items():
        for r in nearest(ds)+nearest(ds,pos,9000):
            r['layer']=name
            rows.append(r)
            print(r,flush=True)
    export('strip_nearest',rows)
if __name__=='__main__':run()
