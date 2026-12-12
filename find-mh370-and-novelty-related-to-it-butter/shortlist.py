"""Check only the approximate centre named in Wonder R84, not the full transect."""
import numpy as np
from grid import local,open_all,take,RESULTS,GEOD
from map65 import picture,registration
from evidence import export
from survey_arc import ga,closest
from shapely import geometry
from shiplegs import segments
from scipy.spatial import cKDTree
POINT=(92.077,-35.166)
def check():
    t=local(*POINT)
    p,q=np.meshgrid(np.arange(-2000,2001,5),np.arange(-2000,2001,5))
    d=np.hypot(p,q)
    x,y=t.transform(p,q,direction='INVERSE')
    masks={}
    for k,s in open_all().items():
        masks[k]=take(s,x,y)>0
    masks['union']=np.logical_or.reduce(list(masks.values()))
    out=[]
    for k,w in masks.items():
        for r in [100,250,500,1000,2000]:
            sel=d<=r
            out.append(dict(layer=k,radius=r,n=int(sel.sum()),fraction=round(w[sel].mean(),6)))
        print(k,'point',w[400,400],'dist',d[w].min(initial=2000.),[a['fraction']for a in out[-5:]])
    export('r84_pixels',out)
    pix,_=registration()
    i,j=np.rint(pix(*POINT)).astype(int)
    print('figure colour',picture()[j,i],'survey offset NM',closest(ga(),POINT)/1852)
    rows=[]
    for name,times,a,h,speed,ok in segments():
        pos=np.c_[*t.transform(*a.T)]
        origin=geometry.Point(0.,0.)
        km=np.array([origin.distance(geometry.LineString([p0,p1]))/1000 for p0,p1 in zip(pos,pos[1:])])
        i=np.where(ok,km,np.inf).argmin()
        rows.append(dict(trip=name,min_km=round(km[i],4),nearest_fix_km=round(np.linalg.norm(pos,axis=1).min()/1000,4),start_utc=times[i],end_utc=times[i+1],knots=round(speed[i],3)))
    export('r84_surface',rows)
    print(sorted(rows,key=lambda r:r['min_km'])[:3])
if __name__=='__main__':check()
