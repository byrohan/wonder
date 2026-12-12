"""Compare native holes to every interior A block corner in Figure 52."""
import numpy as np
import pandas as pd
from survey_grid import image,Fit,GEOD,SITES
from sources import OUT

# Approximate intersections digitised from grid lines alone on page 82.
# NW and SE limits of A blocks, south to north. y coordinates use a crop at y=115.
CORNERS=[
 ((66,486),(105,538)),((90,467),(129,524)),((147,431),(185,483)),
 ((203,391),(242,442)),((257,350),(297,400)),((309,309),(349,357)),
 ((360,267),(399,314)),((409,224),(451,269)),((461,177),(503,218)),
 ((505,134),(546,177)),((549,89),(591,129)),((594,42),(636,83))]

def detect(arr,point,tangent,n,thr):
    # Robust weighted fit, with a buffer to leave out the other line and
    # a 23 pixel span on either side of the vertex.
    x,y=point
    dy,dx=np.mgrid[-25:26,-25:26]
    a=arr[y-25:y+26,x-25:x+26].astype(float)
    white=(a[:,:,0]>205)&(a[:,:,1]>205)&(a[:,:,2]>thr)
    t=dx*tangent[0]+dy*tangent[1]
    h=-dx*tangent[1]+dy*tangent[0]
    mask=white&(abs(h)<5)&(abs(t)<n)&(abs(t)>5)
    s,z=t[mask],h[mask]
    assert len(s)>=9 and (s<0).any() and (s>0).any(),(x,y,len(s))
    coef=np.polyfit(s,z,1)
    for _ in range(4):
        w=1/np.sqrt(1+(z-np.polyval(coef,s))**2)
        coef=np.polyfit(s,z,1,w=w)
    perp=np.array([-tangent[1],tangent[0]])
    return point+perp*coef[1],tangent+perp*coef[0],len(s)

def vertices(arr,n=22,thr=135):
    f=Fit(82)
    out=[]
    for idx,(nw,se) in enumerate(CORNERS):
        lower=20-idx
        d=np.array(se)-np.array(nw)
        d=d/np.linalg.norm(d)
        for tag,point in [('NW',nw),('SE',se)]:
            p=np.array(point)+[0,115]
            a,v,n1=detect(arr,p,d,n,thr)
            b,u,n2=detect(arr,p,np.array([d[1],-d[0]]),n,thr)
            t=np.linalg.solve(np.column_stack((v,-u)),b-a)[0]
            xy=a+t*v
            x,y=f.lonlat(*xy)
            phi=GEOD.inv(x,y,*f.lonlat(*(xy+v*12)))[0]
            out.append(dict(corner=f'{lower}A/{lower+1}A {tag}',x=xy[0],y=xy[1],lon=x,lat=y,transverse_deg=phi,
                       pts_across=n1,pts_along=n2,move=float(np.linalg.norm(xy-p))))
    return pd.DataFrame(out)

def nearest(corners,table):
    out=[]
    for z in table.itertuples():
        d=GEOD.inv(np.full(len(corners),z.lon),np.full(len(corners),z.lat),corners.lon,corners.lat)[2]
        r=corners.iloc[d.argmin()]
        out.append(dict(rank=z.native_rank,corner=r.corner,km=d.min()/1000,
                        offset_deg=(z.long_bearing-r.transverse_deg+45)%90-45))
    return pd.DataFrame(out)

def main():
    a=image(82)
    h=pd.read_csv(OUT/'deep_fill.csv')
    c=vertices(a)
    w=nearest(c,h)
    c.to_csv(OUT/'a_block_corners.csv',index=False,float_format='%.7f')
    w.to_csv(OUT/'corner_distances.csv',index=False,float_format='%.7f')
    print(c[['corner','x','y','transverse_deg','pts_across','pts_along','move']].round(2).to_string(index=False))
    print(w.nsmallest(10,'km').round(3).to_string(index=False))

if __name__=='__main__':
    main()
