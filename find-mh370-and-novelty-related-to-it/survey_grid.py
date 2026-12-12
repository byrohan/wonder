"""Search block assignment and coarse AUV campaign proximity from the 2017 report."""
import pymupdf
import numpy as np
import pandas as pd
from pyproj import Transformer,Geod
from PIL import Image,ImageDraw
from sources import DATA,OUT,digest,retrieve

REPORT='https://libraryonline.erau.edu/online-full-text/ntsb/miscellaneous-reports/Operational-Search-for-MH370-3-October-2017.pdf'
HASH='bb6ccea27d83d42caeaea2dfaad9c8b0b8e9e12c7e75c103fbf0e09628509bf3'
GEOD=Geod(ellps='WGS84')
SITES={'south':(87.82790,-37.94154),'centroid':(87.8265914,-37.9400482),'north':(94.45410,-33.87390)}
# Centres of white ticks at top (86, 88, ... E) and left (32, 34, ... S).
TICKS={
  78:([11,130.5,250,369.5,489.5,609,729,848.5],[139.5,281.5,427.5,577,730]),
  82:([38,158,277.5,397.5,516.5,637,756.5,876.5],[114,256.5,401.5,550.5,704]),
  84:([59.5,179.5,300,420,539.5,659,779.5],[98.5,241.5,387.5,536.5,690.5]),
  97:([109.5,230,349.5,469.5,590,709.5,829.5],[109,252,397.5,547.5,701])
}

def image(p):
    path=retrieve(REPORT,'operational.pdf',HASH,size_limit=44_000_000)
    with pymupdf.open(path) as doc:
        px=pymupdf.Pixmap(doc,doc[p-1].get_images()[0][0])
        assert px.n==3
        return np.frombuffer(px.samples,np.uint8).reshape(px.height,px.width,3)

class Fit:
    def __init__(self,p,epsg=3395,dropx=-1,dropy=-1):
        self.f=Transformer.from_crs(4326,epsg,always_xy=True)
        self.inv=Transformer.from_crs(epsg,4326,always_xy=True)
        tx,ty=map(np.array,TICKS[p])
        U,V=self.f.transform(np.arange(86.,86.+len(tx)*2,2.),np.zeros(len(tx)))[0],self.f.transform(np.zeros(len(ty)),-np.arange(32.,32.+len(ty)*2,2.))[1]
        self.u=np.polyfit(U,tx,1,w=(np.arange(len(tx))!=dropx).astype(float))
        self.v=np.polyfit(V,ty,1,w=(np.arange(len(ty))!=dropy).astype(float))
        self.rx=np.polyval(self.u,U)-tx
        self.ry=np.polyval(self.v,V)-ty
    def xy(self,x,y):
        a,b=self.f.transform(x,y)
        return np.polyval(self.u,a),np.polyval(self.v,b)
    def lonlat(self,u,v):
        return self.inv.transform((u-self.u[1])/self.u[0],(v-self.v[1])/self.v[0])

def inspect():
    for p in TICKS:
        img=image(p)
        fit=Fit(p)
        print(p,'tick residuals',np.round(fit.rx,1),np.round(fit.ry,1))
        out=[]
        for name in ['south','north']:
            a,b=fit.xy(*SITES[name])
            print(name,np.round([a,b],2))
            x,y=round(a),round(b)
            thumb=Image.fromarray(img[y-59:y+60,x-73:x+74]).resize((588,476),Image.Resampling.NEAREST)
            draw=ImageDraw.Draw(thumb)
            u=4*(a-x+73)+1.5
            v=4*(b-y+59)+1.5
            draw.ellipse((u-11,v-11,u+11,v+11),outline='#ee3003',width=2)
            draw.ellipse((u-2,v-2,u+2,v+2),fill='#ee3003')
            out.append(np.array(thumb))
        Image.fromarray(np.hstack(out)).save(DATA/f'centres{p}.png')

# Approximate windows read from the marked search grid in the original graphics.
ANCHOR={78:(120,572),82:(147,546),84:(169,532)}
def axis(a,p,along,threshold=165,radius=36,skip=5,method='line'):
    y,x=np.indices(a.shape[:2])
    start=np.array(ANCHOR[p],float)
    u,v=x-start[0],y-start[1]
    angle=np.deg2rad(-35 if along else 55)
    t=np.array([np.cos(angle),np.sin(angle)])
    d=np.array([-t[1],t[0]])
    s=t[0]*u+t[1]*v
    h=d[0]*u+d[1]*v
    lo=a.min(axis=2)
    line=(lo>=threshold)&(a[:,:,0]>200)&(a[:,:,1]>200)
    if p==78 and along:
        r,g,b=a.astype(float).transpose(2,0,1)
        line=(b>g+65)&(b>r+20)&(r>50)&(g<110)
    # Ignore the intersection and use both arms of the line.
    mask=(abs(s)>skip)&(abs(s)<radius)&(abs(h)<3.6)&line
    s,h=s[mask],h[mask]
    n=len(h)
    assert (s<0).sum()>=3 and (s>0).sum()>=3
    if method=='quad':
        coef=np.polyfit(s,h,2)
    else:
        coef=np.polyfit(s,h,1)
    resid=h-np.polyval(coef,s)
    offset=coef[-1]
    return start+d*offset,t+d*coef[-2],n,np.sqrt(np.mean(resid**2))

def vertex(arr,p,**kwargs):
    a,da,n,ra=axis(arr,p,True,**kwargs)
    b,db,m,rb=axis(arr,p,False,**kwargs)
    w=np.linalg.solve(np.column_stack((da,-db)),b-a)
    pt=a+da*w[0]
    return pt,da/np.linalg.norm(da),db/np.linalg.norm(db),n,m,ra,rb

def campaign_masks(a,tol=68):
    # Figure 65 key: Equator magenta, Supporter cyan, Harmony green.
    targets=np.array([[113,0,77],[38,171,225],[115,168,16]])
    y,x=np.indices(a.shape[:2])
    crop=(x>35)&(x<715)&(y>115)&(y<705)&((x<526)|(y<544))
    return [crop & (((a.astype(float)-t)**2).sum(axis=2)<=tol**2) for t in targets]

def proximity(a,fit,tol):
    masks=campaign_masks(a,tol)
    f=pd.read_csv(OUT/'deep_fill.csv')
    records=[]
    for name,mask in zip(['Equator','Supporter','Harmony','any'],masks+[np.logical_or.reduce(masks)]):
        j,i=np.where(mask)
        lon,lat=fit.lonlat(i,j)
        for label,x,y in [*[(k,*v) for k,v in SITES.items()],
                          *[(str(z.native_rank),z.lon,z.lat) for z in f.itertuples() if z.native_rank<=17]]:
            dist=GEOD.inv(np.full(len(i),x),np.full(len(i),y),lon,lat)[2]
            sel=dist.argmin()
            records.append(dict(site=label,campaign=name,tolerance=tol,pixels=len(i),distance_km=dist[sel]/1000,
                                pixel_x=i[sel],pixel_y=j[sel]))
    return pd.DataFrame(records)

def sensitivity():
    rows=[]
    for p in [82,84]:
        a=image(p)
        for epsg in [3395,3857]:
            fits=[Fit(p,epsg)]+[Fit(p,epsg,dropx=i) for i in range(len(TICKS[p][0]))]+[Fit(p,epsg,dropy=i) for i in range(len(TICKS[p][1]))]
            for tol in [145,165,185]:
                for radius in [24,36,48]:
                    for method in ['line','quad']:
                        pt,u,v,n,m,ra,rb=vertex(a,p,threshold=tol,radius=radius,method=method)
                        for i,fit in enumerate(fits):
                            x,y=fit.lonlat(*pt)
                            q=np.array(fit.xy(*SITES['south']))-pt
                            delta=GEOD.inv(x,y,*SITES['south'])[2]
                            rows.append(dict(page=p,epsg=epsg,omit=i,brightness=tol,radius=radius,model=method,
                              x=pt[0],y=pt[1],lon=x,lat=y,south_m=delta,
                              centroid_m=GEOD.inv(x,y,*SITES['centroid'])[2],
                              e_along_px=q@u,e_cross_px=q@v,pts_along=n,pts_cross=m,
                              rms_along=ra,rms_cross=rb,largest_tick_residual=max(max(abs(fit.rx)),max(abs(fit.ry)))))
    return pd.DataFrame(rows)

def high_res():
    from deep_check import nearest
    import tifffile
    with tifffile.TiffFile(DATA/'auv.tif') as tf:
        r=[]
        for name,(x,y) in SITES.items():
            q=nearest(tf,x,y,limit=65000)
            r.append(dict(site=name,**q))
    return pd.DataFrame(r)

def control(a,f,tol):
    g=pd.read_csv(OUT/'deep_fill.csv')
    mask=np.logical_or.reduce(campaign_masks(a,tol))
    j,i=np.where(mask)
    lon,lat=f.lonlat(i,j)
    rows=[]
    for s in g.itertuples():
        dist=GEOD.inv(np.full(len(i),s.lon),np.full(len(i),s.lat),lon,lat)[2]
        rows.append(dict(native_rank=s.native_rank,filled=s.auv/s.pixels,tolerance=tol,km=dist.min()/1000))
    return pd.DataFrame(rows)

def main():
    for page in TICKS:
        fit=Fit(page)
        print('Page',page,'projected S, N',*[np.round(fit.xy(*SITES[k]),3) for k in ['south','north']])
    v=sensitivity()
    v.to_csv(OUT/'grid_corner.csv',index=False,float_format='%.7f')
    print(v.groupby('page')[['south_m','centroid_m','e_along_px','e_cross_px']].agg(['min','max']).round(3))
    a=image(97)
    f=Fit(97)
    q=pd.concat([proximity(a,f,t) for t in [45,50,55,60,65,68,70,75,80,85,90]])
    q.to_csv(OUT/'campaign_nearest.csv',index=False,float_format='%.7f')
    c=pd.concat([control(a,f,t) for t in [50,68,75]])
    c.to_csv(OUT/'campaign_comparison.csv',index=False,float_format='%.7f')
    print(q[(q.campaign=='any')&q.site.isin(SITES)].pivot(index='tolerance',columns='site',values='distance_km').round(3))
    h=high_res()
    h.to_csv(OUT/'campaign_native.csv',index=False,float_format='%.9f')
    print(h.to_string(index=False))

if __name__=='__main__':
    main()
