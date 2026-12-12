"""Does Figure 65 mark the rectangle even after fitting the map elsewhere?"""
from contacts import public,SITES
from grid import ROOT,RESULTS,GEOD,local
from stripcheck import P,BACK,A,B,DIR,LEFT,L,AB,BOX,distance
from evidence import export
import numpy as np,io,pymupdf
from scipy.spatial import cKDTree
from PIL import Image
from pyproj import Transformer
URL='https://libraryonline.erau.edu/online-full-text/ntsb/miscellaneous-reports/Operational-Search-for-MH370-3-October-2017.pdf'
HASH='bb6ccea27d83d42caeaea2dfaad9c8b0b8e9e12c7e75c103fbf0e09628509bf3'
def picture():
    path=public('atsb.pdf',URL,HASH)
    with pymupdf.open(path) as d:
        img,=[z for z in d[96].get_images() if z[2:4]==(886,771)]
        return np.array(Image.open(io.BytesIO(d.extract_image(img[0])['image'])),float)
def registration():
    x=np.arange(86,99,2)
    y=np.arange(32,41,2)
    # Mercator in WGS84. Fit one common scale factor after centring both axes.
    tr=Transformer.from_crs(4326,3395,always_xy=True)
    a,b=tr.transform(x,np.zeros_like(x))[0],tr.transform(np.zeros_like(y),-y)[1]
    u=np.array([110,230,350,470,590,710,829])
    v=np.array([109,252,398,547,701])
    flat=np.r_[a-a.mean(),b.mean()-b]
    slope=flat@np.r_[u-u.mean(),v-v.mean()]/(flat@flat)
    def pix(lon,lat):
        q,r=tr.transform(lon,lat)
        return (q-a.mean())*slope+u.mean(),(b.mean()-r)*slope+v.mean()
    def coord(i,j):
        return tr.transform((i-u.mean())/slope+a.mean(),b.mean()-(j-v.mean())/slope,direction='INVERSE')
    print('tick residuals',np.round(np.r_[pix(x,x*0)[0]-u,pix(y*0,-y)[1]-v],3))
    return pix,coord

def masks():
    r,g,b=picture().transpose(2,0,1)
    return (r-g>90)&(b-g>55),(g-r>45)&(b-r>70),(g-b>50)&(r-b>35)
def run():
    pix,coord=registration()
    mag,blue,green=masks()
    j,i=np.where(mag)
    lon,lat=coord(i,j)
    keep=(lat<-32.5)&(lat>-39)&(lon>87)&(lon<96)&~((i>525)&(j>550))
    i,j=i[keep],j[keep]
    print('Equator-colour pixels',len(i))
    path=ROOT/'occupied.npy'
    if not path.exists():
        from auvs import build
        build()
    xy=np.load(path)
    x,y=pix(*xy.T)
    # Split at 35 km from the rectangle, keeping a wide buffer out of registration.
    a,b=P.transform(*coord(i,j))
    dist=distance(a,b,True)
    train=dist>35000
    # Fit pixel shift to how closely the remaining Equator marks approach any AUV tile.
    tr=cKDTree(np.c_[x,y])
    costs=[]
    for du in np.arange(-2,2.01,.25):
        for dv in np.arange(-2,2.01,.25):
            d=tr.query(np.c_[i[train]-du,j[train]-dv])[0]
            costs.append((np.minimum(d,3).mean(),du,dv))
    score,u,v=min(costs)
    print('registration n, score, shift',sum(train),score,u,v)
    t=cKDTree(np.c_[*P.transform(*xy.T)])
    ref=np.linspace(A,B,350)
    samples=np.array([ref+s*LEFT for s in [-250,0,250]])
    nearest=t.query(samples)[0]
    print('distance to nearest occupied tile centre (m)',np.round([nearest.min(),nearest.max()]))
    rows=[]
    for tag,du,dv in [('ticks',0,0),('outside_35km',u,v),('independent_axes',0,0)]:
        for s,pts,d in zip([-250,0,250],samples,nearest):
            lon,lat=BACK.transform(*pts.T)
            ii,jj=pix(lon,lat)
            if tag=='independent_axes':
                ii=np.interp(lon,np.arange(86,99,2),[110,230,350,470,590,710,829])
                jj=np.interp(-lat,[32,34,36,38,40],[109,252,398,547,701])
            ix=np.floor(ii+du+.5).astype(int)
            iy=np.floor(jj+dv+.5).astype(int)
            match=mag[iy,ix]
            unique=np.unique(np.c_[iy,ix],axis=0)
            row=dict(method=tag,offset_m=s,du=du,dv=dv,n=len(match),pink=match.sum(),distinct_pixels=len(unique),
              distinct_pink=mag[tuple(unique.T)].sum(),tile_min_m=round(d.min(),2),tile_max_m=round(d.max(),2))
            rows.append(row);print(row['method'],s,match.sum(),len(unique))
    export('figure65',rows)
    # Interrogate all identical-colour marks, away from legend and title.
    rows=[]
    for tag,du,dv in [('ticks',0,0),('outside_35km',u,v)]:
        x0,y0=P.transform(*coord(i-du,j-dv))
        d=t.query(np.c_[x0,y0])[0]
        for label,use in [('near',~train),('far',train),('combined',np.ones(len(i),bool))]:
            a=d[use]
            rows.append(dict(method=tag,where=label,count=len(a),median_m=round(np.median(a),2),
               p90_m=round(np.percentile(a,90),2),over3km=(a>3000).sum(),over6km=(a>6000).sum(),over10km=(a>10000).sum()))
    export('figure65_all',rows)
    rgb=picture()
    for k,p in SITES.items():
        ix,iy=np.rint(pix(*p)).astype(int)
        print(k,ix,iy,rgb[iy,ix])
    # Compare the same diagnostic for other AUV campaigns, excluding
    # the legend and map edges, and restricting to saturated colours.
    summary=[]
    masks_to_test=[]
    for name,base,row in [('Equator',mag,635),('Supporter',blue,671),('Harmony',green,703)]:
        swatch=np.median(rgb[row-4:row+4,559:584],axis=(0,1))
        color=np.linalg.norm(rgb-swatch,axis=2)
        masks_to_test.append((name,base,'relative'))
        for threshold in [35,50,65]:
            masks_to_test.append((name,color<=threshold,str(threshold)))
    for label,mask,criterion in masks_to_test:
        j,i=np.where(mask)
        lon,lat=coord(i,j)
        keep=(lat<-32.5)&(lat>-39.8)&(lon>86)&(lon<96.4)&~((i>525)&(j>550))
        i,j=i[keep],j[keep]
        # Remove background that is far from the grey survey polygon.
        from scipy.ndimage import maximum_filter
        grey=(np.ptp(rgb,axis=2)<10)&(abs(rgb[:,:,0]-104)<10)
        near=maximum_filter(grey,size=15)[j,i]
        for scope,test in [('all',np.ones(len(i),bool)),('near_grey',near)]:
            for tag,du,dv in [('ticks',0,0),('outside_35km',u,v)]:
                x0,y0=P.transform(*coord(i[test]-du,j[test]-dv))
                d=t.query(np.c_[x0,y0])[0]
                summary.append(dict(campaign=label,criterion=criterion,scope=scope,fit=tag,n=len(d),median_m=round(np.median(d),1),
                   far3=(d>3000).sum(),far6=(d>6000).sum(),far10=(d>10000).sum(),prop6=round(np.mean(d>6000),4)))
    export('figure65_campaign',summary)
    print('other marks' ,[(q['where'],q['count'],q['median_m'],q['over6km']) for q in rows])
if __name__=='__main__':run()
