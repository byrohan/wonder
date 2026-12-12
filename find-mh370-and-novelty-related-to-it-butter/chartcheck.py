"""Check the sensitivity of Wonder R40 with both original PDF images."""
from stripcheck import *
from contacts import public
from scipy.ndimage import label
from scipy.spatial import cKDTree
from PIL import Image
import pymupdf,io
DATA={
10:('https://web.archive.org/web/20210411182714id_/http://www.mh370.gov.my/en/mh370-underwater-search-2018?download=132:3-april-2018-english-version','c5ec6e4c39215db3b9041095f0cab686806ab5a1787ee9a5c80b58cde7e7d7c8',36),
18:('https://web.archive.org/web/20190920215828id_/http://mh370.gov.my/en/mh370-underwater-search-2018?download=150:29-may-2018-english-version','48421a60fad43a7bb5d5bc7cc3d3d03c454af9d151de7fcb69f013011b5f99ac',30)}
# The first set comes from R40. A second reading by Cobalt comes from R21.
MARKS={
10:[[(133,23),(334,24),(537,27),(135,261),(530,265),(137,499),(331,499),(524,502)],
    [(133,23),(335,23),(537,27),(135,261),(532,266),(138,499),(330,499),(524,503)]],
18:[[(101,18),(253,18),(404,20),(103,191),(399,194),(106,365),(250,364),(394,367)],
    [(101,18),(253,18),(404,20),(103,191),(399,194),(105,364),(249,364),(394,367)]]}
GROUND=np.array([P.transform(lon,lat)for lat in [-32,-34,-36]for lon in [92,94,96]if (lon,lat)!=(94,-34)])
def read(i):
    url,h,j=DATA[i]
    path=public('update%d.pdf'%i,url,h)
    with pymupdf.open(path) as doc:
        return np.asarray(Image.open(io.BytesIO(doc.extract_image(j)['image'])).convert('RGB'),float)
def project(i,source,omit):
    t=np.c_[MARKS[i][source],np.ones(8)]
    mask=np.arange(8)!=omit
    f=np.linalg.pinv(t[mask])@GROUND[mask]
    residual=np.linalg.norm(t@f-GROUND,axis=1)
    return f,residual
def sets(a):
    candidates=np.sum((a-[169,207,194])**2,axis=2)<=55**2
    labels,n=label(candidates,np.ones((3,3)))
    large=np.nonzero(np.bincount(labels.ravel())>=40)[0]
    y,x=np.where(np.isin(labels,large[large>0]))
    body=np.c_[x,y]
    index=cKDTree(body)
    for threshold in [0,95,110,125,140]:
        if threshold==0:yield threshold,body;continue
        v,u=np.where(a.sum(axis=2)<3*threshold)
        p=np.c_[u,v]
        yield threshold,np.vstack([body,p[index.query(p)[0]<3.5]])
def audit():
    import pandas as pd
    rows=[]
    for i in DATA:
        a=read(i)
        for threshold,xy in sets(a):
            coords=np.c_[xy,np.ones(len(xy))]
            for source in range(2):
                for omit in range(-1,8):
                    f,res=project(i,source,omit)
                    X,Y=(coords@f).T
                    raw=distance(X,Y,False)
                    exact=distance(X,Y,True)
                    # R40 metric subtracts 1 km plus 250 m from distance to the finite centreline.
                    # Also compute the pixel half-diagonal for this affine fit.
                    pixel=np.linalg.norm(np.array([[.5,.5],[.5,-.5]])@f[:2],axis=1).max()
                    j=exact.argmin()
                    rows.append(dict(update=i,controls=['R40','R21'][source],threshold=threshold,omit=omit,
                        r40_m=round(raw.min()-1250,3),centre_to_box_m=round(exact[j],3),max_halfdiag_m=round(pixel,3),
                        box_bound_m=round(exact[j]-pixel,3),holdout_m=round(res[omit],3) if omit>=0 else None,
                        x=int(xy[j,0]),y=int(xy[j,1])))
    export('chart_margin',rows)
    df=pd.DataFrame(rows)
    print(df.groupby(['update','controls','threshold'])[['r40_m','box_bound_m']].min().round(1).to_string())
    print('worst holdout',df.groupby(['update','controls']).holdout_m.max().round(1))
if __name__=='__main__':audit()
