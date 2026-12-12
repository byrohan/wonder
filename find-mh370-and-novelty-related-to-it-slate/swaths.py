"""Approximate the widths and boundaries of the completed-track markings.
No assumed sensor detection range. No observation anchors or particle positions in fitting.
"""
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.optimize import minimize
from scipy.special import expit

from register import project,image,H,W,X,Y
from bran import R,local
from transect import CAMERA
from footprints import records

DATES=['Mar 28','Mar 29','Mar 30','Mar 31','Apr 1']
SPACING=np.array([14,15,12,16,12])
PLANNED=np.array([298636,274705,251009,164087,223143])
THETA=np.array([0,-18.65,-18.65,0,35.5])
CENTER=np.array([240.,199.])
# (along shear, cross tilt, cross curvature), displacements in pixels at 100 px
BEND=[(-1.6,.8,1.0),(-9.,-2.2,1.),(-9.,-2.4,1.),(1.,-.3,.8),(13.,.6,1.1)]
# Hand-measured initial limits for rectified groups of strokes.
# (top,bottom,count,left,right) in increasing screen coordinates.
G=[
 [(-134,-114.5,2,-54,105),(-85.5,-37,5,-53,105),
  (-41,-21,2,-149,-58),(-17.5,2.5,2,-52,105),
  (71,81,1,1,104),(81,100,2,-49,104)],
 [(-101.5,-81,2,-31,119),(-70.5,-39.5,3,-31,119),
  (-7.5,3,1,-30,120),(24.5,159,13,-30,120)],
 [(-93.7,-77.2,2,-55,93),(-60.5,-44,2,-55,93),
  (-26.9,-10.1,2,-55,94),(-10.1,-1.7,1,-55,-16),
  (-1.7,57,7,-55,94),(57,74,2,-17,94),(74,90.7,2,-54,94),
  (140.7,157.3,2,-52,92)],
 [(-61.4,50.7,10,-119,34),(73.5,118,4,-116,33)],
 [(-34.4,-9.5,3,-43,114),(-9.5,-1,1,67,114),
  (-1,7.5,1,36,114),(7.5,32.5,3,-42,114),
  (50,66.8,2,-41,113),(66.8,75.2,1,-41,72),(75.2,117.2,5,-41,112),
  (141.5,149.7,1,34,111),(149.7,183,4,-40,111)]]
ZOOM=4


def rotate(j,xy):
    c,s=np.cos(np.radians(THETA[j])),np.sin(np.radians(THETA[j]))
    return (xy-CENTER)@np.array([[c,-s],[s,c]])


def straighten(uv,b):
    u,v=uv[...,0],uv[...,1]
    return u-b[0]*v/100,v-b[1]*u/100-b[2]*(u/100)**2


def initial(j):
    a=np.asarray(G[j])
    edge=np.unique(a[:,:2].ravel())
    return np.r_[BEND[j],edge,a[:,3:].ravel()]


def shapes(j,p):
    a=np.asarray(G[j])
    v,ii=np.unique(a[:,:2].ravel(),return_inverse=True)
    bounds=p[3:3+len(v)][ii].reshape(-1,2)
    return np.c_[bounds,a[:,2],p[3+len(v):].reshape(-1,2)]


def render(j,p,uv):
    """Implicit rounded strips. Positive inside. Only the zero level is exact."""
    u,v=straighten(uv,p)
    val=np.full_like(u,-1e4)
    for lo,hi,n,left,right in shapes(j,p):
        ok=(v>lo-9)&(v<hi+9)&(u>left-9)&(u<right+9)
        if not ok.any():continue
        rad=(hi-lo)/(2*n)
        y=v[ok]-lo
        x=np.minimum(u[ok]-left,right-u[ok])
        d=np.minimum(y,hi-lo-y)
        # Scalloped ends of contiguous strokes. In the interior only the
        # external boundary matters, even when individual strokes touch.
        center=(np.clip(np.floor(y/(2*rad)),0,n-1)*2+1)*rad
        cap=rad-np.hypot(np.maximum(0,rad-x),y-center)
        val[ok]=np.maximum(val[ok],np.where(x<rad,cap,d))
    return val


@lru_cache(None)
def marks(m,j):
    a=np.stack([image(m,k) for k in ([j,5] if j==3 else [j])])
    color=(np.minimum(a[:,:,:,0],a[:,:,:,1])-a[:,:,:,2]).max(0)
    # Blue sea with no overlaid text, white path or coloured arrow is
    # confident negative evidence. The bright static arc and old seabed
    # search are present on all days, and are excluded on all panels.
    sea=((a[:,:,:,2]>a[:,:,:,0]+18)&(a[:,:,:,0]<90)).any(0)
    static=np.min([np.minimum(image(m,k)[:,:,0],image(m,k)[:,:,1])
                   for k in range(5)],axis=0)>105
    static=ndi.binary_dilation(static,iterations=2)
    return color,sea,~static


def train(j,m):
    p0=initial(j)
    uv=rotate(j,np.stack([X,Y],axis=-1))
    color,sea,active=marks(m,j)
    bright=(color>80)&active
    band=np.abs(render(j,p0,uv))<5
    keep=band&active&(bright|sea)
    a=uv[keep]
    y=bright[keep].astype(float)
    # Asymmetric gap in the colour evidence at antialiased edges can
    # expand the estimate. Use colour transitions alone near visible edges.
    trans=ndi.binary_dilation(bright,iterations=2)&active&~bright
    ok=trans&band&((color>15)|sea)
    if ok.any():
        a=np.vstack([a,uv[ok&~keep]])
        y=np.r_[y,np.zeros((ok&~keep).sum())]
    sigma=np.r_[1,1,1,np.full(len(p0)-3,1.3)]
    def cost(delta):
        z=render(j,p0+delta,a)
        residual=expit(z/.42)-y
        return np.sum(residual**2)+2*np.sum((delta/sigma)**2)
    result=minimize(cost,np.zeros_like(p0),method='L-BFGS-B',
               bounds=[(-2.8,2.8)]*len(p0),options={'eps':1e-6,'ftol':1e-7,'maxiter':150,'maxls':45})
    print(DATES[j],m,round(cost(0),1),round(result.fun,1),result.success,result.message,flush=True)
    return p0+result.x


@lru_cache(None)
def pars(j,fit='mean'):
    if fit=='hand':return initial(j)
    df=pd.read_csv(R/'swath_fit.csv')
    return df[(df.day==j)&(df.fit==fit)].sort_values('term').value.to_numpy()


@lru_cache(maxsize=6)
def margin_map(j,fit='mean'):
    # Integrate the union of all strips in one screen. The field is a signed
    # distance to that union in chart pixels. Clip at the panel edge.
    yy,xx=np.mgrid[:H*ZOOM,:W*ZOOM]
    uv=rotate(j,np.stack([xx,yy],axis=-1)/ZOOM+(1/ZOOM-1)/2)
    b=render(j,pars(j,fit),uv)>=0
    padded=np.pad(b,1)
    outer=ndi.distance_transform_edt(~padded)[1:-1,1:-1]
    inner=ndi.distance_transform_edt(padded)[1:-1,1:-1]
    return ((inner-outer-np.where(b,.5,-.5))/ZOOM).astype('f4')


def margin(j,xy,fit='mean'):
    z=(xy.reshape(-1,2)+.5)*ZOOM-.5
    a=ndi.map_coordinates(margin_map(j,fit),z[:,::-1].T,order=1,mode='constant',cval=-100.)
    return a.reshape(xy.shape[:-1])


def evaluate():
    cam=CAMERA().loc['pooled'].to_numpy()
    rows=[]
    strips=[]
    for j in range(5):
        for fit,m in [('hand',15),('br15',16),('br16',15),('mean',15),('mean',16)]:
            p=pars(j,fit)
            b=render(j,p,rotate(j,np.stack([X,Y],axis=-1)))>=0
            color,sea,active=marks(m,j)
            yes=(color>80)&active
            neg=sea&active&~yes
            tp=(b&yes).sum()
            fp=(b&neg).sum()
            fn=(~b&yes).sum()
            rows.append(dict(day=j,fit=fit,test_panel=m,marked=int(yes.sum()),missed=fn,
                 on_sea=fp,visible_iou=tp/(tp+fp+fn),rendered_km2=b.sum()*cam[2]**2,
                 planned_km2=PLANNED[j],count=sum(row[2] for row in G[j]),spacing_nm=SPACING[j]))
            if fit=='mean' and m==15:
                for row in shapes(j,p):
                    lo,hi,n,l,r=row
                    strips.append(dict(day=j,top=lo,bottom=hi,rows=int(n),left=l,right=r,
                          width_nm=(hi-lo)*cam[2]/1.852/n))
    a=pd.DataFrame(rows)
    a.to_csv(R/'swath_test.csv',index=False,float_format='%.6f')
    pd.DataFrame(strips).to_csv(R/'swath_bands.csv',index=False,float_format='%.6f')
    print(a[a.fit=='mean'].round(3).to_string(index=False))
    obs=records().dropna(subset=['lon','lat'])
    test=[]
    for j in range(5):
        q=obs[obs.day.astype(int)==j+20]
        if not len(q):continue
        v=local(q[['lon','lat']].to_numpy())
        for fit in ('mean','hand','br15','br16'):
            for c,p in CAMERA().iterrows():
                xy=project(v,p.to_numpy())
                z=margin(j,xy,fit)
                test.extend(dict(day=j,photo=ph,fit=fit,camera=c,margin_px=t)
                     for ph,t in zip(q.photo,z))
    t=pd.DataFrame(test)
    t.to_csv(R/'swath_photos.csv',index=False,float_format='%.6f')
    print(t.groupby('day').agg({'photo':'nunique','margin_px':['min','max']}))


if __name__=='__main__':
    rows=[]
    for j in range(5):
        a,b=train(j,15),train(j,16)
        for f,p in [('br15',a),('br16',b),('mean',(a+b)/2)]:
            rows.extend(dict(day=j,fit=f,term=i,value=v) for i,v in enumerate(p))
    pd.DataFrame(rows).to_csv(R/'swath_fit.csv',index=False,float_format='%.7f')
    evaluate()
