"""Register the CSIRO Part IV panels by their overlaid model paths only."""
import pandas as pd
import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import minimize
from functools import lru_cache

from bran import *

# Original pixel centres are (0,0)...(480,397). Some are 480 columns wide.
# Reference camera scale and orientation are only used to build the density grid.
INITIAL=np.array([335.,210.,2.55,1.2])
ZOOM=3
H,W=398,481
Y,X=np.mgrid[:H,:W]


def project(q,p):
    x,y,k,a=p
    c,s=np.cos(np.radians(a)),np.sin(np.radians(a))
    return q@np.array([[c,s],[s,-c]])/k+np.array([x,y])


def invert(q,p):
    x,y,k,a=p
    c,s=np.cos(np.radians(a)),np.sin(np.radians(a))
    return (q-np.array([x,y]))@np.array([[c,s],[s,-c]])*k


@lru_cache(None)
def image(m,j):
    a=panel(m,j)
    if a.shape[1]!=W:
        return ndi.zoom(a,(1,W/a.shape[1],1),order=1)
    return a


@lru_cache(None)
def observed(m,w):
    indices=range(5) if w=='1.2' else [5]
    a=np.stack([image(m,j).min(-1) for j in indices])
    # The minimum channel is small for the blue sea or yellow search marks.
    return np.clip((np.median(a,axis=0)-42)/195,0,1)


@lru_cache(None)
def density(m,w,stop=34):
    # Rasterise physical length of every segment, not just the mean.
    q=local(raw(m,w))[:,:stop]
    dv=np.diff(q,axis=1)
    t=np.arange(0.5,80)/80
    xy=(q[:,:-1,None,:]+dv[:,:,None,:]*t[None,None,:,None]).reshape(-1,2)
    wt=np.repeat(np.linalg.norm(dv,axis=2),80)/80
    i,j=np.rint(project(xy,INITIAL)*ZOOM).astype(int).T
    valid=(i>=0)&(i<ZOOM*W)&(j>=0)&(j<ZOOM*H)
    z=np.bincount((i+j*W*ZOOM)[valid],weights=wt[valid],minlength=H*W*ZOOM**2)
    return ndi.gaussian_filter(z.reshape(H*ZOOM,W*ZOOM)*ZOOM**2,.72*ZOOM)


def sample_density(key,xy,p,alpha=45,stop=34):
    x,y=project(invert(xy,p),INITIAL).T*ZOOM
    d=ndi.map_coordinates(density(*key,stop),[y,x],order=1)
    return -np.expm1(-d/alpha)


def control_points(key):
    a=observed(*key)
    r=density(*key)[::ZOOM,::ZOOM]
    # Include dark halo pixels in dot products. Mask is independent of fitted transform.
    region=(X>=60)&(X<=370)&(Y>=15)&(Y<340)
    mask=region & ndi.maximum_filter((r>.05)|(a>.08),size=21)
    return np.c_[X[mask],Y[mask]],a[mask]


def cosine(a,b):
    # Sum products directly so multithreaded BLAS dispatch is unnecessary.
    return (a*b).sum()/np.sqrt((a*a).sum()*(b*b).sum())


def fit(keys,alpha=45,stop=34):
    def objective(p):
        return -np.mean([cosine(a,sample_density(key,x,p,alpha,stop)) for key,(x,a) in data])
    data=[(key,control_points(key)) for key in keys]
    res=minimize(objective,INITIAL,method='Powell',bounds=[(328,341),(204,217),(2.4,2.75),(-1,3.5)],
                  options={'xtol':.0001,'ftol':1e-7})
    return res.x,-res.fun


def registration():
    allkeys=list(FILES)
    cases=[('pooled',allkeys,45,34),('thin',allkeys,90,34),
           ('thick',allkeys,20,34),('truncate',allkeys,45,24)]
    for key in allkeys:
        name=str(key[0])+'_'+key[1]
        cases.extend([('use_'+name,[key],45,34),('omit_'+name,[k for k in allkeys if k!=key],45,34)])
    rows=[]
    for label,keys,alpha,stop in cases:
        p,s=fit(keys,alpha,stop)
        print(label,p.round(4),round(s,4),flush=True)
        rows.append(dict(fit=label,origin_x=p[0],origin_y=p[1],km_px=p[2],angle=p[3],cosine=s))
    cols=['origin_x','origin_y','km_px','angle']
    r=pd.DataFrame(rows)
    r.to_csv(R/'alignment.csv',index=False,float_format='%.8f')
    q=[]
    for m,w in allkeys:
        pts,z=control_points((m,w))
        for label in ('pooled',f'omit_{m}_{w}'):
            p=r.loc[r.fit==label,cols].to_numpy()[0]
            for model in (15,16):
                v=sample_density((model,w),pts,p)
                q.append(dict(model=m,wind=w,fit=label,predicted=model,cosine=cosine(z,v)))
    a=pd.DataFrame(q)
    a.to_csv(R/'cartography.csv',index=False,float_format='%.8f')
    print(a.round(3).to_string(index=False))


if __name__=='__main__':registration()
