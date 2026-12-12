"""Independent WGS84 path projection and 1 m sampling check at the 17NW example.
Use the same design of fields, recompute cross-track distance and obstruction in Python.
"""
import numpy as np,pandas as pd
from scipy.ndimage import map_coordinates
from types import SimpleNamespace
from grid import local
from contacts import pos
from .terrain_grid import geo,pix,gc,dem,R
from .alternatives import fit
from .precise import analytic
from .fields import simulate
def direct(f,bed,pr):
    # Use east and north, rather than native DEM rows. The normal points southeast.
    x=f[:,5::3];y=-f[:,6::3]
    nx=np.cos(f[:,0,None]);ny=-np.sin(f[:,0,None])
    spacing=f[:,1,None];offset=f[:,2,None]
    across=x*nx+y*ny
    number=np.floor((across-offset)/spacing)
    def z(x,y):
        xx,yy=pr.transform(x,y,direction='INVERSE')
        ij=pix(xx,yy)
        return map_coordinates(bed,ij,order=1,output='float64',cval=np.nan,prefilter=False)
    height=z(x,y)+f[:,7::3]
    clear=np.zeros_like(x,dtype=bool)
    for inc in [0.,1.]:
        d=offset+(number+inc)*spacing-across
        idx=np.where(np.abs(d)<=1000)
        if not len(idx[0]):continue
        a,b=x[idx],y[idx]
        u=(d*nx)[idx];v=(d*ny)[idx]
        # Independent simple uniform mesh along each projected ray, <=1 m.
        k=int(np.ceil(np.max(abs(d[idx]))));t=np.arange(1,k)/k
        base=z(a+u,b+v)+150
        ground=z(a[:,None]+u[:,None]*t,b[:,None]+v[:,None]*t)
        assert np.isfinite(ground).all() and np.isfinite(base).all()
        h=height[idx][:,None]*(1-t)+base[:,None]*t
        clear[idx] |= np.all(ground<=h,axis=1)
    return np.sum(~clear,axis=1)
def main():
    i,j=5448,6589;lon,lat=geo(i,j)
    point=SimpleNamespace(i=i,j=j,offset=pos((lon,lat)))
    pr=local(lon,lat);z=dem();fn=analytic()
    dx,dy=gc()[i,1:3]
    out=[]
    for rep in (986,987,988,989):
        f=fit(rep,point,'fitted').copy()
        a=simulate(fn,z,i,j,dx,dy,f)
        assert np.all(a[:,9]==1)
        b=np.concatenate([direct(batch,z,pr)for batch in np.array_split(f,512)])
        info=dict(rep=rep,trials=len(b),analytic=int((a[:,0]==32).sum()),reprojected=int((b==32).sum()),changed=int(((b==32)!=(a[:,0]==32)).sum()),count_diff=int((b!=a[:,0]).sum()),max_diff=int(np.max(abs(b-a[:,0]))))
        print(info,flush=True);out.append(info)
    pd.DataFrame(out).to_csv(R/'geodesic_check.csv',index=False)
if __name__=='__main__':main()
