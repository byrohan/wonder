"""Band spacing of the released deep-tow image without using the focal void as a feature."""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from contacts import local, arc, SITES
from grid import open_all, take, ROOT
from lines import points
def frame(xy):
    t=local(*xy)
    a=arc()
    x=np.array(t.transform(*a.T)).T
    j=np.argmin((x**2).sum(axis=1))
    direction=x[j+1]-x[j-1]
    along=direction/np.linalg.norm(direction)
    nw=np.array([-along[1],along[0]])
    # Local tangent coordinates for the reference curve, and quadratic offset bend.
    coords=x[j-4:j+5]@np.c_[along,nw]
    p=np.polyfit(*coords.T,2)
    return t,along,nw,p
def sample(ds,xy,q,length=12000,step=5,span=5500):
    t,along,nw,p=frame(xy)
    rows=np.arange(-span,span+step,step)
    out=[]
    # Exclude the centre 3 km around the lookup and around each training point.
    for mid in list(range(-length,-1500,1500))+list(range(1500,length,1500)):
        z=np.arange(mid,mid+1500,step)
        d=rows[:,None]+q+np.polyval(p,z)
        x=along[0]*z+nw[0]*d
        y=along[1]*z+nw[1]*d
        u,v=t.transform(x,y,direction='INVERSE')
        a=take(ds,u,v).astype(float)
        a[a==0]=np.nan
        cov=np.isfinite(a).mean(1)
        med=np.nanmedian(a,axis=1)
        rough=np.nanmedian(abs(a[:,3:]-a[:,:-3]),axis=1)
        # Difference between 25 m strips across each row
        z=np.nanmean(a,axis=1)
        sm=gaussian_filter1d(z,2)
        grad=abs(np.roll(sm,3)-np.roll(sm,-3))
        grad[:10]=grad[-10:]=np.nan
        f=np.stack([med,rough,grad,cov])
        out.append(f)
    return np.array(out)
def build():
    import warnings
    warnings.filterwarnings('ignore',category=RuntimeWarning)
    ds=open_all()['tow']
    pts=points()+[dict(id=0,number=22,lon=SITES[7][0],lat=SITES[7][1])]
    values={}
    for p in pts:
        num=p['number']
        target=1700*num-4350 # fixed reference origin, remove before phase comparison
        v=sample(ds,(p['lon'],p['lat']),target)
        print(p['id'],num,v.shape,round(v[:,3].mean(),3),flush=True)
        values[str(p['id'])]=v
    np.savez_compressed(ROOT/'profiles.npz',**values)
if __name__=='__main__':build()
