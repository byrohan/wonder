"""Short-horizon forward and reverse Lagrangian advection against instrument records."""
from .worldview import swaths,ne,ll,metrics,D,R
from grid import GEOD
from forcing import F,X,Y
from contacts import arc
from survey_arc import ga,smooth
from fleet import interpolate_grid,factors
import numpy as np,pandas as pd,shapely as sh
from scipy.interpolate import CubicSpline
from scipy.ndimage import map_coordinates
from functools import lru_cache
from pathlib import Path
import math
from datetime import datetime
BASE=np.datetime64('2014-03-08T00:00:00')
def days(u):return float((np.datetime64(u)-BASE)/np.timedelta64(1,'D'))
CRASH=days('2014-03-08T00:25:00')
FRANCE=days('2014-03-23T04:00:00')
WV1=days('2014-03-29T04:31:35');WV2=days('2014-04-01T04:22:40')
# depth, downwind speed fraction, left-of-wind angle. Sensitivities, not calibrated objects.
CONFIG={'surface':(0,0,0),'15m':(15,0,0),'wind1':(15,.01,0),'wind2':(15,.02,0),
        'wind3':(15,.03,0),'surface1':(0,.01,0),'surface2':(0,.02,0),
        'left':(15,.02,20),'right':(15,.02,-20)}
@lru_cache(8)
def vel(depth,year=2014):
    p=F/f'current{depth}_{year}.npy'
    z=np.load(p,mmap_mode='r')[:35]
    assert z.shape==(35,len(Y),len(X),2)
    return np.where(z==32767,np.nan,z*.001).astype('f4')
@lru_cache(4)
def air(year=2014):
    w=[]
    for name in ['uwnd','vwnd']:
        with np.load(F/f'{name}{year}.npz')as a:
            t=a['t'];i=int(np.searchsorted(t,np.datetime64(f'{year}-03-08T00')))
            assert t[i]==np.datetime64(f'{year}-03-08T00')
            w.append(a['v'][i:i+121]);x=a['x'];y=a['y']
    return np.ascontiguousarray(interpolate_grid(np.stack(w,axis=-1),x,y),dtype="f4")
def field(name,start,stop,year=2014,step=3,cen=.5):
    # Grid displacements per step. Support reverse times with signed steps.
    depth,f,turn=CONFIG[name]
    n=int(np.ceil(abs(stop-start)*24/step));delta=(stop-start)/n
    t=start+delta*(np.arange(n)+.5)
    c=vel(depth,year)
    wind=air(year)
    alpha=t+2-cen
    def interp(array,idx):
        j=idx.astype(int)
        b=(idx-j).astype('f4')[:,None,None,None]
        assert j.min()>=0 and j.max()<len(array)-1
        return array[j]*(1-b)+array[j+1]*b
    z=np.empty((n,len(Y),len(X),2),'f4')
    a,b=f*np.cos(np.radians(turn)),f*np.sin(np.radians(turn))
    mult=(factors(1)*delta).astype('f4')
    for i in range(0,n,16):
        sl=slice(i,i+16)
        w=interp(wind,t[sl]*4);u,v=w[...,0],w[...,1]
        r=interp(c,alpha[sl])
        r[...,0]+=u*a-v*b;r[...,1]+=v*a+u*b
        z[sl]=r*mult[None,:,None,:]
    return z
def advect(x,y,flow):
    ix=(np.atleast_1d(x)-X[0])*4.;iy=(np.atleast_1d(y)-Y[0])*4.
    def value(s,i,j):return [map_coordinates(q,[j,i],output=float,order=1,mode='constant',cval=np.nan) for q in [s[...,0],s[...,1]]]
    for s in flow:
        u,v=value(s,ix,iy)
        du,dv=value(s,ix+u*.5,iy+v*.5)
        ix+=du;iy+=dv
    return ix/4+X[0],iy/4+Y[0]
def inside(g,step=2000):
    u0,v0,u1,v1=g.bounds
    u,v=np.meshgrid(np.arange(u0+step/2,u1,step),np.arange(v0+step/2,v1,step))
    keep=sh.contains_xy(g,u,v)
    return ll(u[keep],v[keep])
@lru_cache
def nearline(which):
    a=arc() if which=='ref'else ga()
    z=a[(a[:,1]<-20.1)&(a[:,1]>-42)&(a[:,0]>70)]
    if which!='ref':
        z=z[np.argsort(z[:,1])]
        b=np.arange(z[0,1],z[-1,1],.01)
        z=np.c_[CubicSpline(z[:,1],z[:,0])(b),b]
    return metrics(sh.LineString(z))
def distance(x,y,which='ref'):
    u,v=ne(x,y);g=nearline(which)
    sign=np.sign(np.interp(y,arc()[:,1],arc()[:,0])-x)
    return sh.distance(sh.points(u,v),g)*sign/1000
def initial(names=CONFIG):
    one,two=swaths()
    a,b=inside(one,1500);r,s=inside(two,1500)
    out=[]
    for name in names:
        x,y=advect(a,b,field(name,WV1,WV2))
        both=sh.contains_xy(two,*ne(x,y))
        backx,backy=advect(a,b,field(name,WV1,CRASH))
        backr,backs=advect(r,s,field(name,WV2,CRASH))
        for code,j,k,mask in [('first',backx,backy,np.ones(len(a),bool)),('second',backr,backs,np.ones(len(r),bool)),('both',backx,backy,both)]:
            if mask.sum()==0:
                out.append(dict(mode=name,passage=code,samples=0));continue
            u=j[mask];v=k[mask]
            d=distance(u,v);q=distance(u,v,'ga');ok=(abs(d)<=46.3)&(abs(q)<=46.3)
            d2=GEOD.inv(a,b,x,y)[2]
            out.append(dict(mode=name,passage=code,samples=int(mask.sum()),start_n=len(a),at_25nm=ok.sum(),at_100km=(abs(d)<100).sum(),
                 min_arc_km=np.min(abs(d)),median_arc_km=np.median(d),min_ga_km=np.min(abs(q)),back_lat=np.median(v),back_lon=np.median(u),
                 med_displacement_km=np.median(d2)*.001))
    df=pd.DataFrame(out);df.to_csv(R/'wv_reverse.csv',index=False,float_format='%.4f')
    print(df.round(2).to_string(index=False))
if __name__=='__main__':initial()
