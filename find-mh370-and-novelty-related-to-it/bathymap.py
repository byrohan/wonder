"""Align the printed track maps to the margins of the survey bathymetry."""
import numpy as np
from pyproj import Transformer
from scipy.optimize import minimize
from scipy.ndimage import map_coordinates,gaussian_filter
from terrain import bathy
from mission_fit import DATA,OUT,get,X0,Y0,sim
from PIL import Image

def extent():
    file=DATA/'bathy_mask.npz'
    if file.is_file():
        with np.load(file) as a: return a['x'],a['y'],a['mask']
    with bathy() as d:
        # Resample the 150-m Mercator product in a local UTM 45S frame.
        t=Transformer.from_crs(32745,3857,always_xy=True)
        x=np.arange(-420.,930.,.25)
        y=np.arange(-460.,845.,.25)
        arr=np.zeros((len(y),len(x)),bool)
        for i in range(0,len(y),120):
            X,Y=np.meshgrid(X0+x*1000,Y0+y[i:i+120]*1000)
            u,v=(~d.transform)*t.transform(X,Y)
            c,r=np.floor(u).astype(int),np.floor(v).astype(int)
            a,b=c.min(),r.min()
            from rasterio.windows import Window
            q=d.read(1,window=Window(a,b,c.max()+1-a,r.max()+1-b),boundless=True,fill_value=-50000.)
            z=q[r-b,c-a]
            arr[i:i+len(z)]=(z>-10000)&(z<0)
    np.savez_compressed(file,x=x,y=y,mask=arr)
    return x,y,arr

def template(a,threshold=183,area="all"):
    x,y,mask=extent()
    blurred=gaussian_filter(mask.astype(np.float32),3.8)
    v,u=np.indices(a.shape[:2])
    region=~(((v<132)&(u<173))|((v>350)&(u>372))|((v<33)&(u>175))|((v>375)&(u<160)))
    if area=='west':
        region &= (u<340)
    if area=='east':
        region &= (u>210)
    ids=np.column_stack((u[region],v[region]))
    target=(a.astype(float).mean(axis=2)<threshold)[region]
    def pred(z,p):
        xy=(p-z[:2])@np.linalg.inv(sim(z))
        t=(xy-[x[0],y[0]])*4
        return map_coordinates(blurred,t.T[::-1],order=1,cval=0,mode='constant')
    return ids,target,pred

def solve(a,start,stride=3,threshold=183,region="all"):
    pts,q,predict=template(a,threshold,region)
    p=pts[::stride]
    y=q[::stride]
    def obj(z):return ((predict(z,p)-y)**2).mean()
    res=minimize(obj,np.array(start),method='Nelder-Mead',options={'maxiter':250,'xatol':.0003})
    return res.x,res.fun

def paint(a,z,name):
    p,q,predict=template(a)
    im=np.full(a.shape,225,np.uint8)
    r=predict(z,p)>.5
    im[p[:,1],p[:,0]]=np.stack([255-r*185,255-q*185,255-q*155],axis=1)
    Image.fromarray(im).save(DATA/name)

if __name__=='__main__':
    for p,i,start in [(229,1,[197.,232.,.60,.125]),(230,0,[145.,256.,.507,.104])]:
        a=get(p,i)
        z,v=solve(a,start)
        print(p,z,v,flush=True)
        paint(a,z,'match'+str(p)+'.png')
