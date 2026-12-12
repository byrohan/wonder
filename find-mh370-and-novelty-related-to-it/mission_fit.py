"""Register appendix 3.9 from the geographic layout of the AUV imagery."""
import numpy as np
from pyproj import Transformer,Geod
from scipy.spatial import cKDTree
from scipy.optimize import minimize
from scipy.ndimage import distance_transform_edt
from survey_grid import image,Fit,SITES,TICKS,REPORT,HASH,GEOD
from sources import DATA,OUT,retrieve
import pymupdf
from PIL import Image,ImageDraw
import pandas as pd

def get(p,idx):
    with pymupdf.open(retrieve(REPORT,'operational.pdf',HASH,44_000_000)) as d:
        ref=d[p-1].get_images()[idx][0]
        pix=pymupdf.Pixmap(d,ref)
        return np.frombuffer(pix.samples,np.uint8).reshape(pix.height,pix.width,3)

def swath():
    import rasterio
    from rasterio.windows import Window
    file=DATA/'auv_support.npz'
    if file.is_file():
        with np.load(file) as q:
            return q['lon'],q['lat'],q['n']
    out=[]
    # Count pixels in ~500 m tiles, read only full-resolution source.
    with rasterio.open(DATA/'auv.tif') as src:
        for top in range(0,src.height-99,1000):
            h=min(1000,100*((src.height-top)//100))
            w=(src.width//100)*100
            z=src.read(1,window=Window(0,top,w,h))
            n=np.count_nonzero(z.reshape(h//100,100,w//100,100),axis=(1,3))
            j,i=np.where(n>0)
            x,y=src.transform*(i*100+50,top+j*100+50)
            out.append(np.column_stack((x,y,n[j,i])))
    x,y,n=np.vstack(out).T
    np.savez(file,lon=x,lat=y,n=n)
    return x,y,n

FWD=Transformer.from_crs(4326,32745,always_xy=True)
X0,Y0=FWD.transform(*SITES['south'])
def local(lon,lat):
    x,y=FWD.transform(lon,lat)
    return np.column_stack(((np.asarray(x)-X0)/1000,(np.asarray(y)-Y0)/1000))

def chroma(a,k=40):
    r,g,b=a.astype(float).transpose(2,0,1)
    y,x=np.indices(r.shape)
    yellow=(np.minimum(r,g)-b>k)
    blue=(b-r>k)&(b-g>k*.32)
    purple=(np.minimum(r,b)-g>k*.45)&(b-g>k*.75)
    return (yellow|blue|purple)&(x>35)&(x<590)&(y>35)&(y<355)&((x>173)|(y>132))

def pointset():
    lon,lat,n=swath()
    xy=local(lon,lat)
    return xy,n

def sim(z):
    a,b=z[2:4]
    return np.array([[a,b],[b,-a]])

def apply(xy,z):
    return xy@sim(z)+z[:2]

def getfit(xy,n,a,k=40,start=(144.,255.,.51,.096),region='all',cost=3,bounded=True):
    from scipy.ndimage import map_coordinates
    mask=chroma(a,k)
    r=distance_transform_edt(~mask)
    ok=(n>500)&(xy[:,0]<560)
    if region=='south':
        ok&=(xy[:,0]<255)
    if region=='omit':
        ok&=(np.hypot(*xy.T)>100)
    pts=xy[ok]
    wt=n[ok]/10000
    def loss(z):
        if bounded and not .46<np.hypot(*z[2:])<.57:
            return 100.
        v=apply(pts,z)
        d=map_coordinates(r,v.T[::-1],order=1,mode='constant',cval=35)
        return np.average(np.log1p((d/cost)**2),weights=wt)
    x0=np.array(start)
    res=minimize(loss,x0,method='Nelder-Mead',options={'xatol':.0001,'maxiter':600})
    return res.x,res.fun

def show(a,xy,z,name):
    pix=apply(xy,z)
    im=Image.fromarray(a)
    im=im.resize((im.width*2,im.height*2))
    d=ImageDraw.Draw(im)
    for x,y in pix: d.point((2*x+1,2*y+1),fill='orange')
    x,y=np.array(z[:2])*2+1
    d.ellipse((x-6,y-6,x+6,y+6),outline='red',width=2)
    im.save(DATA/name)

# Common background track bends in Figures 3.9 and 3.8.
PAIRS=np.array([[295,119,375,71],[351,111,441,62],[385,114,480,66],[320,126,403,80],[328,139,412,95],
    [232,157,300,116],[294,165,373,126],[135,222,184,191],[150,231,202,203],
    [35,374,67,373],[32,275,62,250],[0,278,-1,263],
    [272,306,348,291],[395,243,490,218],[347,270,432,249]],float)
def crosswalk(pairs):
    a,b=pairs[:,:2],pairs[:,2:]
    orig=a.mean(axis=0)
    target=b.mean(axis=0)
    x,y=[(u[:,0]+1j*u[:,1]) for u in [a-orig,b-target]]
    z=(np.conj(x)*y).sum()/np.sum(abs(x)**2)
    matrix=np.array([[z.real,z.imag],[-z.imag,z.real]])
    offset=target-orig@matrix
    return matrix,offset

def colours(a,t=20):
    r,g,b=a.astype(float).transpose(2,0,1)
    return (g>r+t)&(g>b+t),(r>g+t)&(r>b+t)

def check_legend():
    a,b=get(230,0),get(229,1)
    m,t=crosswalk(PAIRS)
    print('fit background',m,t)
    print(np.c_[PAIRS,PAIRS[:,:2]@m+t-PAIRS[:,2:]].round(1))
    z=np.array([145.69,256.37])
    print('predicted site',z@m+t)
    print('ink at legend',b[380:405,446,:].T)
    show(b,np.zeros((0,2)),np.r_[z@m+t,.5,.1],'tower.png')
