"""Cross-line sonar plots and terrain samples. Distances local, along positive to NE."""
from .terrain_grid import D,R,dem,gc,pix
from .fields import cases
from grid import local,take,open_all
import numpy as np,pandas as pd,sys
from scipy.ndimage import map_coordinates
from pyproj.enums import TransformDirection
import matplotlib.pyplot as plt
def layer(keys):
    for v in pd.read_csv(R/'seeds.csv').itertuples():
        if v.key in keys:yield v.key,v.lon,v.lat,{1:'tow',2:'gp',4:'dhj'}[v.layer]
def fetch(lon,lat,s,cross,along,theta=None):
    y,x=pix(lon,lat)
    row=gc()[round(y)]
    if theta is None:theta=row[3]
    east=np.cos(theta)*cross+np.sin(theta)*along
    north=-np.sin(theta)*cross+np.cos(theta)*along
    ll=local(lon,lat).transform(east,north,direction=TransformDirection.INVERSE)
    data=take(s,*ll)
    yy,xx=pix(*ll)
    t=map_coordinates(dem(),[yy,xx],order=1,output=float)
    return data,t
def plot(keys,half=2600,step=5):
    sources=open_all()
    fig,axs=plt.subplots(len(keys),3,figsize=(12,len(keys)*3.75),squeeze=False,layout='constrained')
    for ax,(key,x,y,name) in zip(axs,layer(keys)):
        c=np.arange(-half,half+1,step)
        val,dep=fetch(x,y,sources[name],c[None,:],-c[:,None])
        alt,_=fetch(x,y,sources['auv'],c[None,:],-c[:,None])
        extent=[-half,half,-half,half];vm=np.percentile(val[val>0],[3,97])
        im=ax[0].imshow(np.where(val>0,val,np.nan),extent=extent,cmap='gray',vmin=vm[0],vmax=vm[1])
        ax[0].set_title(f'{key}    {name}    {abs(y):.3f}°S    {x:.3f}°E')
        ax[1].imshow(np.where(alt>0,alt,np.nan),extent=extent,cmap='gray')
        ax[1].set_title('AUV')
        ax[2].imshow(dep,extent=extent,cmap='terrain')
        ax[2].set_title('Bathymetry')
        for a in ax:
            a.add_patch(plt.Circle((0,0),150,ec='#e42441',fc='none',lw=.8))
            a.set_facecolor('#dde4e6');a.tick_params(labelsize=8)
    fig.savefig(D/('panel'+keys[0]+'.png'),dpi=95)
if __name__=='__main__':plot(sys.argv[1:]or ['H003','H005','H010'])
