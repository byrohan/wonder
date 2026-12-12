"""Independent geometry at the native southern gap. No rotation or interpolation of codes."""
from .terrain_grid import D,R,gc,pix
from grid import SITES,open_all,local,GEOD
from .support import data
from scipy.ndimage import label
import numpy as np,pandas as pd
def extract():
    lon,lat=SITES[7]
    ds=open_all()['tow']
    x,y,z=data(lon,lat,ds)
    e,n=local(lon,lat).transform(x,y)
    theta=gc()[round(pix(lon,lat)[0]),3]
    along=e*np.sin(theta)+n*np.cos(theta)
    across=e*np.cos(theta)-n*np.sin(theta)
    im=(z>=1)&(z<=255)
    labs,num=label(~im,structure=np.ones((3,3)))
    lab=labs.ravel()[(e*e+n*n).argmin()]
    mask=labs==lab
    assert mask.sum()==34228
    return along,across,z,mask
if __name__=='__main__':
    u,v,z,m=extract()
    print('along',u[m].min(),u[m].max(),'across',v[m].min(),v[m].max())
    for x in range(-790,400,40):
        q=(np.abs(v-x)<=20)
        if not (m&q).sum():continue
        a,b=u[m&q].min(),u[m&q].max()
        print(x,round(a),round(b),' '.join(str(round(np.median(z[q&(u>y-20)&(u<y+20)]))) for y in [-900,-550,-410,-325,450,520,600,710,850,1200]))
