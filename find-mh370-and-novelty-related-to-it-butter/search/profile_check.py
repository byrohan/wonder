"""Local lines of sight on a vertical slice at two contrasting GP sites."""
from .terrain_grid import R,geo,pix,dem,D
from .zgrid import ll,z2
from scipy.ndimage import map_coordinates
from matplotlib import pyplot as plt
import numpy as np,pandas as pd
def curve(key):
    lon,lat=geo(*map(int,key[1:].split('-')))
    a,b=z2([lon],[lat]);a,b=a[0],b[0]
    # Positive x is SE along a cross-section of the UTM grid.
    q=np.rint(b/1600)*1600
    samples=np.unique(np.r_[np.arange(-850,851),b-q])
    def alt(x):
        u,v=ll(np.full_like(x,a),b-x)
        return map_coordinates(dem(),pix(u,v),order=1,output=float)
    z=alt(samples)
    fishx=b-q
    target=z[samples==0][0]+1
    fish=z[samples==fishx][0]+150
    t=samples/fishx
    ray=target+t*(fish-target)
    valid=(t>=0)&(t<=1)
    print(key,lon,lat,fishx,target,fish,(z-ray)[valid].max(),((z[valid&(t>0)]-target)/t[valid&(t>0)]).max()+target-(fish-150))
    return samples,z,t,ray,fishx,target,fish,valid
def main():
    a,b=plt.subplots(1,2,figsize=(10.7,3.63),layout='constrained')
    rows=[]
    for axis,key,label in zip(b,['V2545-09945','V3332-09522'],['Z2L23   /   33.6494°S, 94.3871°E','Z2L18   /   34.5277°S, 93.8171°E']):
        x,z,t,ray,fx,h,w,ok=curve(key)
        for i in range(len(x)):
            rows.append(dict(key=key,southeast_m=x[i],bed_m=z[i],ray_m=ray[i]if ok[i]else np.nan))
        floor=z.min()-35
        axis.fill_between(x,floor,z,color='#d1e4e3')
        axis.plot(x,z,color='#0a5e60',lw=1.9)
        axis.plot(x[ok],ray[ok],color='#ab4922',lw=2.4,zorder=5)
        axis.fill_between(x,ray,z,where=ok&(z>ray),color='#e3914b',alpha=.8)
        axis.scatter([fx],[w],marker='v',s=65,color='#ab4922',zorder=6)
        axis.scatter([0],[h],s=42,color='#082f43',zorder=6)
        axis.plot([fx,fx],[w-150,w],color='#ab4922',ls=':',lw=1)
        axis.set_title(label,fontsize=12,color='#0b3548',loc='left',weight='bold')
        axis.set_ylim(floor,max(z.max(),w)+100);axis.set_xlim(-850,850)
        axis.set_xticks([-800,-400,0,400,800])
        axis.set_xlabel('Cross-track distance toward SE (m)')
        axis.tick_params(length=0,pad=5,labelsize=10)
        axis.grid(axis='y',lw=.45,color='#afc6cc');axis.set_axisbelow(True)
        axis.spines[['top','right','left']].set_visible(False)
        axis.annotate('Sonar',(fx,w),xytext=(0,10),textcoords='offset points',ha='center',color='#a24022',fontsize=10)
        axis.annotate('Centre',(0,h),xytext=(-20,-24),textcoords='offset points',ha='center',color='#082f43',fontsize=10)
    b[0].set_ylabel('Elevation relative to sea level (m)')
    a.savefig(R/'profiles.png',dpi=190)
    a.savefig(D/'profiles.png',dpi=79)
    pd.DataFrame(rows).to_csv(R/'profiles.csv',float_format='%.5f',index=False)
if __name__=='__main__':main()
