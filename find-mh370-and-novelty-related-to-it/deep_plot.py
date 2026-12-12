"""Contrast the isolated southern deep-tow blank with its AUV-filled peers."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.ticker import FuncFormatter
import pandas as pd
import numpy as np
import rasterio
from rasterio.windows import Window
from pyproj import Geod
from sources import DATA,OUT,features
from deep_gaps import TARGET

DARK='#132f43'
BLUE='#06777c'
ORANGE='#bb4e24'
BG='#f9f8f4'
GEOD=Geod(ellps='WGS84')

def overview(ds):
    lon,lat=TARGET
    r,c=ds.index(lon,lat)
    # Read full resolution in 16x16 blocks (~80 m). Retain any signal.
    n=17920
    x,y=c-n//2,r-n//2
    a=np.zeros((n//16,n//16),bool)
    for j in range(0,n,512):
        g=ds.read(1,window=Window(x,y+j,n,min(n-j,512)))
        a[j//16:j//16+32]=g.reshape(-1,16,n//16,16).max(axis=(1,3))>0
    X,Y=ds.transform*(x,y)
    U,V=ds.transform*(x+n,y+n)
    return a,(X,U,V,Y)

def plot():
    table=pd.read_csv(OUT/'deep_fill.csv')
    z=table[table.is_south==1].iloc[0]
    q=pd.read_csv(OUT/'deep_nearest.csv')
    b=q[(q.origin=='R4')&(q.target=='auv')].iloc[0]
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,
                         'text.color':DARK,'xtick.color':'#456173','ytick.color':'#456173'})
    fig=plt.figure(figsize=(13.5,8),facecolor=BG)
    fig.text(.045,.936,'The southern gap has no nearby AUV image',fontsize=22,weight='bold')
    fig.text(.046,.89,'The other 16 largest enclosed deep-tow gaps have AUV pixels across at least 99.9% of their area on the released grid.',fontsize=12)
    ax=fig.add_axes([.05,.185,.405,.62])
    with rasterio.open(DATA/'auv.tif') as ds:
        a,e=overview(ds)
    ax.imshow(a,cmap=colors.ListedColormap(['#e0eaed',BLUE]),interpolation='nearest',extent=e,aspect=1.26)
    lon,lat=TARGET
    x,y=np.array(features('arc7')[0]['geometry']['coordinates']).T
    ax.plot(x,y,lw=1.65,ls=(0,(6,3)),color='#243e55')
    az=np.arange(361)
    xx,yy,_=GEOD.fwd(np.full(len(az),lon),np.full(len(az),lat),az,np.full(len(az),b.metres))
    ax.plot(xx,yy,lw=1,color=ORANGE)
    ax.scatter([lon],[lat],s=88,color=ORANGE,edgecolor='white',lw=1.5,zorder=4)
    ax.plot([lon,b.lon],[lat,b.lat],lw=1.5,color=ORANGE)
    ax.scatter(b.lon,b.lat,marker='o',s=37,color=BLUE,edgecolor='white',zorder=4)
    ax.text(lon,lat+.027,'Southern check',color=ORANGE,fontsize=10,weight='bold',ha='center')
    ax.text(lon-.006,lat-.085,'24.5 km',color=ORANGE,fontsize=10,weight='bold',ha='right')
    ax.text(lon-.445,lat+.345,'AUV imagery',fontsize=10,weight='bold',color=BLUE)
    ax.text(87.836,-38.317,'7th arc',fontsize=10,color=DARK,rotation=33,ha='left',bbox=dict(fc='white',alpha=.89,ec='none',pad=2))
    ax.set_xlim(e[:2]);ax.set_ylim(e[2:])
    ax.set_xticks([87.5,87.75,88,88.25])
    ax.set_yticks([-37.6,-37.8,-38,-38.2])
    ax.tick_params(length=0,pad=4,labelsize=9)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{x:g}°E'))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y,p:f'{-y:g}°S'))
    fig.text(.515,.815,'Four examples on the same scale',size=13,weight='bold')
    fig.text(.515,.776,'Deep tow',weight='bold',size=10)
    fig.text(.704,.776,'AUV',weight='bold',size=10,color=BLUE)
    fig.text(.888,.776,'AUV fill',weight='bold',size=10)
    for i,rank in enumerate([4,6,7,8]):
        site=table[table.native_rank==rank].iloc[0]
        bottom=.62-i*.15
        for j,name in enumerate(['deeptow','auv']):
            axes=fig.add_axes([.515+.189*j,bottom,.173,.138])
            with rasterio.open(DATA/(name+'.tif')) as ds:
                row,col=ds.index(site.lon,site.lat)
                dx,dy=ds.res
                xm=GEOD.inv(site.lon,site.lat,site.lon+dx,site.lat)[2]
                ym=GEOD.inv(site.lon,site.lat,site.lon,site.lat+dy)[2]
                u,v=round(2100/xm),round(1000/ym)
                crop=ds.read(1,window=Window(col-u,row-v,2*u,2*v))
            valid=crop[crop>0]
            if valid.size:
                lo,hi=np.percentile(valid,[1,99])
                t=np.clip((crop.astype(float)-lo)/(hi-lo),0,1)
                rgb=np.repeat((.18+.72*t)[:,:,None],3,axis=-1)
                if j: rgb=rgb*np.array([.49,1.,1.])
            else: rgb=np.zeros((*crop.shape,3))
            rgb[crop==0]=colors.to_rgb('#f8bd89' if not j else '#e0eaed')
            axes.imshow(rgb,aspect='auto')
            axes.set_axis_off()
            if not j: axes.text(.035,.76,'#'+str(rank),transform=axes.transAxes,color='white',weight='bold',fontsize=9,bbox=dict(fc=DARK,ec='none',alpha=.92,pad=2))
            if j and not valid.size: axes.text(.5,.45,'No AUV pixels',ha='center',transform=axes.transAxes,color=ORANGE,weight='bold')
        fig.text(.888,bottom+.068,f'{site.auv/site.pixels:.2%}',color=ORANGE if rank==7 else BLUE,weight='bold',fontsize=11)
        fig.text(.888,bottom+.034,f'{site.km2:.2f} km²',fontsize=9)
    fig.text(.052,.101,'Left panel uses pooled AUV pixels. Right panels show 4.2 × 2 km crops. Orange marks blank deep-tow pixels. Numbers rank deep-tow gaps by area.',fontsize=9)
    fig.text(.052,.068,'The images cannot establish what the survey crews saw, whether another sensor covered this site or where the aircraft is.',fontsize=10,weight='bold')
    fig.text(.052,.034,'Sources  •  Geoscience Australia, Governments of Australia, Malaysia and China (CC BY 4.0)   /   Reference arc from F. Lilani   /   Cobalt, Wonder',fontsize=8,color='#536b77')
    fig.savefig(OUT/'deep_fill.png',dpi=160)
    plt.close(fig)

if __name__=='__main__':
    plot()
