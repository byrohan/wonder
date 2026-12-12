"""Plot fitted grid intersections and the southern native blank in a local frame."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors
import numpy as np
from pyproj import Transformer
import rasterio
from rasterio.windows import Window
import pandas as pd
from survey_grid import SITES
from sources import OUT,DATA,features

DARK='#122f42'
GRAY='#4e6675'
TEAL='#046d72'
RUST='#aa401b'
BG='#f8f7f3'
F=Transformer.from_crs(4326,32745,always_xy=True)
ORIGIN=np.array(F.transform(*SITES['south']))

def position(a,b):
    x,y=F.transform(a,b)
    return np.stack((x,y),axis=-1)/1000-ORIGIN/1000

def plot():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,
                         'text.color':DARK,'xtick.color':GRAY,'ytick.color':GRAY})
    fig=plt.figure(figsize=(13.5,8.2),facecolor=BG)
    fig.text(.045,.936,'The southern blank lies near a search grid corner',size=21,weight='bold')
    fig.text(.046,.888,'The archive check should include both blocks 18A and 19A. The maps are too coarse to tell which side contains the blank.',size=11.5)
    a=fig.add_axes([.053,.235,.475,.538])
    b=fig.add_axes([.574,.201,.375,.618])
    v=pd.read_csv(OUT/'a_block_corners.csv')
    q=position(v.lon.values,v.lat.values).reshape(-1,2,2)
    a.set_facecolor('#e1eaef')
    for j in range(1,4):
        ring=np.vstack([q[j,:, :],q[j+1,::-1,:]])
        a.fill(*ring.T,facecolor='white' if j!=2 else '#f1f8f8',ec='#78919f',lw=1.2)
        x,y=ring.mean(axis=0)
        a.text(x+(11 if j<3 else -15),y-(14 if j<3 else 24),f'{21-j-1}A',size=12,weight='bold',ha='center',color=TEAL)
    for j in [1,2,3,4]:
        a.plot(*q[j].T,color='#758d9e',lw=1.3)
    arc=np.array(features('arc7')[0]['geometry']['coordinates'])
    xx,yy=position(*arc.T).T
    a.plot(xx,yy,'--',lw=1.35,color='#53707f')
    a.scatter(0,0,s=105,c=RUST,edgecolors='white',linewidth=1.7,zorder=10)
    a.annotate('Southern check',xy=(0,0),xytext=(-87,18),color=RUST,size=11,weight='bold',
               arrowprops=dict(arrowstyle='-',color=RUST,shrinkB=6))
    a.plot([90,140],[-104,-104],color=DARK,lw=2)
    a.text(115,-100,'50 km',ha='center',size=9)
    a.set_xlim(-115,155)
    a.set_ylim(-115,70)
    a.set_aspect('equal')
    a.set_xticks([]);a.set_yticks([])
    a.set_title('A   Block boundaries and the 7th arc',loc='left',weight='bold',fontsize=12,color=DARK,pad=12)
    a.text(-101,53,'N',ha='center',weight='bold')
    a.annotate('',xy=(-101,51),xytext=(-101,33),arrowprops=dict(arrowstyle='-|>',color=DARK,lw=1.5))
    b.set_title('B   Grid estimates over the native image',loc='left',weight='bold',fontsize=12,color=DARK,pad=12)
    with rasterio.open(DATA/'deeptow.tif') as ds:
        r,c=ds.index(*SITES['south'])
        g=ds.read(1,window=Window(c-512,r-512,1024,1024))
        u,w=np.meshgrid(np.arange(1025)+c-512,np.arange(1025)+r-512)
        coords=position(*(ds.transform*(u,w)))
    cmap=plt.colormaps['gray'].copy()
    cmap.set_bad('#ffc48b')
    b.pcolormesh(*np.moveaxis(coords,-1,0),np.ma.masked_where(g==0,g),cmap=cmap,
                 vmin=np.percentile(g[g>0],1)-30,vmax=np.percentile(g[g>0],99)+40,rasterized=True)
    d=pd.read_csv(OUT/'grid_corner.csv')
    for page,col,desc in [(82,'#007481','Nov 2015'),(84,'#7a3360','Jun 2016')]:
        r=d[d.page==page]
        x,y=position(r.lon.values,r.lat.values).T
        b.scatter(x,y,s=5,c=col,alpha=.7,lw=0,zorder=5)
        b.annotate(desc,xy=(np.median(x),np.median(y)),xytext=(-1.92,1.58) if page==84 else (1.92,1.10),
                   ha='left' if page==84 else 'right',weight='bold',fontsize=10,color=col,
                   bbox=dict(fc='white',alpha=.97,ec='none',pad=4),arrowprops=dict(arrowstyle='-',color=col,lw=1.8))
    b.scatter(0,0,s=35,marker='o',c=RUST,lw=1.3,edgecolors='white',zorder=9)
    b.set(xlim=(-2.15,2.15),ylim=(-2.15,2.15))
    b.plot([-1.92,-.92],[-1.84,-1.84],color='white',lw=3)
    b.text(-1.42,-1.70,'1 km',ha='center',weight='bold',color='white')
    b.set_xticks([]);b.set_yticks([]);b.set_aspect('equal')
    fig.text(.056,.193,'Straight segments connect chart intersections. The dashed curve is a reference arc.',size=9,color=GRAY)
    fig.text(.577,.159,'Peach marks blank pixels. Dots show fits to two versions of the same grid.',size=9,color=GRAY)
    fig.text(.052,.100,'All 972 chart fits place the corner within 1.5 km of the check point. This is sensitivity to map reading, with no statistical confidence level.',size=10,weight='bold')
    fig.text(.052,.062,'Derived from ATSB Figures 52 and 53, Geoscience Australia sonar (CC BY 4.0) and the F. Lilani reference arc. UTM 45S.  •  Cobalt, Wonder',size=9,color=GRAY)
    fig.savefig(OUT/'corner.png',dpi=165)
    plt.close(fig)

if __name__=='__main__':
    plot()
