"""Plot the actual agreement and disagreement of NOAA and GEBCO source maps."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon,Patch
from gaps26 import H,ROT,CORE,CORNERS,raster,support
import argparse

INK='#112e46'
GREY='#496173'
DARK='#006f68'
FOCUS='#b43f16'


def draw(path):
    g,x,y,step=raster(2400)
    sb,sid,t,meas=support()
    coords=sb@ROT
    en=CORE@ROT
    plt.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,'axes.labelcolor':GREY,
        'xtick.color':GREY,'ytick.color':GREY,'axes.spines.top':False,'axes.spines.right':False,
        'axes.spines.left':False,'axes.spines.bottom':False,'font.size':10})
    fig=plt.figure(figsize=(12.,7.35),facecolor='#ffffff')
    fig.text(.068,.935,'The seabed record northeast of Howland',fontsize=21,weight='bold')
    fig.text(.069,.897,'Two depth grids show almost no measurements in the overlap. NOAA maps a strip through it.',fontsize=12)
    axes=[fig.add_axes([u,.212,.403,.644]) for u in [.069,.559]]
    for i,ax in enumerate(axes):
        width=28 if i==0 else 9
        east,north=(15.,26.) if i==0 else en
        lim=(east-width,east+width,north-width,north+width)
        # Start with a large-area service view to include Howland. At the
        # right, use a separately rendered, finer NOAA image.
        m,xx,yy,d=raster(3600) if i==0 else (g,x,y,step)
        extent=[xx[0]-d/2,xx[-1]+d/2,yy[-1]-d/2,yy[0]+d/2]
        ax.imshow(m,extent=extent,interpolation='nearest',vmin=0,vmax=3,
                  cmap=ListedColormap(['#eff3f5','#a6ccc5','#a6ccc5','#438e86']))
        where=(t==44)&(abs(sb-CORE)<6).all(1)
        active=(abs(coords[:,0]-east)<=width)&(abs(coords[:,1]-north)<=width)&where
        if i:
            ax.scatter(*coords[active].T,c=INK,s=32,marker='D',linewidths=.9,edgecolors='white',zorder=4)
            ax.plot(*en,marker='+',markersize=11,markeredgewidth=2,color=INK,zorder=5)
        else:
            ax.plot(0,0,'o',mfc=INK,mec='white',ms=7,zorder=4)
            ax.text(-.5,2.1,'Howland',ha='center',weight='bold',color='white')
            for c,ls,p in [([16,24],'-',(27.,12.5)),([24,32],'--',(10.,50.))]:
                ax.add_patch(Polygon((c+CORNERS*10)@ROT,fill=False,ec=INK,lw=1.65,ls=ls))
                ax.text(*p,'E16' if ls=='-' else 'E32',weight='bold',ha='center',fontsize=11)
        ax.add_patch(Polygon((CORE+CORNERS*6)@ROT,fill=False,ec=FOCUS,lw=2))
        ax.axis(lim);ax.set_aspect('equal')
        ticks=np.arange(0,45,10) if i==0 else [12,18,24]
        ax.set_xticks(ticks,[f'{abs(H[0]-360.+k/60):.2f}°W' for k in ticks])
        ticks=np.arange(0,55,10) if i==0 else [23,29,35]
        ax.set_yticks(ticks,[f'{H[1]+k/60:.2f}°N' for k in ticks])
        ax.tick_params(axis='both',length=0,pad=5,labelsize=9)
        a=lim[1]-.08*width
        b=lim[2]+.10*width
        h=10 if i==0 else 3
        ax.plot([a-h,a],[b,b],lw=2,color=INK)
        ax.text(a-h/2,b+.05*width,f'{h} NM',ha='center',va='bottom',fontsize=9)
    axes[1].text(en[0]-5.1,en[1]+6.8,'12 × 12 NM',color=FOCUS,weight='bold',ha='center')
    axes[1].text(en[0]+7.2,en[1]+7.1,'N ↑',ha='center',color=INK)
    axes[1].annotate('Centre',xy=en,xytext=en+[2.1,.6],color=INK,arrowprops=dict(arrowstyle='-',color=INK),va='center')
    fig.legend(handles=[Patch(facecolor='#438e86',label='NOAA higher density'),
          Patch(facecolor='#a6ccc5',label='NOAA lower density'),
          Line2D([],[],lw=2,c=FOCUS,label='Overlap'),
          Line2D([],[],marker='D',mfc=INK,mec=INK,color='none',ms=6,label='GEBCO mixed depths in overlap')],
          loc='lower center',bbox_to_anchor=(.51,.101),frameon=False,ncol=4,columnspacing=1.7,fontsize=10)
    fig.text(.069,.075,'Source maps record depth coverage. They cannot show whether a survey could detect an aircraft.',fontsize=10.2)
    fig.text(.069,.038,'NOAA Bathymetry Coverage and Gap Analysis  ·  GEBCO Compilation Group (2026)  ·  Local flight chart  ·  Research use only',
             color=GREY,fontsize=9)
    fig.savefig(path,dpi=180)
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--output',default='chart26.png')
    draw(p.parse_args().output)
