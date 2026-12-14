"""Make a common sky grid for the matched-filter depth on the main star."""
from report import *
from localize import *
from matplotlib.colors import LinearSegmentedColormap

def plot(k):
    stars=gaia(k)
    data=measurements(k,templates(k))
    fig,axes=plt.subplots(1,len(data),figsize=(4*len(data),4.8))
    fig.subplots_adjust(left=.073,right=.968,top=.77,bottom=.22,wspace=.15)
    pal=LinearSegmentedColormap.from_list('sky',['#f5f7fa','#b8dcd9','#53aaa2','#05776e','#0c3450'])
    xy=np.linspace(-6.4,6.4,81)
    for i,(label,meas) in enumerate(data.items()):
        ax=axes[i]
        res=localize(meas,stars)
        power=np.array([[profile(meas,(x,y))[2] for x in xy] for y in xy])
        high=np.max(power)
        ax.imshow(power,origin='lower',extent=[-6.48,6.48,-6.48,6.48],vmin=0,vmax=high,cmap=pal)
        ax.contour(xy,xy,high-power,levels=[3,10],colors=['white','#d3eaf0'],linewidths=.8)
        ax.plot(0,0,'+',color='white',ms=14,mew=1.9)
        for sid,off,g,stat,dist in res['neighbors']:
            ax.scatter(*off,s=58,facecolors='none',edgecolors='#b33813',linewidths=1.6)
        ax.plot(*res['offset'],marker='D',markersize=5,color='#ffbe5b',mec=INK,mew=.45)
        ax.set_xlim(6.4,-6.4);ax.set_ylim(-6.4,6.4)
        ax.set_title('41.013-day signal' if label=='signal' else 'Control   /   '+label,loc='left',fontsize=11,color=INK,pad=9,fontweight='bold')
        ax.set_xlabel('East offset (arcsec)',fontsize=9,color=INK)
        if not i:ax.set_ylabel('North offset (arcsec)',fontsize=9,color=INK)
        else:ax.set_yticklabels([])
        ax.tick_params(length=0,labelsize=8,colors=SLATE,pad=4)
        ax.spines[:].set_visible(False)
    fig.text(.04,.92,'Where does the light disappear?',color=INK,fontsize=18,fontweight='bold')
    fig.text(.041,.86,'Kepler-378    /    The white cross marks the target. Circles mark Gaia neighbors. The diamond shows the best fit.',fontsize=10.5,color=SLATE)
    fig.text(.041,.055,'Darker shading indicates better agreement with the missing light in each panel. Lines show changes of 3 and 10 in the fit statistic, not confidence limits.',fontsize=9,color=SLATE)
    fig.savefig(ART/f'{k}-sky.png',dpi=150)
    plt.close(fig)
if __name__=='__main__':plot(9718066)
