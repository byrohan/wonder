"""Two scales for the first Z2L13 records query, plus parameter sensitivity."""
from .zinspect import *
from matplotlib.patches import Rectangle
from matplotlib import rcParams
from matplotlib.ticker import MultipleLocator
INK='#102f41';TEAL='#087468';GOLD='#ffda64';RUST='#b34522';GRAY='#4b6270';PALE='#edf4f4'
rcParams.update({'axes.labelcolor':GRAY,'text.color':INK,'xtick.color':GRAY,'ytick.color':GRAY,'font.family':'DejaVu Sans',
                   'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False})
def coords(prop):
    a,b=z2([prop['from_lon'],prop['to_lon']],[prop['from_lat'],prop['to_lat']])
    return a/1000,b/1000-14.4
def segments_for(name):
    return [f['properties']for f in json.load(open(name))['features']]
def chart():
    p=segments_for(R/'gp_query.geojson')[0]
    bands=segments_for('results/visibility/query.geojson')
    x,y=coords(p)
    origin=coords(bands[0])[0][0]
    fig,(ax,bx)=plt.subplots(2,1,figsize=(10,5.35),gridspec_kw=dict(height_ratios=[.88,1.15],hspace=.64))
    fig.subplots_adjust(left=.088,bottom=.108,top=.92,right=.981)
    ax.set(xlim=(-2,100.5),ylim=(-2,2.07),xticks=np.arange(0,101,10),yticks=[-1.6,0,1.6],yticklabels=['Z2L11','Z2L13','Z2L15'])
    ax.set_facecolor(PALE);ax.tick_params(length=0,pad=6,labelsize=9)
    ax.grid(axis='y',color='#738c91',ls=(0,(4,3)),lw=1)
    ax.grid(axis='x',color='#dfe9e9',lw=.7)
    ax.set_title('The 87 km records request follows one side of Z2L13',loc='left',fontsize=13,weight='bold',pad=9)
    for i,d in enumerate(bands):
        u,v=coords(d);u-=origin
        ax.plot(u,v,color=TEAL,lw=5,solid_capstyle='butt')
        cx=(u.mean() if i!=2 else u[1]-6)
        ax.text(cx,-1.18,d['id']+'   '+str(round(d['length_km']))+' km',ha='center',color=TEAL,weight='bold',fontsize=9)
    ax.plot(x-origin,y,color=RUST,lw=7,solid_capstyle='butt')
    ax.annotate('Q13   9 km',xy=(x.mean()-origin,y.mean()),xytext=(x.mean()-origin,.74),ha='center',color=RUST,weight='bold',arrowprops={'arrowstyle':'-','color':RUST,'shrinkB':6})
    ax.set_xlabel('Distance northeast from the start of L1 (km)    •    Cross-track distances exaggerated',labelpad=6,fontsize=9)
    # At this scale take samples at 5 m across and 10 m along.
    sl=np.arange(-5500,5500,10)+5;cross=np.arange(-2050,2050,5)+2.5
    sx,sy=ll(sl[None,:]+x.mean()*1000,cross[:,None]+14400)
    ds=open_all()
    im=take(ds['gp'],sx,sy)
    for s in ds.values():s.close()
    bx.set_facecolor('#b4cbcf')
    bx.imshow(np.where(im==0,np.nan,im),origin='lower',aspect='auto',cmap='gray',vmin=30,vmax=209,extent=[-5.5,5.5,-2.05,2.05],interpolation='none')
    bx.set_title('Q13  /  Go Phoenix public sonar image',loc='left',fontsize=13,weight='bold',pad=9)
    for t in [-1.6,0,1.6]:bx.axhline(t,color='white',lw=1,ls=(0,(5,5)),alpha=.88)
    dx=x-x.mean()
    bx.fill([dx[0],dx[1],dx[1],dx[0]],[y[0]+.1,y[1]+.1,y[1]-.1,y[0]-.1],fc='none',ec=GOLD,lw=2.1)
    bx.set(xticks=np.arange(-5,6),yticks=[-1.6,0,1.6],yticklabels=['Z2L11','Z2L13','Z2L15'])
    bx.tick_params(length=0,pad=6,labelsize=9)
    bx.set_xlabel('Distance northeast of the midpoint (km)    •    Yellow outline is 200 m wide    •    Dashed lines are planned',fontsize=9,labelpad=7)
    fig.savefig(R/'gp_query.png',dpi=186)
    fig.savefig(D/'gp_query.png',dpi=93)
    plt.close(fig)
def sensitivity():
    f=pd.read_csv(R/'gp_stress.csv')
    fig,ax=plt.subplots(figsize=(9.6,3.15))
    fig.subplots_adjust(left=.075,right=.984,top=.88,bottom=.22)
    a=f[(f.ship_m==5000)&(f.layer_m==1500)&(f.extra_m<=250)]
    for reach,colour in [(900,TEAL),(1000,RUST),(1100,'#526cb0')]:
        q=a[a.reach_m==reach];ax.plot(q.extra_m,q.total_km,marker='o',lw=2,color=colour,ms=5,label=f'{reach:,} m reach')
    ax.axvline(150,ymax=.81,ls='--',lw=.8,color='#7a8a91')
    ax.annotate('9 km',xy=(150,9),xytext=(168,19),color=RUST,weight='bold',arrowprops=dict(arrowstyle='-',color=RUST))
    ax.set_ylim(-1,30)
    ax.grid(axis='y',alpha=.25);ax.set_xlabel('Additional lateral allowance beyond the 100 m half-width (m)')
    ax.legend(frameon=False,ncol=3,fontsize=9,loc='upper right')
    ax.set_title('Kilometres retained from the 87 km of candidate records',loc='left',size=12,weight='bold')
    ax.tick_params(length=0)
    fig.savefig(R/'gp_stress.png',dpi=158);fig.savefig(D/'gp_stress.png',dpi=93);plt.close(fig)
if __name__=='__main__':chart();sensitivity()
