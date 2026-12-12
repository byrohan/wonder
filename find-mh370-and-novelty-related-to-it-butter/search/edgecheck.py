"""Change the strip background and directly compare adjoining cross-sections."""
from .step import *
from scipy.stats import binned_statistic
def profiles(u,v,z,l,h,step):
    edges=np.arange(-700,301,step)
    ids=(u>=l)&(u<h)&(v>=edges[0])&(v<=edges[-1])&(z>0)&(z<256)
    return binned_statistic(v[ids],z[ids],'median',bins=edges).statistic
def trials():
    u,v,z,m=extract();out=[]
    for step in [10,20]:
        x=np.arange(-700,300,step)+step/2
        for end in [1,-1]:
            for a,b in [(405,595),(420,570),(470,610)]:
                y=profiles(u*end,v,z,a,b,step)
                for j in range(650,1451,100):
                    c=profiles(u*end,v,z,j,j+150,step)
                    fit=interval(x,y-c)
                    out.append(dict(sign=end,start=a,stop=b,step=step,bg=j,**fit))
    p=pd.DataFrame(out)
    print(p.groupby('sign').agg({'centre':['min','median','max'],'r2gain':['min','median','max']}))
    p.to_csv(R/'southern_background.csv',index=False,float_format='%.6f')
def plot():
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle,Polygon
    mpl.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,
                 'axes.edgecolor':'#9dafb8','text.color':'#123547','xtick.color':'#355465','ytick.color':'#355465'})
    u,v,z,m=extract()
    tbl=pd.read_csv(R/'southern_slices.csv')
    f=pd.read_csv(R/'southern_fits.csv').iloc[0]
    fig=plt.figure(figsize=(12,6.55),facecolor='white')
    L=fig.add_gridspec(2,2,width_ratios=[1,1],wspace=.26,hspace=.54,left=.07,right=.97,bottom=.19,top=.79)
    ax=fig.add_subplot(L[:,0])
    # Render native cell centres in this display only, measurements above are native.
    idx=(np.abs(u)<945)&(v>=-1105)&(v<705)
    sel=idx&(z>=1)&(z<=255)
    ax.set_facecolor('#112e3f')
    ax.scatter(v[sel],u[sel],c=z[sel],cmap='gray',vmin=145,vmax=252,s=1.9,marker='s',linewidth=0,rasterized=True)
    coral='#cb5031';aqua='#00817c'
    ax.add_patch(Rectangle((-440,410),250,190,fill=False,ec='#00bfa4',lw=2))
    ax.plot([-410,-410,-170,-170],[-375,-331,-336,-380],lw=2,color='#ff7848')
    ax.plot([-312.5]*2,[-730,870],ls=(0,(3,4)),color='#eaa83f',lw=1.3)
    ax.text(45,145,'No public\nimage values',ha='center',va='center',color='white',size=10)
    ax.scatter([0],[0],marker='+',color='white',s=48)
    ax.set_aspect('equal');ax.set_xlim(-1100,700);ax.set_ylim(-930,930)
    ax.set_title('Fugro deep tow  /  rotated to the local arc',loc='left',fontsize=11,fontweight='bold',pad=9)
    ax.set_xlabel('Across track (m)    ·    southeast →',size=10);ax.set_ylabel('Along track (m)    ·    northeast →',size=10)
    for n,(color,key,values,title,dy) in enumerate([(coral,'edge',tbl.sw_edge_m,'Southwest edge of the blank','Along track (m)'),(aqua,'delta',tbl.ne_median-tbl.ne_background,'Northeast strip, minus local background','Display value change')]):
        ax=fig.add_subplot(L[n,1])
        x=tbl.cross_m;lo=f[key+'_lo'];hi=f[key+'_hi'];mid=f[key+'_centre']
        ax.axvspan(lo,hi,color=color,alpha=.115)
        ax.axvline(mid,ls='--',color=color,lw=1)
        ax.axvline(-312.5,ls=':',color='#d69b2a',lw=1.2)
        ax.plot(x,values,color=color,lw=1.6)
        ax.set_xlim(-700,300)
        ax.set_title(title,loc='left',size=11,fontweight='bold',pad=12)
        ax.set_ylabel(dy,size=9);ax.tick_params(labelsize=8)
        ax.text(.98,.93,'Centre %+.0f m'%mid,transform=ax.transAxes,fontsize=9,ha='right',va='top',color=color)
        if n:ax.set_xlabel('Across track (m)',size=10)
    fig.text(.06,.938,'Two features line up across the southern blank',size=19,weight='bold')
    fig.text(.06,.88,'37.94154°S, 87.82790°E    /    Yellow marks the stripe estimate made without the central 800 m of imagery.',size=11)
    fig.text(.06,.071,'The 25 m difference depends on subtracting a background. Raw brightness often selects a different band. Neither establishes a vehicle track.',size=9.6)
    fig.text(.06,.03,'Geoscience Australia, 2018  ·  Phase 2 display (CC BY 4.0), adapted  /  10 m analysis bins  /  WGS84  /  Local arc heading 54.31°',size=8.4,color='#506778')
    fig.savefig(R/'southern_step.png',dpi=150)
    fig.savefig(D/'step_preview.png',dpi=83)
if __name__=='__main__':trials();plot()
