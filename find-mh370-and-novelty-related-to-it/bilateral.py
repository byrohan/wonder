"""Compare opposite sides of a fixed reference, including displaced controls."""
import numpy as np
from strip import PATH,LO,HI,STEP,strip_centers,extract
from check_flat import HOLE,relative,axis
from geo import write_csv
from sources import OUT

def dice(x,y):
    den=x.sum()+y.sum()
    return 2*np.sum(x&y)/den if den else np.nan

def transitions(z,a,c):
    focus=(a>6000)&(a<8100)
    rows=[]
    for inner,outer in [(350,600),(400,550),(450,600),(500,600)]:
        m=(abs(c)>=inner)&(abs(c)<outer)
        codes=z[focus][:,m].reshape(focus.sum(),2,-1)
        for k in [0,243]:
            fraction=(codes==k).mean(axis=2)
            for l,col in enumerate(fraction.T):
                # Boundaries of contiguous 5 m cells above 80%, retain lengths >=20 m.
                edges=np.diff(np.r_[0,col>.8,0])
                for i,j in zip(np.flatnonzero(edges==1),np.flatnonzero(edges==-1)):
                    if j-i>=4:
                        rows.append(dict(inner=inner,outer=outer,side=['NW','SE'][l],
                            value=k,start_m=int(a[focus][i]-STEP/2),end_m=int(a[focus][j-1]+STEP/2),
                            length_m=(j-i)*STEP))
    write_csv('switches.csv',rows)

def opposition(z,a,c):
    out=[]
    for lower,upper in [(-5,15),(15,180),(15,90),(90,180),(-200,180)]:
        sample=z[(a>=lower*1000)&(a<upper*1000)]
        for shift in [0,-50,50]:
            sides=sample[:,abs(c-shift)<1000].reshape(len(sample),2,-1)
            values=(sides==243).mean(axis=2)
            for fraction in [.05,.10,.20,.40]:
                for ds in [1,2]:
                    p,q=(values[::ds]>=fraction).T
                    observed=dice(p,q)
                    displaced=np.array([dice(p,np.roll(q,sign*d//(STEP*ds)))
                          for d in range(2000,10001,100) for sign in (-1,1)])
                    out.append(dict(start_km=lower,end_km=upper,shift_m=shift,fraction=fraction,
                        step=STEP*ds,n=len(p),nw=p.sum(),se=q.sum(),both=(p&q).sum(),
                        overlap=round(observed,5),lag_median=round(np.median(displaced),5),
                        lag_max=round(np.max(displaced),5)))
    write_csv('opposition.csv',out)

def compare_terrain(z,a,c):
    # R16 extension, 25 m nearest-neighbour samples in the same 2 km strip.
    depth=np.load(PATH/'relief.npy')[:,abs(c[2::5])<1000].reshape(-1,40,80)
    r=np.nanmax(depth,axis=(1,2))-np.nanmin(depth,axis=(1,2))
    sides=z[:,abs(c)<1000].reshape(-1,200,400)
    h=(sides==243).mean((1,2))
    v=(sides!=0).mean((1,2))
    rows=[]
    for start,end in [(LO,HI),(-10,142),(15,180)]:
        for share in [0,.8]:
            x=np.arange(LO,HI)
            m=(x>=start)&(x<end)&(v>=share)&np.isfinite(r)
            i=np.flatnonzero(m&(h>.02))
            j=np.flatnonzero(m&(h<=.02))
            win=r[i,None]>r[j]
            for maximum in [5,10,20,400]:
                keep=abs(i[:,None]-j)<=maximum
                rows.append(dict(start=start,end=end,min_fraction=share,max_delta_km=maximum,
                       marked=len(i),others=len(j),marked_median=round(float(np.median(r[i])),2),
                       others_median=round(float(np.median(r[j])),2),pairs=keep.sum(),
                       higher_fraction=round(float(win[keep].mean()),4)))
    write_csv('strip_relief.csv',rows)

def chart(z,a,c):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.colors import ListedColormap
    from matplotlib.lines import Line2D
    fig,axs=plt.subplots(2,1,figsize=(10,7.4),gridspec_kw={'hspace':.54,'left':.105,
        'right':.958,'top':.77,'bottom':.2},facecolor='#fcfbf7')
    navy='#143f62'
    orange='#d86228'
    third='#e5e7e1'
    fg='#243d4c'
    for ax,start in zip(axs,[5.5,37.5]):
        m=(a>=start*1000)&(a<(start+5)*1000)
        v=z[m,:][:,abs(c)<1100]
        h=np.select([v==0,v==243],[1,2],default=0)
        ax.imshow(h.T,origin='upper',aspect='auto',interpolation='nearest',
                  cmap=ListedColormap([third,orange,navy]),vmin=0,vmax=2,
                  extent=[start,start+5,1100,-1100])
        ax.axhline(0,ls=(0,(5,5)),c='#334846',alpha=.8,lw=.8)
        ax.set_yticks([-1000,-500,0,500,1000],['1 km NW','500 m','Axis','500 m','1 km SE'])
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0,color=fg,labelcolor=fg,pad=6,labelsize=9)
        ax.set_xticks(np.arange(start,start+5.01,.5))
    x0,y0=relative([HOLE])
    axs[0].scatter(x0/1000,y0,marker='o',s=65,edgecolor=fg,facecolor='white',lw=1.8,zorder=5)
    axs[0].set_title('Northern blank   /   Centre at 33.87390°S, 94.45410°E',loc='left',color=fg,pad=10,fontsize=11)
    axs[1].set_title('Farther northeast   /   A second stretch with paired bands',loc='left',color=fg,pad=10,fontsize=11)
    axs[1].set_xlabel('Distance northeast along the fitted axis (km)',color=fg,labelpad=9,fontsize=10)
    fig.text(.055,.924,'Two sides of a survey line change together',fontsize=20,weight='bold',color=navy)
    marks=[Patch(facecolor=orange,label='Zero (blank)'),Patch(facecolor=navy,label='Pixel value 243'),
           Patch(facecolor=third,label='Other values'),Line2D([],[],marker='o',color=fg,ls='none',
            markerfacecolor='white',markeredgewidth=1.5,label='R4 north centre')]
    fig.legend(handles=marks,loc='upper left',ncol=4,bbox_to_anchor=(.045,.903),frameon=False,fontsize=10)
    fig.text(.055,.062,'Go Phoenix 5 m display mosaic only. Axis inferred from image geometry. Axis scales differ.\nAustralia, Malaysia and China (2018), CC BY 4.0, adapted by Cobalt. These values cannot establish seabed search quality.',
             fontsize=9,color=fg,linespacing=1.55)
    fig.savefig(OUT/'opposition.png',dpi=175)
    plt.close(fig)

if __name__=='__main__':
    if not (PATH/'relief.npy').exists():
        extract()
    z=np.load(PATH/'phoenix.npy')
    a,c=strip_centers()
    transitions(z,a,c)
    opposition(z,a,c)
    compare_terrain(z,a,c)
    chart(z,a,c)
