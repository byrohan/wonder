"""Local image and offsets in the line-number test, using raw native deep-tow values."""
import numpy as np
import shapely
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from contacts import arc, SITES, local
from grid import open_all, take, RESULTS
from lines import envelope,points,write

def project():
    lon,lat=SITES[7]
    t=local(lon,lat)
    a=arc()
    line=shapely.LineString(np.array(t.transform(*a[(a[:,1]>-40)&(a[:,1]<-35)].T)).T)
    p=shapely.Point(0,0)
    q=p.distance(line)
    xy=np.array(line.interpolate(line.project(p)).coords[0])
    nw=-xy/q
    along=np.array([nw[1],-nw[0]])
    return t,line,q,nw,along

def analysis():
    t,line,q,nw,along=project()
    ds=open_all()['tow']
    # Exactly the isolated component, verified by native.py
    c,r=ds.index(*SITES[7])[::-1]
    a=ds.read(1,window=((r-350,r+350),(c-350,c+350)))
    rr,cc=np.nonzero(a==0)
    assert len(rr)==34228
    x,y=ds.transform*(cc+c-350+.5,rr+r-350+.5)
    xy=np.array(t.transform(x,y))
    vals=shapely.distance(shapely.points(xy.T),line)
    print('point centroid range of offsets (m)',q,vals.mean(),vals.min(),vals.max())
    rows=[]
    for extra in [100,150,250,300,500,750]:
        a,b=envelope(points(),extra)
        lo=(b[20]+b[21])/2
        hi=(a[21]+a[22])/2
        rows.append(dict(extra_m=extra,lower_m=round(lo,3),upper_m=round(hi,3),
                         site=int(lo<=q<=hi),mean=int(lo<=vals.mean()<=hi),
                         certain_centres=int(((vals>=lo)&(vals<=hi)).sum()),
                         possible_21=int((vals<=lo).sum()),possible_23=int((vals>=hi).sum())))
    print(rows)
    write('line_centres',rows)
    return t,line,q,nw,along,ds

def figure():
    t,line,q,nw,along,ds=analysis()
    xx=np.arange(-3500,3501,5)
    yy=np.arange(-2900,2901,5)
    xs,ys=np.meshgrid(xx,yy)
    east=xs*along[0]+ys*nw[0]
    north=xs*along[1]+ys*nw[1]
    u,v=t.transform(east,north,direction='INVERSE')
    im=take(ds,u,v)
    low,high=envelope(points())
    fig=plt.figure(figsize=(11.4,6),layout='constrained')
    gs=fig.add_gridspec(1,2,width_ratios=[1.6,1])
    ax=fig.add_subplot(gs[0])
    side=fig.add_subplot(gs[1])
    fig.suptitle('Fugro line numbers near the southern image blank',weight='bold',size=17)
    ax.set_title('Deep-tow image   /   37.94154°S   87.82790°E',loc='left',fontsize=11,pad=9)
    ax.imshow(np.ma.masked_equal(im,0),extent=[-3.5025,3.5025,-2.9025,2.9025],cmap='gray',vmin=160,vmax=242,origin='lower')
    ax.set_facecolor('#f89c36')
    # Draw interval contours directly on the local map at 100 m sampling.
    dist=shapely.distance(shapely.points(east[::20,::20],north[::20,::20]),line)
    for n in [21,22,23]:
        l,h=low[n-1],high[n-1]
        ax.contour(xx[::20]/1e3,yy[::20]/1e3,dist,levels=[l,h],colors=['#03566a'],linewidths=1.25)
        ax.text(-3.36,((l+h)/2-q)/1e3,str(n)+'NW',va='center',fontsize=10,weight='bold',c='white',bbox=dict(fc='#03566a',ec='none',pad=3))
    ax.plot(0,0,'+',ms=11,c='#281812',mew=2)
    ax.set_xlabel('Distance along the arc toward the northeast (km)')
    ax.set_ylabel('Distance toward the northwest (km)')
    side.set_title('Possible plan offsets from the reference arc',loc='left',fontsize=11,pad=9)
    side.set_xlim(20.15,23.8)
    side.set_ylim(29.8,36)
    side.set_xticks([21,22,23],['21NW','22NW','23NW'])
    side.set_ylabel('Northwest offset (km)')
    side.set_axisbelow(True)
    side.grid(axis='y',alpha=.25)
    side.spines[['top','right']].set_visible(False)
    side.axhline(q/1000,color='#b94d00',ls='--',lw=1.5)
    side.annotate('R4 point\n32.90 km',(20.29,q/1000+.1),color='#9c4500',fontsize=10)
    for n in [21,22,23]:
        l,h=low[n-1]/1000,high[n-1]/1000
        side.add_patch(Rectangle((n-.17,l),.34,h-l,color='#03566a'))
        side.text(n,h+.12,f'{h:.2f}',ha='center',va='bottom')
        side.text(n,l-.12,f'{l:.2f}',ha='center',va='top')
    fig.supxlabel('Orange indicates missing imagery. Teal bounds show feasible offsets under the spacing model, without navigation fixes.\nGA 5 m deep tow and contact records  ·  Governments of Australia, Malaysia and China, 2018  ·  Arc by F. Lilani  ·  CC BY 4.0',size=9,color='#414c54')
    fig.savefig(RESULTS/'line_lookup.png',dpi=155)
if __name__=='__main__': figure()
