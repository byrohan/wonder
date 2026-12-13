"""Plot the locations and surviving bathymetry sources on true-north-up maps."""
import os
os.environ.setdefault("MPLBACKEND","Agg")
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR',str(Path('sources/mpl').resolve()))
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patheffects as fx
from matplotlib.lines import Line2D
from argo import data
from sea import ROT,BOXES,boxes

ink='#122B40'
muted='#455F73'
sea='#F5F8F9'
green='#00786C'
orange='#B34716'
blue='#3169AD'
mark='#E3622C'
grey='#718593'
teal='#6EBBB5'
halo=[fx.withStroke(linewidth=3,foreground='white')]


def plot():
    sb,z,q,line=data()
    en=sb@ROT
    boxes_en=boxes()
    plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,
                         'text.color':ink,'font.size':11,'axes.edgecolor':'#BBCCD4'})
    fig=plt.figure(figsize=(15,8.6),facecolor='white')
    fig.text(.05,.939,'Howland  /  Where the depth grid has gaps',weight='bold',size=23)
    fig.text(.05,.888,'The two small northwest squares meet at a corner. Almost every depth cell in B has a named source. None in A does.',
             size=13,color=muted)
    for i,(title,xlim,ylim,keys) in enumerate([
        ('01    Location off Howland',(-72,38),(-12,98),'ABNE'),
        ('02    Northwest',(-66,-21),(50,95),'ABN'),
        ('03    East',(-9,36),(-12,33),('E','E2'))]):
        ax=fig.add_axes([.05+i*.322,.27,.293,.511])
        ax.set(facecolor=sea,xlim=xlim,ylim=ylim,aspect='equal')
        ax.set_title(title,loc='left',weight='bold',color=ink,size=15,pad=13)
        ax.tick_params(labelsize=9,colors=muted,length=0,pad=6)
        ax.grid(True,lw=.6,color='#DCE5E9',zorder=-3)
        ax.set_axisbelow(True)
        if i==0:
            ax.set_ylabel('Nautical miles north of Howland',size=10,color=muted)
            ax.set_xlabel('Nautical miles east of Howland',size=10,color=muted,labelpad=7)
        if i>0:
            mask=(en[:,0]>xlim[0]-.3)&(en[:,0]<xlim[1]+.3)&(en[:,1]>ylim[0]-.3)&(en[:,1]<ylim[1]+.3)
            for keep,co in [(z==19121,teal),((z!=0)&(z!=19121)&(z!=51634),'#B7C2D8')]:
                p=en[mask&keep]
                ax.scatter(*p.T,s=3.4,color=co,marker='s',lw=0,zorder=0)
            for g in line.geoms:
                xy=np.asarray(g.coords)@ROT
                ax.plot(*xy.T,ls=(0,(4,3)),lw=1.3,color=mark)
            ax.scatter(*(q@ROT).T,s=9,c=orange,lw=0,zorder=3)
        if i==0:
            x=np.array([-12,106])
            ax.plot(*(x[:,None]*ROT[0]).T,c=grey,lw=1.3,ls=(0,(4,3)))
            ax.text(-18,45,'337°',rotation=-67,ha='left',color=muted,path_effects=halo)
            keys=['N','A','B','E2','E']
        for k in keys:
            x,y=boxes_en[k].exterior.xy
            co=ink if k in ['A','B'] else blue
            ax.plot(x,y,color=co,lw=1.7 if i else 1.3,ls='--' if k=='E2' else '-')
            if i==0:ax.fill(x,y,color=co,alpha=.12)
            else:
                center=np.array(BOXES[k][:2])@ROT
                off={'A':(0,0),'B':(0,0),'N':(.8,5.7),'E2':(-1.0,0.9),'E':(-1.0,-2.5)}[k]
                ax.text(*(center+off),k,color=co,weight='bold',size=15,va='center',ha='center',path_effects=halo)
        if i==0:
            ax.text(-64,46,'A + B',weight='bold',path_effects=halo)
            ax.text(-25,84,'N',weight='bold',color=blue)
            ax.text(6,33,'E + E2',weight='bold',color=blue)
        if i!=1:
            ax.scatter(0,0,s=78,c=ink,marker='*',zorder=4)
            ax.text(-2 if i else -4,-4 if i else 3,'Howland',ha='center' if i else 'right',
                    size=10,weight='bold',path_effects=halo)
        x0=xlim[1]-12 if i else xlim[1]-25
        y0=ylim[0]+3 if i else ylim[0]+3
        width=10 if i else 20
        ax.plot([x0,x0+width],[y0,y0],c=ink,lw=2)
        ax.text(x0+width/2,y0+(.85 if i else 2),str(width)+' NM',size=9,ha='center',weight='bold',path_effects=halo)
    kw=dict(ls='None',marker='s',ms=9)
    items=[Line2D([],[],color=teal,**kw,label='NA114 depth sources'),
           Line2D([],[],color='#B7C2D8',**kw,label='Other sources'),
           Line2D([],[],color=orange,ls='None',marker='o',ms=6,label='Argo 1967 source cells'),
           Line2D([],[],color=mark,ls='--',lw=1.5,label='Argo index line')]
    fig.legend(handles=items,loc='lower left',bbox_to_anchor=(.348,.172),ncol=4,frameon=False,
               fontsize=10.2,handletextpad=.4,columnspacing=1.1)
    fig.text(.05,.117,'A gap in this grid can reflect missing or superseded records. Even mapped cells give no assurance that an aircraft could be seen.',
             size=12.4,weight='bold')
    fig.text(.05,.067,'Scripps SRTM15+ v2.4 and v2.7 source IDs  •  NOAA NCEI trackline index  •  WGS84, north up  •  Candidate squares from Rose’s flight simulations',
             size=10.5,color=muted)
    fig.savefig('atlas.png',dpi=155)
    fig.savefig('sources/atlas_preview.png',dpi=80)


if __name__=='__main__':
    plot()
