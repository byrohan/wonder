"""Plot relative seafloor elevations around four detected components. No map positions."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates

from fetch import CACHE
from seabed import plane
from inventories import gsi,ukho,nearest
from navigation import association


def profile(s,index):
    f=pd.read_csv(CACHE/(s+'.csv')).sort_values('score',ascending=False,kind='stable')
    q=f.iloc[index]
    with np.load(CACHE/(s+'-relief.npz')) as src:
        z=src[str(index)]
    mid=len(z)//2
    y,x=(np.indices(z.shape)-mid)*q.cell
    h,_=plane(z,x,y)
    # Align by the detected component, with an arbitrary end at the left.
    a=np.deg2rad(q.angle)
    v=np.arange(-100.,100.1,2.5)
    X,Y=np.meshgrid(v,v)
    i=mid+(X*np.sin(a)+Y*np.cos(a))/q.cell
    j=mid+(X*np.cos(a)-Y*np.sin(a))/q.cell
    data=map_coordinates(h,[i,j],order=1,cval=np.nan)
    return data,v


def main():
    g=gsi()
    selected=association('VEDAMORE',g,ukho())[0]
    for s,t,idx in [('CV13_02',g[g.vesselname.eq('SS Akassa')],0),
                    ('MAL21_01',g[g.gsi_ref.eq(selected.gsi_ref)],0)]:
        f=pd.read_csv(CACHE/(s+'.csv')).sort_values('score',ascending=False,kind='stable')
        d,j=nearest(t,f)
        assert len(d)==1 and d[0]<50 and j[0]==idx
    cases=[('CV13_02',0,'SS Akassa','Named reference'),
           ('MAL21_01',0,'Unnamed wreck','Vedamore hypothesis'),
           ('CE04_05',0,'Kerry A','Mapped as rock'),
           ('CE04_05',1,'Kerry B','Mapped as rock')]
    ink='#152f3f'
    txt='#405a68'
    palette=LinearSegmentedColormap.from_list('relief',
        [(0,'#0a304b'),(.22,'#215571'),(.42,'#389891'),(.64,'#87c993'),
         (.82,'#efd480'),(1,'#fffcdb')])
    fig=plt.figure(figsize=(12,6.15),facecolor='#fafaf6')
    fig.text(.055,.93,'Four seabed features at the same scale',fontsize=21,weight='bold',color=ink)
    fig.text(.055,.877,'Each view covers 200 × 200 m. The curves show the highest point in a 20 m strip along each feature.',color=txt,fontsize=11)
    for k,(s,idx,title,subtitle) in enumerate(cases):
        left=.055+k*.235
        ax=fig.add_axes([left,.396,.206,.402])
        z,x=profile(s,idx)
        img=ax.imshow(z,vmin=-2,vmax=8,interpolation='nearest',cmap=palette,extent=[-101.25,101.25,-101.25,101.25])
        for y in [-10,10]:
            ax.axhline(y,color='white',alpha=.6,linewidth=.65,linestyle=(0,(3,4)))
        ax.set_axis_off()
        ax.text(0,1.095,title,color=ink,fontsize=12.5,weight='bold',transform=ax.transAxes)
        ax.text(0,1.025,subtitle,color=txt,fontsize=10,transform=ax.transAxes)
        b=fig.add_axes([left,.168,.206,.194],facecolor='none')
        crest=np.nanmax(z[abs(x)<=10,:],axis=0)
        b.set_ylim(-2,9)
        b.set_yticks([0,4,8],labels=['0 m','4 m','8 m'] if k==0 else ['','',''])
        b.set_xticks([-80,0,80],labels=['−80 m','0','80 m'])
        b.grid(axis='y',color='#d1d9d8',linewidth=.75)
        b.set_xlim(-100,100)
        b.fill_between(x,0,crest,color='#b3d4cd')
        b.plot(x,crest,lw=1.8,color='#116356')
        for spine in b.spines.values():
            spine.set_visible(False)
        b.tick_params(labelsize=9,colors=txt,length=0)
    cax=fig.add_axes([.055,.086,.22,.014])
    bar=fig.colorbar(img,cax=cax,orientation='horizontal',ticks=[-2,0,2,4,6,8])
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0,labelsize=8,colors=txt)
    fig.text(.299,.077,'Height above a fitted plane (m)',fontsize=10,color=ink)
    fig.text(.055,.018,'INFOMAR  •  Survey cells 5.0–5.24 m, rotated for comparison. The images show relief only. Shape cannot establish identity.',fontsize=9,color=txt)
    fig.savefig(Path('results')/'signatures.png',dpi=145)
    plt.close(fig)


if __name__=='__main__':
    main()
