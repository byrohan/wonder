"""Plot the range of conditional geographic membership across the grid."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from pathlib import Path
import pandas as pd
import numpy as np

R=Path('results')
a=pd.read_csv(R/'season_counts.csv.gz').merge(pd.read_csv(R/'replay_sites.csv'))
for v in ('distinct','first_distinct','ever_five','later_only'):a[v]=a[v]*100/a.n
navy='#152f44'
teal='#047b82'
orange='#b94620'
plt.rcParams.update({'font.size':10,'text.color':navy,'axes.labelcolor':navy,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#a6b6c1','xtick.color':'#475e6f','ytick.color':'#475e6f'})
fig=plt.figure(figsize=(11.2,8.7))
gs=fig.add_gridspec(3,1,height_ratios=[1,1,1.7],hspace=.58,top=.824,bottom=.146,left=.115,right=.956)
fig.text(.04,.945,'Where do all 24 drift scenarios reach mapped search areas?',size=17,weight='bold')
fig.text(.04,.904,'Share of 2,048 simulated objects entering at least one dated polygon, by launch position',size=11)
cm=LinearSegmentedColormap.from_list('sea',['#f8efe2','#efc587','#72beb2','#0b7c86','#103957'])
for i,(k,fn,title) in enumerate([('first_distinct','min','Lowest share across scenarios'),('distinct','max','Highest share across scenarios')]):
    ax=fig.add_subplot(gs[i,0])
    q=a.pivot_table(index='offset_nm',columns='south',values=k,aggfunc=fn).sort_index()
    im=ax.imshow(q,origin='lower',extent=[27.4875,33.5125,-35,35],interpolation='nearest',aspect='auto',cmap=cm,vmin=0,vmax=100)
    ax.set_title(title,weight='bold',loc='left',size=11,pad=7)
    ax.set(xticks=np.arange(27.5,33.51,.5),yticks=[-30,0,30],yticklabels=['30 SE','On arc','30 NW'],ylabel='Offset (NM)')
    ax.hlines(0,27.4875,33.5125,ls=':',lw=1,color='white',alpha=.9)
    ax.plot([31.175,31.45,31.45,31.175,31.175],[-24,-24,24,24,-24],color='white',lw=1.5)
    if i==0:
        ax.text(.01,.085,'White box spans the 80% interval at ±20 NM',transform=ax.transAxes,color=navy,
                size=8.5,bbox=dict(boxstyle='round,pad=.2',fc='white',ec='none',alpha=.91))
cax=fig.add_axes([.66,.866,.29,.015])
cb=fig.colorbar(im,cax=cax,orientation='horizontal',ticks=[0,25,50,75,100])
cb.ax.tick_params(labelsize=8,size=2)
cb.outline.set_visible(False)
fig.text(.59,.869,'Share (%)',size=9)
ax=fig.add_subplot(gs[2,0])
p=a[a.offset_nm==0]
for k,col,lab in [('first_distinct',teal,'All 39 dates, first occurrence only'),('ever_five',orange,'March 28 to April 1 only')]:
    t=p.groupby('south')[k].min()
    ax.plot(t.index,t.values,c=col,lw=2,label=lab)
ax.set_title('On the arc, later dates change the picture north of 30°S',loc='left',weight='bold',size=11,pad=9)
ax.set(xticks=np.arange(27.5,33.51,.5),xlim=(27.4875,33.5125),ylim=(-3,105),yticks=[0,25,50,75,100],
       ylabel='Lowest share (%)',xlabel='Reference latitude on the seventh arc (°S)')
ax.grid(alpha=.3)
ax.legend(loc='lower center',bbox_to_anchor=(.5,-.51),ncol=2,frameon=False,fontsize=9)
fig.text(.04,.024,'Geographic overlap only. The lower map keeps repeated features. Time, drift and actual detection conditions remain uncertain.',size=9)
fig.savefig(R/'season.png',dpi=160)
