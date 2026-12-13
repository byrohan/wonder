"""Signed geographic margins for the NOAA control. No source feature geometry."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from pathlib import Path
import numpy as np
R=Path('results')
a=pd.read_csv(R/'observed_inside.csv',dtype={'ID':str})
a=a[(a.ID=='300234011279030')&a.day.between(21,25)]
b=pd.read_csv(R/'buoy_local.csv')
p=b[(b.hours==1)&(b.field_day==.5)]
navy='#142e45'
c=['#006e70','#c25324','#6455a8']
plt.rcParams.update({'font.size':10,'text.color':navy,'axes.labelcolor':navy,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#adbbc4','xtick.color':'#445d70','ytick.color':'#445d70'})
fig,ax=plt.subplots(figsize=(10.2,5.9))
fig.subplots_adjust(top=.74,left=.112,right=.97,bottom=.22)
fig.text(.052,.914,'A buoy lay inside the March 31 search area. Both models missed it.',size=15,weight='bold')
fig.text(.052,.851,'NOAA drifter 300234011279030   /   Simulations start March 8 at 31.589°S, 98.097°E',size=11)
ax.set(xlim=(-.55,4.55),ylim=(-195,98),xticks=np.arange(5),xticklabels=['Mar 28','Mar 29','Mar 30','Mar 31','Apr 1'],
       ylabel='Distance inside polygon (km)')
ax.axhspan(0,100,color='#e5f3ee')
ax.axhline(0,c='#678697',lw=1.1)
for j,(z,name) in enumerate([(a,'Observed buoy'),(p[p.model=='glob'],'GlobCurrent'),(p[p.model=='g12'],'GLORYS12')]):
    y='margin_km' if j==0 else 'inward_km'
    x=np.arange(5)+.19*(j-1)
    g=z.groupby('day')[y].agg(['min','max'])
    v=z[z.hour==6].sort_values('day')[y].values
    ax.vlines(x,g['min'],g['max'],lw=3,color=c[j],alpha=.55)
    ax.scatter(x,v,marker=['o','s','D'][j],color=c[j],s=48,label=name,zorder=5)
    ax.annotate(f'{v[3]:+.1f}',(x[3],v[3]),xytext=(11,3 if j!=1 else -11),textcoords='offset points',color=c[j],weight='bold')
ax.grid(axis='y',c='#9eacb8',alpha=.26)
ax.set_axisbelow(True)
ax.legend(ncol=3,loc='lower left',bbox_to_anchor=(-.02,1),frameon=False,handletextpad=.35,columnspacing=1.8)
ax.text(.015,.89,'Inside the dated search area',weight='bold',c='#146765',transform=ax.transAxes)
ax.text(.015,.055,'Outside',weight='bold',c='#546777',transform=ax.transAxes)
fig.text(.052,.102,'Points show 06:00 UTC. Vertical lines span four six-hourly fixes per day. Each day has a different search boundary.',fontsize=10)
fig.text(.052,.045,'NOAA Global Drifter Program, AMSA via Geoscience Australia, Copernicus Marine. Near-15 m currents with no added wind.',fontsize=9)
fig.savefig(R/'buoy.png',dpi=155)
