"""Show the separation of footprint and track proximity for the south R4 point."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from march19 import axes,at_times,project,R

navy='#162f42'
teal='#087f82'
amber='#c65726'
plt.rcParams.update({'font.size':10,'text.color':navy,'axes.labelcolor':navy,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#a6b6c1','xtick.color':'#475e6f','ytick.color':'#475e6f'})
a=pd.read_csv(R/'march_axes.csv').rename(columns={'axis':'variant'})
f=a.query('shift_km==0 and variant=="edge" and inside==4096').sort_values('at6_5')
caps,pairs=axes()
b,e=pairs['edge']
fig=plt.figure(figsize=(11,7.15))
gs=fig.add_gridspec(2,2,top=.81,bottom=.19,left=.085,right=.965,wspace=.44,hspace=.22,width_ratios=[1,1.12])
fig.text(.04,.925,'All 4,096 points inside the search area. How many near a line?',size=17,weight='bold')
fig.text(.04,.872,'March 19 at 06:00 UTC   /   Model launch at 37.94154°S, 87.82790°E   /   Six cases with complete polygon overlap',size=10.5)
for i,k in enumerate([('g12',0,2.2224,'low'),('g12',15,2.2224,'high')]):
    ax=fig.add_subplot(gs[i,0])
    pos=project(at_times(k)[6])
    xx,yy=b[0],e[0]
    loc=(pos-xx)@np.array([[yy[0]-xx[0],xx[1]-yy[1]],[yy[1]-xx[1],yy[0]-xx[0]]])/np.linalg.norm(yy-xx)
    ax.axhspan(-5,5,color='#dceae9')
    ax.axhline(0,c='#215e6b',lw=1,ls='--')
    ax.scatter(*loc.T,s=4,alpha=.22,color=(teal if i==0 else amber),lw=0,rasterized=True)
    ax.set(xlim=(100,240),ylim=(-43,43),yticks=[-30,0,30],ylabel='Across (km)')
    ax.text(.03,.86 if i else .1,['Shallow • 1.2% wind','15 m • 3% wind'][i],transform=ax.transAxes,weight='bold',size=10)
    if not i:
        ax.set_title('Two GLORYS12 clouds',loc='left',weight='bold',size=11)
        ax.set_xticks([])
    else:ax.set_xlabel('Along the inferred northernmost axis (km)')
ax=fig.add_subplot(gs[:,1])
def label(q):
    return ('GC' if q.model=='glob' else 'G12')+' · '+('15 m' if q.depth else 'top')+' · '+dict(low='1.2%',high='3%',waves='waves')[q.law]
labels=[label(r) for r in f.itertuples()]
for j,r in enumerate(f.itertuples()):
    q=a[(a.depth==r.depth)&(a.model==r.model)&(a.rms_km==r.rms_km)&(a.law==r.law)]
    x=r.at6_5*100/4096
    ax.plot([100*q.at6_5.min()/4096,100*q.at6_5.max()/4096],[5-j]*2,color='#afc5d1',lw=6,solid_capstyle='round')
    ax.scatter(x,5-j,color=teal if j==0 else amber if j==5 else navy,s=45,zorder=3)
    ax.annotate(f'{r.at6_5:,}',(x,5-j),xytext=(0,10),textcoords='offset points',ha='center',weight='bold')
ax.set_title('Within 5 km of any inferred axis',weight='bold',loc='left',size=11)
ax.set(yticks=range(6),yticklabels=labels[::-1],xlim=(-3,58),ylim=(-.48,5.75),xlabel='Share of simulated paths (%)')
ax.grid(axis='x',alpha=.25)
ax.set_axisbelow(True)
ax.tick_params(axis='y',labelsize=9)
fig.text(.04,.083,'Dots and counts use the central axes. Bars allow two axis fits and shifts of ±5 km. GC is GlobCurrent and G12 is GLORYS12.',size=9.5)
fig.text(.04,.046,'All six use 1.2 NM daily spread. The lines are inferred from the AMSA footprint. The 5 km threshold is illustrative. No detection is implied.',size=9)
fig.savefig(R/'focus.png',dpi=155)
