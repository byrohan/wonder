"""Redraw inferred track footprints and model points, without the source basemap."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

from swaths import *
from bran import FILES,sample

c=['#067c83','#c85727']
navy='#123149'
plt.rcParams.update({'font.size':10,'text.color':navy,'axes.labelcolor':navy,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#a6b6c1','xtick.color':'#475e6f','ytick.color':'#475e6f'})
fig=plt.figure(figsize=(12,8.1))
gs=fig.add_gridspec(3,5,height_ratios=[1,1,1.08],left=.11,right=.977,top=.837,bottom=.131,hspace=.26,wspace=.09)
p=CAMERA().loc['pooled'].to_numpy()
a=pd.read_csv(R/'bran_counts.csv').query('hour==6 and ring==0')
t=records().dropna(subset=['lon','lat'])
fig.text(.034,.94,'How often did a simulated object enter a search band?',weight='bold',size=18)
fig.text(.034,.897,'CSIRO Part IV    /    30.5°S  97.86°E    /    199 trajectories per simulation, sampled at 06:00 UTC',size=11)
for i,m in enumerate([15,16]):
    for j in range(5):
        ax=fig.add_subplot(gs[i,j])
        b=margin_map(j)
        ax.imshow(b>0,cmap=matplotlib.colors.ListedColormap(['#f4f7fa','#cbd7df']),interpolation='nearest',
            extent=[-.5,W-.5,H-.5,-.5])
        ax.set(xlim=(80,385),ylim=(355,50),xticks=[],yticks=[])
        for k,w in enumerate(['1.2','3']):
            xy=project(local(sample(m,w,20+j+.25)),p)
            ax.scatter(*xy.T,s=6,alpha=.56,color=c[k],lw=0)
        obs=t[t.day.astype(int)==20+j]
        if len(obs):
            q=project(local(obs[['lon','lat']].to_numpy()),p)
            ax.scatter(*q.T,marker='+',s=24,linewidths=1,color='#152234')
        ax.plot(*p[:2],marker='*',color='#36495d',ms=8)
        for spine in ax.spines.values():spine.set_visible(False)
        for k,w in enumerate([1.2,3]):
            val=a[(a.model==m)&(a.wind==w)]['d'+str(j)].iloc[0]
            ax.text(.035+.265*k,.035,str(val),transform=ax.transAxes,color=c[k],weight='bold',size=10)
        if i==0:ax.set_title(DATES[j],size=11,weight='bold',loc='left')
        if j==0:ax.set_ylabel(f'BRAN20{m}',weight='bold',labelpad=8)
        if i==j==0:
            ax.plot([95,95+100/p[2]],[79,79],lw=2,color=navy)
            ax.text(138,84,'100 km',size=8)
ax=fig.add_subplot(gs[2,:3])
cats=['2015  /  1.2%','2016  /  1.2%','2015  /  3%','2016  /  3%']
sens=pd.read_csv(R/'bran_sensitivity.csv')
for i,(m,w) in enumerate([(15,1.2),(16,1.2),(15,3),(16,3)]):
    y=3-i
    b=sens[(sens.model==m)&(sens.wind==w)]
    z=a[(a.model==m)&(a.wind==w)].mean_days.iloc[0]
    ax.plot([b.item_min.min()/199,b.item_max.max()/199],[y,y],lw=3,c='#bbc9d5',solid_capstyle='round')
    r=b[b.erode_px.abs()<=2]
    ax.plot([r.item_min.min()/199,r.item_max.max()/199],[y,y],lw=6,c=c[i//2],alpha=.5,solid_capstyle='round')
    ax.scatter(z,y,c=c[i//2],s=48,zorder=3)
    ax.annotate(f'{z:.2f}',(z,y),xytext=(0,8),textcoords='offset points',ha='center',weight='bold',color=c[i//2])
ax.set(yticks=[3,2,1,0],yticklabels=cats,xlim=(0,4),ylim=(-.4,3.92),xticks=range(5))
ax.grid(axis='x',color='#e3e9ee')
ax.set_title('Average days inside the markings',fontsize=12,weight='bold',loc='left',pad=6)
ax=fig.add_subplot(gs[2,3:])
ax.set_axis_off()
ax.text(.10,.97,'How to read the maps',transform=ax.transAxes,fontsize=12,weight='bold')
for i,(label,color) in enumerate([('1.2% wind response',c[0]),('3% wind response',c[1]),('Reconstructed search bands','#cbd7df'),('Located RNZAF photos',navy),('Model launch centre',navy)]):
    ax.scatter(.12,.79-.155*i,s=60 if i!=4 else 85,marker=['o','o','s','+','*'][i],color=color,transform=ax.transAxes)
    ax.text(.17,.79-.155*i,label,transform=ax.transAxes,va='center',size=10)
fig.text(.035,.059,'Counts are objects inside each day’s bands. Ranges vary time and alignment, moving band edges by up to 5.3 km (colour) or 13.2 km (grey).',size=9.5)
fig.text(.035,.029,'A plotted area does not give the radar or visual detection range. Maps share one scale and crop. Timing and edge tests are scenarios.',size=9.5)
fig.savefig(R/'swaths.png',dpi=155)
