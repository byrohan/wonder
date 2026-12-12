"""Compare boundary dependence and fixed-site simulation results."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from pathlib import Path
R=Path('results')
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'text.color':'#183145','axes.labelcolor':'#183145','xtick.color':'#3d5365',
                     'ytick.color':'#3d5365','axes.edgecolor':'#8c9cab'})
fig,axes=plt.subplots(2,2,figsize=(10,7.45))
fig.subplots_adjust(top=.82,bottom=.16,hspace=.46,wspace=.23,left=.09,right=.975)
fig.text(.035,.939,'The best photo match moves when the launch grid widens',size=17,weight='bold')
fig.text(.035,.895,'Share of simulations within 50 km, taking the least favourable of two photos and two current models.',size=11)
raw=pd.read_csv(R/'wider_counts.csv')
raw['rate']=100*raw[['glob_e','glob_w','g12_e','g12_w']].min(axis=1)/8192
v=pd.read_csv(R/'cloud_confirm.csv')
c=['#067b80','#b94e2f']
for i,law in enumerate(('mixed','wide')):
    ax=axes[0,i]
    a=raw[raw.law==law]
    ax.axvspan(-20,20,fc='#e2ecf3',zorder=0)
    for (d,sd),r in a.groupby(['depth','rms_km']):
        y=r.groupby('offset_nm').rate.max()
        ax.plot(y.index,y.values,color=c[int(d>0)],ls='--' if sd>3 else '-',lw=1.9)
        ax.scatter(y.idxmax(),y.max(),color=c[int(d>0)],s=26,zorder=5)
    ax.set(xlim=(-102,52),ylim=(0,11),xticks=np.arange(-100,51,20),xlabel='Offset across arc (NM)      SE  ←  0  →  NW')
    ax.set_title(['Wind response 1.2 to 3%','Wind response 0 to 3%'][i],loc='left',weight='bold')
    if not i:ax.set_ylabel('Best fraction (%)')
    ax.text(.97,.93,'±20 NM shaded',transform=ax.transAxes,ha='right',va='top',fontsize=9)
    ax=axes[1,i]
    sub=v[v.region==('base','large')[i]]
    for (d,sd,mode),r in sub.groupby(['depth','rms_km','law']):
        x=r.set_index('shift_km').validation*100
        ax.plot(x.index,x-x[0],color=c[int(d>0)],alpha=.85,ls='--' if sd>3 else '-',lw=1.45)
    ax.axhline(0,color='#4a6172',lw=1,ls=':')
    ax.set(xticks=[-20,0,20,40,60,80],xlabel='Shift of both photos to the southwest (km)')
    ax.set_title(['Retest inside ±20 NM','Retest on the extended grid'][i],loc='left',weight='bold')
    if not i:ax.set_ylabel('Change (percentage points)')
    for b in axes[:,i]:
        b.grid(axis='y',color='#ced8df',alpha=.65)
        b.set_axisbelow(True)
ymin=min(b.get_ylim()[0] for b in axes[1])
ymax=max(b.get_ylim()[1] for b in axes[1])
for b in axes[1]:b.set_ylim(ymin,ymax)
fig.text(.04,.075,'Near surface',c=c[0],weight='bold')
fig.text(.175,.075,'Near 15 m',c=c[1],weight='bold')
fig.text(.29,.075,'Daily spread of 1.2 NM (solid) or 5 NM (dashed). Dots mark peaks. Both wind ranges below.',size=9)
fig.text(.04,.035,'Bottom panels use 65,536 fresh draws per model at each selected location. Zero shift is the reported pair. No debris identification.',size=9)
fig.savefig(R/'cloud.png',dpi=155)
