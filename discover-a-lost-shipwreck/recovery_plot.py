"""Plot the aggregate score-six injection rates without site coordinates."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import pandas as pd

out=Path('results')
f=pd.read_csv(out/'recovery.csv')
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','text.color':'#122E40'})
fig,axs=plt.subplots(1,2,figsize=(10,4.9),sharey=True)
fig.subplots_adjust(left=.085,right=.96,top=.72,bottom=.24,wspace=.16)
fig.text(.034,.903,'How much would the seabed hide?',size=20,weight='bold')
fig.text(.034,.83,'Share of placements yielding a detection within 50 m with a score of at least six',size=12)
for ax,kind,title in zip(axs,['candidate','analogue'],['Unnamed wreck template','13 other wreck templates']):
    ax.set_title(title,loc='left',pad=10,fontsize=12,weight='bold',color='#122E40')
    ax.set_ylim(-4,106)
    ax.set_xlim(0,102)
    ax.spines[:].set_visible(False)
    ax.set_xticks([0,25,50,100])
    ax.xaxis.set_major_formatter(PercentFormatter(100))
    ax.yaxis.set_major_formatter(PercentFormatter(100))
    ax.tick_params(length=0,pad=6,labelcolor='#405664')
    ax.grid(axis='y',color='#dfe6e9',linewidth=.7)
    ax.set_axisbelow(True)
    d=f[(f.kind==kind)&(f.case!='1969')].groupby('strength').score6
    ax.fill_between(d.min().index*100,d.min(),d.max(),color='#a7dadd',alpha=.75)
    for case in ['contact','1953','1983','1985','1969']:
        a=f[(f.kind==kind)&(f.case==case)]
        focus=case=='1969'
        color='#c55525' if focus else '#007883'
        ax.plot(a.strength*100,a.score6,color=color,lw=2.5 if focus else 1.1,
                marker='o' if focus else '.',ms=5,label='1969 report' if focus else
                ('Four other backgrounds' if case=='contact' else None),alpha=1 if focus else .72)
    ax.set_xlabel('Fraction of original relief',labelpad=8,color='#334C5B')
fig.legend(*axs[0].get_legend_handles_labels(),loc='lower left',bbox_to_anchor=(.022,.014),
           ncol=2,frameon=False)
fig.text(.968,.05,'2,048 placements per template and background',ha='right',size=9,color='#405664')
fig.savefig(out/'recovery.png',dpi=150,facecolor='white')
