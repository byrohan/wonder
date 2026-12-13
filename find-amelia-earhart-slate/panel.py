"""Plot paired reach fractions on the forty pre-specified cells."""
import os
from pathlib import Path
os.environ.setdefault('MPLBACKEND','Agg')
os.environ.setdefault('MPLCONFIGDIR',str(Path('sources/mpl').resolve()))
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import to_rgb
from forty import table40

INK='#122D43'
MUTED='#445E73'
COLS=['#E8EDF0','#C5E6DF','#79CCBC','#2A918D','#186073','#15364E']
LABELS=['0%','>0 to 5%','5 to 15%','15 to 30%','30 to 50%','50 to 100%']


def panel():
    plt.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,'font.size':11})
    sb,_=table40()
    choices=[r for r in csv.DictReader(open('sources/forty_n20.csv')) if int(r['local'])==0 and
             float(r['delay'])==0 and float(r['wind'])==0]
    assert len(choices)==40
    fig=plt.figure(figsize=(13.6,9.6))
    fig.text(.052,.947,'How much of the search could drifting debris have escaped?',weight='bold',size=20.5)
    fig.text(.052,.901,'Each map shows the same 40 candidates. Darker cells had more opportunities for a daytime encounter.',size=13,color=MUTED)
    for i,(col,title) in enumerate([('24h','First day'),('48h','First two days'),('union','Through July 19')]):
        ax=fig.add_axes([.044+.309*i,.204,.258,.593])
        ax.set(xlim=(-44,68),ylim=(-73,103),aspect='equal')
        ax.axis('off')
        ax.set_title(title,loc='left',weight='bold',color=INK,pad=11,fontsize=15)
        ax.plot([0,0],[-70,100],lw=1.05,color='#75919F',ls=(0,(3,3)),zorder=-1)
        for j,((s,b),r) in enumerate(zip(sb,choices)):
            y=float(r[col])
            k=np.searchsorted([0,5,15,30,50],y,side='left')
            ax.add_patch(Rectangle((b-5,s-5),10,10,facecolor=COLS[k],edgecolor='white',lw=.8))
            ax.text(b,s,str(j+1),color='white' if k>=3 else INK,ha='center',va='center',fontsize=9,
                    weight='bold' if j<10 else 'normal')
        ax.add_patch(Rectangle((-30,-70),20,30,fill=False,edgecolor='#CB5727',lw=1.6))
        for name,xy,anchor in [('Howland',(0,0),(35,0)),('Baker',(-6.57,-36.88),(35,-41))]:
            ax.scatter(*xy,zorder=6,s=40,color='#C7501B',edgecolor='white')
            ax.annotate(name,xy,anchor,color='#A83F16',size=9.2,weight='bold',va='center',
                        arrowprops=dict(arrowstyle='-',lw=.9,color='#CD7149',shrinkA=3,shrinkB=3))
        ax.text(35,97,'337° up',size=9.5,color=MUTED)
        ax.annotate('',(47,87),(40.75,72.3),arrowprops=dict(arrowstyle='-|>',color=INK,lw=1.7))
        ax.text(49,86,'N',size=10,weight='bold')
        ax.plot([33,53],[-65,-65],color=INK,lw=1.8)
        ax.text(43,-61,'20 NM',color=MUTED,ha='center',size=9)
    for j,(name,c) in enumerate(zip(LABELS,COLS)):
        x=.064+j*.143
        fig.add_artist(Rectangle((x,.152),.021,.021,transform=fig.transFigure,color=c))
        fig.text(x+.028,.161,name,va='center',size=11)
    fig.text(.052,.108,'From the six outlined squares southwest of Baker, no simulated drift came within 7 nautical miles of a ship in daylight in 48 hours.',
             size=11.5,weight='bold')
    fig.text(.052,.066,'Numbers show the original R284 ranks. Colour shows the share of simulated drifts within reach of seven ships, plus carrier flight areas in the last panel.',
             size=10,color=MUTED)
    fig.text(.052,.04,'July 2 at 20:13 UTC release  •  35 equally weighted NOAA buoys  •  No added windage  •  A close approach does not guarantee detection.',
             size=10,color=MUTED)
    fig.savefig('panel.png',dpi=150)
    fig.savefig('sources/panel_view.png',dpi=85)


if __name__=='__main__':panel()
