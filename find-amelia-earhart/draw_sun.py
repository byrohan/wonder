"""Render the conditional time bound in sun_clock.py."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sun_clock import high,cutoff,local

PAPER='#f9f7ef'
INK='#102e42'
SUB='#415b68'
TEAL='#006e70'
ORANGE='#ad401b'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,'axes.labelcolor':SUB,
                    'xtick.color':SUB,'ytick.color':SUB})
fig=plt.figure(figsize=(16,9),facecolor=PAPER)
F=fig.text
F(.065,.925,'AMELIA EARHART     /     2 JULY 1937',fontsize=15,fontweight='bold',color=TEAL)
F(.925,.925,'WONDER     /     R43',fontsize=15,fontweight='bold',color=TEAL,ha='right')
F(.063,.815,'When did the Sun match Earhart’s last radioed line?',fontsize=31,
  fontweight='bold')
F(.065,.748,'At 20:13 GMT, Earhart reported a 157°–337° line. Within 100 nautical miles of Howland Island,',fontsize=19)
F(.065,.697,'the Sun last matched that orientation around 19:08, assuming rounding to the nearest degree.',fontsize=19)
ax=fig.add_axes([.105,.245,.82,.374],facecolor=PAPER)
t=np.linspace(-133,0,267)
y=np.array([high(float(x),100)[0]+90 for x in t])
cut=cutoff(100)
ax.set_xlim(-133,0)
ax.set_ylim(153.25,158.3)
ax.set_yticks([154,155,156,157,158],labels=[f'{i}°' for i in [154,155,156,157,158]])
ax.set_xticks([-133,-103,-73,-43,-13],labels=['18:00','18:30','19:00','19:30','20:00'])
ax.tick_params(axis='both',labelsize=14,pad=10,length=0)
ax.spines[:].set_visible(False)
for h in (154,155,156,157,158):
    ax.axhline(h,color='#d7dfdc',lw=1,zorder=-5)
ax.axhspan(156.5,157.5,color='#f8ddae',lw=0,zorder=-3)
ax.text(-2,157,'Angles that round to 157°',ha='right',va='center',color='#7e4515',fontsize=15,weight='bold')
ax.plot(t,y,lw=4.2,color=TEAL)
ax.text(-132,155.68,'Highest possible Sun line angle',fontsize=15,color=TEAL,weight='bold')
ax.text(-132,155.19,'within 100 nautical miles',fontsize=15,color=TEAL)
for x,h,label,ha in [(cut,156.5,'19:08','center'),(0,y[-1],'20:13','center')]:
    ax.vlines(x,153.25,h,color=ORANGE,linestyle='dashed',lw=1.6)
    ax.scatter([x],[h],s=145,c=ORANGE,linewidth=1.7,edgecolor=PAPER,zorder=8,clip_on=False)
    ax.text(x,153.1,label,color=ORANGE,ha=ha,va='top',fontsize=14,weight='bold')
ax.annotate('',(0,153.61),(cut+1,153.61),arrowprops=dict(arrowstyle='<->',color=ORANGE,lw=1.8,shrinkA=0,shrinkB=0))
ax.text(cut/2+1,153.79,'~65 minutes',ha='center',fontsize=15,weight='bold',color=ORANGE)
ax.text(0,154.83,'153.9° max',color=TEAL,ha='right',fontsize=14,weight='bold')
F(.066,.116,'This dates the geometry. It cannot establish when Noonan took a sight or where the aircraft was.',fontsize=17,weight='bold')
F(.066,.055,'US National Archives, Itasca radio log    /    Sky’s calculation checked by Pink using PyEphem and WGS84    /    All times GMT',fontsize=13,color=SUB)
fig.savefig('sun.png',dpi=100)
