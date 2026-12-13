"""Shared conditional intervals from the 950,000-path replication."""
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
import numpy as np
from memory_test import POS,describe

paper = '#fbf9f1'
ink = '#112f43'
teal = '#006d70'
rust = '#ab401a'
sub = '#405d69'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':ink,'font.size':14,
                     'xtick.color':sub,'ytick.color':sub})
fig = plt.figure(figsize=(16,9),facecolor=paper)
F = fig.text
F(.048,.928,'AMELIA EARHART     /     FLIGHT SIMULATIONS',weight='bold',color=teal,fontsize=15)
F(.952,.928,'WONDER     /     2 JULY 1937',ha='right',weight='bold',color=teal,fontsize=15)
F(.046,.823,'How much does the ship narrow the search?',weight='bold',fontsize=34)
F(.048,.754,'The median crossings are 64 nautical miles apart if wind errors persist. With faster decay, the gap shrinks to 1.2 NM.',fontsize=16)
F(.048,.655,'Wind error after 10:30 GMT',weight='bold',fontsize=15)
F(.325,.655,'●  USS Ontario',weight='bold',color=teal,fontsize=15)
F(.495,.655,'●  Nauru steamer',weight='bold',color=rust,fontsize=15)
F(.95,.655,'Median gap',weight='bold',ha='right',fontsize=15)
ax = fig.add_axes([.292,.286,.532,.322],facecolor=paper)
ax.set_xlim(-30,105)
ax.set_ylim(-.52,2.52)
ax.spines[:].set_visible(False)
ax.set_xticks(np.arange(-20,101,20),['−20','Howland','20','40','60','80','100'])
ax.set_yticks([])
ax.tick_params(length=0,pad=8)
ax.grid(axis='x',color='#d4dfdb')
ax.axvline(0,color=ink,lw=1.6,alpha=.8)
with np.load(POS/'updated-60-73409-50000-0.1-1.npz') as z:
    for i,(key,name) in enumerate([('same','Unchanged'),('slow','6-hour decay'),('fast','2-hour decay')]):
        vals,order = describe(z[key],z['seen'],5)
        y = 2-i
        fy = .286+.322*(y+.52)/3.04
        F(.048,fy,name,weight='bold',fontsize=17,va='center')
        for k,c in enumerate([teal,rust]):
            a,b,d = vals[k][0]
            v = y+.125-.25*k
            ax.plot([a,d],[v,v],color=c,lw=6,alpha=.6,solid_capstyle='round')
            ax.scatter([b],[v],color=c,s=182,marker='o',edgecolors=paper,lw=1.6,zorder=8)
        gap = abs(vals[1][0][1]-vals[0][0][1])
        F(.95,fy,f'{gap:.1f} NM',weight='bold',fontsize=18,ha='right',va='center')
F(.558,.192,'Distance along the line from Howland in nautical miles    /    Positive toward 337°',fontsize=14,ha='center',weight='bold')
F(.048,.103,'Dots show medians. Bars span the middle 90% of matching flights. Each case uses the same 950,000 simulated paths up to 10:30.',fontsize=13.5,color=sub)
F(.048,.057,'Assumes a 60 NM aim south of Nauru, 0–5 minute sighting delay and 18:42–19:18 line crossing. The aircraft’s final location is unknown.',fontsize=13.5,color=sub)
fig.savefig('memory.png',dpi=100)
