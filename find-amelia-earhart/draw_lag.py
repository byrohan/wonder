"""Comparison of two reporting-delay scenarios with an independent seed."""
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import MaxNLocator
from lag_test import lag,OUT,np

PAPER='#faf8ef'
TEAL='#006d70'
INK='#112f43'
RUST='#a8401c'
SUB='#405d69'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,'font.size':13,
                    'xtick.color':SUB,'ytick.color':SUB})
fig=plt.figure(figsize=(16,9),facecolor=PAPER)
F=fig.text
F(.052,.925,'AMELIA EARHART    /    SHIP REPORTED AT 10:30 GMT',fontsize=15,weight='bold',color=TEAL)
F(.948,.925,'WONDER    /    2 JULY 1937',fontsize=15,weight='bold',color=TEAL,ha='right')
F(.05,.812,'A few minutes can change which ship fits the report',weight='bold',fontsize=31)
F(.052,.732,'Suppose Earhart flew at steady airspeed and saw a ship ahead. How long before her radio call did she see it?',fontsize=18)
F(.052,.657,'Matching simulations per million, weighted by time in view',fontsize=16,weight='bold',color=SUB)
for i,aim in enumerate([90,60]):
    q=lag(np.load(OUT/f'lag-{aim}-50000-0.npy'))*1.e6/950000
    ax=fig.add_axes([.085+.48*i,.29,.38,.265],facecolor=PAPER)
    ax.spines[:].set_visible(False)
    ax.set_title(f'Aim {aim} nautical miles south of Nauru',weight='bold',color=INK,pad=15,fontsize=16)
    ax.grid(axis='y',color='#d7ded8',zorder=-4)
    ax.set_xticks([1,5,10,15],labels=['1','5','10','15 min'])
    ax.set_ylim((0,500) if i==0 else (0,1600))
    ax.set_yticks(np.arange(0,501,100) if i==0 else np.arange(0,1601,400))
    ax.tick_params(length=0,pad=8)
    ax.set_xlim(.8,15.4)
    for j,(c,label) in enumerate([(TEAL,'USS Ontario'),(RUST,'Nauru steamer')]):
        ax.plot(np.arange(1,16),q[j],c=c,lw=4.0,solid_capstyle='round')
        ax.scatter([5,10],q[j,[4,9]],c=c,edgecolors=PAPER,lw=1.4,s=120,zorder=5)
    if i==0:
        ax.text(1.1,120,'Nauru steamer',color=RUST,weight='bold')
        ax.text(8.4,329,'USS Ontario',color=TEAL,weight='bold')
    else:
        ax.text(1.1,900,'Nauru steamer',color=RUST,weight='bold')
        ax.text(1.1,210,'USS Ontario',color=TEAL,weight='bold')
F(.5,.195,'Maximum delay from sighting to call, with all delays from zero to that maximum equally likely',ha='center',fontsize=15,weight='bold')
F(.052,.106,'Assumptions include a 12 NM viewing range, a ship within 45° of the nose and reaching the Howland line between 18:42 and 19:18 GMT.',fontsize=14,color=SUB)
F(.052,.057,'The plots use different vertical scales. Each uses 950,000 simulated flights. The actual delay, route, speed and ship remain unknown.',fontsize=14,color=SUB)
fig.savefig('timing.png',dpi=100)
