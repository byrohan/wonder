"""Map the conditional envelope in nauru_arrival.py."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Circle
from nauru_arrival import *

PAPER='#faf8ef'
TEAL='#006d70'
INK='#112f43'
RUST='#a8401c'
SUB='#405d69'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,'font.size':13})
fig=plt.figure(figsize=(16,9),facecolor=PAPER)
F=fig.text
F(.052,.924,'AMELIA EARHART    /    2 JULY 1937',fontsize=15,weight='bold',color=TEAL)
F(.948,.924,'WONDER    /    SHIP SIGHTING',ha='right',fontsize=15,weight='bold',color=TEAL)
F(.05,.823,'Could Earhart have seen the Nauru steamer on a direct route?',weight='bold',fontsize=27)
ax=fig.add_axes([.05,.115,.555,.655],facecolor=PAPER)
ax.set_aspect('equal')
ax.set_xlim(-191,150)
ax.set_ylim(-199,31)
ax.spines[:].set_visible(False)
ax.set_xticks([])
ax.set_yticks([])
w=11*(rise()-OBS)+3
ax.add_patch(Circle((0,0),w+12,facecolor='#cce6dc',edgecolor=TEAL,lw=1.7))
ax.add_patch(Circle((0,0),w,facecolor='#add7c9',edgecolor=TEAL,ls='--',lw=1.2))
def project(pt):
    d,az=inv(NAURU,pt)
    return np.array([d*sin(radians(az)),d*cos(radians(az))])
def mark(pt,label,dx,dy,color=INK,align='left'):
    x,y=project(pt)
    ax.scatter(x,y,c=color,s=85,edgecolors=PAPER,zorder=5)
    ax.text(x+dx,y+dy,label,ha=align,va='center',weight='bold',fontsize=12,color=color)
mark(NAURU,'Nauru',6,1)
anchor=(167.8,-10/3)
card=move(anchor,340,11*OBS)
ax.plot(*np.array([project(anchor),project(card)]).T,ls=':',c=SUB,lw=1.75)
mark(card,'Card projection',5,3)
mark(NAVY,'Navy estimate',-6,3,align='right')
mark(anchor,'00:00 GMT report',7,0)
dist,b=inv(START,HOWLAND)
route=np.array([project(move(START,b,x)) for x in np.linspace(270,720,200)])
ax.plot(*route.T,lw=3.5,color=INK)
ax.text(-177,-172,'Direct route to Howland',rotation=12.,weight='bold',va='bottom',color=INK)
q=project(move(START,b,crossing(NAURU)[0]))
t=q/np.linalg.norm(q)*(w+12)
ax.annotate('',q,t,arrowprops=dict(arrowstyle='<->',lw=2.4,color=RUST,shrinkA=0,shrinkB=0))
ax.text(q[0]-5,q[1]+13,'29 NM',weight='bold',ha='right',color=RUST)
ax.plot([-177,-127],[12,12],color=SUB,lw=2.3)
ax.plot([-177,-177],[10,14],color=SUB,lw=1.7)
ax.plot([-127,-127],[10,14],color=SUB,lw=1.7)
ax.text(-152,18,'50 NM',ha='center',color=SUB,fontsize=11)
ax.text(-151,-33,'Ship limit',ha='left',color=TEAL,weight='bold')
ax.annotate('',(-91,-27),(-105,-30),arrowprops=dict(arrowstyle='-',color=TEAL))
ax.text(114,-92,'12 NM\nviewing\nrange',ha='center',va='center',color=TEAL,weight='bold')
ax.annotate('',(78,-64),(103,-78),arrowprops=dict(arrowstyle='-',color=TEAL))
F(.62,.698,'Work backward from daybreak',fontsize=19,weight='bold')
F(.62,.627,'Suppose the ship reached within 3 nautical\nmiles of Nauru by sunrise. At up to 11 knots,\nit had to be within ~95 NM of Nauru at 10:30\nGMT, when the sighting was reported.',va='top',fontsize=16,linespacing=1.45)
F(.62,.411,'At least 29 NM from that route',fontsize=19,weight='bold',color=RUST)
F(.62,.344,'If Earhart was within 12 NM of that ship,\nshe had to be at least 29 NM from a direct\nroute from the reported Nukumanu position.\nSeeing farther would reduce this bound.',va='top',fontsize=16,linespacing=1.45)
F(.052,.055,'Sources    NOAA ICOADS folio 37914, Lexington Group report, Sydney telegram of 3 July. The ship’s identity and arrival time remain uncertain.',fontsize=13,color=SUB)
fig.savefig('nauru.png',dpi=100)
