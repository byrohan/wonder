"""Show conditional changes for every year and level, from wind_replay stdout."""
import re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

paper = '#fbf9f1'
ink = '#112f43'
teal = '#006d70'
rust = '#ab401a'
sub = '#405d69'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':ink,'font.size':14,
                     'xtick.color':sub,'ytick.color':sub})
fig = plt.figure(figsize=(16,9),facecolor=paper)
F = fig.text
F(.048,.931,'AMELIA EARHART     /     WHERE WOULD EACH FLIGHT CROSS THE HOWLAND LINE?',weight='bold',color=teal,fontsize=14)
F(.952,.931,'WONDER     /     2 JULY 1937',ha='right',weight='bold',color=teal,fontsize=14)
F(.046,.822,'The wind changes as the aircraft moves',weight='bold',fontsize=35)
F(.048,.744,'At one fixed point, the wind models tend to disagree in the same way for hours. Along the flight path, that link weakens.',fontsize=16)
F(.048,.657,'Weather sample',weight='bold',fontsize=14)
F(.254,.657,'●  Moving along either route',weight='bold',color=teal,fontsize=15)
F(.622,.657,'◆  Staying near the projected steamer',weight='bold',color=rust,fontsize=15)
ax = fig.add_axes([.238,.291,.69,.328],facecolor=paper)
ax.set_xlim(-22,62)
ax.set_ylim(-.5,5.5)
ax.spines[:].set_visible(False)
ax.set_xticks(range(-20,61,10))
ax.set_yticks([])
ax.tick_params(length=0,pad=8)
ax.grid(axis='x',color='#d4dfdb')
ax.axvline(0,color=ink,lw=1.6,alpha=.8)
data = {}
for case in ['station','combined']:
    for line in (Path('out/memory')/(case+'.log')).read_text().splitlines():
        m = re.match(r'(Station|Steamer|Ontario)-(\d+)-(\d+)-same lag 5 .*signed gap (\S+)',line)
        if m:
            name,year,level,gap = m.groups()
            data[name,int(year),int(level)] = float(gap)
for i,(year,level) in enumerate((a,b) for a in (1950,1980,2010) for b in (850,700)):
    y = 5-i
    F(.048,.291+.328*(y+.5)/6,str(year),va='center',weight='bold',fontsize=15)
    F(.108,.291+.328*(y+.5)/6,f'{level} hPa',va='center',color=sub,fontsize=14)
    a,b,c = [data[k,year,level] for k in ('Ontario','Steamer','Station')]
    ax.plot([(a+b)/2,c],[y,y],color='#c4cdcc',lw=2,zorder=2)
    ax.scatter([a,b],[y+.128,y-.128],color=teal,s=95,zorder=6,edgecolors=paper,lw=1.0)
    ax.scatter([c],[y],color=rust,s=115,marker='D',zorder=5,edgecolors=paper,lw=1.2)
F(.582,.198,'Median crossing difference in nautical miles    /    Nauru steamer minus USS Ontario, positive toward 337°',fontsize=13.5,ha='center',weight='bold')
F(.048,.11,'Every marker compares the same two ship scenarios. Only the way we estimate how long northward wind errors persist changes.',fontsize=14,color=sub)
F(.048,.060,'380,000 simulated flights, with June–August differences between NOAA 20CRv2 and NCEP/NCAR. The aircraft’s final position is unknown.',fontsize=14,color=sub)
fig.savefig('transfer.png',dpi=100)
