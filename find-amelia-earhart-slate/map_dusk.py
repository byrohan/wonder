"""Render Itasca's afternoon pass and the two nearby priority cells."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from matplotlib.patches import Polygon
from dusk import *

def plot():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':'#173143',
                         'axes.labelcolor':'#42596b','xtick.color':'#42596b','ytick.color':'#42596b'})
    fig,ax=plt.subplots(figsize=(10,9))
    fig.subplots_adjust(left=.11,bottom=.15,top=.84,right=.96)
    fig.text(.08,.935,'Itasca neared both northern tiles after dark',fontsize=21,weight='bold')
    fig.text(.08,.89,'July 3, 1937, ship time   •   7 nautical miles around the reconstructed track   •   No debris drift',fontsize=11.5)
    ax.set_aspect('equal')
    ax.set_facecolor('#f3f8fa')
    for s in ax.spines.values():s.set_color('#bfd1d7')
    ax.set_xlim(-70,18)
    ax.set_ylim(44,113)
    ax.set_xlabel('Nautical miles east of Howland',labelpad=8)
    ax.set_ylabel('Nautical miles north of Howland',labelpad=8)
    ax.xaxis.set_major_locator(MultipleLocator(10))
    ax.grid(True,color='#dce8ea',lw=.7)
    ax.set_axisbelow(True)
    p=ship('ITASCA')
    def xyz(u):return tracks.interp(p[:,:3],u)
    def mark(t,txt,offs,align='left'):
        pos=xyz(t)
        ax.plot(*pos,'o',color='white',mec='#143c50',ms=5,zorder=8)
        ax.annotate(txt,pos,xytext=offs,textcoords='offset points',weight='bold',ha=align,va='center',zorder=9,
                    arrowprops=dict(arrowstyle='-',color='#4f697a',shrinkA=4,shrinkB=4))
    times=[START]+[brentq(lambda u:sky(event(p,u),u)-level,START,START+5) for level in [-.833,-6,-18]]+[START+6.5]
    colors=['#e9a837','#db7843','#7859a9','#1f4565']
    for a,b,c in zip(times,times[1:],colors):
        z=legs(p,a,b,False).reshape(-1,3)
        cut=LineString(z[:,1:]).buffer(7,quad_segs=64)
        ax.add_patch(Polygon(np.array(cut.exterior.coords),facecolor=c,edgecolor='none',alpha=.19,zorder=2))
        ax.plot(*z[:,1:].T,lw=3.2,color=c,zorder=4)
    for k,g in list(boxes().items())[:2]:
        xy=np.array(g.exterior.coords)
        ax.add_patch(Polygon(xy,facecolor='#fdfdfd',edgecolor='none',zorder=1))
        ax.plot(*xy.T,color='#006354',lw=2.3,zorder=5)
        ax.text(*np.array(g.centroid.coords[0])+[1.0,-3.4 if k=='A' else 0],k,ha='center',va='center',color='#005b51',
                weight='bold',fontsize=19,zorder=10)
    mark(START+2,'18:00',(-24,36),'right')
    mark(times[1],'18:29   Sunset', (48,17))
    mark(times[2],'18:52   End of civil twilight',(48,-4))
    mark(times[3],'19:45   Full darkness',(42,-30))
    mark(START+4,'20:00   Logged fix',(-24,46),'right')
    mark(START+4+39/60,'20:39   Near B',(-33,54),'right')
    ax.text(-15,56,'At sunset, the nearest edges were\n31 NM away for A and 43 for B.',fontsize=11.2,ha='center',color='#244358',
            bbox=dict(facecolor='white',edgecolor='#bbd3d4',pad=9))
    fig.text(.08,.045,'Sources  •  USCG Itasca deck log, pp. 10–11  ·  Jacobson navigation table  ·  Wonder R257–258\nThe shaded corridor shows proximity only. Times are rounded. Full darkness uses a solar altitude of −18°.',fontsize=9,color='#4b626e')
    fig.savefig('dusk.png',dpi=165)
    plt.close(fig)

if __name__=='__main__':
    plot()
