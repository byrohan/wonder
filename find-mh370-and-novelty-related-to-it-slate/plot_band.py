"""An original plot of derived positions and the paired control scores."""
import os
os.environ.setdefault('MPLCONFIGDIR','data/mpl')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from transect import *
from water_plot import navy,grey,lime,orange,blue


def graph():
    p=CAMERA().loc['pooled'].to_numpy()
    scale=p[2]
    z=screen()
    low,high,a,width,*_=fitband(z,80)
    obs=records().query('21 < day < 22')
    q=sample_uv(obs[['lon','lat']].to_numpy(),p)
    shift=pd.read_csv(R/'translations.csv')
    f=plt.figure(figsize=(11.5,7.6))
    plt.rcParams.update({'font.size':10,'text.color':navy,'axes.labelcolor':navy,'xtick.color':grey,'ytick.color':grey,
                         'axes.edgecolor':'#CED6D9','axes.spines.top':False,'axes.spines.right':False})
    f.text(.08,.94,'How unusual is the fit to two reported groups?',size=20,weight='bold')
    f.text(.08,.897,'29 March 2014    /    RNZAF photo positions registered to a search marking in CSIRO Part IV',color=grey,size=11)
    ax=f.add_axes([.09,.568,.86,.26])
    # Cross-axis increases toward the south. Chart rotated to align this band.
    d=lambda x:(x+27)*scale
    e=lambda y:(y+71)*scale
    ax.contourf(d(U),e(V),a.astype(int),levels=[.5,1.5],colors=['#DAEEEB'])
    ax.contour(d(U),e(V),a.astype(int),levels=[.5],colors=[lime],linewidths=.85)
    x=np.linspace(-20,117,200)
    for k in range(3):
        ax.plot(d(x),e(low(x)-(k+.5)*width/3),color=lime,ls='--',lw=.85)
    ax.scatter(d(q[:,0]),e(q[:,1]),s=40,c=navy,zorder=6,edgecolors='white',linewidths=.7)
    for key,txt,dx,dy in [(5832,'#5832',-22,-41),(5853,'#5853',-27,-35),(5847,'#5847 / 49',-25,-33),(5846,'#5846',-20,-33)]:
        xx,yy=q[obs.photo.to_numpy()==key][0]
        col=orange if key in [5832,5853] else navy
        if col==orange:
            ax.scatter(d(xx),e(yy),s=68,c=col,zorder=7,edgecolors='white',linewidths=.9)
        ax.annotate(txt,xy=(d(xx),e(yy)),xytext=(d(xx)+dx,e(yy)+dy),color=col,weight='bold',
              arrowprops={'arrowstyle':'-','color':col,'lw':.85,'shrinkB':6},zorder=8)
    ax.set(xlim=(-12,414),ylim=(94,-10),xlabel='Distance along the rotated chart (km)',ylabel='Across (km)')
    ax.set_title('All nine located frames fall in the southern third',loc='left',weight='bold',size=12,pad=9)
    b=f.add_axes([.09,.157,.86,.237])
    for dep,col,title in [(0,blue,'Near surface'),(15,orange,'Near 15 m')]:
        s=shift[shift.depth==dep]
        b.plot(s.translation_km,s.best_km,c=col,alpha=.27,lw=1.4)
        valid=s[s.translation_km.between(-25,90)]
        b.plot(valid.translation_km,valid.best_km,c=col,lw=2.,marker='o',ms=3,label=title)
        b.scatter(0,s[s.translation_km==0].best_km,c=col,edgecolors='white',s=68,zorder=8)
    b.set(xlim=(-120,120),ylim=(10,78),xlabel='Shift of both targets along their geodesic (km, positive to the southwest)',ylabel='Worst miss (km)')
    b.axvspan(-25,90,alpha=.55,color='#DAEEEB',zorder=-1)
    b.axvline(0,ls='--',color=navy,lw=.9)
    b.text(-3,69,'Reported pair',ha='right',size=10)
    b.set_xticks(np.arange(-120,121,20))
    b.legend(loc='upper left',ncols=2,frameon=False)
    b.set_title('11 of 23 in-band controls fit better at depth, 13 of 23 near the surface',loc='left',weight='bold',size=12,pad=9)
    f.text(.09,.048,'Dashes show inferred centres of chart strokes. Shading below marks the nominal control range. Each curve requires one fit to both current products.',size=9,color=grey)
    f.text(.09,.02,'Approximate search markings only. Neither the aircraft’s exact path nor the objects’ identities are established.',size=9,color=grey)
    f.savefig(R/'band.png',dpi=140)


if __name__=='__main__':graph()
