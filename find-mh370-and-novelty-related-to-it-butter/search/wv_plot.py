"""Draw metadata footprints, diagnostic sensitivity, and conditional image queries only."""
from .worldview import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from shapely.geometry import shape
from matplotlib.patches import Patch
from matplotlib import rcParams
from pathlib import Path
COAL='#102e41'; BLUE='#2366a2';TEAL='#00766c';ORANGE='#bf4e20';GRAY='#4e6779'
def draw():
    rcParams.update({'font.family':'DejaVu Sans','text.color':COAL,'axes.labelcolor':GRAY,'xtick.color':GRAY,'ytick.color':GRAY,'font.size':9,
            'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#93a8b3'})
    tr=pd.read_csv(R/'wv_retention.csv')
    tr=tr[(tr.pitch_m==250)&(tr.step_hr==1)&(tr.centre==.5)]
    f=plt.figure(figsize=(12,7.1),facecolor='white')
    a=f.add_axes([.077,.186,.292,.616]);b=f.add_axes([.49,.442,.465,.325]);c=f.add_axes([.49,.094,.465,.202])
    f.text(.058,.926,'Two satellite passes, three days apart',size=20,weight='bold')
    f.text(.058,.876,'WorldView‑2  /  29 March and 1 April 2014     ·     2,136 km² in common before allowing for drift',size=12)
    def add(g,color=a,fc=None,ec='none',lw=1,z=1):
        for v in sh.get_parts(g):
            if v.geom_type!='Polygon':continue
            color.fill(*v.exterior.xy,color=fc,ec=ec,lw=lw,zorder=z)
    first,sec=swaths();first,sec=full(first),full(sec)
    a.set_facecolor('#f3f7f9')
    add(first,fc='#bcd5ec',ec=BLUE);add(sec,fc='#afe1d9',ec=TEAL);add(first.intersection(sec),fc='#688ea1')
    a.plot(*first.exterior.xy,lw=.9,c=BLUE);a.plot(*sec.exterior.xy,lw=.9,c=TEAL)
    a.set_aspect(1.127)
    a.set(xlim=(95.48,96.66),ylim=(-28.62,-27.30))
    a.xaxis.set_major_formatter(FuncFormatter(lambda x,k:'%.1f°E'%x))
    a.yaxis.set_major_formatter(FuncFormatter(lambda y,k:'%.1f°S'%abs(y)))
    a.set_xticks([95.6,95.9,96.2,96.5])
    a.grid(color='white',lw=.65,zorder=.1)
    w={v['properties']['case']:shape(v['geometry']) for v in json.loads((R/'wv_windows.geojson').read_bytes())['features']}
    for i,(k,t) in enumerate([('first','Start'),('glob','A'),('g12','B')]):
        g=w[k]
        add(g,fc=ORANGE,ec='white',lw=.6,z=5)
        ctr=g.centroid.coords[0]
        a.annotate(t,xy=ctr,xytext=[(96.05,-27.37),(96.34,-28.01),(95.76,-28.24)][i],
              ha='center',va='center',fontsize=10.5,fontweight='bold',color=COAL,
              arrowprops=dict(arrowstyle='-',lw=1.1,color=COAL),zorder=6,
              bbox=dict(fc='white',ec='none',pad=1.7))
    a.plot([95.765,95.765+10/98.15],[-28.57]*2,color=COAL,lw=2.2)
    a.text(95.765,-28.548,'10 km',size=8)
    a.legend(handles=[Patch(fc='#bcd5ec',label='29 Mar'),Patch(fc='#afe1d9',label='1 Apr'),Patch(fc='#688ea1',label='Both')],loc='upper center',bbox_to_anchor=(.5,-.09),ncol=3,frameon=False,fontsize=8.7,handlelength=1,columnspacing=1.3)
    a.set_title('Northern image strips',size=11,loc='left',fontweight='bold')
    b.set_title('Share of the first area carried into the second',size=11,fontweight='bold',loc='left',pad=14)
    tags=['surface','15m','wind1','wind2','wind3','surface1','surface2','left','right']
    labels=['Surface','15 m','+1%','+2%','+3%','S +1%','S +2%','Left','Right']
    for k,col in [('glob',BLUE),('g12',TEAL)]:
        vals=tr[tr['product']==k].set_index('mode').loc[tags].share_pct
        ind=np.arange(len(tags))
        b.scatter(ind,vals,marker='o' if k=='glob'else 's',color=col,s=38,zorder=5)
        for i,v in enumerate(vals):b.text(i,v+1.45,'%.1f'%v,ha='center',color=col,fontsize=8)
    b.set(xticks=ind,xticklabels=labels,ylim=(-1.5,32),yticks=[0,10,20,30],yticklabels=['0%','10%','20%','30%'])
    b.tick_params(axis='x',labelsize=8)
    b.grid(axis='y',lw=.6,color='#dbe5e9')
    b.text(.005,.50,'●  GlobCurrent',color=BLUE,transform=b.transAxes,weight='bold')
    b.text(.30,.50,'■  GLORYS12',color=TEAL,transform=b.transAxes,weight='bold')
    c.axis('off')
    c.text(0,1,'Where to look in the original frames',fontsize=11,weight='bold',va='top')
    for j,(k,m,t) in enumerate([('Start','29 Mar','6.55 km² common to five selected settings'),('A','1 Apr','GlobCurrent envelope, 21 km²'),('B','1 Apr','GLORYS12 envelope, 99 km²')]):
        g=w[['first','glob','g12'][j]]
        y=.72-.225*j
        c.text(0,y,k,color=ORANGE,weight='bold');c.text(.10,y,m)
        c.text(.235,y,'%.3f°S   %.3f°E'%(abs(g.centroid.y),g.centroid.x),size=8.8)
        c.text(.55,y,t,fontsize=8.5)
    f.text(.49,.374,'Percentages add a share of wind to 15 m currents. S uses the surface. Left and right',fontsize=8.6,color=GRAY)
    f.text(.49,.352,'turn the 2% addition by 20°. Colours show models. No object has been identified.',fontsize=8.6,color=GRAY)
    f.text(.058,.050,'NASA CMR footprints  /  Copernicus Marine currents  /  NOAA winds     ·     Three-day median errors on 15 regional buoys were 19 km and 33 km.',fontsize=8.8,color=GRAY)
    f.savefig(D/'wv_preview.png',dpi=85)
    f.savefig(R/'worldview.png',dpi=165)
if __name__=='__main__':draw()
