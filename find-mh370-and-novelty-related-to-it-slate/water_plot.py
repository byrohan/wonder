"""Plot programme outputs only. No original imagery."""
import os
os.environ.setdefault('MPLCONFIGDIR','data/mpl')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd
import numpy as np
from shapely import from_wkt,union_all
from drift import R

navy,blue,lime,orange,grey='#142E45','#1B7195','#138273','#B44816','#61707D'
def plot():
    plt.rcParams.update({'font.size':10,'text.color':navy,'axes.labelcolor':navy,'xtick.color':grey,'ytick.color':grey,
                         'axes.edgecolor':'#CED6D9','axes.spines.top':False,'axes.spines.right':False})
    f,(a,b)=plt.subplots(1,2,figsize=(13,5.5),gridspec_kw={'width_ratios':[1.26,1]})
    f.subplots_adjust(left=.064,right=.965,top=.76,bottom=.19,wspace=.27)
    f.text(.063,.91,'Can a nearby buoy rescue a satellite match?',size=20,weight='bold')
    f.text(.064,.842,'Moving a forecast by one buoy’s entire error can produce overlap. On other buoy pairs that adjustment usually makes the forecast worse.',size=10.5)
    tab=pd.read_csv(R/'pan_inventory.csv')
    s=union_all(from_wkt(tab[tab.date=='2014-04-01'].polygon))
    a.fill(*s.exterior.xy,color='#BEDADB',edgecolor=lime)
    a.text(95.84,-27.78,'1 Apr\nWorldView-2',ha='right',va='center',color=lime,weight='bold',fontsize=9)
    obs=pd.read_csv(R/'sightings.csv')
    p=obs[obs.day.between(21,22)]
    a.scatter(p.lon,p.lat,c=navy,s=33,zorder=6)
    for i,dx,dy in [(5846,.09,.08),(5847,.09,-.19),(5853,.08,-.04)]:
        v=p[p.photo==i].iloc[0]
        a.text(v.lon+dx,v.lat+dy,'5847 / 49' if i==5847 else ('5853 / 54' if i==5853 else str(i)),size=9)
    a.text(96.95,-29.74,'Four more frames lie east →',ha='right',color=grey,size=8)
    z=pd.read_csv(R/'drifters.csv',dtype={'id':str})
    t=z.query("t0==21.25 and t1==24.25 and id=='300234011279030' and depth==15 and add_pct==0")
    for row in t.itertuples():
        a.plot([row.start_lon,row.pred_lon],[row.start_lat,row.pred_lat],color=blue,ls=':',lw=1.4)
        a.scatter(row.pred_lon,row.pred_lat,marker='x',color=blue,s=50)
    a.annotate('',(row.end_lon,row.end_lat),(row.start_lon,row.start_lat),arrowprops=dict(color=orange,arrowstyle='-|>',lw=2))
    a.scatter(row.start_lon,row.start_lat,color=orange)
    a.text(94.09,-28.94,'Observed buoy',size=9,color=orange)
    a.text(94.02,-30.19,'Two buoy forecasts',color=blue,size=9)
    a.set(xlim=(93.95,97.15),ylim=(-30.3,-27.3),xlabel='Longitude (°E)',ylabel='Latitude (°N)')
    a.set_aspect(1/np.cos(np.radians(29)))
    a.grid(color='#E4EAED',linewidth=.65)
    a.set_axisbelow(True)
    a.set_title('29 March positions and 1 April pass',loc='left',weight='bold',size=12,pad=12)
    g=pd.read_csv(R/'transfer.csv')
    g=g[(g['sample']=='all')&(g.min_km!=120)]
    y=np.arange(len(g))
    b.barh(y-.18,g.raw_rms,height=.33,color=blue,label='Unadjusted')
    b.barh(y+.18,g.full_rms,height=.33,color=orange,label='Full correction')
    b.set_yticks(y,[f'{u}–{v}' for u,v in zip(g.min_km,g.max_km)])
    b.invert_yaxis()
    b.axhspan(1.55,2.45,color='#F5E5C8',zorder=-1)
    b.set(xlim=(0,78),xlabel='RMS endpoint error (km)',ylabel='Separation at start (km)')
    b.legend(loc='lower right',frameon=False,fontsize=9)
    b.text(59.5,2.23,'58.4',color=orange,size=10,weight='bold')
    b.text(43,1.88,'42.1',color=blue,size=10,weight='bold')
    b.set_title('Three-day drifter tests outside 2014',loc='left',weight='bold',size=12,pad=12)
    f.text(.064,.05,'NASA CMR  •  RNZAF photo log  •  NOAA GDP  •  Copernicus Marine GlobCurrent and GLORYS12.   Right panel uses GlobCurrent.   No debris identification.',color=grey,size=9)
    f.savefig(R/'water.png',dpi=155,facecolor='white')
if __name__=='__main__':plot()
