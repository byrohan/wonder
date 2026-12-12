"""Local map panels from public Phase 2 GeoTIFFs and derived geometry only."""
import numpy as np, pandas as pd,json,shapely as sh,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.lines import Line2D
from quality_control import project,inv,P,B
from visibility import R, D
from corridor import chart
from contacts import arc
from survey_arc import ga
from grid import open_all,local,take
from shiplegs import segments as trips
from pyproj import Transformer
navy='#102f3e';blue='#1761a8';teal='#00766a';rust='#b54424';gold='#f4b640'
def geo(name):
    return [(f['properties']['id'],sh.geometry.shape(f['geometry'])) for f in json.loads((R/name).read_text())['features']]
def graph():
    # Horizontal coordinate = along fitted NE direction relative to first trace endpoint.
    ref=np.array(project(94.646917,-33.530225))
    def proj(x,y):
        s,t=project(x,y);return (s-ref[0])/1000,(t-ref[1])/1000
    fig,ax=plt.subplots(figsize=(10.4,4.45))
    ax.set_facecolor('#f3f7f7')
    for poly in sh.get_parts(chart()):
        if poly.geom_type!='Polygon':continue
        ax.fill(*proj(*poly.exterior.xy),color='#c3d9e2',lw=0)
        for hole in poly.interiors:ax.fill(*proj(*hole.xy),color='#f3f7f7',lw=0)
    # Densify the actual GA WGS84 segments
    from grid import GEOD
    coords=ga()
    a=[]
    for p,q in zip(coords[:-1],coords[1:]):
        if min(p[1],q[1])> -31 or max(p[1],q[1])< -36 or p[0]<85:continue
        a.extend([p,*GEOD.npts(*p,*q,90),q])
    ax.plot(*proj(*np.array(a).T),color=blue,ls='--',lw=1.8,label='GA survey arc')
    ts=[v for v in trips() if v[0]=='ARMADA 86 05 P4'][0]
    _,time,xy,h,kn,ok=ts
    plotted=False
    for i in np.flatnonzero(ok):
        if time[i].strftime('%Y-%m-%d')!='2026-12-05':continue
        x,y=proj(*xy[i:i+2].T)
        ax.plot(x,y,color='#bb6d1d',lw=1.4,marker='o',ms=2.8,label='5 Dec 2026 surface track' if not plotted else None)
        plotted=True
    for j,(name,g) in enumerate(geo('query.geojson')):
        x,y=proj(*g.exterior.xy)
        lo,hi=min(x),max(x)
        ax.plot([lo,hi],[np.mean(y),np.mean(y)],lw=5,color=teal,solid_capstyle='butt')
        ax.text(((lo+hi)/2 if j else 10),1.28,[name+'   48 km',name+'   5 km',name+'   34 km'][j],ha='center',weight='bold',color=teal,fontsize=11)
    ax.text(72,9.15,'2018 coverage trace',color=navy,fontsize=9.5,ha='center',bbox=dict(facecolor='#c3d9e2',edgecolor='none',pad=2))
    ax.set(xlim=(-3,102),ylim=(-13,11),xlabel='Kilometres northeast from the southwest end of L1',ylabel='Across track (km)    •    NW positive')
    ax.spines[['right','top','left','bottom']].set_visible(False)
    ax.tick_params(length=0,labelsize=9,pad=6)
    ax.grid(alpha=.25,zorder=-5)
    ax.legend(loc='upper left',ncol=2,fontsize=9,frameon=True,framealpha=.96,edgecolor='none')
    fig.tight_layout(pad=.5)
    fig.savefig(R/'corridor.png',dpi=180)
    plt.close(fig)
def panels():
    ds=open_all()
    groups=dict(geo('patches.geojson'))
    sites=pd.read_csv(R/'patches.csv').set_index('id')
    fig,axes=plt.subplots(1,3,figsize=(10.7,4.04))
    for ax,name,layer,title in zip(axes,['T1','T1','T2'],['tow','auv','tow'],['T1   Deep tow','T1   Underwater vehicle','T2   Deep tow']):
        x,y=sites.loc[name,['lon','lat']]
        p=local(x,y)
        grid=np.arange(-3000,3001,5)
        u,v=p.transform(*np.meshgrid(grid,grid[::-1]),direction='INVERSE')
        w=take(ds[layer],u,v)
        ax.set_facecolor(navy)
        ax.imshow(np.ma.masked_equal(w,0),vmin=1,vmax=255,cmap='gray',extent=[-3,3,-3,3],interpolation='bilinear')
        for f in sh.get_parts(sh.transform(groups[name],p.transform,interleaved=False)):
            ax.plot(*(np.array(f.exterior.xy)*.001),color='#ec5821',lw=1.6)
        ax.set(xticks=[],yticks=[]);ax.set_title(title,loc='left',fontsize=12.5,color=navy,weight='bold')
        ax.plot([-2.63,-1.63],[-2.5,-2.5],lw=3,color=gold,solid_capstyle='butt')
        ax.text(-2.13,-2.32,'1 km',fontsize=9,ha='center',color='white',bbox=dict(facecolor=navy,edgecolor='none',pad=1))
        ax.spines[:].set_visible(False)
    fig.tight_layout(pad=.25)
    fig.savefig(R/'block18.png',dpi=167)
    plt.close(fig)
if __name__=='__main__':graph();panels()
