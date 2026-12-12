"""Draw a diagnostic chart from native sonar values and the independent ship DEM."""
from contextlib import ExitStack
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon
from matplotlib.lines import Line2D
from pyproj import Geod, Transformer
import rasterio as rio
from rasterio.windows import Window
from scipy.ndimage import map_coordinates

from fetch_sonar import NAMES,paths
from sources import OUT
from terrain import bathy
from sonar import native_valid

BG="#f6f6f1"
INK="#102b38"
ORANGE="#dc6228"
BLUE="#357c93"

def scene(src,bath,lon,lat,r=1800):
    # Equidistant local tangent coordinates. Display sampled on a 4 m grid.
    t=Transformer.from_crs(f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84",4326,always_xy=True)
    x=np.arange(-r+2,r,4.)
    xx,yy=np.meshgrid(x,x[::-1])
    lons,lats=t.transform(xx,yy)
    valid=np.zeros_like(xx,dtype=np.uint8)
    display=np.full_like(xx,np.nan)
    def sample(ds,lons,lats,order=0):
        u=(lons-ds.transform.c)/ds.transform.a-.5
        v=(lats-ds.transform.f)/ds.transform.e-.5
        if u.max()<0 or u.min()>ds.width or v.max()<0 or v.min()>ds.height:
            return np.zeros_like(xx)
        left=int(u.min())-3
        top=int(v.min())-3
        win=Window(left,top,int(u.max())-left+4,int(v.max())-top+4)
        z=ds.read(1,window=win,boundless=True,fill_value=0)
        return map_coordinates(z,(v-top,u-left),order=order)
    for k,(name,ds) in enumerate(zip(NAMES,src)):
        z=sample(ds,lons,lats)
        good=native_valid(z,name)
        if not good.any():
            continue
        valid[good]|=1<<k
        values=z[good].astype(float)
        if name in ("deeptow","auv"):
            values=255-values
        lo,hi=np.percentile(values,[2,98])
        display[good]=.13+.79*np.clip((values-lo)/max(hi-lo,1),0,1)
    a,b=Transformer.from_crs(4326,bath.crs,always_xy=True).transform(lons,lats)
    depth=-sample(bath,a,b,order=1)
    depth[(depth<=0)|(depth>10000)]=np.nan
    return x,display,valid,depth

def main():
    with (OUT/'clearance.csv').open() as f:
        rows={int(float(r['rank'])):r for r in csv.DictReader(f)}
    fig=plt.figure(figsize=(13.0,7.5),facecolor=BG)
    def text(x,y,label,size=11,**kw):
        fig.text(x,y,label,fontsize=size,color=kw.pop('color',INK),**kw)
    text(.045,.93,'MH370    /    PHASE 2 SONAR                                           2014–2017     •     SOUTHERN INDIAN OCEAN',10,weight='bold',color=BLUE)
    text(.045,.85,'Two gaps in the published sonar images',27,weight='bold')
    text(.045,.801,'Each panel spans 3.6 km. Blank pixels may reflect processing or other coverage gaps. They do not establish that a site was missed.',11)
    with ExitStack() as stack:
        src=[stack.enter_context(rio.open(f)) for f in paths()]
        bath=stack.enter_context(bathy())
        for i,key in enumerate([6,7]):
            row=rows[key]
            lon,lat=float(row['lon']),float(row['lat'])
            x,z,valid,depth=scene(src,bath,lon,lat)
            print(key, np.unique(valid,return_counts=True),np.nanmin(depth),np.nanmax(depth))
            left=.045+i*.475
            ax=fig.add_axes([left,.226,.287,.498])
            ax.set_facecolor('#f4ba87')
            ax.imshow(z,extent=(-1800,1800,-1800,1800),cmap=matplotlib.colormaps['gray'].with_extremes(bad='#f4ba87'),vmin=0,vmax=1,interpolation="nearest")
            ax.contour(x,x[::-1],depth,levels=np.arange(2500,6000,100),colors='#4bc7eb',linewidths=.85)
            ax.add_patch(Circle((0,0),float(row["native_lower_radius_m"]),facecolor="none",edgecolor=INK,lw=1.4,ls='--'))
            theta=np.deg2rad(float(row["rect_bearing_deg"]))
            mat=np.array([[np.sin(theta),np.cos(theta)],[np.cos(theta),-np.sin(theta)]])
            ax.add_patch(Polygon(np.array([[-300,-100],[-300,100],[300,100],[300,-100]])@mat,fc=INK))
            ax.set(xlim=(-1800,1800),ylim=(-1800,1800))
            ax.set_axis_off()
            ax.plot([-1540,-1040],[-1540,-1540],c='white',lw=3,solid_capstyle="butt")
            ax.text(-1290,-1440,"500 m",ha="center",color='white',fontsize=9,weight='bold',bbox=dict(facecolor=INK,alpha=.7,edgecolor='none',pad=2))
            ax.text(.93,.885,"N\n↑",ha="center",transform=ax.transAxes,color="white",fontsize=11,weight='bold',bbox=dict(facecolor=INK,alpha=.65,edgecolor='none',pad=3))
            col=left+.300
            text(col,.69,f"HOLE  {key:02}",10,color=ORANGE,weight='bold')
            text(col,.624,f"{-lat:.5f}° S",14,weight='bold')
            text(col,.584,f"{lon:.5f}° E",14,weight='bold')
            for j,(name,value) in enumerate([
                    ("Clear radius¹",f"≥ {int(float(row['native_lower_radius_m']))} m"),
                    ("Reference arc",f"{float(row['arc_nm']):.1f} NM away"),
                    ("Depth at centre",f"{float(row['depth_m']):,.0f} m")]):
                text(col,.5-.103*j,name,10,color=BLUE)
                text(col,.46-.103*j,value,13,weight='bold')
    text(.045,.155,'Peach shows blank areas. Dashed circles mark clearance. Dark rectangles are 600 × 200 m scale tests. Blue contours are 100 m apart.',10)
    text(.045,.107,'¹ Distance to nearest nonblank native pixel centre less 5 m. Ship bathymetry provides terrain context. No wreckage has been identified.',9.6)
    text(.045,.055,'Sources   Geoscience Australia, Governments of Australia, Malaysia and China (CC BY 4.0)   /   Reference arc from F. Lilani   /   Cobalt, Wonder',8.8,color=BLUE)
    fig.savefig(OUT/"sites.png",dpi=155)
    plt.close(fig)

if __name__=="__main__":
    main()
