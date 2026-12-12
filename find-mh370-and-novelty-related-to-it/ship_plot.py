"""Compare two equal-area 2025–26 AIS proxies and show the 2018 map check."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.path import Path
from matplotlib.patches import PathPatch
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import shapely as sh
from ship_tracks import (in_region,geoms,ring,scheduled,CENTERS)
from geo import inv
from progress_maps import (PROJ,BACK,fit,tint,polygons)
from sources import OUT,features

BG='#fcfbf7'
TEXT='#213f53'
BLUE='#1f5f8b'
ORANGE='#c25024'
GREEN='#118071'
MUTED='#51656d'

def draw(ax,g,back,fill):
    for sub in sh.get_parts(sh.orient_polygons(g)):
        if sub.geom_type!='Polygon':
            continue
        paths=[]
        for r in [sub.exterior,*sub.interiors]:
            coords=np.array(r.coords)
            xy=np.column_stack(back.transform(*coords.T))
            paths.append(Path(xy,closed=True))
        ax.add_patch(PathPatch(Path.make_compound_path(*paths),facecolor=fill,
                               linewidth=0,edgecolor='none',zorder=3))

def setup(ax,bounds,star=True):
    x,y=zip(*features('arc7')[0]['geometry']['coordinates'])
    ax.plot(x,y,dashes=[4,4],lw=.85,c=MUTED,zorder=2)
    if star:
        ax.scatter(*CENTERS['north'],marker='o',s=44,facecolor=BG,edgecolor=TEXT,linewidth=1.6,zorder=8)
        ax.annotate('R4 north',CENTERS['north'],xytext=(-8,-3),textcoords='offset points',
                    fontsize=9,ha='right',weight='bold',color=TEXT,zorder=10,
                    bbox=dict(boxstyle='round,pad=.18',facecolor=BG,edgecolor='none',alpha=.96))
    x0,x1,y0,y1=bounds
    ax.set_aspect(1/np.cos(np.deg2rad(35)))
    ax.set_xticks(np.arange(np.ceil(x0),x1),[f'{v:.0f}°E' for v in np.arange(np.ceil(x0),x1)])
    ax.set_yticks(np.arange(np.ceil(y0),y1),[f'{-v:.0f}°S' for v in np.arange(np.ceil(y0),y1)])
    ax.set_xlim(x0,x1)
    ax.set_ylim(y0,y1)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=5,labelcolor=MUTED,labelsize=9)
    ax.set_facecolor('#f1f3ef')
    ax.grid(color='#dee5e3',lw=.7,zorder=1)

def calibration():
    d=in_region('2025-26')
    d=d[d.sph<5]
    fits=pd.read_csv(OUT/'ship_fit.csv').query('speed==5').iloc[0]
    full=ring(geoms(d),fits.all_width_km)
    proper=ring(geoms(d[scheduled(d.mid,0)]),fits.scheduled_width_km)
    fig=plt.figure(figsize=(11.5,6.8),facecolor=BG)
    ax=fig.add_axes([.069,.174,.473,.64])
    setup(ax,(91.8,95.4,-36.8,-33.55))
    draw(ax,full.difference(proper),inv,ORANGE)
    draw(ax,proper.difference(full),inv,GREEN)
    draw(ax,proper.intersection(full),inv,BLUE)
    fig.text(.047,.911,'Same area, different parts of the ocean',size=21,color=TEXT,weight='bold')
    fig.text(.047,.858,'Two ship-track estimates each cover 7,571 km². They share just 4,234 km².',size=12,color=MUTED)
    marks=[Patch(facecolor=BLUE,label='In both estimates'),
           Patch(facecolor=ORANGE,label='All dates only'),
           Patch(facecolor=GREEN,label='Contract dates only'),
           Line2D([],[],color=MUTED,dashes=[4,4],label='Seventh arc')]
    fig.legend(handles=marks,ncol=2,loc='upper left',frameon=False,bbox_to_anchor=(.547,.808),
               fontsize=10,handlelength=1.6,labelcolor=TEXT,columnspacing=1.7)
    for y,h,b in [(.616,'All dates','876 slow hours  ·  2.43 km buffer'),
                  (.495,'Published contract dates','518 slow hours  ·  4.81 km buffer'),
                  (.365,'Why the dates matter','Malaysia reported the area surveyed under\nthe agreement. Earlier activity also appears\nin the ship tracks. Adding it changes which\nplaces fall inside an equal-area estimate.')]:
        fig.text(.557,y,h,weight='bold',size=12.3,color=TEXT)
        fig.text(.557,y-.020,b,va='top',linespacing=1.45,size=10.5,color=MUTED)
    fig.text(.047,.059,'Ship positions are a proxy. Neither map establishes where underwater vehicles collected sonar. Times classified in UTC.\nMH370-CAPTION AIS via F. Lilani’s open search map · Malaysia Ministry of Transport, 8 March 2026 · Calculations by Cobalt',
             size=9,color=MUTED,linespacing=1.5)
    fig.savefig(OUT/'ship_fit.png',dpi=165)
    plt.close(fig)

def historical():
    d=in_region('2018')
    d=d[(d.sph<5)&(d.mid>='2018-01-22')&(d.mid<'2018-05-28')]
    model,_=fit(18)
    shade=polygons(tint(18,35),model)
    proximity=ring(geoms(d,PROJ),2.5)
    fig=plt.figure(figsize=(11.5,6.75),facecolor=BG)
    ax=fig.add_axes([.045,.175,.476,.645])
    setup(ax,(90.85,96.5,-36.85,-31.7))
    draw(ax,shade,BACK,'#9dcac5')
    draw(ax,proximity,BACK,BLUE)
    fig.text(.047,.91,'How well do slow ship tracks match the 2018 chart?',weight='bold',size=19.4,color=TEXT)
    fig.text(.047,.86,'Site 1  /  Malaysia’s 29 May 2018 update and hourly positions of Seabed Constructor',size=11,color=MUTED)
    marks=[Patch(facecolor='#9dcac5',label='Reconstructed progress shading'),
           Patch(facecolor=BLUE,label='2.5 km around slow ship segments'),
           Line2D([],[],color=MUTED,dashes=[4,4],label='Seventh arc')]
    fig.legend(handles=marks,frameon=False,bbox_to_anchor=(.52,.808),loc='upper left',labelcolor=TEXT,fontsize=10)
    bx=fig.add_axes([.532,.37,.402,.23],facecolor=BG)
    s=pd.read_csv(OUT/'ship_reference.csv').query('update==18 and speed_kn==5 and threshold==35').iloc[0]
    radii=[2.5,5,10,15,20,25,30]
    x=np.arange(len(radii))
    vals=np.array([s['within_'+str(r)+'km'] for r in radii])*100
    bx.bar(x,vals,color=[ORANGE]+[GREEN]*6,width=.70)
    for a,b in zip(x,vals):
        bx.text(a,b+3,f'{b:.1f}%',size=8.6,ha='center',color=TEXT)
    bx.spines[:].set_visible(False)
    bx.set_xticks(x,[str(r) for r in radii])
    bx.set_ylim(0,116)
    bx.set_yticks([])
    bx.tick_params(length=0,labelcolor=MUTED)
    bx.set_xlabel('Buffer radius (km)',size=10,color=MUTED)
    bx.set_title('Share of shaded pixels within each buffer',loc='left',size=11,color=TEXT,weight='bold')
    fig.text(.532,.244,'A ship can support underwater vehicles at a distance.\nThe track also has a 79-hour gap. The published chart\nis approximate and may omit internal survey gaps.',
             size=10.3,color=MUTED,va='top',linespacing=1.45)
    fig.text(.047,.055,'Derived from Malaysia’s Operational Search Update 18, Diagram 2, and MH370-CAPTION via F. Lilani’s open search map.\nShip segments below 5 knots. AIS does not identify underwater vehicle tracks. Calculations by Cobalt.',
             size=9,color=MUTED,linespacing=1.46)
    fig.savefig(OUT/'ship_reference.png',dpi=165)
    plt.close(fig)

if __name__=='__main__':
    calibration()
    historical()
