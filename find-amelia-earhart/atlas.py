"""Create a map of two specific search domains. Needs matplotlib."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch, Patch
from matplotlib.lines import Line2D
import numpy as np
from shapely import get_parts
from shapely.geometry.polygon import orient
from tracks import chart
from footprint import sector, covered, DAY, ALL, pct

INK="#142F45"
LIGHT="#E2EBF1"
SEA="#07887C"
NIGHT="#FFB969"
PAPER="#FAFCFD"
GREY="#47627A"


def paint(ax,shape,face,edge="none",lw=1.0,z=1):
    for p in get_parts(shape):
        if p.geom_type!="Polygon" or p.is_empty:
            continue
        p=orient(p)
        rings=[p.exterior,*p.interiors]
        path=MPath.make_compound_path(*(MPath(np.asarray(ring.coords),closed=True) for ring in rings))
        ax.add_patch(PathPatch(path,facecolor=face,edgecolor=edge,lw=lw,zorder=z))


def plot():
    plt.rcParams.update({"font.family":"DejaVu Sans","text.color":INK,
                         "axes.labelcolor":GREY,"axes.edgecolor":"#C3D0D9",
                         "xtick.color":GREY,"ytick.color":GREY})
    track=chart()
    fig,axs=plt.subplots(1,2,figsize=(13,8),facecolor=PAPER)
    fig.subplots_adjust(left=.067,right=.97,top=.758,bottom=.195,wspace=.2)
    fig.text(.06,.936,"EARHART  /  SURFACE SEARCH                                    2–3 JULY 1937",fontsize=10,weight="bold",color=SEA)
    fig.text(.06,.874,"How much of the sector came within 7 nautical miles of Itasca?",fontsize=19,weight="bold")
    fig.text(.06,.83,"The same route covers a larger share of the smaller sector described in a later dispatch.",fontsize=12,color=GREY)
    for ax,region,subtitle,span,ticks in zip(axs,[sector(),sector(0,120,-40,45)],
            ["Original plan   ·   337° to 045°, 40–200 NM","July 6 account   ·   320° to 045°, 0–120 NM"],
            [[-103,153,-16,232],[-91,95,-10,170]],[50,30]):
        ax.set_facecolor(PAPER)
        ax.set_aspect("equal",anchor='N')
        ax.set_xlim(span[:2])
        ax.set_ylim(span[2:])
        ax.set_title(subtitle,fontsize=12,loc="left",pad=13,weight="bold")
        ax.set_xlabel("East of Howland (NM)",fontsize=10)
        ax.set_ylabel("North of Howland (NM)",fontsize=10)
        ax.set_xticks(np.arange(np.ceil(span[0]/ticks)*ticks,span[1],ticks))
        ax.set_yticks(np.arange(0,span[3],ticks))
        ax.tick_params(labelsize=9,length=0,pad=5)
        ax.grid(color="#B2C4D0",lw=.45,alpha=.6,zorder=2)
        paint(ax,region,LIGHT,GREY)
        for win,col,z in [(ALL,NIGHT,3),(DAY,SEA,4)]:
            paint(ax,covered(track,windows=win).intersection(region),col,z=z)
        ax.plot(*track[:,1:].T,color=INK,lw=1.25,zorder=5)
        ax.scatter(0,0,s=30,edgecolor="white",facecolor=INK,zorder=6)
        ax.annotate("Howland",(0,0),xytext=(7,0),textcoords="offset points",va="center",fontsize=9,weight="bold",zorder=7)
        pct1=pct(covered(track),region)
        pct2=pct(covered(track,windows=ALL),region)
        ax.text(.03,.965,f"{pct1:.1f}% daylight",transform=ax.transAxes,fontsize=11,color=SEA,weight="bold",va="top")
        ax.text(.53,.965,f"{pct2:.1f}% all hours",transform=ax.transAxes,fontsize=10,va="top")
    fig.legend(handles=[Line2D([],[],color=INK,label="Chart track"),Patch(color=SEA,label="In range by day"),
                        Patch(color=NIGHT,label="In range only at night"),Patch(color=LIGHT,label="Beyond 7 NM")],
               loc="lower center",bbox_to_anchor=(.5,.099),ncol=4,frameon=False,fontsize=10)
    fig.text(.06,.073,"Static points, chart reconstruction, July 2 at 10:40 through July 3 at 19:10 ship time. Panels use different scales.",fontsize=10)
    fig.text(.06,.042,"Proximity does not measure detection. Sources include the cutter chart (NARA RG 181), Thompson’s report and the July 6 dispatch.",fontsize=9,color=GREY)
    fig.savefig("sectors.png",dpi=150)
    plt.close(fig)


if __name__=="__main__":
    plot()
