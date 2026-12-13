"""Reproduce the coordinated search and flight diagnostic."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from line_search import (LINE,NORMAL,CENTER,TRACKS,MODES,NAMES,corridor,
                         intervals,sorted_s,percent)

INK="#172e40"
BLUE="#166484"
GREEN="#008474"
OCHRE="#ae5a17"
PURPLE="#7353a3"
PALETTE=[BLUE,GREEN,OCHRE,PURPLE]


def axis_style(ax):
    ax.spines[["top","right","left"]].set_visible(False)
    ax.spines["bottom"].set_color("#b0bdc3")
    ax.tick_params(length=0,pad=7)
    ax.grid(axis="y",color="#d9e2e6",linewidth=.75)
    ax.set_axisbelow(True)


def main():
    with np.load(Path("out/crossings.npz")) as data:
        runs=sorted_s(data)
    plt.rcParams.update({"font.size":10.5,"text.color":INK,"axes.labelcolor":INK,
                          "xtick.color":INK,"ytick.color":INK,"axes.titleweight":"bold",
                          "axes.titlecolor":INK,"font.family":"DejaVu Sans"})
    fig=plt.figure(figsize=(12,7.45),facecolor="white")
    fig.text(.06,.936,"How much of the reported line did Itasca approach?",fontsize=19,weight="bold")
    fig.text(.06,.89,"July 2–3, 1937   /   7 NM daylight radius   /   hypothetical stationary targets at modeled line crossings",fontsize=11)
    ax=fig.add_axes([.075,.195,.345,.62])
    upper=fig.add_axes([.535,.565,.412,.23])
    lower=fig.add_axes([.535,.195,.412,.23])
    for a in [ax,upper,lower]:
        axis_style(a)
    ax.set_facecolor("#f4f8fa")
    ax.set_aspect("equal")
    ax.set(xlim=(-55,82),ylim=(-21,121),xlabel="Nautical miles east of Howland",ylabel="Nautical miles north")
    ax.set_title("Cutter track and two parallel lines",loc="left",pad=13)
    study=corridor("log28")
    for p in getattr(study,"geoms",[study]):
        ax.fill(*p.exterior.xy,color="#bbdfe7",alpha=.9,lw=0)
        for h in p.interiors:
            ax.fill(*h.xy,color="#f4f8fa")
    tr=TRACKS["log28"][:,1:]
    ax.plot(*tr.T,color=BLUE,lw=1.25,label="Log track, including night")
    a=np.array([-25,145])
    for x,c,ls in [(0,INK,"--"),(-11,OCHRE,"--")]:
        pts=CENTER+x*NORMAL+a[:,None]*LINE
        ax.plot(*pts.T,color=c,lw=1.3,ls=ls)
    ax.text(-46,38,"11 NM\nWSW",color=OCHRE,ha="center",fontsize=9,weight="bold")
    ax.text(-30,107,"337°",fontsize=10,weight="bold")
    ax.text(41,112,"7 NM by day",color=BLUE,fontsize=10,weight="bold")
    top=intervals(study)[0][1]*LINE+CENTER
    ax.plot(*top,"o",ms=6,color=INK)
    ax.annotate("57 NM",xy=top,xytext=(-10,65),ha="center",arrowprops=dict(arrowstyle="-",lw=.8,color=INK))
    ax.plot(*CENTER,"o",ms=7,color=INK)
    ax.text(7,1,"Howland",weight="bold")
    ax.legend(loc="lower right",frameon=False,fontsize=8.5)
    upper.set_title("Modeled crossings for four navigation assumptions",loc="left",pad=12,fontsize=12)
    upper.axvspan(-6.9,57.2,color="#bbdfe7",alpha=.6,lw=0)
    upper.axvline(0,color=INK,lw=.9,ls=":")
    for name,s,c in zip(NAMES,runs,PALETTE):
        bins=np.arange(-155,216,10)
        counts=np.histogram(s,bins)[0]/len(s)*100
        upper.plot((bins[:-1]+bins[1:])/2,counts,color=c,label=name,lw=2)
    upper.set(xlim=(-130,190),ylim=(0,30),xticks=[-100,-50,0,50,100,150],
              ylabel="% per 10 NM",xlabel="Signed distance on line (NM)     SSE  −   /   +  NNW")
    upper.legend(ncol=1,fontsize=8.8,frameon=False,loc="upper right")
    lower.set_title("Shift the points perpendicular to the line",loc="left",pad=12,fontsize=12)
    u=np.arange(-18,20.001,.25)
    for c,s in zip(PALETTE,runs):
        vals=[]
        for k in TRACKS:
            poly=corridor(k)
            vals.append([percent(intervals(poly,x),s) for x in u])
        lower.fill_between(u,np.min(vals,axis=0),np.max(vals,axis=0),color=c,alpha=.15,lw=0)
        lower.plot(u,vals[1],color=c,lw=1.6)
    lower.axvline(-11,color=OCHRE,ls="--",lw=1.1)
    lower.axvline(0,color=INK,ls=":",lw=.9)
    lower.set(xlim=(-18,20),xticks=[-15,-11,-5,0,5,10,15,20],ylim=(0,100),yticks=[0,25,50,75,100],
              ylabel="% within 7 NM",xlabel="Perpendicular offset (NM)     WSW  −   /   +  ENE")
    fig.text(.06,.067,"Solid curves use the log28 track. Bands show the range across five tracks. The blue strip above marks log28 proximity.",fontsize=9.5)
    fig.text(.06,.038,"A crossing is not a ditching position. Proximity does not imply detection.  Sources • Itasca deck log, Chater report, NOAA 20CRv3",fontsize=9.3)
    plt.savefig("crossings.png",dpi=165)
    plt.close()


if __name__=="__main__":
    main()
