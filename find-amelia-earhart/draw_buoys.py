"""Track displacements and cumulative opportunity in the three areas."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from drifters import DURATION,Region
from analogue import SITES,read,subset,unit

INK="#1a3342"
OCEAN="#247898"
GREEN="#007e69"
WARM="#c15421"
GREY="#9db4bf"


def main():
    data=read()
    region=Region()
    plt.rcParams.update({"font.size":10,"axes.spines.right":False,"axes.spines.top":False,
                         "axes.edgecolor":"#a2b4bc","axes.labelcolor":INK,"text.color":INK,
                         "axes.titlecolor":INK,"xtick.color":INK,"ytick.color":INK})
    fig,axes=plt.subplots(2,3,figsize=(12.6,8.4),gridspec_kw={"height_ratios":[1.33,1]})
    fig.subplots_adjust(top=.81,bottom=.17,wspace=.24,hspace=.37,left=.075,right=.965)
    fig.text(.055,.933,"Did the current carry missed water into later flights?",size=20,weight="bold")
    fig.text(.055,.889,"Modern buoy paths translated to the chart gaps   /   June–August starts within 90 NM   /   one per drogued buoy at each site",size=11)
    for ax in axes.ravel():
        ax.grid(color="#dee7ea",lw=.6)
        ax.set_axisbelow(True)
        ax.tick_params(length=0,pad=5)
    titles=("July 13   ·   eastern gap","July 14   ·   rain gap","July 15   ·   rain gap")
    for j,site in enumerate(SITES):
        a,b=axes[:,j]
        x=subset(data,site,status=1)
        wins={w.uid:w for w in region.select(site) if not w.reason and w.drogue}
        assert set(wins)==set(x["uid"])
        h=DURATION[site]
        a.set_title(titles[j],loc="left",weight="bold",pad=13,size=12)
        a.set_aspect("equal",adjustable="box")
        a.set(xlim=(-230,230),ylim=(-180,180),xticks=[-200,-100,0,100,200],
              yticks=[-150,-75,0,75,150],xlabel="Displacement east (NM)")
        a.axhline(0,c="#aec4cf",lw=.8)
        a.axvline(0,c="#aec4cf",lw=.8)
        for row in np.sort(x,order="mid"):
            w=wins[row["uid"]]
            points=w.offset(np.r_[np.arange(0,h,6),h])
            assert (abs(points[:,0])<230).all() and (abs(points[:,1])<180).all()
            color=WARM if row["mid"]>=90 else OCEAN
            a.plot(*points.T,c=color,lw=1.7 if color==WARM else .95,
                   alpha=.97 if color==WARM else .60)
            a.plot(*points[-1],"o",ms=3.1,c=color)
        a.plot(0,0,"o",ms=5,c=INK)
        a.text(.025,.92,f"{(x['mid']>=90).sum()} of {len(x)} reach 90%",color=WARM,
               transform=a.transAxes,weight="bold")
        a.text(.975,.045,f"{h:.1f} hours",ha="right",transform=a.transAxes,color=INK)
        if j==0:
            a.set_ylabel("Displacement north (NM)")
        # Rank on midpoint share, preserving ties and pairing intervals.
        for i,k in enumerate(np.lexsort((x["outer3"],x["mid"]))):
            color=WARM if x["mid"][k]>=90 else OCEAN
            b.plot([i,i],[x["inner3"][k],x["outer3"][k]],c=GREY,lw=2)
            b.plot(i,x["mid"][k],"o",ms=4.2,c=color)
        b.set(xlim=(-1,len(x)),ylim=(-5,107),yticks=[0,25,50,75,100],
              xticks=[],xlabel=f"{len(x)} tracks, ranked by overlap")
        b.axhline(90,color=WARM,ls="--",lw=.9)
        if j==0:
            b.set_ylabel("Area in later flights (%)")
    fig.text(.055,.096,"Each dot below is one path at flight midpoints. Grey bars allow the full flight windows and ±3 NM changes to flight boundaries.",size=10)
    fig.text(.055,.059,"Orange marks at least 90% overlap. These analogues do not estimate 1937 probabilities or include direct windage.  Sources • NOAA GDP and RG 181",size=9.3)
    fig.savefig("buoys.png",dpi=162)
    plt.close(fig)


if __name__=="__main__":
    main()
