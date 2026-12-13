"""Render the digitized Lexington chart, gap sensitivities and noon message."""
from matplotlib.patches import Patch
import numpy as np
from atlas import paint, INK, SEA, PAPER, LIGHT, GREY, plt
from gaps import MASKS, CLOCK, definition, evaluate, scenarios

GOLD="#EE9826"
DARK="#9D4228"
LINE="#617F94"


def theme():
    plt.rcParams.update({"font.family":"DejaVu Sans","text.color":INK,
                         "axes.labelcolor":GREY,"axes.edgecolor":"#C3D0D9",
                         "xtick.color":GREY,"ytick.color":GREY})


def axes_geo(ax):
    ax.set_aspect("equal",adjustable="box")
    ax.set_facecolor(PAPER)
    ax.tick_params(length=0,pad=5,labelsize=9)
    ax.set_axisbelow(True)
    ax.grid(color="#D3DFE6",lw=.55)
    def ew(t):
        if t==0:
            return "180°"
        return f"{180-abs(t)//60}°{'E' if t<0 else 'W'}"
    def ns(t):
        return "0°" if not t else f"{abs(t)//60}°{'S' if t<0 else 'N'}"
    xs=[-300,-180,-60,0,60,180]
    ys=range(-60,361,60)
    ax.set_xticks(list(xs),[ew(t) for t in xs])
    ax.set_yticks(list(ys),[ns(t) for t in ys])


def main():
    theme()
    fig=plt.figure(figsize=(14,8.6),facecolor=PAPER)
    fig.text(.055,.93,"EARHART  /  USS LEXINGTON                                         13–18 JULY 1937",fontsize=10,weight="bold",color=SEA)
    fig.text(.055,.864,"Would drifting objects reach the later air searches?",fontsize=23,weight="bold")
    fig.text(.055,.815,"Three gaps marked on the Navy chart give different answers under the same current.",fontsize=13,color=GREY)
    ax=fig.add_axes([.056,.218,.51,.525])
    axes_geo(ax)
    for key in CLOCK:
        paint(ax,MASKS[key],"#D1E2E9",LINE,lw=.95)
    for key in CLOCK:
        paint(ax,MASKS[key],"none",LINE,lw=.9,z=2)
    ax.set_xlim(-315,247)
    ax.set_ylim(-122,359)
    for i,case in enumerate(["east","rain14","rain15"]):
        p=definition(case)[0]
        paint(ax,p,GOLD,DARK,z=4)
        x,y=p.centroid.coords[0]
        pos=[(158,198),(-45,-59),(-118,170)][i]
        ax.annotate(["A","B","C"][i],(x,y),pos,ha="center",va="center",fontsize=12,color=PAPER,weight="bold",
                    bbox=dict(boxstyle="circle,pad=.35",fc=DARK,ec="none"),
                    arrowprops=dict(arrowstyle="-",color=DARK,lw=1.25),zorder=6)
    ax.scatter([203,207],[48,12],s=18,color=INK,zorder=4)
    for x,y,label in [(203,48,"Howland"),(207,12,"Baker")]:
        ax.annotate(label,(x,y),xytext=(0,-13),textcoords="offset points",ha="center",fontsize=8.5)
    ax.set_title("Charted flight boundaries",loc="left",pad=12,fontsize=13,weight="bold")
    ax.legend(handles=[Patch(facecolor="#D1E2E9",edgecolor=LINE,label="Morning or afternoon search"),
                       Patch(facecolor=GOLD,edgecolor=DARK,label="Gap tested")],
              loc="upper center",bbox_to_anchor=(.5,-.067),ncol=2,frameon=False,fontsize=10)
    right=fig.add_axes([.62,.207,.326,.525],facecolor=PAPER)
    right.set_title("Share entering a later flight area",loc="left",pad=20,fontsize=13,weight="bold")
    right.set_xlim(0,100)
    right.set_ylim(-1.05,12.2)
    right.set_xticks(np.arange(0,101,25),[str(x)+"%" for x in range(0,101,25)])
    right.tick_params(length=0,pad=6,labelsize=10)
    right.set_yticks([])
    right.grid(axis="x",color="#D3DFE6",lw=.75)
    for s in right.spines.values():
        s.set_visible(False)
    settings=[("drop DR","Omit flagged row",GREY),("print","Printed mean",SEA),("W 1.0","West at 1 kt",INK)]
    for i,(case,title) in enumerate([("east","A    July 13   ·   Eastern gap"),("rain14","B    July 14   ·   Rain squall"),("rain15","C    July 15   ·   Rain squall")]):
        top=11.7-4.45*i
        right.text(0,top,title,fontsize=11.5,weight="bold",color=DARK,va="center",bbox=dict(fc=PAPER,ec="none",pad=1))
        for j,(k,label,col) in enumerate(settings):
            y=top-.99-j*.87
            val=evaluate(case,scenarios()[k],brackets=False)[1]
            right.barh(y,val,height=.48,color=col,zorder=3)
            right.text(-2,y,label,ha="right",va="center",fontsize=9.2)
            right.text(val+1.5,y,f"{val:.1f}%",ha="left",va="center",weight="bold",fontsize=9.5,color=col)
    fig.text(.056,.102,"Start with evenly spaced points in each gap at the time of the missed search. Count each point once if it drifts into a later flight area. Times use flight midpoints.",fontsize=10)
    fig.text(.056,.069,"The printed current is 0.45 kt toward 314°. Omitting the doubtful 3.1 kt row gives 0.277 kt toward 312°. Actual currents varied. No sighting probability is implied.",fontsize=9.5,color=GREY)
    fig.text(.056,.037,"Sources include NARA RG 181, search charts folder 1, p. 4, and RG 38, Navy search report, pp. 67–76. All positions and boundaries are approximate.",fontsize=9,color=GREY)
    fig.savefig("lexington.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    main()
